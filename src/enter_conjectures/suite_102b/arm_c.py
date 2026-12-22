"""Study 102B vNext — Arm 102BvC (v6.0, upgraded from v5.0-enter):
CGR Network Pruning, Greedy CGR-Lite Trajectory, Head-to-Head CYP2D6i Swap,
Deduplicated FDA Phase-4 CNS Benchmark & ENTER M2+M7+M8 Spectral/W+/- /RVW Audit.
"""
from __future__ import annotations

import json
from collections import deque
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd

from .governance import (
    GOVERNANCE_FLAGS,
    bh_fdr,
    compute_rvw_certificate,
    dump_strict_json,
    spectral_paving_blocks,
    wpm_hub_leverage_audit,
)

CGR_MOLECULES = {
    "Core_DXM": ["dextromethorphan"],
    "Core_Piracetam": ["piracetam"],
    "Core_CYP2D6i": ["bupropion"],
    "Bacopa": ["bacoside A", "bacopaside I", "bacoside A3"],
    "cAMP_Forskolin": ["forskolin", "colforsin"],
    "cAMP_Sceletium": ["mesembrine"],
    "Citicoline": ["citicoline"],
    "Omega3_DHA": ["docosahexaenoic acid"],
    "Fisetin": ["fisetin"],
    "L_Glutamine": ["L-glutamine"],
    "NAC": ["acetylcysteine"],
    "NMN": ["nicotinamide mononucleotide"],
}

CYP2D6_PANEL = ["bupropion", "quinidine", "fluoxetine", "paroxetine", "duloxetine"]

FDA_CNS_BENCHMARK_PANEL = [
    "ketamine", "memantine", "amantadine", "fluvoxamine", "fluoxetine", "vortioxetine",
    "bupropion", "quinidine", "donepezil", "galantamine", "riluzole", "lamotrigine",
    "aripiprazole", "clozapine", "quetiapine", "roflumilast", "trazodone", "amitriptyline",
]

CURATED_MECHANISTIC_TARGETS_BASE = {
    "Core_CYP2D6i": ["CYP2D6"],
    "cAMP_Forskolin": ["ADCY1", "ADCY8"],
    "cAMP_Sceletium": ["PDE4A", "PDE4B", "PDE4C", "PDE4D", "SLC6A4"],
    "Bacopa": ["BDNF", "NTRK2", "CREBBP", "CAMK2A"],
    "Core_Piracetam": ["GRIA1", "GRIA2", "GRIA3", "GRIA4"],
    "L_Glutamine": [
        "GLUL", "GLS", "GLS2", "SLC1A1", "SLC1A2", "SLC1A3",
        "SLC38A1", "SLC38A2", "SLC38A3", "SLC17A6", "SLC17A7", "SLC17A8",
    ],
    "NAC": ["SLC7A11", "GCLC", "GCLM", "GRIN1", "GRIN2A", "GRIN2B"],
    "NMN": ["NAMPT", "SIRT1", "PPARGC1A"],
    "Citicoline": ["PCYT1A", "CHKA", "CHPT1", "CEPT1", "CHRNA7", "P2RY2", "UCK2", "SLC5A7"],
    "Omega3_DHA": ["PLA2G4A", "PLA2G4B", "PLA2G4C", "PLA2G4D", "PLA2G4E", "PLA2G4F", "DLG4", "GRIA1", "GRIA2"],
}
CITICOLINE_KENNEDY_ONLY = ["PCYT1A", "CHKA", "CHPT1", "CEPT1"]


class SimpleGraph:
    def __init__(self) -> None:
        self._adj: Dict[str, Dict[str, float]] = {}

    def add_edge(self, u: str, v: str, weight: float = 1.0) -> None:
        if u == v:
            return
        self._adj.setdefault(u, {})[v] = max(weight, self._adj.get(u, {}).get(v, 0.0))
        self._adj.setdefault(v, {})[u] = max(weight, self._adj.get(v, {}).get(u, 0.0))

    def nodes(self) -> List[str]:
        return list(self._adj.keys())

    def degree(self, n: str) -> int:
        return len(self._adj.get(n, ()))

    def number_of_nodes(self) -> int:
        return len(self._adj)

    def number_of_edges(self) -> int:
        return sum(len(v) for v in self._adj.values()) // 2

    def shortest_path_lengths(self, source: str) -> Dict[str, int]:
        dist = {source: 0}
        q = deque([source])
        while q:
            u = q.popleft()
            du = dist[u] + 1
            for v in self._adj.get(u, ()):
                if v not in dist:
                    dist[v] = du
                    q.append(v)
        return dist

    def to_adjacency_matrix(self) -> np.ndarray:
        nds = sorted(self._adj.keys())
        idx = {n: i for i, n in enumerate(nds)}
        A = np.zeros((len(nds), len(nds)), dtype=float)
        for u, nbrs in self._adj.items():
            iu = idx[u]
            for v, w in nbrs.items():
                A[iu, idx[v]] = float(w)
        return A


class NetworkProximityEngine:
    def __init__(self, G: SimpleGraph, anchor_genes: List[str], disorder_weights: Dict[str, Dict[str, float]], occ_midpoint: float = 4.5) -> None:
        self.G = G
        self.occ_midpoint = occ_midpoint
        self.nodes = sorted(G.nodes())
        self.node_to_idx = {n: i for i, n in enumerate(self.nodes)}
        self.anchors = [a for a in anchor_genes if a in self.node_to_idx]

        n_a, n_v = len(self.anchors), len(self.nodes)
        D = np.full((n_a, n_v), np.inf, dtype=float)
        for i, a in enumerate(self.anchors):
            for node, dist in G.shortest_path_lengths(a).items():
                D[i, self.node_to_idx[node]] = float(dist)
        self.D = D

        self.disorder_vecs = {
            dis: np.array([max(0.0, float(wmap.get(a, 0.0))) for a in self.anchors], dtype=float)
            for dis, wmap in disorder_weights.items()
        }

        degs = np.array([G.degree(n) for n in self.nodes])
        order = np.argsort(degs)
        ranks = np.empty(n_v, dtype=int)
        ranks[order] = np.arange(n_v)
        n_bins = min(10, max(1, n_v // 5))
        self.node_bin: Dict[str, int] = {}
        self.bins: Dict[int, List[str]] = {}
        for i, n in enumerate(self.nodes):
            b = int(ranks[i] * n_bins / max(1, n_v))
            self.node_bin[n] = b
            self.bins.setdefault(b, []).append(n)

    def coverage(self, target_dict: Dict[str, float], disorder_name: str, max_hops: int | None = None, anchor_mask: np.ndarray | None = None, fixed_denom: bool = True) -> float:
        w = self.disorder_vecs[disorder_name]
        if anchor_mask is not None:
            w = np.where(anchor_mask, w, 0.0)
        pos_a = w > 0
        if not np.any(pos_a):
            return 0.0
        t_items = [(self.node_to_idx[g], float(p)) for g, p in target_dict.items() if g in self.node_to_idx]
        if not t_items:
            return 0.0
        t_idx = np.array([x[0] for x in t_items], dtype=int)
        p_vec = np.array([x[1] for x in t_items], dtype=float)

        sub_D = self.D[np.ix_(pos_a, t_idx)]
        if max_hops is not None:
            sub_D = np.where(sub_D <= max_hops, sub_D, np.inf)
        scale = np.maximum(1.0, p_vec - 4.5)
        occ = 1.0 / (1.0 + np.power(10.0, self.occ_midpoint - p_vec))
        scores = np.where(np.isfinite(sub_D), occ[None, :] / (1.0 + sub_D / scale[None, :]), -1.0)
        best = scores.max(axis=1)
        valid = best >= 0.0
        if not np.any(valid):
            return 0.0
        w_pos = w[pos_a]
        if fixed_denom:
            return float(np.dot(w_pos, np.where(valid, best, 0.0)) / np.sum(w_pos))
        wa = w_pos[valid]
        return float(np.dot(wa, best[valid]) / np.sum(wa))

    def fraction_anchors_reached(self, target_dict: Dict[str, float], max_hops: int | None = None) -> float:
        t_idx = np.array([self.node_to_idx[g] for g in target_dict if g in self.node_to_idx], dtype=int)
        if len(t_idx) == 0:
            return 0.0
        fracs = []
        for w in self.disorder_vecs.values():
            pos_a = w > 0
            if not np.any(pos_a):
                continue
            sub_D = self.D[np.ix_(pos_a, t_idx)]
            reached = np.any(sub_D <= max_hops, axis=1) if max_hops is not None else np.any(np.isfinite(sub_D), axis=1)
            fracs.append(float(np.mean(reached)))
        return float(np.mean(fracs)) if fracs else 0.0

    def mean_coverage(self, target_dict: Dict[str, float], max_hops: int | None = None, anchor_mask: np.ndarray | None = None, fixed_denom: bool = True) -> float:
        vals = [self.coverage(target_dict, d, max_hops=max_hops, anchor_mask=anchor_mask, fixed_denom=fixed_denom) for d in self.disorder_vecs]
        return float(np.mean(vals)) if vals else 0.0


def aggregate_targets(comp_map: Dict[str, Dict[str, float]], exclude=None, attenuate=None, penalty: float = 0.0) -> Dict[str, float]:
    excl = {exclude} if isinstance(exclude, str) else (set(exclude) if exclude else set())
    agg: Dict[str, float] = {}
    for label, d in comp_map.items():
        if label in excl:
            continue
        for s, p in d.items():
            eff = max(0.0, p - penalty) if (attenuate and label in attenuate) else p
            agg[s] = max(agg.get(s, 0.0), eff)
    return agg


def _run_perm_null(engine: NetworkProximityEngine, comp_map: Dict[str, Dict[str, float]], mode: str, n_perm: int, pk_penalty: float, seed: int, pk_mode: bool | None = None) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    pk = ("pk" in mode.lower()) if pk_mode is None else bool(pk_mode)
    full_obs = engine.mean_coverage(aggregate_targets(comp_map))
    rows = []
    for comp_label, cdict in sorted(comp_map.items()):
        tg = {s: p for s, p in cdict.items() if s in engine.node_to_idx}
        k = len(tg)
        is_pk_gate = pk and (comp_label == "Core_CYP2D6i")
        rest_unatt = aggregate_targets(comp_map, exclude=comp_label)
        rest_base = aggregate_targets(comp_map, exclude=comp_label, attenuate={"Core_DXM"}, penalty=pk_penalty) if is_pk_gate else rest_unatt
        rest_cov = engine.mean_coverage(rest_base)
        obs_delta = full_obs - rest_cov
        if k == 0:
            rows.append({"mode": mode, "pk_gated": pk, "component": comp_label, "n_targets": 0, "observed_delta": obs_delta, "null_mean": None, "null_std": None, "z_score": None, "p_value": None})
            continue
        pvals = list(tg.values())
        t_syms = list(tg.keys())
        null_d = np.empty(n_perm, dtype=float)
        for j in range(n_perm):
            rand_t: Dict[str, float] = {}
            used = set()
            for i, s in enumerate(t_syms):
                pool = engine.bins.get(engine.node_bin.get(s, 0), engine.nodes)
                avail = [n for n in pool if n not in used] or engine.nodes
                rs = avail[int(rng.integers(0, len(avail)))]
                used.add(rs)
                rand_t[rs] = max(rand_t.get(rs, 0.0), pvals[i])
            base_j = rest_unatt if (is_pk_gate and "CYP2D6" in rand_t) else rest_base
            full_j = dict(base_j)
            for s, p in rand_t.items():
                full_j[s] = max(full_j.get(s, 0.0), p)
            null_d[j] = engine.mean_coverage(full_j) - rest_cov
        mu, sd = float(null_d.mean()), float(null_d.std())
        z = (obs_delta - mu) / sd if sd > 1e-12 else 0.0
        p = float((np.sum(null_d >= obs_delta - 1e-12) + 1) / (n_perm + 1))
        rows.append({"mode": mode, "pk_gated": pk, "component": comp_label, "n_targets": k, "observed_delta": obs_delta, "null_mean": mu, "null_std": sd, "z_score": z, "p_value": p})
    df = pd.DataFrame(rows)
    df["q_bh"] = bh_fdr(df["p_value"].tolist())
    return df.sort_values("z_score", ascending=False).reset_index(drop=True)


def run_102bvC_v6(cache_dir: Path, cgr_modules: Dict[str, List[str]], out_dir: Path) -> Dict[str, Any]:
    api_dir = cache_dir / "api_live"
    chembl_raw = json.loads((api_dir / "chembl_102b_live.json").read_text())["molecules"]
    ot_scores = json.loads((api_dir / "opentargets_102b_live.json").read_text())["scores"]
    edges_700 = json.loads((api_dir / "string_v12_102b_700.json").read_text())
    edges_400 = json.loads((api_dir / "string_v12_102b_400.json").read_text())

    anchor_genes = sorted({g for gl in cgr_modules.values() for g in gl})
    anchor_set = set(anchor_genes)

    G700, G400 = SimpleGraph(), SimpleGraph()
    for e in edges_700:
        G700.add_edge(str(e["preferredName_A"]).upper(), str(e["preferredName_B"]).upper(), weight=float(e["score"]))
    for e in edges_400:
        G400.add_edge(str(e["preferredName_A"]).upper(), str(e["preferredName_B"]).upper(), weight=float(e["score"]))

    eng700 = NetworkProximityEngine(G700, anchor_genes, ot_scores, occ_midpoint=4.5)
    eng400 = NetworkProximityEngine(G400, anchor_genes, ot_scores, occ_midpoint=4.5)

    # Resolve binding maps from live ChEMBL cache
    binding_map: Dict[str, Dict[str, float]] = {}
    for lbl, aliases in CGR_MOLECULES.items():
        merged: Dict[str, float] = {}
        for nm in aliases:
            for g, p in chembl_raw.get(nm, {}).get("targets_by_symbol", {}).items():
                merged[g] = max(merged.get(g, 0.0), float(p))
        binding_map[lbl] = merged

    cyp_binding = {cyp: dict(chembl_raw.get(cyp, {}).get("targets_by_symbol", {})) for cyp in CYP2D6_PANEL}

    def _build_cmap(include_mech: bool = True, pseudo_p: float = 6.0, citi_kennedy_only: bool = False, cyp_name: str | None = None) -> Dict[str, Dict[str, float]]:
        cm = {lbl: dict(binding_map.get(lbl, {})) for lbl in CGR_MOLECULES}
        if cyp_name is not None:
            cm["Core_CYP2D6i"] = dict(cyp_binding.get(cyp_name, {}))
        if include_mech:
            for lbl, syms in CURATED_MECHANISTIC_TARGETS_BASE.items():
                use_syms = CITICOLINE_KENNEDY_ONLY if (lbl == "Citicoline" and citi_kennedy_only) else syms
                cur = cm.get(lbl, {})
                for s in use_syms:
                    cur[s] = max(cur.get(s, 0.0), pseudo_p)
                cm[lbl] = cur
        return cm

    cmap_full = _build_cmap(include_mech=True, pseudo_p=6.0, citi_kennedy_only=False)
    cmap_kenn = _build_cmap(include_mech=True, pseudo_p=6.0, citi_kennedy_only=True)

    # 1. Permutation nulls (1,000 perms primary PK & non-PK; 400 perms STRING>=400 PK-gated)
    perm_pk = _run_perm_null(eng700, cmap_full, "with_metabolic_and_pk", 1000, 1.0, GOVERNANCE_FLAGS["SEED"], pk_mode=True)
    perm_mech = _run_perm_null(eng700, cmap_full, "with_metabolic", 1000, 1.0, GOVERNANCE_FLAGS["SEED"], pk_mode=False)
    perm_400 = _run_perm_null(eng400, cmap_full, "string400_pk", 400, 1.0, GOVERNANCE_FLAGS["SEED"], pk_mode=True)

    perm_pk.to_csv(out_dir / "102BvC_v6_permutation_null_pk.csv", index=False)
    perm_mech.to_csv(out_dir / "102BvC_v6_permutation_null_metabolic.csv", index=False)
    perm_400.to_csv(out_dir / "102BvC_v6_permutation_null_string400_pk.csv", index=False)

    # Citicoline dual-axis audit
    citi_dual = {
        "Kennedy_Only_4g_delta": float(eng700.mean_coverage(aggregate_targets(cmap_kenn)) - eng700.mean_coverage(aggregate_targets(cmap_kenn, exclude="Citicoline"))),
        "Full_CDP_Axis_8g_delta": float(eng700.mean_coverage(aggregate_targets(cmap_full)) - eng700.mean_coverage(aggregate_targets(cmap_full, exclude="Citicoline"))),
    }

    # 2. Greedy backward CGR-Lite pruning (k = 12 -> 1)
    active = sorted(cmap_full.keys())
    full_cov = eng700.mean_coverage(aggregate_targets(cmap_full))
    prune_rows = [{"step": 0, "k_remaining": len(active), "dropped_this_step": "NONE (Full Stack)", "mean_cov_4dis": full_cov, "pct_of_full": 100.0, "step_loss": 0.0, "remaining_stack": ",".join(active)}]
    cur_cov = full_cov
    for step in range(1, len(active)):
        best_drop, best_cov = None, -1.0
        for cand in active:
            rem = [c for c in active if c != cand]
            cyp_miss = "Core_CYP2D6i" not in rem
            agg = aggregate_targets({c: cmap_full[c] for c in rem}, attenuate={"Core_DXM"} if cyp_miss else None, penalty=1.0)
            cov = eng700.mean_coverage(agg)
            if cov > best_cov:
                best_cov, best_drop = cov, cand
        active.remove(best_drop)
        prune_rows.append({"step": step, "k_remaining": len(active), "dropped_this_step": best_drop, "mean_cov_4dis": best_cov, "pct_of_full": 100.0 * best_cov / max(full_cov, 1e-12), "step_loss": cur_cov - best_cov, "remaining_stack": ",".join(active)})
        cur_cov = best_cov
    prune_df = pd.DataFrame(prune_rows)
    prune_df.to_csv(out_dir / "102BvC_v6_greedy_pruning_curve.csv", index=False)

    # 3. Fixed-denominator hop sensitivity (d=0 <= d<=1 <= Full Graph)
    full_agg = aggregate_targets(cmap_full)
    hop_rows = []
    for lbl, mh in [("d=0 (Direct Only)", 0), ("d<=1 (1-Hop)", 1), ("Full Graph", None)]:
        fc = eng700.mean_coverage(full_agg, max_hops=mh, fixed_denom=True)
        r = {"hop_scope": lbl, "pct_anchors_reached": 100.0 * eng700.fraction_anchors_reached(full_agg, max_hops=mh), "full_cov": fc}
        for comp in ("Core_DXM", "Core_CYP2D6i", "Core_Piracetam", "cAMP_Sceletium", "Citicoline", "L_Glutamine"):
            att = {"Core_DXM"} if comp == "Core_CYP2D6i" else None
            r[comp] = fc - eng700.mean_coverage(aggregate_targets(cmap_full, exclude=comp, attenuate=att, penalty=1.0), max_hops=mh, fixed_denom=True)
        hop_rows.append(r)
    hop_df = pd.DataFrame(hop_rows)
    hop_df.to_csv(out_dir / "102BvC_v6_hop_sensitivity.csv", index=False)

    # 4. Per-module LOO heatmap table (Modules 01-06)
    mod_rows = []
    for mname, mgenes in cgr_modules.items():
        if mname == "07_Pharm_Metabolic":
            continue
        mset = set(mgenes)
        amask = np.array([a in mset for a in eng700.anchors], dtype=bool)
        base_m = eng700.mean_coverage(full_agg, anchor_mask=amask)
        row = {"module": mname, "base_cov": base_m}
        for comp in sorted(cmap_full.keys()):
            att = {"Core_DXM"} if comp == "Core_CYP2D6i" else None
            row[comp] = base_m - eng700.mean_coverage(aggregate_targets(cmap_full, exclude=comp, attenuate=att, penalty=1.0), anchor_mask=amask)
        mod_rows.append(row)
    mod_df = pd.DataFrame(mod_rows)
    mod_df.to_csv(out_dir / "102BvC_v6_per_module_loo_delta.csv", index=False)

    # 5. Head-to-head CYP2D6i network swap
    cyp_rows = []
    for cyp in CYP2D6_PANEL:
        cm_c = _build_cmap(include_mech=True, pseudo_p=6.0, cyp_name=cyp)
        fc = eng700.mean_coverage(aggregate_targets(cm_c))
        cyp_rows.append({
            "CYP2D6i": cyp,
            "n_binding_targets": len(cyp_binding.get(cyp, {})),
            "solo_cov_4dis": eng700.mean_coverage(cm_c["Core_CYP2D6i"]),
            "full_stack_cov": fc,
            "delta_no_pk": fc - eng700.mean_coverage(aggregate_targets(cm_c, exclude="Core_CYP2D6i")),
            "delta_with_pk": fc - eng700.mean_coverage(aggregate_targets(cm_c, exclude="Core_CYP2D6i", attenuate={"Core_DXM"}, penalty=1.0)),
        })
    cyp_df = pd.DataFrame(cyp_rows).sort_values("solo_cov_4dis", ascending=False).reset_index(drop=True)
    cyp_df.to_csv(out_dir / "102BvC_v6_CYP2D6i_network_swap.csv", index=False)

    # 6. Parent-deduplicated FDA Phase-4 CNS Benchmark Leaderboard
    by_parent: Dict[str, Dict[str, Any]] = {}
    for bdrug in FDA_CNS_BENCHMARK_PANEL:
        info = chembl_raw.get(bdrug, {})
        cid = info.get("parent_chembl_id")
        tdict = info.get("targets_by_symbol", {})
        if not cid or not tdict:
            continue
        hits_anchor = sorted(set(tdict.keys()) & anchor_set)
        covs = {d: eng700.coverage(tdict, d) for d in ("MDD", "BIP", "SCZ", "OCD")}
        rec = {
            "parent_chembl_id": cid,
            "drug_name": bdrug.upper(),
            "n_total_targets": len(tdict),
            "n_anchor_hits": len(hits_anchor),
            "targets_hit": ", ".join(hits_anchor[:8]),
            "mean_cov_4dis": float(np.mean(list(covs.values()))),
            "cov_MDD": covs["MDD"],
            "cov_BIP": covs["BIP"],
            "cov_SCZ": covs["SCZ"],
            "cov_OCD": covs["OCD"],
        }
        cur = by_parent.get(cid)
        if cur is None or (rec["n_anchor_hits"], rec["mean_cov_4dis"]) > (cur["n_anchor_hits"], cur["mean_cov_4dis"]):
            by_parent[cid] = rec
    fda_df = pd.DataFrame(list(by_parent.values())).sort_values("mean_cov_4dis", ascending=False).reset_index(drop=True)
    fda_df.to_csv(out_dir / "102BvC_v6_fda_phase4_benchmark.csv", index=False)

    # 7. ENTER M2+M7+M8 Spectral Paving, W+/- Hub Leverage & RVW Cutoff Audit (STRING 700 vs 400)
    A700 = G700.to_adjacency_matrix()
    labels_pav, max_blk_op = spectral_paving_blocks(A700, n_blocks=4)
    wpm = wpm_hub_leverage_audit(A700 @ A700.T, k=1, tau=0.25)
    z700 = dict(zip(perm_pk["component"], perm_pk["z_score"].fillna(0.0)))
    z400 = dict(zip(perm_400["component"], perm_400["z_score"].fillna(0.0)))
    rvw = compute_rvw_certificate(z700, z400, sensitivity_thresh=0.15)

    enter_audit = {
        "n_paving_blocks": int(len(set(labels_pav))),
        "max_block_laplacian_op_norm": float(max_blk_op),
        "wpm_eta_1": float(wpm["eta_k"]),
        "polygenic_pass": bool(wpm["polygenic_pass"]),
        "hub_flag": wpm["flag"],
        "rvw_700_vs_400": float(rvw["rvw"]),
        "spearman_rho_700_vs_400": float(rvw["spearman_rho"]),
        "cutoff_sensitive": bool(rvw["cutoff_sensitive"]),
    }

    summary = {
        "arm": "102BvC",
        "version": "v6.0",
        "governance": GOVERNANCE_FLAGS,
        "string_graphs": {
            "primary_700": {"nodes": G700.number_of_nodes(), "edges": G700.number_of_edges()},
            "sensitivity_400": {"nodes": G400.number_of_nodes(), "edges": G400.number_of_edges()},
        },
        "full_stack_mean_cov_4dis": float(full_cov),
        "citicoline_dual_axis_audit": citi_dual,
        "enter_m2_m7_m8_audit": enter_audit,
        "permutation_null_pk": perm_pk.to_dict(orient="records"),
        "permutation_null_string400_pk": perm_400.to_dict(orient="records"),
        "greedy_pruning_curve": prune_df.to_dict(orient="records"),
        "hop_sensitivity": hop_df.to_dict(orient="records"),
        "cyp2d6i_network_swap": cyp_df.to_dict(orient="records"),
        "fda_phase4_top10": fda_df.head(10).to_dict(orient="records"),
        "status": "PASS",
    }
    dump_strict_json(summary, out_dir / "102BvC_v6_summary.json")
    return summary
