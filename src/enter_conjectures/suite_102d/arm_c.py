"""102DvC v7.0: Metabolite-Deconvolved LINCS L1000, CRISPR-KO Synergy/Cancellation & Direct CNS RNA-seq Audit."""
from __future__ import annotations

import gzip
import itertools
import math
import pathlib
import re
from typing import Any, Dict, List, Set, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from .governance import GOVERNANCE, bh_fdr, bot_miss, camera_vif_test, load_gmt

BG_UNIVERSE = 12328
OPPOSITION_THRESH = -0.25

COMPOUND_PANEL: Dict[str, str] = {
    "citicoline": "Title_Direct_CDP",
    "nmn": "Title_Direct_NMN",
    "nac": "Title_Direct_NAC",
    "piracetam": "Core_CGR",
    "dextrorphan": "Core_CGR",
    "quinidine": "Core_CGR",
    "bupropion": "Core_CGR",
    "choline": "Proxy_CDP_Metabolite",
    "uridine": "Proxy_CDP_Metabolite",
    "cytidine": "Proxy_CDP_Metabolite",
    "betaine": "Proxy_CDP_OneCarbon",
    "folic_acid": "Proxy_CDP_OneCarbon",
    "donepezil": "Proxy_Cholinergic_AChEi",
    "galantamine": "Proxy_Cholinergic_AChEi",
    "rivastigmine": "Proxy_Cholinergic_AChEi",
    "physostigmine": "Proxy_Cholinergic_AChEi",
    "nicotine": "Proxy_Cholinergic_nAChR",
    "varenicline": "Proxy_Cholinergic_nAChR",
    "carbachol": "Proxy_Cholinergic_mAChR",
    "nicotinamide": "Proxy_NMN_NAD",
    "niacin": "Proxy_NMN_NAD",
    "resveratrol": "Proxy_NMN_SIRT1",
    "glutamine": "Comparator_CGR",
    "forskolin": "Comparator_CGR",
    "fisetin": "Comparator_CGR",
    "ketamine": "Comparator_Glutamatergic",
    "riluzole": "Comparator_Glutamatergic",
}

CURATED_ALIASES: Dict[str, List[str]] = {
    "citicoline": ["citicoline", "cdp-choline", "cytidine 5'-diphosphocholine", "cytidine diphosphate choline"],
    "nmn": ["nicotinamide mononucleotide", "beta-nicotinamide mononucleotide", "nmn"],
    "nac": ["n-acetyl-l-cysteine", "n-acetylcysteine", "acetylcysteine", "n-acetyl cysteine"],
    "choline": ["choline", "choline chloride", "choline bitartrate", "choline-chloride"],
    "uridine": ["uridine", "uridine-5'-monophosphate", "uridine 5'-monophosphate"],
    "cytidine": ["cytidine"],
    "betaine": ["betaine", "betaine anhydrous", "trimethylglycine"],
    "folic_acid": ["folic acid", "folic-acid", "folate"],
    "donepezil": ["donepezil", "donepezil hydrochloride"],
    "galantamine": ["galantamine", "galantamine hydrobromide"],
    "rivastigmine": ["rivastigmine", "rivastigmine tartrate"],
    "physostigmine": ["physostigmine", "physostigmine salicylate"],
    "nicotine": ["nicotine", "nicotine ditartrate"],
    "varenicline": ["varenicline", "varenicline tartrate"],
    "carbachol": ["carbachol", "carbamylcholine"],
    "nicotinamide": ["nicotinamide", "niacinamide"],
    "niacin": ["niacin", "nicotinic acid"],
    "dextrorphan": ["dextrorphan", "dextrorphan tartrate"],
    "glutamine": ["glutamine", "l-glutamine"],
}

CRISPR_KO_TARGETS = ["CHKA", "CHKB", "SLC44A1", "CHRNA7", "P2RY2", "UCK2", "NAMPT", "SIRT1", "NFE2L2"]

SUPER_MODULE_RULES: Dict[str, Tuple[str, ...]] = {
    "SM1_LTP_Glutamatergic": ("long-term potentiation", "long-term synaptic potentiation", "glutamatergic synapse", "regulation of synaptic plasticity", "glutamate receptor signaling"),
    "SM2_Neurotrophin_mTOR_Transl": ("neurotrophin signaling", "mtor signaling", "tor signaling", "brain-derived neurotrophic", "positive regulation of translation", "translational elongation"),
    "SM3_Spine_Actin_Remodel": ("regulation of actin cytoskeleton", "dendritic spine", "actin filament organization", "actin cytoskeleton reorganization"),
    "SM4_PSD_Adhesion_GABA": ("cell adhesion molecules", "gabaergic synapse", "postsynaptic density", "synapse assembly", "synapse organization"),
    "SM5_Vesicle_Neurotrans": ("synaptic vesicle cycle", "synaptic vesicle", "neurotransmitter secretion", "neurotransmitter transport", "vacuolar proton-transporting v-type atpase"),
    "SM6_Astro_GSH_Redox": ("glutathione metabolism", "glutathione metabolic", "cellular response to oxidative stress", "glutamate metabolic", "alanine, aspartate and glutamate metabolism"),
    "SM7_Mito_Bioenergetics": ("oxidative phosphorylation", "fatty acid degradation", "fatty acid beta-oxidation", "mitochondrial translation", "atp synthesis coupled electron transport", "citrate cycle"),
    "SM8_Kennedy_PC_Cholin": ("glycerophospholipid metabolism", "cholinergic synapse", "phosphatidylcholine", "glycerophospholipid biosynthetic", "choline metabolic"),
    "SM9_NAD_Pyrimidine_Salvage": ("nicotinate and nicotinamide metabolism", "pyrimidine metabolism", "nad biosynthetic", "nad metabolic", "nicotinamide"),
}

MITO_STRESS_DIAGNOSTIC: Dict[str, List[str]] = {
    "ISR_UPRmt_Stress": ["ATF4", "DDIT3", "CHAC1", "TRIB3", "ASNS", "HSPA9", "HSPD1", "HSPE1", "LONP1", "CLPP", "GDF15", "FGF21", "EIF2AK3", "PPP1R15A", "SESN2"],
    "Apoptosis_Mitophagy": ["BAX", "BBC3", "PMAIP1", "CASP3", "CASP9", "CYCS", "PINK1", "PRKN", "BNIP3", "BNIP3L", "FUNDC1", "OPTN", "SQSTM1", "BECN1"],
    "OXPHOS_Core_Complex": ["NDUFA1", "NDUFA2", "NDUFB7", "NDUFS1", "NDUFV1", "SDHA", "SDHB", "SDHAF1", "UQCRC1", "UQCRC2", "COX4I1", "COX5A", "COX6A1", "ATP5F1A", "ATP5F1B", "ATP5MC1"],
    "Mito_Biogenesis_Fus": ["PPARGC1A", "PPARGC1B", "TFAM", "NRF1", "NFE2L2", "OPA1", "MFN1", "MFN2", "TOMM20", "TOMM40", "POLG", "SIRT3"],
}


def _build_super_modules(libs: Dict[str, Dict[str, List[str]]]) -> Dict[str, Set[str]]:
    out: Dict[str, Set[str]] = {}
    for sm, pats in SUPER_MODULE_RULES.items():
        genes: Set[str] = set()
        for lib in libs.values():
            for term, glist in lib.items():
                tl = term.lower()
                if any(p in tl for p in pats) and len(glist) <= 350:
                    genes.update(glist)
        out[sm] = genes
    return out


def _signed_log2_or(up_g: Set[str], dn_g: Set[str], gset: Set[str], n_bg: int = BG_UNIVERSE) -> float:
    def _l2or(ov: int, sn: int, pn: int) -> float:
        a = ov + 0.5
        b = max(sn - ov, 0) + 0.5
        c = max(pn - ov, 0) + 0.5
        d = max(n_bg - sn - pn + ov, 0) + 0.5
        return math.log2((a * d) / (b * c))
    oru = _l2or(len(up_g & gset), len(up_g), len(gset)) if up_g else 0.0
    ordn = _l2or(len(dn_g & gset), len(dn_g), len(gset)) if dn_g else 0.0
    return oru - ordn


def _safe_cos(a: np.ndarray, b: np.ndarray) -> float:
    na, nb = float(np.linalg.norm(a)), float(np.linalg.norm(b))
    if na < 1e-12 or nb < 1e-12:
        return 0.0
    return float(np.dot(a, b) / (na * nb))


def _index_lincs_gmt(gmt: Dict[str, List[str]]) -> Dict[str, Dict[str, Set[str]]]:
    idx: Dict[str, Dict[str, Set[str]]] = {}
    for term, genes in gmt.items():
        low = term.strip().lower()
        if low.endswith(" up"):
            base, d = low[:-3].strip(), "up"
        elif low.endswith(" down"):
            base, d = low[:-5].strip(), "down"
        else:
            continue
        idx.setdefault(base, {"up": set(), "down": set()})[d].update(genes)
    return idx


def _moderated_t_and_exact_perm(
    expr_df: pd.DataFrame,
    treat_cols: List[str],
    ctrl_cols: List[str],
    gene_sets: Dict[str, Set[str]],
    rng: np.random.Generator,
    d0: float = 4.0,
) -> Dict[str, Any]:
    """Empirical Bayes moderated t-test + CAMERA-VIF + exact exhaustive permutation test."""
    cols = treat_cols + ctrl_cols
    Y = expr_df[cols].to_numpy(dtype=float)
    n_t, n_c = len(treat_cols), len(ctrl_cols)
    n_tot = n_t + n_c
    grp = np.array([1.0] * n_t + [0.0] * n_c, dtype=float)
    X = np.column_stack([np.ones(n_tot), grp])
    df_res = n_tot - 2

    # Moderated t (Smyth 2004 empirical Bayes shrinkage)
    yt, yc = Y[:, :n_t], Y[:, n_t:]
    diff = yt.mean(axis=1) - yc.mean(axis=1)
    s2 = (np.sum((yt - yt.mean(axis=1, keepdims=True)) ** 2, axis=1) +
          np.sum((yc - yc.mean(axis=1, keepdims=True)) ** 2, axis=1)) / max(df_res, 1)
    s02 = float(np.median(s2[s2 > 0])) if np.any(s2 > 0) else 1e-4
    s2_post = (d0 * s02 + df_res * s2) / (d0 + df_res)
    se_mod = np.sqrt(np.maximum(s2_post * (1.0 / n_t + 1.0 / n_c), 1e-18))
    t_mod = diff / se_mod

    # Residuals for CAMERA-VIF
    resid = np.hstack([yt - yt.mean(axis=1, keepdims=True), yc - yc.mean(axis=1, keepdims=True)])
    gene_idx = {g: i for i, g in enumerate(expr_df.index)}

    # Build exact exhaustive combinations if comb(n_tot, n_t) <= 1000
    n_comb = math.comb(n_tot, n_t)
    if n_comb <= 1000:
        perm_splits = list(itertools.combinations(range(n_tot), n_t))
        perm_mode = f"EXACT_EXHAUSTIVE ({n_comb})"
    else:
        perm_splits = [tuple(rng.choice(n_tot, size=n_t, replace=False)) for _ in range(1000)]
        perm_mode = "MONTE_CARLO (1000)"

    # Precompute permutation t-stats (fast vectorized using pooled s02)
    set_idxs = {k: np.array([gene_idx[g] for g in gs if g in gene_idx], dtype=int) for k, gs in gene_sets.items()}
    obs_means = {k: float(np.mean(t_mod[idxs])) for k, idxs in set_idxs.items() if len(idxs) >= 3}
    exceed = {k: 0 for k in obs_means}

    all_idx = np.arange(n_tot)
    for t_idx in perm_splits:
        t_mask = np.zeros(n_tot, dtype=bool)
        t_mask[list(t_idx)] = True
        yp_t = Y[:, t_mask]
        yp_c = Y[:, ~t_mask]
        dp = yp_t.mean(axis=1) - yp_c.mean(axis=1)
        s2p = (np.sum((yp_t - yp_t.mean(axis=1, keepdims=True)) ** 2, axis=1) +
               np.sum((yp_c - yp_c.mean(axis=1, keepdims=True)) ** 2, axis=1)) / max(df_res, 1)
        s2p_post = (d0 * s02 + df_res * s2p) / (d0 + df_res)
        tp = dp / np.sqrt(np.maximum(s2p_post * (1.0 / n_t + 1.0 / n_c), 1e-18))
        for k, om in obs_means.items():
            if abs(float(np.mean(tp[set_idxs[k]]))) >= abs(om):
                exceed[k] += 1

    rows = []
    for k, idxs in set_idxs.items():
        if len(idxs) < 3:
            continue
        cam = camera_vif_test(t_mod, resid, idxs, df_res)
        p_ex = float(exceed[k] / len(perm_splits)) if n_comb <= 1000 else float((exceed[k] + 1.0) / (len(perm_splits) + 1.0))
        rows.append({
            "module": k,
            "n_genes": int(len(idxs)),
            "mean_mod_t": round(obs_means[k], 4),
            "t_camera": cam["t_camera"],
            "vif": cam["vif"],
            "p_camera": cam["p_camera"],
            "p_exact_perm": round(p_ex, 5),
            "perm_mode": perm_mode,
        })
    if rows:
        qs = bh_fdr([r["p_exact_perm"] for r in rows])
        for r, q in zip(rows, qs):
            r["q_bh_perm"] = round(float(q), 5)
    return {"t_mod": pd.Series(t_mod, index=expr_df.index), "module_results": rows, "perm_mode": perm_mode}


def run_102dvc(cache_102d: pathlib.Path, cache_102c: pathlib.Path, cache_102b: pathlib.Path, seed: int = 10260) -> Dict[str, Any]:
    rng = np.random.default_rng(seed)

    # 1. Load live GMT libraries (Discovery + Independent Holdout)
    kegg = load_gmt(cache_102c / "KEGG_2021_Human.gmt")
    gobp = load_gmt(cache_102c / "GO_Biological_Process_2023.gmt")
    reactome = load_gmt(cache_102c / "Reactome_2022.gmt")
    wiki = load_gmt(cache_102d / "WikiPathway_2023_Human.gmt")

    sm_disc = _build_super_modules({"KEGG": kegg, "GOBP": gobp})
    sm_hold = _build_super_modules({"Reactome": reactome, "Wiki": wiki})
    sm_names = list(SUPER_MODULE_RULES.keys())

    # 2. Track 1A: LINCS L1000 Chemical Consensus + CRISPR-KO Consensus
    chem_idx = _index_lincs_gmt(load_gmt(cache_102b / "LINCS_L1000_Chem_Pert_Consensus_Sigs.gmt"))
    crispr_idx = _index_lincs_gmt(load_gmt(cache_102d / "LINCS_L1000_CRISPR_KO_Consensus_Sigs.gmt"))

    comp_sigs: Dict[str, Dict[str, Set[str]]] = {}
    for comp in COMPOUND_PANEL:
        aliases = CURATED_ALIASES.get(comp, [comp, comp.replace("_", " "), comp.replace("_", "-")])
        up_s, dn_s = set(), set()
        for al in aliases:
            al_l = al.lower().strip()
            if al_l in chem_idx:
                up_s.update(chem_idx[al_l]["up"])
                dn_s.update(chem_idx[al_l]["down"])
        if up_s or dn_s:
            comp_sigs[comp] = {"up": up_s, "down": dn_s}

    crispr_sigs: Dict[str, Dict[str, Set[str]]] = {}
    for gene in CRISPR_KO_TARGETS:
        gl = gene.lower()
        if gl in crispr_idx:
            crispr_sigs[gene] = crispr_idx[gl]

    # Compute 9-Super-Module signed ORA profiles (Discovery & Holdout)
    comp_disc_vecs = {c: np.array([_signed_log2_or(s["up"], s["down"], sm_disc[m]) for m in sm_names]) for c, s in comp_sigs.items()}
    comp_hold_vecs = {c: np.array([_signed_log2_or(s["up"], s["down"], sm_hold[m]) for m in sm_names]) for c, s in comp_sigs.items()}
    crispr_disc_vecs = {g: np.array([_signed_log2_or(s["up"], s["down"], sm_disc[m]) for m in sm_names]) for g, s in crispr_sigs.items()}

    v_pira = comp_disc_vecs.get("piracetam", np.zeros(len(sm_names)))
    v_dxo = comp_disc_vecs.get("dextrorphan", np.zeros(len(sm_names)))

    comp_rows = []
    for c in sorted(comp_sigs.keys()):
        vd = comp_disc_vecs[c]
        vh = comp_hold_vecs[c]
        cos_pira = _safe_cos(vd, v_pira)
        cos_dxo = _safe_cos(vd, v_dxo)
        disc_hold_r = float(stats.pearsonr(vd, vh)[0]) if (np.std(vd) > 1e-8 and np.std(vh) > 1e-8) else 0.0
        comp_rows.append({
            "compound": c,
            "compound_class": COMPOUND_PANEL[c],
            "n_up": len(comp_sigs[c]["up"]),
            "n_down": len(comp_sigs[c]["down"]),
            "cos_vs_piracetam": round(cos_pira, 4),
            "cos_vs_dextrorphan": round(cos_dxo, 4),
            "hard_cancel_pira": bool(cos_pira <= OPPOSITION_THRESH),
            "hard_cancel_dxo": bool(cos_dxo <= OPPOSITION_THRESH),
            "disc_holdout_r": round(disc_hold_r, 4),
            "sm7_mito_score": round(float(vd[sm_names.index("SM7_Mito_Bioenergetics")]), 4),
            "sm8_kennedy_score": round(float(vd[sm_names.index("SM8_Kennedy_PC_Cholin")]), 4),
            "sm9_nad_pyr_score": round(float(vd[sm_names.index("SM9_NAD_Pyrimidine_Salvage")]), 4),
            "mean_sm_all": round(float(np.mean(vd)), 4),
        })

    # CRISPR-KO Genetic Inversion Audit (comparing KO vs CDP proxies & Core CGR)
    crispr_rows = []
    for g in sorted(crispr_sigs.keys()):
        vg = crispr_disc_vecs[g]
        crispr_rows.append({
            "crispr_ko_gene": g,
            "n_up": len(crispr_sigs[g]["up"]),
            "n_down": len(crispr_sigs[g]["down"]),
            "cos_vs_piracetam": round(_safe_cos(vg, v_pira), 4),
            "cos_vs_dextrorphan": round(_safe_cos(vg, v_dxo), 4),
            "cos_vs_choline": round(_safe_cos(vg, comp_disc_vecs["choline"]), 4) if "choline" in comp_disc_vecs else None,
            "cos_vs_uridine": round(_safe_cos(vg, comp_disc_vecs["uridine"]), 4) if "uridine" in comp_disc_vecs else None,
            "cos_vs_nicotinamide": round(_safe_cos(vg, comp_disc_vecs["nicotinamide"]), 4) if "nicotinamide" in comp_disc_vecs else None,
            "sm7_mito_score": round(float(vg[sm_names.index("SM7_Mito_Bioenergetics")]), 4),
            "sm8_kennedy_score": round(float(vg[sm_names.index("SM8_Kennedy_PC_Cholin")]), 4),
        })

    # 3. Track 1B: Direct CNS / Neuronal GEO RNA-seq Cohorts
    track1b_sets = {**sm_disc, **{k: set(v) for k, v in MITO_STRESS_DIAGNOSTIC.items()}}

    # 3a. GSE299277: Human iPSC Neurons (ABCA7 p.Tyr622* + CDP-choline vs H2O, n=5 vs 5) + Baseline Reversal
    df299 = pd.read_csv(cache_102d / "GSE299277_counts.txt.gz", sep="\t")
    sample_cols_299 = [c for c in df299.columns if c.startswith("D24-")]
    df299["gene_name"] = df299["gene_name"].astype(str).str.upper()
    df299 = df299[df299["gene_name"].notna() & (df299["gene_name"] != "NAN")]
    df299_g = df299.groupby("gene_name")[sample_cols_299].sum()
    df299_g = df299_g[df299_g.mean(axis=1) >= 10.0]
    cpm299 = np.log2(df299_g.div(df299_g.sum(axis=0), axis=1) * 1e6 + 1.0)

    cdp_cols = ["D24-18563", "D24-18564", "D24-18565", "D24-18566", "D24-18567"]
    mut_h2o = ["D24-18555", "D24-18556", "D24-18557", "D24-18558", "D24-18559"]
    wt_h2o = ["D24-18553", "D24-18554"]
    res299_cdp = _moderated_t_and_exact_perm(cpm299, cdp_cols, mut_h2o, track1b_sets, rng)

    # ABCA7 baseline disease vector (Mut H2O - WT H2O) vs CDP-choline rescue (Mut CDP - Mut H2O)
    abca7_dis = cpm299[mut_h2o].mean(axis=1) - cpm299[wt_h2o].mean(axis=1)
    cdp_eff = cpm299[cdp_cols].mean(axis=1) - cpm299[mut_h2o].mean(axis=1)
    top500_dis = abca7_dis.abs().nlargest(500).index
    r_rev_299_all, p_rev_299_all = stats.pearsonr(abca7_dis, cdp_eff)
    r_rev_299_top, p_rev_299_top = stats.pearsonr(abca7_dis.loc[top500_dis], cdp_eff.loc[top500_dis])

    # 3b. GSE225718: Human iPSC Brain Organoids (Alpers POLG + NR vs Untreated, n=6 vs 6) + Baseline Reversal
    df225 = pd.read_csv(cache_102d / "GSE225718_CPM_organoid.csv.gz")
    org_cols = [c for c in df225.columns if c.startswith(("A1_", "A2_", "C_"))]
    df225["gene_name"] = df225["gene_name"].astype(str).str.upper()
    df225_g = df225.groupby("gene_name")[org_cols].mean()
    df225_g = df225_g[df225_g.mean(axis=1) >= 1.0]
    log225 = np.log2(df225_g + 1.0)
    nr_cols = [c for c in org_cols if c.endswith("NR")]
    no_cols = [c for c in org_cols if c.endswith("NO")]
    ctrl_org = [c for c in org_cols if c.startswith("C_")]
    res225_nr = _moderated_t_and_exact_perm(log225, nr_cols, no_cols, track1b_sets, rng)

    alpers_dis = log225[no_cols].mean(axis=1) - log225[ctrl_org].mean(axis=1)
    nr_eff = log225[nr_cols].mean(axis=1) - log225[no_cols].mean(axis=1)
    top500_alp = alpers_dis.abs().nlargest(500).index
    r_rev_225_all, p_rev_225_all = stats.pearsonr(alpers_dis, nr_eff)
    r_rev_225_top, p_rev_225_top = stats.pearsonr(alpers_dis.loc[top500_alp], nr_eff.loc[top500_alp])

    # 3c. GSE110256: Primary Mouse Cortical Neurons (n=9 Vehicle vs n=1 per drug, exploratory z-score)
    with gzip.open(cache_102d / "GSE110256_series_matrix.txt.gz", "rt", errors="replace") as f:
        t110, a110 = [], []
        for line in f:
            if line.startswith("!Sample_title"):
                t110 = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1") and "agent:" in line.lower():
                a110 = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
    id_by_arm: Dict[str, List[str]] = {}
    for title, ag in zip(t110, a110):
        m = re.search(r"\[(HI\.[^\]]+)\]", title)
        if not m:
            continue
        cid = m.group(1)
        al = ag.lower()
        if "vehicle" in al:
            id_by_arm.setdefault("vehicle", []).append(cid)
        elif "dextromethorphan" in al:
            id_by_arm.setdefault("dextromethorphan", []).append(cid)
        elif "acetylcysteine" in al:
            id_by_arm.setdefault("nac", []).append(cid)
        elif "riluzole" in al:
            id_by_arm.setdefault("riluzole", []).append(cid)
        elif "memantine" in al:
            id_by_arm.setdefault("memantine", []).append(cid)
        elif "galantamine" in al:
            id_by_arm.setdefault("galantamine", []).append(cid)
        elif "rivastigmine" in al:
            id_by_arm.setdefault("rivastigmine", []).append(cid)

    df110 = pd.read_csv(cache_102d / "GSE110256_combined.count.txt.gz", sep="\t")
    use_cols_110 = sorted({c for lst in id_by_arm.values() for c in lst if c in df110.columns})
    df110["symbol"] = df110["symbol"].astype(str).str.upper()
    df110_g = df110.groupby("symbol")[use_cols_110].sum()
    df110_g = df110_g[df110_g.mean(axis=1) >= 10.0]
    log110 = np.log2(df110_g.div(df110_g.sum(axis=0), axis=1) * 1e6 + 1.0)
    veh_cols = [c for c in id_by_arm.get("vehicle", []) if c in log110.columns]
    veh_mu = log110[veh_cols].mean(axis=1)
    veh_sd = log110[veh_cols].std(axis=1).replace(0, np.nan).fillna(log110[veh_cols].std(axis=1).median())

    gse110_summary = []
    for arm in ["dextromethorphan", "nac", "riluzole", "memantine", "galantamine", "rivastigmine"]:
        acols = [c for c in id_by_arm.get(arm, []) if c in log110.columns]
        if not acols:
            continue
        z_arm = (log110[acols].mean(axis=1) - veh_mu) / veh_sd
        rec = {"drug": arm, "n_treated": len(acols), "n_vehicle": len(veh_cols), "qc_note": "EXPLORATORY_N1"}
        for sm in ["SM1_LTP_Glutamatergic", "SM6_Astro_GSH_Redox", "SM7_Mito_Bioenergetics", "SM8_Kennedy_PC_Cholin", "OXPHOS_Core_Complex", "ISR_UPRmt_Stress"]:
            g_hit = [g for g in track1b_sets[sm] if g in z_arm.index]
            rec[sm] = round(float(z_arm.loc[g_hit].mean()), 4) if g_hit else None
        gse110_summary.append(rec)

    return {
        "arm": "102DvC",
        "version": "v7.0",
        "governance": GOVERNANCE,
        "track1a_lincs_summary": {
            "n_panel_compounds": len(COMPOUND_PANEL),
            "n_matched_lincs_consensus": len(comp_sigs),
            "missing_compounds": sorted(set(COMPOUND_PANEL.keys()) - set(comp_sigs.keys())),
            "n_crispr_ko_matched": len(crispr_sigs),
            "missing_crispr_ko": sorted(set(CRISPR_KO_TARGETS) - set(crispr_sigs.keys())),
            "n_super_modules": len(sm_names),
        },
        "track1a_compound_audit": sorted(comp_rows, key=lambda r: r["cos_vs_piracetam"], reverse=True),
        "track1a_crispr_ko_audit": crispr_rows,
        "track1b_cns_rnaseq": {
            "GSE299277_CDP_Choline_iPSC_Neurons": {
                "n_treated": len(cdp_cols),
                "n_ctrl": len(mut_h2o),
                "n_genes": int(len(cpm299)),
                "perm_mode": res299_cdp["perm_mode"],
                "abca7_baseline_reversal_all_genes": {"pearson_r": round(float(r_rev_299_all), 4), "p": float(p_rev_299_all)},
                "abca7_baseline_reversal_top500": {"pearson_r": round(float(r_rev_299_top), 4), "p": float(p_rev_299_top)},
                "module_results": res299_cdp["module_results"],
            },
            "GSE225718_NR_NAD_Brain_Organoids": {
                "n_treated": len(nr_cols),
                "n_ctrl": len(no_cols),
                "n_genes": int(len(log225)),
                "perm_mode": res225_nr["perm_mode"],
                "alpers_baseline_reversal_all_genes": {"pearson_r": round(float(r_rev_225_all), 4), "p": float(p_rev_225_all)},
                "alpers_baseline_reversal_top500": {"pearson_r": round(float(r_rev_225_top), 4), "p": float(p_rev_225_top)},
                "module_results": res225_nr["module_results"],
            },
            "GSE110256_Mouse_Cortical_Neurons_Exploratory": gse110_summary,
            "GSE262303_Microglia_NMN": bot_miss(
                "GSE262303_NO_PROCESSED_COUNTS",
                "NCBI GEO provides no processed count matrix for GSE262303 (only raw SRA FASTQs); excluded under zero-fabrication governance.",
                scope="geo_rnaseq_track1b",
            ),
        },
    }
