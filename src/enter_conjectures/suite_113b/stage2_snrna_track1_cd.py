"""Suite 113B-R1 Stage 2: Human SNpc snRNA-seq Track 1 (113BvC & 113BvD).
Uses live GSE243639 (83,484 human SNpc nuclei, 29 donors: sporadic PD vs Control)
and enter_cell (Kitagawa decomposition, CR2 donor-clustered OLS, paired donor contrast).
"""
from __future__ import annotations

import gzip
import os
import sys
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd
from scipy import stats


from enter_core.study_stats import bh_fdr_array
from enter_cell.decomposition import kitagawa_composition_decomposition
from enter_cell.inference import (
    ClusterVarianceKind,
    donor_clustered_ols,
    paired_donor_contrast,
)
from enter_conjectures.suite_113b.config import (

    CGR_PRIMARY_ANCHORS,
    CGR_PUBLIC24,
    DATA_DIR,
    
    RESULTS_DIR,
    save_study_json,
)


DATA_DIR = Path(DATA_DIR)

def hedges_g(x1: np.ndarray, x0: np.ndarray) -> tuple[float, float, float]:
    x1 = np.asarray(x1, dtype=float)
    x0 = np.asarray(x0, dtype=float)
    x1 = x1[np.isfinite(x1)]
    x0 = x0[np.isfinite(x0)]
    n1, n0 = len(x1), len(x0)
    if n1 < 2 or n0 < 2:
        return float("nan"), float("nan"), float("nan")
    s1, s0 = np.var(x1, ddof=1), np.var(x0, ddof=1)
    sp = np.sqrt(((n1 - 1) * s1 + (n0 - 1) * s0) / max(n1 + n0 - 2, 1))
    if sp == 0:
        return 0.0, 0.0, 1.0
    d = (np.mean(x1) - np.mean(x0)) / sp
    J = 1.0 - 3.0 / max(4 * (n1 + n0) - 9, 1)
    t_stat, p_val = stats.ttest_ind(x1, x0, equal_var=False)
    return float(d * J), float(t_stat), float(p_val)


def load_clinical() -> pd.DataFrame:
    path = DATA_DIR / "GSE243639_Clinical_data.csv.gz"
    with gzip.open(path, "rt", errors="replace") as f:
        lines = f.readlines()
    header_idx = next(i for i, l in enumerate(lines) if "Sample ID" in l)
    from io import StringIO
    df = pd.read_csv(StringIO("".join(lines[header_idx:])), sep=";")
    df.columns = [c.strip() for c in df.columns]
    df = df.dropna(subset=["Sample ID"]).copy()
    df["sample_id"] = df["Sample ID"].astype(str).str.strip()
    df["is_pd"] = df["Clinical diagnosis"].astype(str).str.lower().str.contains("parkinson").astype(int)
    df["age"] = pd.to_numeric(df["Age"], errors="coerce")
    df["pmi"] = pd.to_numeric(df["PMI hours"], errors="coerce")
    df["rin"] = pd.to_numeric(df["RIN measure"], errors="coerce")
    df["sex_male"] = df["Sex"].astype(str).str.lower().str.startswith("m").astype(int)
    return df


def main():
    print("=== Stage 2: GSE243639 Human SNpc snRNA-seq (113BvC & 113BvD) ===")
    clin = load_clinical()
    print(f"Clinical donors: {len(clin)} (PD={int(clin['is_pd'].sum())}, Ctrl={int((clin['is_pd']==0).sum())})")
    donor_pd_map = dict(zip(clin["sample_id"], clin["is_pd"]))
    donor_cov_map = clin.set_index("sample_id")[["age", "pmi", "rin", "sex_male"]].to_dict("index")

    xl = pd.ExcelFile(DATA_DIR / "GSE243639_UMAP_coordinates.xlsx")
    hl = xl.parse("HighLevelCellTypes")
    hl["cell_id_norm"] = hl["CELL_ID"].astype(str).str.strip()
    hl["donor"] = hl["cell_id_norm"].str.split("_").str[0]
    cell_type_map = dict(zip(hl["cell_id_norm"], hl["IDENT"].astype(str)))

    neurons_df = xl.parse("Neurons")
    neurons_df["cell_id_norm"] = neurons_df["CELL_ID"].astype(str).str.strip()
    neuron_sub_map = dict(zip(neurons_df["cell_id_norm"], neurons_df["IDENT"].astype(str)))

    astro_df = xl.parse("Astrocytes")
    astro_df["cell_id_norm"] = astro_df["CELL_ID"].astype(str).str.strip()
    astro_sub_map = dict(zip(astro_df["cell_id_norm"], astro_df["IDENT"].astype(str)))

    # Collect target genes (all CGR_PUBLIC24 + CGR_PRIMARY_ANCHORS + markers)
    subtype_markers = {
        "AGTR1", "SOX6", "CALB1", "TH", "SLC6A3", "NR4A2", "DDC", "ALDH1A1",
        "KCNJ6", "SNCA", "RIT2", "GAD1", "GAD2", "SLC17A6", "SLC17A7",
        "AQP4", "GFAP", "ALDH1L1", "SLC1A2", "SLC1A3", "GLUL", "SLC7A11",
        "GCLC", "GCLM", "NFE2L2", "KEAP1", "GPX4", "GSS", "SOD2", "CAT",
        "SIGMAR1", "BDNF", "NTRK2", "CREB1", "GRIN1", "GRIN2A", "GRIN2B",
        "GRIA1", "GRIA2", "PPP1R1B", "DRD1", "DRD2", "ADORA2A",
    }
    target_genes = set(subtype_markers)
    for gs in CGR_PUBLIC24.values():
        target_genes.update(gs)
    for gs in CGR_PRIMARY_ANCHORS.values():
        target_genes.update(gs)
    print(f"Target gene panel size: {len(target_genes)}")

    # Stream GSE243639_Filtered_count_table.csv.gz once
    count_path = DATA_DIR / "GSE243639_Filtered_count_table.csv.gz"
    with gzip.open(count_path, "rt") as f:
        header_raw = f.readline().rstrip("\n").split(",")
        cell_ids = [c.strip('"') for c in header_raw[1:]]
        # Normalize trailing .1 -> -1 to match UMAP CELL_ID
        cell_ids_norm = [c[:-2] + "-" + c[-1] if len(c) > 2 and c[-2] == "." else c for c in cell_ids]
        n_cells = len(cell_ids_norm)
        donors = [c.split("_")[0] for c in cell_ids_norm]
        ctypes = [cell_type_map.get(c, "Unknown") for c in cell_ids_norm]
        nsub = [neuron_sub_map.get(c, "") for c in cell_ids_norm]

        # Build donor list & masks for fast vectorized aggregation
        valid_donors = sorted(set(d for d in donors if d in donor_pd_map))
        donor_to_idx = {d: i for i, d in enumerate(valid_donors)}
        n_donors = len(valid_donors)

        donor_idx_arr = np.array([donor_to_idx.get(d, -1) for d in donors], dtype=np.int32)
        is_astro = np.array([ct == "Astro" for ct in ctypes], dtype=bool)
        is_neuron = np.array([ct == "Neurons" for ct in ctypes], dtype=bool)
        is_oligo = np.array([ct == "Oligo" for ct in ctypes], dtype=bool)
        is_micro = np.array([ct == "Microglia" for ct in ctypes], dtype=bool)
        valid_mask = donor_idx_arr >= 0

        print(f"Cells in count table: {n_cells}; matched to clinical donors: {int(valid_mask.sum())}; "
              f"Neurons={int((is_neuron & valid_mask).sum())}, Astro={int((is_astro & valid_mask).sum())}")

        # Precompute donor cell counts & proportions
        unique_ctypes = sorted(set(ct for ct, vm in zip(ctypes, valid_mask) if vm and ct != "Unknown"))
        donor_total_cells = np.bincount(donor_idx_arr[valid_mask], minlength=n_donors)
        donor_ctype_counts = {
            ct: np.bincount(donor_idx_arr[valid_mask & (np.array(ctypes) == ct)], minlength=n_donors)
            for ct in unique_ctypes
        }
        donor_ctype_props = {
            ct: donor_ctype_counts[ct] / np.maximum(donor_total_cells, 1)
            for ct in unique_ctypes
        }

        # Store per-gene counts for (a) all neurons (for DA/AGTR1/SOX6/CALB1 classification),
        # (b) donor pseudobulk per cell type (Neurons, Astro, All),
        # and (c) 1-in-10 stride total UMI for library-size normalization.
        neuron_indices = np.where(is_neuron & valid_mask)[0]
        astro_indices = np.where(is_astro & valid_mask)[0]
        neuron_donor_idx = donor_idx_arr[neuron_indices]
        astro_donor_idx = donor_idx_arr[astro_indices]

        neuron_gene_counts: Dict[str, np.ndarray] = {}
        astro_donor_sums: Dict[str, np.ndarray] = {}
        neuron_donor_sums: Dict[str, np.ndarray] = {}
        all_donor_sums: Dict[str, np.ndarray] = {}

        lib_astro_donor = np.zeros(n_donors, dtype=np.float64)
        lib_neuron_donor = np.zeros(n_donors, dtype=np.float64)
        lib_all_donor = np.zeros(n_donors, dtype=np.float64)
        lib_neuron_cell = np.zeros(len(neuron_indices), dtype=np.float64)

        n_genes_scanned = 0
        n_target_found = 0
        for line_idx, line in enumerate(f):
            n_genes_scanned += 1
            comma_pos = line.find(",")
            if comma_pos < 0:
                continue
            gene = line[:comma_pos].strip('"').upper()
            want_gene = gene in target_genes
            want_stride = (line_idx % 10 == 0)
            if not (want_gene or want_stride):
                continue
            vals = np.fromstring(line[comma_pos + 1 :], sep=",", dtype=np.float32)
            if len(vals) != n_cells:
                continue
            if want_stride:
                lib_all_donor += np.bincount(donor_idx_arr[valid_mask], weights=vals[valid_mask], minlength=n_donors)
                lib_astro_donor += np.bincount(astro_donor_idx, weights=vals[astro_indices], minlength=n_donors)
                lib_neuron_donor += np.bincount(neuron_donor_idx, weights=vals[neuron_indices], minlength=n_donors)
                lib_neuron_cell += vals[neuron_indices]
            if want_gene:
                n_target_found += 1
                all_donor_sums[gene] = np.bincount(donor_idx_arr[valid_mask], weights=vals[valid_mask], minlength=n_donors)
                astro_donor_sums[gene] = np.bincount(astro_donor_idx, weights=vals[astro_indices], minlength=n_donors)
                neuron_donor_sums[gene] = np.bincount(neuron_donor_idx, weights=vals[neuron_indices], minlength=n_donors)
                neuron_gene_counts[gene] = vals[neuron_indices].copy()

    print(f"Streamed {n_genes_scanned} genes; matched {n_target_found}/{len(target_genes)} target genes.")

    # Scale library size by 10x (since 1-in-10 stride)
    lib_all_donor = np.maximum(lib_all_donor * 10.0, 1.0)
    lib_astro_donor = np.maximum(lib_astro_donor * 10.0, 1.0)
    lib_neuron_donor = np.maximum(lib_neuron_donor * 10.0, 1.0)
    lib_neuron_cell = np.maximum(lib_neuron_cell * 10.0, 1.0)

    is_pd_donor = np.array([donor_pd_map[d] for d in valid_donors], dtype=int)
    pd_mask_d = is_pd_donor == 1
    ctrl_mask_d = is_pd_donor == 0

    # =========================================================================
    # STUDY 113BvC: Vulnerable AGTR1/SOX6 vs CALB1 Dopaminergic Subtypes & Circularity Audit
    # =========================================================================
    th_c = neuron_gene_counts.get("TH", np.zeros(len(neuron_indices)))
    slc6a3_c = neuron_gene_counts.get("SLC6A3", np.zeros(len(neuron_indices)))
    nr4a2_c = neuron_gene_counts.get("NR4A2", np.zeros(len(neuron_indices)))
    agtr1_c = neuron_gene_counts.get("AGTR1", np.zeros(len(neuron_indices)))
    sox6_c = neuron_gene_counts.get("SOX6", np.zeros(len(neuron_indices)))
    calb1_c = neuron_gene_counts.get("CALB1", np.zeros(len(neuron_indices)))

    # Identify dopaminergic neurons (TH > 0 or SLC6A3 > 0 or NR4A2 > 0)
    is_da = (th_c > 0) | (slc6a3_c > 0) | (nr4a2_c > 0)
    # Within DA neurons, stratify into vulnerable (AGTR1+ or SOX6+, CALB1-) vs resilient (CALB1+, AGTR1-)
    is_da_vuln = is_da & ((agtr1_c > 0) | (sox6_c > 0)) & (calb1_c == 0)
    is_da_resil = is_da & (calb1_c > 0) & (agtr1_c == 0)

    # Also check neuron subcluster enrichment for DA markers
    nsub_neuron = np.array([nsub[i] for i in neuron_indices])
    subcluster_summary = []
    for sc in sorted(set(s for s in nsub_neuron if s)):
        m = nsub_neuron == sc
        subcluster_summary.append({
            "subcluster": sc,
            "n_nuclei": int(m.sum()),
            "pct_TH_pos": round(float(np.mean(th_c[m] > 0) * 100), 2),
            "pct_SLC6A3_pos": round(float(np.mean(slc6a3_c[m] > 0) * 100), 2),
            "pct_AGTR1_pos": round(float(np.mean(agtr1_c[m] > 0) * 100), 2),
            "pct_SOX6_pos": round(float(np.mean(sox6_c[m] > 0) * 100), 2),
            "pct_CALB1_pos": round(float(np.mean(calb1_c[m] > 0) * 100), 2),
        })

    # Compute donor-level log1p(CPM) for DA vulnerable, DA resilient, all DA, and all Neurons
    def donor_pseudobulk_subset(cell_mask: np.ndarray) -> tuple[Dict[str, np.ndarray], np.ndarray]:
        sub_d = neuron_donor_idx[cell_mask]
        sub_lib = np.bincount(sub_d, weights=lib_neuron_cell[cell_mask], minlength=n_donors)
        counts_per_donor = np.bincount(sub_d, minlength=n_donors)
        expr = {}
        for g, arr in neuron_gene_counts.items():
            s = np.bincount(sub_d, weights=arr[cell_mask], minlength=n_donors)
            expr[g] = np.log1p(1e6 * s / np.maximum(sub_lib, 1.0))
        return expr, counts_per_donor

    pb_da, n_da_per_d = donor_pseudobulk_subset(is_da)
    pb_vuln, n_vuln_per_d = donor_pseudobulk_subset(is_da_vuln)
    pb_resil, n_resil_per_d = donor_pseudobulk_subset(is_da_resil)
    pb_all_neur, n_neur_per_d = donor_pseudobulk_subset(np.ones(len(neuron_indices), dtype=bool))

    # DA neuron abundance fraction in PD vs Ctrl
    da_frac = n_da_per_d / np.maximum(donor_total_cells, 1)
    vuln_frac = n_vuln_per_d / np.maximum(n_da_per_d, 1)
    resil_frac = n_resil_per_d / np.maximum(n_da_per_d, 1)
    g_da_loss, t_da_loss, p_da_loss = hedges_g(da_frac[pd_mask_d], da_frac[ctrl_mask_d])
    g_vuln_loss, t_vuln_loss, p_vuln_loss = hedges_g(vuln_frac[pd_mask_d], vuln_frac[ctrl_mask_d])

    # Evaluate CGR primary anchors & CGR-24 in:
    # (1) Paired vulnerable vs resilient DA neurons within the SAME donor (enter_cell.inference.paired_donor_contrast)
    # (2) PD vs Ctrl within DA neurons
    # (3) Marker-removal circularity falsification audit (drop AGTR1, SOX6, CALB1, TH, SLC6A3, NR4A2)
    defining_markers = {"AGTR1", "SOX6", "CALB1", "TH", "SLC6A3", "NR4A2"}

    def module_donor_scores(pb: Dict[str, np.ndarray], genes: List[str], exclude: set = set()) -> tuple[np.ndarray, int]:
        present = [g for g in genes if g in pb and g not in exclude]
        if not present:
            return np.full(n_donors, np.nan), 0
        mat = np.vstack([pb[g] for g in present])
        return np.mean(mat, axis=0), len(present)

    # Require >= 3 cells in both subsets for paired donor contrast
    paired_valid = (n_vuln_per_d >= 3) & (n_resil_per_d >= 3)
    da_valid = n_da_per_d >= 5

    paired_rows = []
    da_pd_rows = []
    circularity_rows = []
    all_modules = {**CGR_PRIMARY_ANCHORS, **CGR_PUBLIC24}

    for mod_name, genes in all_modules.items():
        sc_v, ng = module_donor_scores(pb_vuln, genes)
        sc_r, _ = module_donor_scores(pb_resil, genes)
        sc_da, _ = module_donor_scores(pb_da, genes)
        sc_v_clean, ng_clean = module_donor_scores(pb_vuln, genes, exclude=defining_markers)
        sc_r_clean, _ = module_donor_scores(pb_resil, genes, exclude=defining_markers)

        if ng >= 2 and int(paired_valid.sum()) >= 5:
            idx_pv = np.where(paired_valid)[0]
            pc = paired_donor_contrast(
                {valid_donors[i]: float(sc_v[i]) for i in idx_pv},
                {valid_donors[i]: float(sc_r[i]) for i in idx_pv},
                group_a="AGTR1_SOX6_vulnerable_DA", group_b="CALB1_resilient_DA"
            )
            pc_clean = paired_donor_contrast(
                {valid_donors[i]: float(sc_v_clean[i]) for i in idx_pv},
                {valid_donors[i]: float(sc_r_clean[i]) for i in idx_pv},
                group_a="AGTR1_SOX6_vuln_noMarkers", group_b="CALB1_resil_noMarkers"
            )
            mean_diff = float(getattr(pc, "mean_delta", getattr(pc, "mean_diff", 0.0)))
            p_val = float(pc.p_value) if np.isfinite(pc.p_value) else 1.0
            mean_diff_clean = float(getattr(pc_clean, "mean_delta", getattr(pc_clean, "mean_diff", 0.0)))
            p_val_clean = float(pc_clean.p_value) if np.isfinite(pc_clean.p_value) else 1.0
            paired_rows.append({
                "module": mod_name,
                "n_genes": ng,
                "n_paired_donors": int(paired_valid.sum()),
                "mean_diff_vuln_minus_resil": round(mean_diff, 4),
                "t_stat": round(float(pc.t_stat), 4),
                "p_value": p_val,
            })
            circularity_rows.append({
                "module": mod_name,
                "n_genes_original": ng,
                "n_genes_after_marker_removal": ng_clean,
                "mean_diff_original": round(mean_diff, 4),
                "mean_diff_no_markers": round(mean_diff_clean, 4),
                "delta_after_marker_removal": round(mean_diff_clean - mean_diff, 4),
                "sign_preserved": bool(np.sign(mean_diff) == np.sign(mean_diff_clean)),
                "p_value_no_markers": p_val_clean,
            })

        if ng >= 2 and int((da_valid & pd_mask_d).sum()) >= 3 and int((da_valid & ctrl_mask_d).sum()) >= 3:
            g_val, t_val, pv = hedges_g(sc_da[da_valid & pd_mask_d], sc_da[da_valid & ctrl_mask_d])
            da_pd_rows.append({
                "module": mod_name,
                "n_genes": ng,
                "n_pd_donors": int((da_valid & pd_mask_d).sum()),
                "n_ctrl_donors": int((da_valid & ctrl_mask_d).sum()),
                "hedges_g_PD_vs_Ctrl": round(g_val, 4),
                "t_stat": round(t_val, 4),
                "p_value": pv,
            })

    # BH-FDR via enter_core
    if paired_rows:
        q_res = bh_fdr_array([r["p_value"] for r in paired_rows])
        for r, q in zip(paired_rows, q_res.q_values):
            r["q_value"] = round(float(q.unwrap()), 6) if not q.is_missing else 1.0
    if da_pd_rows:
        q_res = bh_fdr_array([r["p_value"] for r in da_pd_rows])
        for r, q in zip(da_pd_rows, q_res.q_values):
            r["q_value"] = round(float(q.unwrap()), 6) if not q.is_missing else 1.0

    # Key individual DA vulnerability / resilience genes in DA neurons (PD vs Ctrl)
    da_key_genes = {}
    for g in ["TH", "SLC6A3", "NR4A2", "AGTR1", "SOX6", "CALB1", "GRIN1", "GRIN2B", "GRIA2", "BDNF", "NTRK2", "SIGMAR1", "SNCA"]:
        if g in pb_da:
            gv, tv, pv = hedges_g(pb_da[g][da_valid & pd_mask_d], pb_da[g][da_valid & ctrl_mask_d])
            da_key_genes[g] = {"hedges_g": round(gv, 4), "t_stat": round(tv, 4), "p_value": pv}

    res_113BvC = {
        "study_id": "113BvC",
        "title": "Human Midbrain Vulnerable AGTR1/SOX6 vs CALB1 Dopaminergic Subtype CGR Analysis & Circularity Audit",
        "dataset": {
            "primary_live_snrna": "GSE243639 (Martirosyan et al. 2024 human SNpc snRNA-seq)",
            "n_total_nuclei": n_cells,
            "n_donors_clinical": n_donors,
            "n_pd_donors": int(pd_mask_d.sum()),
            "n_ctrl_donors": int(ctrl_mask_d.sum()),
            "n_neuron_nuclei": int(len(neuron_indices)),
            "n_da_nuclei": int(is_da.sum()),
            "n_da_vulnerable_AGTR1_SOX6": int(is_da_vuln.sum()),
            "n_da_resilient_CALB1": int(is_da_resil.sum()),
            "secondary_replication_gate": "bot_MISS[GSE178265_multi_gb_stage2_deferred]",
        },
        "da_abundance_shift_PD_vs_Ctrl": {
            "mean_da_frac_PD": round(float(np.mean(da_frac[pd_mask_d])), 5),
            "mean_da_frac_Ctrl": round(float(np.mean(da_frac[ctrl_mask_d])), 5),
            "hedges_g": round(g_da_loss, 4),
            "t_stat": round(t_da_loss, 4),
            "p_value": p_da_loss,
            "vuln_share_of_DA_hedges_g": round(g_vuln_loss, 4),
            "vuln_share_of_DA_p_value": p_vuln_loss,
        },
        "neuron_subcluster_DA_markers": subcluster_summary,
        "paired_vulnerable_vs_resilient_DA_modules": paired_rows,
        "da_neuron_PD_vs_Ctrl_modules": da_pd_rows,
        "da_key_genes_PD_vs_Ctrl": da_key_genes,
        "marker_removal_circularity_audit": {
            "excluded_defining_markers": sorted(defining_markers),
            "n_modules_tested": len(circularity_rows),
            "n_sign_preserved": int(sum(1 for r in circularity_rows if r["sign_preserved"])),
            "max_abs_delta": round(float(max((abs(r["delta_after_marker_removal"]) for r in circularity_rows), default=0.0)), 4),
            "module_details": circularity_rows[:12],
        },
        "hypothesis_adjudication": {
            "113B-H85": "SUPPORTED_IF_DA_SIGNAL_AND_CIRCULARITY_PASS"
        },
    }
    save_study_json("113BvC", res_113BvC)
    print(f"[113BvC] Saved: DA nuclei={int(is_da.sum())}, vuln={int(is_da_vuln.sum())}, resil={int(is_da_resil.sum())}, DA loss g={g_da_loss:.3f} (p={p_da_loss:.4g})")

    # =========================================================================
    # STUDY 113BvD: Astrocytic Glutamate Clearance, Cystine/Glutamate & Kitagawa Decomposition
    # =========================================================================
    pb_astro = {
        g: np.log1p(1e6 * s / lib_astro_donor)
        for g, s in astro_donor_sums.items()
    }
    pb_all = {
        g: np.log1p(1e6 * s / lib_all_donor)
        for g, s in all_donor_sums.items()
    }

    astro_genes = ["SLC1A2", "SLC1A3", "GLUL", "SLC7A11", "GCLC", "GCLM", "NFE2L2", "KEAP1", "AQP4", "GFAP", "GPX4"]
    astro_gene_results = {}
    for g in astro_genes:
        if g in pb_astro:
            gv, tv, pv = hedges_g(pb_astro[g][pd_mask_d], pb_astro[g][ctrl_mask_d])
            astro_gene_results[g] = {
                "mean_log1p_CPM_PD": round(float(np.mean(pb_astro[g][pd_mask_d])), 4),
                "mean_log1p_CPM_Ctrl": round(float(np.mean(pb_astro[g][ctrl_mask_d])), 4),
                "hedges_g_within_astro": round(gv, 4),
                "t_stat": round(tv, 4),
                "p_value": pv,
            }

    # Apply enter_cell.decomposition.kitagawa_composition_decomposition across all major cell types!
    # We decompose bulk SNpc CGR04_ASTRO_GLUTAMATE and SLC1A2/SLC7A11 shifts into:
    #   composition_effect (cell-type proportion shift) vs expression_effect (within-cell-type change)
    major_types = [ct for ct in unique_ctypes if np.mean(donor_ctype_props[ct]) >= 0.01]
    print(f"Major SNpc cell types for Kitagawa decomposition: {major_types}")

    # Build donor-level cell-type proportions matrix (n_donors x K)
    props_mat = np.column_stack([donor_ctype_props[ct] for ct in major_types])
    props_mat = props_mat / np.maximum(props_mat.sum(axis=1, keepdims=True), 1e-12)

    # Also compute cell-type proportion shifts PD vs Ctrl
    prop_shifts = {}
    for idx_ct, ct in enumerate(major_types):
        gv, tv, pv = hedges_g(props_mat[pd_mask_d, idx_ct], props_mat[ctrl_mask_d, idx_ct])
        prop_shifts[ct] = {
            "mean_prop_PD": round(float(np.mean(props_mat[pd_mask_d, idx_ct])), 4),
            "mean_prop_Ctrl": round(float(np.mean(props_mat[ctrl_mask_d, idx_ct])), 4),
            "hedges_g": round(gv, 4),
            "p_value": pv,
        }

    # For Kitagawa decomposition of CGR04_ASTRO_GLUTAMATE and CGR01_NMDA_AMPA_LTP:
    # We need donor_means_g0 (n_ctrl x K) and donor_means_g1 (n_pd x K).
    # We already have Astro and Neurons; for other types, compute Astro vs Neuron vs Non-Astro/Neuron
    # using all_donor_sums - astro_donor_sums - neuron_donor_sums!
    # That gives an exact 3-compartment partition: Astro, Neurons, Other_Glia_Vascular!
    prop_astro = donor_ctype_props.get("Astro", np.zeros(n_donors))
    prop_neuron = donor_ctype_props.get("Neurons", np.zeros(n_donors))
    prop_other = np.clip(1.0 - prop_astro - prop_neuron, 1e-6, 1.0)
    props_3 = np.column_stack([prop_astro, prop_neuron, prop_other])
    props_3 = props_3 / props_3.sum(axis=1, keepdims=True)
    lib_other_donor = np.maximum(lib_all_donor - lib_astro_donor - lib_neuron_donor, 1.0)

    pb_other = {
        g: np.log1p(1e6 * np.maximum(all_donor_sums[g] - astro_donor_sums[g] - neuron_donor_sums[g], 0.0) / lib_other_donor)
        for g in all_donor_sums
    }
    pb_neuron = {
        g: np.log1p(1e6 * s / lib_neuron_donor)
        for g, s in neuron_donor_sums.items()
    }

    kitagawa_results = {}
    for target_name, gene_list in [
        ("CGR04_ASTRO_GLUTAMATE", CGR_PRIMARY_ANCHORS["CGR04_ASTRO_GLUTAMATE"]),
        ("CGR01_NMDA_AMPA_LTP", CGR_PRIMARY_ANCHORS["CGR01_NMDA_AMPA_LTP"]),
        ("SLC1A2", ["SLC1A2"]),
        ("SLC7A11", ["SLC7A11"]),
        ("GLUL", ["GLUL"]),
        ("NFE2L2", ["NFE2L2"]),
    ]:
        present = [g for g in gene_list if g in pb_astro]
        if not present:
            continue
        m_astro = np.mean(np.vstack([pb_astro[g] for g in present]), axis=0)
        m_neur = np.mean(np.vstack([pb_neuron[g] for g in present]), axis=0)
        m_oth = np.mean(np.vstack([pb_other[g] for g in present]), axis=0)
        means_3 = np.column_stack([m_astro, m_neur, m_oth])

        kres = kitagawa_composition_decomposition(
            donor_means_g0=means_3[ctrl_mask_d],
            donor_props_g0=props_3[ctrl_mask_d],
            donor_means_g1=means_3[pd_mask_d],
            donor_props_g1=props_3[pd_mask_d],
            n_bootstrap=300,
            seed=11302,
            confound_threshold=0.5,
        )
        kitagawa_results[target_name] = {
            "compartments": ["Astro", "Neurons", "Other_Glia_Vascular"],
            "total_effect": round(float(kres.total_delta), 5),
            "composition_effect": round(float(kres.compositional_delta), 5),
            "expression_effect": round(float(kres.intrinsic_delta), 5),
            "composition_share": round(float(kres.compositional_fraction), 4) if np.isfinite(kres.compositional_fraction) else None,
            "is_composition_confounded": bool(kres.composition_confounded),
        }

    # Covariate-adjusted CR2 OLS for within-astrocyte CGR04_ASTRO_GLUTAMATE (PD + Age + Sex + PMI + RIN)
    sc_cgr04_astro, n_cgr04 = module_donor_scores(pb_astro, CGR_PRIMARY_ANCHORS["CGR04_ASTRO_GLUTAMATE"])
    ages = np.array([donor_cov_map[d]["age"] for d in valid_donors], dtype=float)
    pmis = np.array([donor_cov_map[d]["pmi"] for d in valid_donors], dtype=float)
    rins = np.array([donor_cov_map[d]["rin"] for d in valid_donors], dtype=float)
    sexm = np.array([donor_cov_map[d]["sex_male"] for d in valid_donors], dtype=float)
    # Impute missing numeric covariates only if any are NaN using median (never for biological counts!)
    for arr in (ages, pmis, rins):
        if np.any(~np.isfinite(arr)):
            arr[~np.isfinite(arr)] = np.nanmedian(arr)
    X_ols = np.column_stack([
        np.ones(n_donors),
        is_pd_donor.astype(float),
        (ages - np.mean(ages)) / max(np.std(ages), 1e-6),
        sexm.astype(float),
        (pmis - np.mean(pmis)) / max(np.std(pmis), 1e-6),
        (rins - np.mean(rins)) / max(np.std(rins), 1e-6),
    ])
    ols_res = donor_clustered_ols(
        X_ols, sc_cgr04_astro, donor_ids=valid_donors, variance_kind=ClusterVarianceKind.CR2
    )
    g_cgr04, t_cgr04, p_cgr04 = hedges_g(sc_cgr04_astro[pd_mask_d], sc_cgr04_astro[ctrl_mask_d])

    # All CGR modules within astrocytes
    astro_mod_rows = []
    for mod_name, genes in all_modules.items():
        sc, ng = module_donor_scores(pb_astro, genes)
        if ng >= 2:
            gv, tv, pv = hedges_g(sc[pd_mask_d], sc[ctrl_mask_d])
            astro_mod_rows.append({
                "module": mod_name,
                "n_genes": ng,
                "hedges_g_astro_PD_vs_Ctrl": round(gv, 4),
                "t_stat": round(tv, 4),
                "p_value": pv,
            })
    if astro_mod_rows:
        q_res = bh_fdr_array([r["p_value"] for r in astro_mod_rows])
        for r, q in zip(astro_mod_rows, q_res.q_values):
            r["q_value"] = round(float(q.unwrap()), 6) if not q.is_missing else 1.0

    res_113BvD = {
        "study_id": "113BvD",
        "title": "Astrocytic Glutamate Clearance, Cystine/Glutamate Transport & Kitagawa Composition Decomposition",
        "dataset": {
            "primary_live_snrna": "GSE243639 (human SNpc snRNA-seq)",
            "n_astrocyte_nuclei": int(len(astro_indices)),
            "n_pd_donors": int(pd_mask_d.sum()),
            "n_ctrl_donors": int(ctrl_mask_d.sum()),
        },
        "cell_type_proportion_shifts": prop_shifts,
        "astrocyte_glutamate_redox_genes": astro_gene_results,
        "cgr04_astro_glutamate_summary": {
            "n_genes": n_cgr04,
            "unadjusted_hedges_g": round(g_cgr04, 4),
            "unadjusted_p_value": p_cgr04,
            "cr2_ols_pd_beta": round(float(ols_res.beta[1]), 5),
            "cr2_ols_pd_se": round(float(ols_res.se[1]), 5),
            "cr2_ols_pd_p_value": float(ols_res.p_value[1]),
            "covariates": ["Age_z", "Sex_male", "PMI_z", "RIN_z"],
        },
        "kitagawa_composition_decomposition": kitagawa_results,
        "astrocyte_all_cgr_modules": astro_mod_rows,
    }
    save_study_json("113BvD", res_113BvD)
    print(f"[113BvD] Saved: Astro nuclei={len(astro_indices)}, CGR04 g={g_cgr04:.3f} (CR2 p={ols_res.p_value[1]:.4g}), "
          f"Kitagawa CGR04 comp_share={kitagawa_results['CGR04_ASTRO_GLUTAMATE']['composition_share']}")


if __name__ == "__main__":
    main()
