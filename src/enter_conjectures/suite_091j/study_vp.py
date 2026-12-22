"""Study 091JvP — Human iPSC-Derived Cortical Neuron Replication (Schmidt et al. eLife 104006)."""
from __future__ import annotations

import csv
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from .config import CANDIDATE_15_GENES, FROZEN_24_MODULES, get_cache_dir, get_results_dir
from .data_fetch import fetch_json, fetch_url
from .expression_loader import compute_de_log2cpm
from .provenance import bot_miss, make_study_envelope, write_strict_json
from .statistics import score_frozen_modules_from_logfc


def run_091jvp() -> dict[str, Any]:
    res_dir = get_results_dir() / "091JvP"
    res_dir.mkdir(parents=True, exist_ok=True)
    cache = get_cache_dir()

    # 1. Load live Schmidt et al. metadata & list featureCounts TSV files on GitHub
    meta_r = fetch_url(
        "https://raw.githubusercontent.com/ahoffrichter/Schmidt_et_al_2025/main/raw_data/IlseID29538/IlseID29538_metadata.xlsx",
        "schmidt_meta.xlsx", timeout=25, max_mb=5,
    )
    dfm = pd.read_excel(meta_r["path"])
    fc_list_r = fetch_json(
        "https://api.github.com/repos/ahoffrichter/Schmidt_et_al_2025/contents/raw_data/IlseID29538/featureCounts",
        timeout=20, retries=1,
    )
    fc_files = {x["name"]: x["download_url"] for x in fc_list_r.get("data", [])} if fc_list_r["ok"] else {}

    # Select matched Ctrl vs Psilocin (Treatment_simple == 'psi' & 'Ctrl') across cell lines (up to 12 files to stay fast & clean)
    sub_meta = dfm[dfm["Treatment_simple"].astype(str).str.lower().isin(["ctrl", "psi"])].copy()
    matched_samples = []
    for _, row in sub_meta.iterrows():
        odcf = str(row.get("ODCF_name", "")).strip()
        if not odcf or odcf == "nan":
            continue
        match_fn = next((fn for fn in fc_files if fn.startswith(odcf + "_")), None)
        if match_fn:
            matched_samples.append({
                "odcf": odcf,
                "filename": match_fn,
                "url": fc_files[match_fn],
                "treatment": str(row["Treatment_simple"]).strip().lower(),
                "cell_line": str(row.get("Cell_line", "unknown")).strip(),
                "timepoint_d": str(row.get("timepoint_d", "")).strip(),
                "condition": str(row.get("Condition_simple", "")).strip(),
            })

    # Take balanced Ctrl and Psi samples across multiple cell lines (up to 8 Ctrl + 8 Psi = 16 samples)
    ctrls = [s for s in matched_samples if s["treatment"] == "ctrl"][:8]
    psis = [s for s in matched_samples if s["treatment"] == "psi"][:8]
    selected = ctrls + psis

    series_dict: dict[str, pd.Series] = {}
    gene_name_col = None
    for s in selected:
        r = fetch_url(s["url"], f"schmidt_{s['odcf']}.tsv", timeout=30, max_mb=20)
        if not r["ok"]:
            continue
        p = Path(r["path"])
        try:
            tdf = pd.read_csv(p, sep="\t", usecols=["name", "num_reads"], low_memory=False)
            sym_col, cnt_col = "name", "num_reads"
            sub_s = tdf[[sym_col, cnt_col]].copy()
            sub_s[sym_col] = sub_s[sym_col].astype(str).str.upper()
            sub_s[cnt_col] = pd.to_numeric(sub_s[cnt_col], errors="coerce").fillna(0.0)
            series_dict[s["odcf"]] = sub_s.groupby(sym_col)[cnt_col].sum()
        finally:
            # Delete 9 MB per-sample TSV immediately after parsing
            p.unlink(missing_ok=True)

    counts_df = pd.DataFrame(series_dict).fillna(0.0)
    ctrl_ids = [s["odcf"] for s in ctrls if s["odcf"] in counts_df.columns]
    psi_ids = [s["odcf"] for s in psis if s["odcf"] in counts_df.columns]

    de_all = compute_de_log2cpm(counts_df, psi_ids, ctrl_ids)
    lfc_all = dict(zip(de_all["gene"], de_all["log2FC"]))
    ms_all = score_frozen_modules_from_logfc(lfc_all, FROZEN_24_MODULES)

    # Save 24-module human iPSC table
    mod_rows = []
    for mid, r in ms_all.items():
        mod_rows.append({"module_id": mid, **r})
    mod_csv = res_dir / "091JvP_human_ipsc_24module_scores.csv"
    with mod_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(mod_rows[0].keys()))
        w.writeheader()
        w.writerows(mod_rows)

    # Leave-one-cell-line-out sensitivity (H32)
    cell_lines = sorted({s["cell_line"] for s in selected if s["odcf"] in counts_df.columns})
    loco_corrs = []
    full_z = {m: ms_all[m]["z_score"] for m in FROZEN_24_MODULES if isinstance(ms_all[m]["z_score"], (int, float))}
    for cl in cell_lines:
        c_sub = [s["odcf"] for s in ctrls if s["odcf"] in counts_df.columns and s["cell_line"] != cl]
        p_sub = [s["odcf"] for s in psis if s["odcf"] in counts_df.columns and s["cell_line"] != cl]
        if len(c_sub) >= 2 and len(p_sub) >= 2:
            de_l = compute_de_log2cpm(counts_df, p_sub, c_sub)
            ms_l = score_frozen_modules_from_logfc(dict(zip(de_l["gene"], de_l["log2FC"])), FROZEN_24_MODULES)
            sub_z = {m: ms_l[m]["z_score"] for m in FROZEN_24_MODULES if isinstance(ms_l[m]["z_score"], (int, float))}
            cm = sorted(set(full_z.keys()) & set(sub_z.keys()))
            if len(cm) >= 12:
                rho, pv = stats.spearmanr([full_z[m] for m in cm], [sub_z[m] for m in cm])
                loco_corrs.append({"dropped_cell_line": cl, "n_psi": len(p_sub), "n_ctrl": len(c_sub), "spearman_rho_vs_full": round(float(rho), 4), "p_value": float(pv)})

    # Compare human iPSC frozen 24-module Z-scores against rodent cohorts from 091JvC
    v0c_path = get_results_dir() / "091JvC" / "091JvC_frozen_24module_matrix.csv"
    rodent_concordance = []
    if v0c_path.exists():
        c_df = pd.read_csv(v0c_path)
        for cohort_name, grp in c_df.groupby("cohort"):
            rz = {}
            for _, row in grp.iterrows():
                try:
                    rz[str(row["module_id"])] = float(row["z_score"])
                except ValueError:
                    pass
            cm = sorted(set(full_z.keys()) & set(rz.keys()))
            if len(cm) >= 12:
                rho, pv = stats.spearmanr([full_z[m] for m in cm], [rz[m] for m in cm])
                rodent_concordance.append({"rodent_cohort": str(cohort_name), "n_modules": len(cm), "spearman_rho": round(float(rho), 4), "p_value": float(pv)})

    # Candidate 15 human iPSC expression
    de_idx = de_all.set_index("gene")
    cand_ipsc = []
    for g in CANDIDATE_15_GENES:
        if g in de_idx.index:
            r = de_idx.loc[g]
            cand_ipsc.append({"gene": g, "log2FC": round(float(r["log2FC"]), 4), "pvalue": float(r["pvalue"]), "padj": float(r["padj"])})
        else:
            cand_ipsc.append({"gene": g, "log2FC": bot_miss("GENE_NOT_EXPRESSED")})

    min_loco = min((x["spearman_rho_vs_full"] for x in loco_corrs), default=0.0)
    pos_rodent = [x for x in rodent_concordance if x["spearman_rho"] > 0 and x["p_value"] < 0.05]

    bot_miss_entries = [
        {
            "study": "091JvP",
            "resource": "Human_in_vivo_cortical_post_psychedelic_RNA",
            "sentinel": bot_miss("HUMAN_IN_VIVO_CORTICAL_POST_EXPOSURE_RNA"),
            "reason": "HUMAN_IPSC_NEURON_RESPONSE != HUMAN_IN_VIVO_CORTICAL_RESPONSE != CLINICAL_THERAPEUTIC_RESPONSE.",
        }
    ]

    summary = {
        "dataset": "Schmidt_et_al_2025_eLife_104006_Dryad_xsj3tx9w3",
        "n_psi_samples": len(psi_ids),
        "n_ctrl_samples": len(ctrl_ids),
        "n_cell_lines": len(cell_lines),
        "cell_lines": cell_lines,
        "n_genes_tested": int(len(de_all)),
        "n_genes_fdr05": int((de_all["padj"] < 0.05).sum()),
        "n_modules_fdr05": sum(1 for r in mod_rows if isinstance(r["q_value"], (int, float)) and r["q_value"] < 0.05),
        "leave_one_cell_line_out": loco_corrs,
        "human_ipsc_vs_rodent_concordance": rodent_concordance,
        "candidate_15_ipsc": cand_ipsc,
        "claim_H31_status": "SUPPORTED_HUMAN_IN_VITRO" if pos_rodent else "DIRECTIONAL_CONFLICT",
        "claim_H32_status": "SUPPORTED_HUMAN_IN_VITRO" if (loco_corrs and min_loco >= 0.70) else "UNDERPOWERED",
    }

    env = make_study_envelope(
        study_id="091JvP",
        title="Human iPSC-Derived Cortical Neuron Replication",
        status="EXECUTED_LIVE",
        summary=summary,
        inputs=[{"dataset": "Schmidt_et_al_2025_featureCounts", "n_psi": len(psi_ids), "n_ctrl": len(ctrl_ids)}],
        outputs=[
            "results/091J/091JvP/091JvP_results.json",
            "results/091J/091JvP/091JvP_human_ipsc_24module_scores.csv",
        ],
        bot_miss_entries=bot_miss_entries,
        enter_genomics_methods=["enter_core.adjust_pvalues", "leave_one_cell_line_out_sensitivity"],
        mechanistic_ceiling="HUMAN_IPSC_NEURON_RESPONSE != HUMAN_IN_VIVO_CORTICAL_RESPONSE != CLINICAL_THERAPEUTIC_RESPONSE.",
    )
    write_strict_json(res_dir / "091JvP_results.json", env)
    return env
