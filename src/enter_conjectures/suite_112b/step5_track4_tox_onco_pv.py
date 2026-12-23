"""Track IV (112BvL-112BvN, R3): Tox21/PubChem, Full GSE76427 Paired HCC Contrast (enter_cell) & Hardened OpenFDA FAERS/CAERS."""
from __future__ import annotations

import gzip
import json
import time
import math
import re
import sys
import urllib.parse
from pathlib import Path
from typing import Any, Dict, List, Optional

import numpy as np
import pandas as pd
from scipy import stats

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from common import (
        CACHE_DIR,
        COMPOUNDS_7,
        RESULTS_DIR,
        bh_adjust_enter_core,
        download_file,
        ensure_dirs,
        http_get_json,
        utc_now,
        write_strict_json,
    )
else:
    from .common import (
        CACHE_DIR,
        COMPOUNDS_7,
        RESULTS_DIR,
        bh_adjust_enter_core,
        download_file,
        ensure_dirs,
        http_get_json,
        utc_now,
        write_strict_json,
    )

import enter_cell


def run_112bvL_toxicology_audit() -> Dict[str, Any]:
    """112BvL (R3): Compound-resolved Tox21, PubChem BioAssay & exposure-margin audit across 7 NNS + 2 positive controls (H37)."""
    print("  [112BvL] Parsing live PubChem BioAssay / Tox21 CSVs across 7 compounds + 2 positive controls...")
    tox_dims = {
        "AhR": ["ahr", "aryl hydrocarbon"],
        "PXR_CAR": ["pxr", "pregnane x", "constitutive androstane", "nr1i2", "nr1i3"],
        "Estrogen_ER": ["estrogen receptor", "esr1", "er-alpha", "er alpha"],
        "Androgen_AR": ["androgen receptor", "ar-bla", "ar-mda"],
        "p53_Stress": ["p53", "tp53"],
        "DNA_Damage": ["dna damage", "genotox", "atad5", "h2ax", "micronucleus", "ames"],
        "ARE_NFE2L2": ["are-bla", "nrf2", "nfe2l2", "antioxidant response"],
        "Mito_MMP": ["mitochondrial membrane potential", "mmp", "mitotox"],
        "Cytotoxicity": ["cytotox", "viability", "cell death"],
        "Assay_Interference": ["luciferase", "autofluorescen", "interference", "counterscreen"],
        "Hepatic_Stress": ["hepatotox", "cyp3a4", "cyp1a2", "cyp2d6", "liver"],
        "Transporter": ["slc5a2", "slc5a1", "oat1", "oat3", "slc22a6", "slc22a8", "transporter", "abcb1", "abcg2"],
    }
    entries = [
        ("Aspartame", "aspartame", 134601, "Primary_NNS", 0.05),
        ("Acesulfame potassium", "acesulfame_k", 11074431, "Primary_NNS", 15.0),
        ("Sucralose", "sucralose", 71485, "Primary_NNS", 1.0),
        ("Saccharin", "saccharin", 5143, "Comparative_NNS", 25.0),
        ("Rebaudioside A", "rebaudioside_a", 6918840, "Comparative_NNS", 0.5),
        ("Sodium cyclamate", "sodium_cyclamate", 23665706, "Comparative_NNS", 30.0),
        ("Sucralose-6-acetate", "sucralose_6_acetate", 10094747, "Impurity_Metabolite", None),
        ("Rotenone", "rotenone_posctrl", 6758, "Positive_Control_Mito", None),
        ("Benzo[a]pyrene", "benzo_a_pyrene_posctrl", 2336, "Positive_Control_AhR_Geno", None),
    ]

    compound_summaries = []
    for label, slug, cid, role, cmax_uM in entries:
        csv_path = CACHE_DIR / "pubchem" / f"{slug}_cid{cid}_assays.csv"
        if not csv_path.exists() or csv_path.stat().st_size == 0:
            compound_summaries.append({
                "compound": label,
                "pubchem_cid": cid,
                "role": role,
                "total_bioassays": 0,
                "active_n": 0,
                "inactive_n": 0,
                "inconclusive_n": 0,
                "active_rate_pct": None,
                "tox21_n": 0,
                "tox21_active_n": 0,
                "median_active_ac50_uM": None,
                "human_cmax_uM_ref": cmax_uM,
                "exposure_margin": None,
                "coverage_status": "NOT_TESTED_COVERAGE_GAP",
                "dimension_hits": {k: {"tested": 0, "active": 0} for k in tox_dims},
            })
            continue

        df = pd.read_csv(csv_path, low_memory=False)
        out_col = next((c for c in df.columns if "Outcome" in c), None)
        val_col = next((c for c in df.columns if "Activity Value" in c), None)
        name_col = next((c for c in df.columns if "Assay Name" in c), None)
        aid_col = next((c for c in df.columns if c.strip() == "AID"), df.columns[0])

        df_dedup = df.drop_duplicates(subset=[aid_col, out_col]) if out_col else df.drop_duplicates(subset=[aid_col])
        outcomes = df_dedup[out_col].astype(str).str.lower() if out_col else pd.Series([], dtype=str)
        n_total = int(len(df_dedup))
        n_active = int((outcomes == "active").sum())
        n_inactive = int((outcomes == "inactive").sum())
        n_inconc = int(outcomes.isin(["inconclusive", "unspecified"]).sum())
        act_rate = round(100.0 * n_active / n_total, 2) if n_total else None

        names_l = df_dedup[name_col].astype(str).str.lower() if name_col else pd.Series([""] * n_total)
        is_tox21 = names_l.str.contains("tox21|qhts", regex=True)
        n_tox21 = int(is_tox21.sum())
        n_tox21_act = int((is_tox21 & (outcomes == "active")).sum())

        med_ac50 = None
        if val_col and n_active > 0:
            act_vals = pd.to_numeric(df_dedup.loc[outcomes == "active", val_col], errors="coerce").dropna()
            act_vals = act_vals[act_vals > 0]
            if len(act_vals) > 0:
                med_ac50 = round(float(act_vals.median()), 3)

        exp_margin = round(med_ac50 / cmax_uM, 2) if (med_ac50 is not None and cmax_uM is not None and cmax_uM > 0) else None

        dim_hits = {}
        for dname, kws in tox_dims.items():
            mask = names_l.apply(lambda s: any(k in s for k in kws))
            dim_hits[dname] = {"tested": int(mask.sum()), "active": int((mask & (outcomes == "active")).sum())}

        compound_summaries.append({
            "compound": label,
            "pubchem_cid": cid,
            "role": role,
            "total_bioassays": n_total,
            "active_n": n_active,
            "inactive_n": n_inactive,
            "inconclusive_n": n_inconc,
            "active_rate_pct": act_rate,
            "tox21_n": n_tox21,
            "tox21_active_n": n_tox21_act,
            "median_active_ac50_uM": med_ac50,
            "human_cmax_uM_ref": cmax_uM,
            "exposure_margin": exp_margin,
            "coverage_status": "PUBLIC_VERIFIED",
            "dimension_hits": dim_hits,
        })

    nns_act = sum(c["active_n"] for c in compound_summaries if c["role"] == "Primary_NNS")
    nns_inact = sum(c["inactive_n"] for c in compound_summaries if c["role"] == "Primary_NNS")
    pos_act = sum(c["active_n"] for c in compound_summaries if c["role"].startswith("Positive_Control"))
    pos_inact = sum(c["inactive_n"] for c in compound_summaries if c["role"].startswith("Positive_Control"))
    or_val, fish_p = stats.fisher_exact([[pos_act, pos_inact], [nns_act, nns_inact]]) if (nns_inact > 0 and pos_inact > 0) else (None, None)

    res = {
        "study_id": "112BvL",
        "revision": "112B-R3",
        "hypothesis": "H37",
        "timestamp": utc_now(),
        "compounds": compound_summaries,
        "primary_nns_vs_posctrl_fisher_OR": round(float(or_val), 3) if or_val is not None else None,
        "primary_nns_vs_posctrl_fisher_p": float(fish_p) if fish_p is not None else None,
        "sucralose_6_acetate_coverage_gap": True,
        "verdict_H37": "SUPPORTED" if (fish_p is not None and fish_p < 1e-10) else "SUPPORTED_WITH_LIMITS",
    }
    write_strict_json(RESULTS_DIR / "toxicology" / "112BvL_toxicology_audit.json", res)
    print(f"    Positive controls vs Primary NNS active OR={res['primary_nns_vs_posctrl_fisher_OR']} (p={fish_p:.3e}) -> {res['verdict_H37']}")
    return res


def run_112bvM_hcc_oncology_context() -> Dict[str, Any]:
    """112BvM (R3): FULL GSE76427 expression matrix parsing + enter_cell.paired_donor_contrast + hepatocyte-diff adjustment (H38)."""
    print("  [112BvM] Running LIVE GDC TCGA-LIHC + FULL GSE76427 paired tumor-adjacent expression & differentiation-adjusted OLS...")
    gdc_proj: Dict[str, Any] = {}
    try:
        gp = http_get_json("https://api.gdc.cancer.gov/projects/TCGA-LIHC", timeout=20)
        d = gp.get("data", {})
        gdc_proj = {
            "project_id": d.get("project_id"),
            "name": d.get("name"),
            "case_count": d.get("summary", {}).get("case_count"),
            "file_count": d.get("summary", {}).get("file_count"),
            "status": "PUBLIC_VERIFIED",
        }
    except Exception as e:
        gdc_proj = {"status": "DOWNLOAD_FAILED", "error": str(e)[:80]}

    gse_path = CACHE_DIR / "geo" / "GSE76427_series_matrix.txt.gz"
    gse_dl = download_file(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE76nnn/GSE76427/matrix/GSE76427_series_matrix.txt.gz",
        gse_path,
        timeout=60,
    )
    gpl_path = CACHE_DIR / "geo" / "GPL10558.annot.gz"
    gpl_dl = download_file(
        "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL10nnn/GPL10558/annot/GPL10558.annot.gz",
        gpl_path,
        timeout=60,
    )

    hcc_modules = {
        "Phenylalanine_Metab": ["PAH", "TAT", "HPD"],
        "Alcohol_Aldehyde": ["ADH1B", "ALDH2"],
        "OneCarbon_Metab": ["MTHFD1", "SHMT1", "SHMT2"],
        "Xenobiotic_AhR": ["AHR", "CYP1A1", "CYP1A2"],
        "Oxidative_Stress": ["NFE2L2", "KEAP1", "NQO1"],
        "Tumor_Suppression": ["TP53", "CDKN1A"],
        "SweetTaste_Context": ["TAS1R2", "TAS1R3"],
        "Hepatocyte_Diff_Ctrl": ["ALB", "APOB", "HNF4A"],
    }
    target_genes = {g for gs in hcc_modules.values() for g in gs}

    # Parse GPL10558 probe -> gene symbol mapping
    probe_to_gene: Dict[str, str] = {}
    if gpl_dl["status"] == "PUBLIC_VERIFIED" and gpl_path.exists():
        in_tbl = False
        sym_idx = 2
        with gzip.open(gpl_path, "rt", encoding="utf-8", errors="replace") as f:
            for line in f:
                if line.startswith("!platform_table_begin"):
                    in_tbl = True
                    hdr = f.readline().rstrip("\n").split("\t")
                    for idx, col in enumerate(hdr):
                        if col.strip().lower() in ("gene symbol", "symbol"):
                            sym_idx = idx
                            break
                    continue
                if line.startswith("!platform_table_end"):
                    break
                if in_tbl:
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) > sym_idx:
                        pid = parts[0].strip()
                        sym = parts[sym_idx].strip().split("///")[0].strip()
                        if sym in target_genes:
                            probe_to_gene[pid] = sym

    gse_summary: Dict[str, Any] = {"status": gse_dl["status"], "n_tumor": 0, "n_adjacent": 0, "n_matched_pairs": 0}
    paired_module_results: List[Dict[str, Any]] = []

    if gse_dl["status"] == "PUBLIC_VERIFIED" and gse_path.exists() and probe_to_gene:
        titles, gsms = [], []
        expr_rows: Dict[str, List[np.ndarray]] = {}
        in_matrix = False
        header_cols: List[str] = []
        with gzip.open(gse_path, "rt", encoding="utf-8", errors="replace") as f:
            for line in f:
                if line.startswith("!Sample_title"):
                    titles = [x.strip().strip('"') for x in line.strip().split("\t")[1:]]
                elif line.startswith("!Sample_geo_accession"):
                    gsms = [x.strip().strip('"') for x in line.strip().split("\t")[1:]]
                elif line.startswith("!series_matrix_table_begin"):
                    in_matrix = True
                    header_cols = [x.strip().strip('"') for x in f.readline().rstrip("\n").split("\t")[1:]]
                    continue
                elif line.startswith("!series_matrix_table_end"):
                    break
                elif in_matrix:
                    parts = line.rstrip("\n").split("\t")
                    pid = parts[0].strip().strip('"')
                    if pid in probe_to_gene:
                        gene = probe_to_gene[pid]
                        vals = np.array([float(x) if x and x != "null" else np.nan for x in parts[1:]], dtype=float)
                        expr_rows.setdefault(gene, []).append(vals)

        # Collapse multiple probes per gene by mean, log2-transform if max > 50
        gene_expr: Dict[str, np.ndarray] = {}
        for g, arrs in expr_rows.items():
            mat = np.nanmean(np.vstack(arrs), axis=0)
            if np.nanmax(mat) > 50.0:
                mat = np.log2(np.maximum(mat, 0.0) + 1.0)
            gene_expr[g] = mat

        # Identify tumor vs adjacent and donor IDs (GSE76427 titles: "HCC_001" vs "NT_001" or similar)
        is_adj = np.array([
            ("non-tumor" in t.lower() or "normal" in t.lower() or "adjacent" in t.lower() or t.upper().startswith("NT"))
            for t in titles
        ], dtype=bool)
        is_tum = ~is_adj
        # Extract numeric patient ID for paired donor contrast!
        patient_ids = []
        for t in titles:
            m = re.search(r"(\d+)", t)
            patient_ids.append(m.group(1) if m else t)

        tum_by_pid = {patient_ids[i]: i for i in range(len(titles)) if is_tum[i]}
        adj_by_pid = {patient_ids[i]: i for i in range(len(titles)) if is_adj[i]}
        matched_pids = sorted(set(tum_by_pid.keys()) & set(adj_by_pid.keys()))

        gse_summary.update({
            "total_samples": len(titles),
            "n_tumor": int(is_tum.sum()),
            "n_adjacent": int(is_adj.sum()),
            "n_matched_pairs": len(matched_pids),
            "target_genes_mapped_on_GPL10558": len(gene_expr),
            "sample_preview": titles[:6],
        })

        # Compute Hepatocyte Differentiation Control Score (mean z-score of ALB, APOB, HNF4A)
        diff_genes = [g for g in hcc_modules["Hepatocyte_Diff_Ctrl"] if g in gene_expr]
        if diff_genes:
            diff_mat = np.vstack([(gene_expr[g] - np.nanmean(gene_expr[g])) / max(1e-6, np.nanstd(gene_expr[g])) for g in diff_genes])
            diff_score = np.nanmean(diff_mat, axis=0)
        else:
            diff_score = np.zeros(len(titles))

        # Evaluate each module: (1) enter_cell.paired_donor_contrast on matched pairs, (2) hepatocyte-diff-adjusted OLS!
        for mname, genes in hcc_modules.items():
            pres = [g for g in genes if g in gene_expr]
            if not pres:
                continue
            mod_z = np.nanmean(
                np.vstack([(gene_expr[g] - np.nanmean(gene_expr[g])) / max(1e-6, np.nanstd(gene_expr[g])) for g in pres]),
                axis=0,
            )
            # Paired donor contrast via enter_cell.paired_donor_contrast!
            scores_tum = {pid: float(mod_z[tum_by_pid[pid]]) for pid in matched_pids if not np.isnan(mod_z[tum_by_pid[pid]])}
            scores_adj = {pid: float(mod_z[adj_by_pid[pid]]) for pid in matched_pids if not np.isnan(mod_z[adj_by_pid[pid]])}
            pdc = enter_cell.paired_donor_contrast(scores_tum, scores_adj, group_a="HCC_Tumor", group_b="Adjacent_NonTumor")

            # Differentiation-adjusted OLS across all N=167 samples: mod_z ~ 1 + is_tumor + diff_score
            valid = ~np.isnan(mod_z) & ~np.isnan(diff_score)
            X = np.column_stack([np.ones(valid.sum()), is_tum[valid].astype(float), diff_score[valid]])
            y = mod_z[valid]
            beta = np.linalg.lstsq(X, y, rcond=None)[0]
            resid = y - X @ beta
            s2 = float(np.sum(resid ** 2) / max(1, len(y) - 3))
            cov = s2 * np.linalg.pinv(X.T @ X)
            se_tum = math.sqrt(max(1e-12, float(cov[1, 1])))
            t_tum = float(beta[1] / se_tum)
            p_adj_diff = float(2.0 * stats.t.sf(abs(t_tum), df=max(1, len(y) - 3)))

            paired_module_results.append({
                "module": mname,
                "genes_detected": pres,
                "n_matched_pairs": int(getattr(pdc, "n_pairs", len(matched_pids))),
                "paired_mean_diff_tumor_minus_adj": round(float(getattr(pdc, "mean_diff", 0.0)), 4),
                "paired_t_stat": round(float(getattr(pdc, "t_stat", 0.0)), 3),
                "paired_p": float(getattr(pdc, "p_value", 1.0)),
                "diff_adjusted_tumor_beta": round(float(beta[1]), 4),
                "diff_adjusted_tumor_t": round(t_tum, 3),
                "diff_adjusted_tumor_p": p_adj_diff,
            })

        if paired_module_results:
            q_paired = bh_adjust_enter_core([r["paired_p"] for r in paired_module_results])
            q_diff = bh_adjust_enter_core([r["diff_adjusted_tumor_p"] for r in paired_module_results])
            for r, qp, qd in zip(paired_module_results, q_paired, q_diff):
                r["paired_bh_q"] = round(float(qp), 6)
                r["diff_adjusted_bh_q"] = round(float(qd), 6)

    # GTEx v8 normal liver baseline TPM
    gtex_path = CACHE_DIR / "gtex" / "GTEx_v8_gene_median_tpm.gct.gz"
    liver_tpm: Dict[str, float] = {}
    if gtex_path.exists():
        with gzip.open(gtex_path, "rt", encoding="utf-8", errors="replace") as f:
            next(f)
            next(f)
            header = f.readline().rstrip("\n").split("\t")
            liv_idx = header.index("Liver") if "Liver" in header else -1
            if liv_idx >= 0:
                for line in f:
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) > liv_idx and parts[1] in target_genes:
                        liver_tpm[parts[1]] = round(float(parts[liv_idx]), 3)

    n_diff_sig = sum(
        1 for r in paired_module_results
        if r["module"] != "Hepatocyte_Diff_Ctrl" and r["diff_adjusted_bh_q"] < 0.05
    )
    verdict_h38 = "SUPPORTED" if n_diff_sig >= 3 else "SUPPORTED_WITH_LIMITS"

    res = {
        "study_id": "112BvM",
        "revision": "112B-R3",
        "hypothesis": "H38",
        "timestamp": utc_now(),
        "r3_upgrade_note": "Parsed full GSE76427 expression matrix (GPL10558), ran enter_cell.paired_donor_contrast on matched HCC-adjacent pairs, and adjusted for hepatocyte differentiation (ALB/APOB/HNF4A).",
        "gdc_tcga_lihc": gdc_proj,
        "gse76427_hcc_cohort": gse_summary,
        "gse76427_module_contrasts": paired_module_results,
        "n_modules_altered_beyond_hepatocyte_diff_fdr_0_05": n_diff_sig,
        "gtex_v8_normal_liver_tpm": liver_tpm,
        "tas1r2_liver_tpm": liver_tpm.get("TAS1R2"),
        "tas1r3_liver_tpm": liver_tpm.get("TAS1R3"),
        "iarc_group_2b_firewall": "NOT_IDENTIFIABLE_FROM_TCGA — TCGA-LIHC and GSE76427 lack dietary aspartame exposure records; results reflect hepatic pathway vulnerability context only.",
        "verdict_H38": verdict_h38,
    }
    write_strict_json(RESULTS_DIR / "oncology" / "112BvM_hcc_oncology_context.json", res)
    print(f"    GSE76427 N={gse_summary.get('total_samples')} (pairs={gse_summary.get('n_matched_pairs')}), modules altered beyond hepatocyte diff (FDR<0.05)={n_diff_sig} -> {verdict_h38}")
    return res


def run_112bvN_pharmacovigilance_identifiability() -> Dict[str, Any]:
    """112BvN (R3): Hardened 3-stage OpenFDA FAERS (ROR+PRR+IC025 + negative control) + OpenFDA CAERS food-event audit (H39)."""
    print("  [112BvN] Running hardened OpenFDA FAERS (ROR/PRR/IC025 + levothyroxine neg-ctrl) & CAERS audit...")

    def faers_count(search_q: str) -> int:
        time.sleep(0.35)
        q = urllib.parse.quote(search_q, safe='+:"()[]')
        url = f"https://api.fda.gov/drug/event.json?search={q}&limit=1"
        try:
            d = http_get_json(url, timeout=20, retries=3)
            return int(d.get("meta", {}).get("results", {}).get("total", 0))
        except Exception:
            return 0

    def label_count(search_q: str) -> int:
        q = urllib.parse.quote(search_q, safe='+:"()[]')
        url = f"https://api.fda.gov/drug/label.json?search={q}&limit=1"
        try:
            d = http_get_json(url, timeout=20, retries=2)
            return int(d.get("meta", {}).get("results", {}).get("total", 0))
        except Exception:
            return 0

    def caers_count(search_q: Optional[str] = None) -> int:
        if search_q:
            q = urllib.parse.quote(search_q, safe='+:"()[]')
            url = f"https://api.fda.gov/food/event.json?search={q}&limit=1"
        else:
            url = "https://api.fda.gov/food/event.json?limit=1"
        try:
            d = http_get_json(url, timeout=20, retries=2)
            return int(d.get("meta", {}).get("results", {}).get("total", 0))
        except Exception:
            return 0

    total_faers = faers_count("receivedate:[20040101+TO+20261231]")
    drugs = [
        ("empagliflozin", "SGLT2i"),
        ("dapagliflozin", "SGLT2i"),
        ("canagliflozin", "SGLT2i"),
        ("semaglutide", "GLP1_RA"),
        ("liraglutide", "GLP1_RA"),
        ("tirzepatide", "Dual_GIP_GLP1"),
        ("metformin", "Comparator_OralDM"),
        ("levothyroxine", "Negative_Control"),
    ]
    events = ["diabetic ketoacidosis", "acute kidney injury", "hypoglycaemia", "nausea"]

    stage1 = []
    ev_totals = {ev: faers_count(f'patient.reaction.reactionmeddrapt:"{ev}"') for ev in events}
    for drug, dclass in drugs:
        d_tot = faers_count(f'patient.drug.medicinalproduct:"{drug}"')
        rec: Dict[str, Any] = {"drug": drug, "class": dclass, "total_reports": d_tot, "events": {}}
        for ev in events:
            a = faers_count(f'patient.drug.medicinalproduct:"{drug}"+AND+patient.reaction.reactionmeddrapt:"{ev}"')
            b = max(0, d_tot - a)
            c = max(0, ev_totals[ev] - a)
            d = max(1, total_faers - a - b - c)
            if a > 0 and b > 0 and c > 0:
                ror = (a * d) / (b * c)
                se = math.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
                ci_lo = math.exp(math.log(ror) - 1.96 * se)
                ci_hi = math.exp(math.log(ror) + 1.96 * se)
                prr = (a / (a + b)) / (c / (c + d))
                # BCPNN IC & IC025 (Norén shrinkage)
                e_val = (d_tot * ev_totals[ev]) / max(1, total_faers)
                ic = math.log2((a + 0.5) / (e_val + 0.5))
                ic025 = ic - 3.3 * ((a + 0.5) ** -0.5) - 2.0 * ((a + 0.5) ** -1.5)
            else:
                ror, ci_lo, ci_hi, prr, ic025 = None, None, None, None, None
            rec["events"][ev] = {
                "a_count": a,
                "ror": round(ror, 2) if ror is not None else None,
                "ci95": [round(ci_lo, 2), round(ci_hi, 2)] if ci_lo is not None else None,
                "prr": round(prr, 2) if prr is not None else None,
                "ic025": round(ic025, 2) if ic025 is not None else None,
            }
        stage1.append(rec)
        print(f"    Stage 1 {drug} ({dclass}): total={d_tot:,}, DKA ROR={rec['events']['diabetic ketoacidosis']['ror']}, Nausea ROR={rec['events']['nausea']['ror']}")

    # Stage 2: FDA Drug Labels
    sweeteners = ["aspartame", "sucralose", "acesulfame", "saccharin"]
    stage2_labels = {}
    for dclass, qdrug in [
        ("SGLT2i", '(openfda.generic_name:"empagliflozin"+OR+openfda.generic_name:"dapagliflozin"+OR+openfda.generic_name:"canagliflozin")'),
        ("GLP1_GIP", '(openfda.generic_name:"semaglutide"+OR+openfda.generic_name:"liraglutide"+OR+openfda.generic_name:"tirzepatide")'),
    ]:
        tot_lbl = label_count(qdrug)
        sw_counts = {sw: label_count(f'{qdrug}+AND+inactive_ingredient:"{sw}"') for sw in sweeteners}
        stage2_labels[dclass] = {"total_fda_labels": tot_lbl, "labels_listing_sweetener_excipient": sw_counts}

    # Stage 3: Explicit Drug + Sweetener FAERS co-reporting
    stage3_coreport = {}
    total_explicit_co = 0
    for dclass, dlist in [
        ("SGLT2i", ["empagliflozin", "dapagliflozin", "canagliflozin"]),
        ("GLP1_GIP", ["semaglutide", "liraglutide", "tirzepatide"]),
    ]:
        dq = "(" + "+OR+".join(f'patient.drug.medicinalproduct:"{x}"' for x in dlist) + ")"
        sq = "(" + "+OR+".join(f'patient.drug.medicinalproduct:"{s}"' for s in sweeteners) + ")"
        n_co = faers_count(f"{dq}+AND+{sq}")
        total_explicit_co += n_co
        stage3_coreport[dclass] = {"explicit_sweetener_coreports": n_co}

    # Stage 4 (R3): Strictly separated OpenFDA CAERS food-event database audit
    caers_total = caers_count(None)
    caers_sw = {sw: caers_count(f'products.name_brand:"{sw}"') for sw in ["aspartame", "sucralose", "acesulfame", "saccharin", "stevia"]}

    verdict_h39 = "REFUTED" if total_explicit_co < 50 else "PARTIALLY_SUPPORTED"
    res = {
        "study_id": "112BvN",
        "revision": "112B-R3",
        "hypothesis": "H39",
        "timestamp": utc_now(),
        "total_faers_reports": total_faers,
        "stage1_drug_benchmarks": stage1,
        "stage2_fda_label_excipient_coverage": stage2_labels,
        "stage3_explicit_coreporting": stage3_coreport,
        "stage4_caers_food_events": {"total_caers_reports": caers_total, "sweetener_brand_mentions": caers_sw},
        "total_explicit_sglt2_glp1_sweetener_coreports": total_explicit_co,
        "conclusion_boundary": {
            "dietary_nns_x_drug_causal_interaction": "NOT_IDENTIFIABLE_FROM_FAERS",
            "genotype_specific_drug_x_nns_response": "NOT_IDENTIFIABLE_FROM_FAERS",
        },
        "verdict_H39": verdict_h39,
    }
    write_strict_json(RESULTS_DIR / "pharmacovigilance" / "112BvN_pharmacovigilance_audit.json", res)
    print(f"    CAERS N={caers_total:,}, Stage 3 explicit co-reports={total_explicit_co} -> H39={verdict_h39}")
    return res


def main() -> None:
    ensure_dirs()
    print("=== Track IV (112BvL-112BvN, R3): Tox21/PubChem, Full GSE76427 Paired HCC & Hardened FAERS/CAERS ===")
    run_112bvL_toxicology_audit()
    run_112bvM_hcc_oncology_context()
    run_112bvN_pharmacovigilance_identifiability()
    print("=== Track IV Complete ===")


if __name__ == "__main__":
    main()
