#!/usr/bin/env python3
"""Stage 2: CONN01vC (GTEx v2 54-tissue covariance firewall + HPA JSON + Gavish-Donoho),
CONN01vD (GTEx v2 eQTL/sQTL + Zenin 2019 Healthspan + enter_coloc exact ABF + enter_mr Fieller),
CONN01vE (GSE68719 PD BA9 + GSE124439 NYGC ALS Cortex + enter_cell CR2 & Kitagawa decomposition).
"""
import glob
import gzip
import json
import math
import os
import re
import sys
import tempfile
import time
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

_EG_ROOT = Path(os.environ.get("EC2026_ENTER_GENOMICS_DIR", str(Path(tempfile.gettempdir()) / "enter-genomics")))
for p in sorted(glob.glob(str(_EG_ROOT / "packages" / "*" / "src"))):
    if p not in sys.path:
        sys.path.insert(0, p)

import enter_cell
import enter_coloc
import enter_core
import enter_mr

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
CACHE = Path(os.environ.get("EC2026_CONN01_CACHE_DIR", str(Path(tempfile.gettempdir()) / "conn01_cache")))
RES = Path(os.environ.get("EC2026_CONN01_OUT_DIR", str(Path(tempfile.gettempdir()) / "conn01_results")))

def ensure_dirs() -> None:
    """Lazily create output and cache directories on execution (not import)."""
    CACHE.mkdir(parents=True, exist_ok=True)
    (RES / "studies").mkdir(parents=True, exist_ok=True)
    (RES / "tables").mkdir(parents=True, exist_ok=True)
    (RES / "figures").mkdir(parents=True, exist_ok=True)

MODULES = {
    "M1_POLYAMINE": ["ODC1", "AMD1", "SRM", "SMS", "SAT1", "PAOX", "SMOX", "OAZ1"],
    "M2_HYPUSINATION": ["DHPS", "DOHH", "EIF5A", "EIF5A2"],
    "M3_SOCE_CA2": ["ORAI1", "ORAI2", "ORAI3", "STIM1", "STIM2", "ATP2A2", "ATP2A3"],
    "M4_NUCLEAR_PORE": ["NUP93", "NUP153", "NUP107", "NUP160", "NUP205", "LMNB1", "LMNA"],
    "M5_SARM1_NAD": ["SARM1", "NMNAT2", "NAMPT", "SIRT3", "SIRT5", "PARP1"],
    "M6_CCT_NEGCTRL": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"],
    "M7_ECM_COLLAGEN_POSCTRL": ["COL1A1", "COL1A2", "COL3A1", "COL4A1", "COL6A1", "FN1", "SPARC"],
    "M8_CGR01_NMDA_AMPA": ["GRIN1", "GRIN2A", "GRIN2B", "GRIA1", "GRIA2", "DLG4", "CAMK2A", "SYNGAP1"],
    "M9_PROLIFERATION_CTRL": ["MKI67", "TOP2A", "PCNA", "CDK1", "CCNB1", "BUB1", "MCM2", "AURKB"],
}
CORE_GENES = ["ODC1", "DHPS", "DOHH", "EIF5A", "ORAI1", "STIM1", "NUP93", "NUP153", "SARM1", "NMNAT2", "NAMPT", "SIRT5"]


def unwrap_lifted(x):
    if hasattr(x, "is_missing"):
        return "bot_MISS[LIFTED_MISSING]" if x.is_missing else x.unwrap()
    return x


def clean_json(obj):
    obj = unwrap_lifted(obj)
    if isinstance(obj, dict):
        return {str(k): clean_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean_json(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        return "bot_MISS[NON_FINITE]" if (math.isnan(v) or math.isinf(v)) else v
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    return obj


def write_strict_json(path: Path, data: dict):
    path.write_text(json.dumps(clean_json(data), indent=2, allow_nan=False), encoding="utf-8")


def http_json(url: str, timeout: int = 25):
    req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8"))


# =====================================================================
# CONN01vC: GTEx v2 54-Tissue Expression & Covariance Firewall + HPA
# =====================================================================
def run_vC():
    print(">>> Running CONN01vC: Live GTEx v2 54-Tissue Expression & Covariance Firewall + HPA JSON")
    reg_df = pd.read_csv(RES / "tables" / "CONN01v0_gene_registry.csv")
    sym_to_ens = dict(zip(reg_df["symbol"], reg_df["ensembl_gene_id"]))

    # Resolve versioned GENCODE IDs from GTEx v2 reference/gene endpoint
    gtex_meta_cache = CACHE / "gtex_v2_gene_meta.json"
    if gtex_meta_cache.exists():
        gtex_gids = json.loads(gtex_meta_cache.read_text())
    else:
        gtex_gids = {}
        query_syms = sorted(set(CORE_GENES + MODULES["M1_POLYAMINE"] + MODULES["M2_HYPUSINATION"] + MODULES["M3_SOCE_CA2"] + MODULES["M4_NUCLEAR_PORE"] + MODULES["M5_SARM1_NAD"] + MODULES["M6_CCT_NEGCTRL"] + ["NDUFS2", "COX4I1", "ATP5F1A", "UQCRC1", "SDHA"]))
        for i in range(0, len(query_syms), 10):
            qs = "&".join(f"geneId={urllib.parse.quote(s)}" for s in query_syms[i : i + 10])
            try:
                res = http_json(f"https://gtexportal.org/api/v2/reference/gene?{qs}&itemsPerPage=100")
                for row in res.get("data", []):
                    sym = row.get("geneSymbol")
                    gid = row.get("gencodeId")
                    if sym and gid:
                        gtex_gids[sym] = gid
            except Exception as e:
                print(f"  GTEx ref batch err: {e}")
            time.sleep(0.15)
        gtex_meta_cache.write_text(json.dumps(gtex_gids, indent=2))

    # Fetch 54-tissue medianGeneExpression from GTEx v2
    expr_cache = CACHE / "gtex_v2_median_expr.json"
    if expr_cache.exists():
        expr_rows = json.loads(expr_cache.read_text())
    else:
        expr_rows = []
        gids = list(gtex_gids.values())
        for i in range(0, len(gids), 10):
            qs = "&".join(f"gencodeId={urllib.parse.quote(g)}" for g in gids[i : i + 10])
            url = f"https://gtexportal.org/api/v2/expression/medianGeneExpression?{qs}&datasetId=gtex_v8&itemsPerPage=1000"
            try:
                res = http_json(url, timeout=30)
                expr_rows.extend(res.get("data", []))
            except Exception as e:
                print(f"  GTEx expr batch err: {e}")
            time.sleep(0.15)
        expr_cache.write_text(json.dumps(expr_rows))

    edf = pd.DataFrame(expr_rows)
    piv = edf.pivot_table(index="tissueSiteDetailId", columns="geneSymbol", values="median", aggfunc="mean")
    piv.to_csv(RES / "tables" / "CONN01vC_gtex54_median_tpm.csv")

    log_piv = np.log2(piv + 1.0)
    oxphos_cols = [c for c in ["NDUFS2", "COX4I1", "ATP5F1A", "UQCRC1", "SDHA"] if c in log_piv.columns]
    oxphos_load = log_piv[oxphos_cols].mean(axis=1) if oxphos_cols else log_piv.mean(axis=1)

    # Gavish-Donoho effective rank via enter_core
    core_present = [g for g in CORE_GENES if g in log_piv.columns]
    X_std = (log_piv[core_present] - log_piv[core_present].mean()) / (log_piv[core_present].std(ddof=1) + 1e-12)
    gd_rank = enter_core.gavish_donoho_effective_rank(X_std.to_numpy())
    eff_rank_val = unwrap_lifted(getattr(gd_rank, "effective_rank", getattr(gd_rank, "rank", None)))

    # Pairwise raw & OXPHOS-partial correlations for LINK-19 target pairs across 54 tissues
    target_pairs = [
        ("EIF5A", "ODC1"),
        ("DOHH", "ODC1"),
        ("DOHH", "NUP93"),
        ("EIF5A", "ORAI1"),
        ("DOHH", "ORAI1"),
        ("ORAI1", "SARM1"),
        ("EIF5A", "DOHH"),
        ("NUP93", "NUP153"),
    ]
    pair_results = {}
    for g1, g2 in target_pairs:
        if g1 in log_piv.columns and g2 in log_piv.columns:
            x, y, z = log_piv[g1].to_numpy(), log_piv[g2].to_numpy(), oxphos_load.to_numpy()
            r_raw, p_raw = stats.spearmanr(x, y)
            # residualize x and y on OXPHOS load
            bx = np.polyfit(z, x, 1)
            by = np.polyfit(z, y, 1)
            rx, ry = x - np.polyval(bx, z), y - np.polyval(by, z)
            r_part, p_part = stats.spearmanr(rx, ry)
            pair_results[f"{g1}__{g2}"] = {
                "n_tissues": int(len(x)),
                "spearman_raw": round(float(r_raw), 4),
                "p_raw": float(p_raw),
                "spearman_partial_oxphos": round(float(r_part), 4),
                "p_partial_oxphos": float(p_part),
                "survives_firewall": bool(abs(r_part) >= 0.15 and p_part < 0.05),
            }
        else:
            pair_results[f"{g1}__{g2}"] = "bot_MISS[GENE_NOT_IN_GTEX_V2]"

    # Tissue specificity tau & UBIQUITOUS_PERIPHERAL_RISK firewall (per 113CvAS)
    brain_tissues = [t for t in piv.index if t.startswith("Brain_")]
    periph_tissues = [t for t in piv.index if not t.startswith("Brain_")]
    firewall = {}
    for g in core_present:
        vals = piv[g].to_numpy()
        vmax = float(np.max(vals))
        tau = float(np.sum(1.0 - vals / (vmax + 1e-12)) / (len(vals) - 1)) if vmax > 0 else 0.0
        brain_med = float(piv.loc[brain_tissues, g].median())
        periph_med = float(piv.loc[periph_tissues, g].median())
        ratio = brain_med / (periph_med + 1e-6)
        firewall[g] = {
            "tau_specificity": round(tau, 4),
            "brain_median_tpm": round(brain_med, 3),
            "peripheral_median_tpm": round(periph_med, 3),
            "brain_to_peripheral_ratio": round(ratio, 3),
            "flag": "UBIQUITOUS_PERIPHERAL_RISK" if (tau < 0.45 and ratio < 1.2) else ("BRAIN_ENRICHED" if ratio >= 1.5 else "MODERATE_SHARED"),
        }

    # Live HPA JSON check for top 6 targets
    hpa_cache = CACHE / "hpa_conn01.json"
    if hpa_cache.exists():
        hpa_info = json.loads(hpa_cache.read_text())
    else:
        hpa_info = {}
        for g in ["ODC1", "DOHH", "EIF5A", "ORAI1", "NUP93", "SARM1"]:
            eid = sym_to_ens.get(g)
            if eid and not str(eid).startswith("bot_MISS"):
                try:
                    d = http_json(f"https://www.proteinatlas.org/{eid}.json", timeout=20)
                    hpa_info[g] = {
                        "rna_tissue_specificity": d.get("RNA tissue specificity"),
                        "rna_brain_regional_specificity": d.get("RNA brain regional specificity"),
                        "subcellular_main": d.get("Subcellular main location"),
                    }
                except Exception as e:
                    hpa_info[g] = f"bot_MISS[HPA_ERR:{type(e).__name__}]"
                time.sleep(0.15)
        hpa_cache.write_text(json.dumps(hpa_info, indent=2))

    n_surv = sum(1 for v in pair_results.values() if isinstance(v, dict) and v["survives_firewall"])
    verdict = "SUPPORTED" if n_surv >= 4 else ("PARTIALLY_SUPPORTED" if n_surv >= 2 else "REFUTED")
    out = {
        "study_id": "CONN01vC",
        "suite": "CONN01",
        "title": "54-Tissue GTEx v2 Expression & Covariance Firewall + HPA Subcellular Audit",
        "datasets": ["GTEx Portal API v2 (54 tissues)", "Human Protein Atlas JSON", "MitoCarta 3.0 OXPHOS"],
        "n_tissues": int(len(piv)),
        "n_genes_queried": int(piv.shape[1]),
        "enter_core_gavish_donoho_effective_rank": eff_rank_val,
        "link19_pairwise_firewall": pair_results,
        "tissue_specificity_firewall": firewall,
        "hpa_subcellular_audit": hpa_info,
        "n_pairs_surviving_firewall": n_surv,
        "verdict": verdict,
        "bot_miss_count": sum(1 for v in pair_results.values() if isinstance(v, str)),
    }
    write_strict_json(RES / "studies" / "CONN01vC.json", out)
    print(f"  CONN01vC DONE: {len(piv)} tissues, {n_surv}/{len(pair_results)} LINK-19 pairs survive OXPHOS firewall, eff_rank={eff_rank_val}, verdict={verdict}")
    return out, gtex_gids


# =====================================================================
# CONN01vD: GTEx v2 eQTL/sQTL + enter_coloc exact ABF + enter_mr Fieller
# =====================================================================
def run_vD(gtex_gids):
    print(">>> Running CONN01vD: Live GTEx v2 eQTL/sQTL + enter_coloc Exact ABF + enter_mr Fieller CI")
    tissues = ["Brain_Frontal_Cortex_BA9", "Brain_Substantia_nigra", "Whole_Blood", "Artery_Aorta", "Muscle_Skeletal"]
    eqtl_cache = CACHE / "gtex_v2_eqtl_sqtl_conn01.json"
    if eqtl_cache.exists():
        eqtl_data = json.loads(eqtl_cache.read_text())
    else:
        eqtl_data = {"eqtl": {}, "sqtl": {}}
        for g in ["ODC1", "DHPS", "DOHH", "EIF5A", "ORAI1", "STIM1", "NUP93", "NUP153", "SARM1"]:
            gid = gtex_gids.get(g)
            if not gid:
                continue
            eqtl_data["eqtl"][g] = {}
            eqtl_data["sqtl"][g] = {}
            for t in tissues:
                try:
                    u1 = f"https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId={urllib.parse.quote(gid)}&tissueSiteDetailId={t}&datasetId=gtex_v8&itemsPerPage=250"
                    eqtl_data["eqtl"][g][t] = http_json(u1, timeout=25).get("data", [])
                except Exception:
                    eqtl_data["eqtl"][g][t] = []
                try:
                    u2 = f"https://gtexportal.org/api/v2/association/singleTissueSqtl?gencodeId={urllib.parse.quote(gid)}&tissueSiteDetailId={t}&datasetId=gtex_v8&itemsPerPage=250"
                    eqtl_data["sqtl"][g][t] = http_json(u2, timeout=25).get("data", [])
                except Exception:
                    eqtl_data["sqtl"][g][t] = []
                time.sleep(0.08)
        eqtl_cache.write_text(json.dumps(eqtl_data))

    # Compute exact Wakefield log-ABF and cross-tissue Blood vs Brain_BA9 / Artery_Aorta colocalization via enter_coloc
    # plus Blood-to-Brain Wald Ratio + Fieller Confidence Set via enter_mr.classical.fieller_confidence_set
    coloc_rows = []
    fieller_rows = []
    bot_miss_loci = []

    def p_nes_to_logbf(nes, pval, W=0.04):
        p = max(min(float(pval), 1.0 - 1e-12), 1e-300)
        z = stats.norm.isf(p / 2.0) * (1.0 if nes >= 0 else -1.0)
        se = abs(nes) / (abs(z) + 1e-12) if abs(z) > 1e-9 else 1.0
        V = se * se
        r = W / (V + W)
        return 0.5 * (math.log(1.0 - r) + r * z * z), se

    for g, tmap in eqtl_data["eqtl"].items():
        n_eqtl_blood = len(tmap.get("Whole_Blood", []))
        n_eqtl_ba9 = len(tmap.get("Brain_Frontal_Cortex_BA9", []))
        n_eqtl_aorta = len(tmap.get("Artery_Aorta", []))
        n_sqtl_tot = sum(len(eqtl_data["sqtl"].get(g, {}).get(t, [])) for t in tissues)

        # Cross-tissue shared variants: Whole_Blood vs Brain_Frontal_Cortex_BA9 (or Artery_Aorta if BA9 empty)
        for target_t in ["Brain_Frontal_Cortex_BA9", "Artery_Aorta"]:
            b_rows = {r["variantId"]: r for r in tmap.get("Whole_Blood", []) if r.get("variantId") and r.get("pValue") is not None and r.get("nes") is not None}
            t_rows = {r["variantId"]: r for r in tmap.get(target_t, []) if r.get("variantId") and r.get("pValue") is not None and r.get("nes") is not None}
            shared = sorted(set(b_rows) & set(t_rows))
            if len(shared) >= 3:
                lbf1, lbf2 = [], []
                best_v = min(shared, key=lambda v: float(b_rows[v]["pValue"]))
                for v in shared:
                    lb1, _ = p_nes_to_logbf(b_rows[v]["nes"], b_rows[v]["pValue"])
                    lb2, _ = p_nes_to_logbf(t_rows[v]["nes"], t_rows[v]["pValue"])
                    lbf1.append(lb1)
                    lbf2.append(lb2)
                res_abf = enter_coloc.compute_exact_coloc_abf_cancellation_free(np.array(lbf1), np.array(lbf2))
                surf = enter_coloc.compute_prior_robustness_surface(np.array(lbf1), np.array(lbf2))
                pph4 = float(unwrap_lifted(res_abf.pp_h4))
                pph3 = float(unwrap_lifted(res_abf.pp_h3))
                # Fieller CI on lead shared variant
                _, se_b = p_nes_to_logbf(b_rows[best_v]["nes"], b_rows[best_v]["pValue"])
                _, se_t = p_nes_to_logbf(t_rows[best_v]["nes"], t_rows[best_v]["pValue"])
                gam = float(b_rows[best_v]["nes"])
                Gam = float(t_rows[best_v]["nes"])
                fci = enter_mr.classical.fieller_confidence_set(gamma=gam, se_gamma=se_b, Gamma=Gam, se_Gamma=se_t)
                wald_b = Gam / gam if abs(gam) > 1e-9 else float("nan")
                coloc_rows.append(
                    {
                        "gene": g,
                        "tissue_pair": f"Whole_Blood_vs_{target_t}",
                        "n_shared_eqtls": len(shared),
                        "pp_h3": round(pph3, 4),
                        "pp_h4": round(pph4, 4),
                        "prior_sensitive": bool(getattr(surf, "is_prior_sensitive", getattr(surf, "prior_sensitive", False))),
                        "n_sqtl_5tissues": n_sqtl_tot,
                    }
                )
                fieller_rows.append(
                    {
                        "gene": g,
                        "tissue_pair": f"Whole_Blood_to_{target_t}",
                        "lead_variant": best_v,
                        "beta_wald": round(wald_b, 4),
                        "fieller_kind": str(getattr(fci, "kind", getattr(fci, "shape", type(fci).__name__))),
                        "fieller_repr": str(fci)[:120],
                    }
                )
            else:
                bot_miss_loci.append(f"bot_MISS[GTEX_SHARED_EQTL_LT3:{g}:Whole_Blood_vs_{target_t}:n={len(shared)}]")

    # Also summarize eQTL / sQTL counts per gene across the 5 tissues
    count_summary = {}
    for g in ["ODC1", "DHPS", "DOHH", "EIF5A", "ORAI1", "STIM1", "NUP93", "NUP153", "SARM1"]:
        count_summary[g] = {
            "eqtl_counts": {t: len(eqtl_data["eqtl"].get(g, {}).get(t, [])) for t in tissues},
            "sqtl_counts": {t: len(eqtl_data["sqtl"].get(g, {}).get(t, [])) for t in tissues},
        }

    pd.DataFrame(coloc_rows).to_csv(RES / "tables" / "CONN01vD_coloc_abf.csv", index=False)
    n_h4_80 = sum(1 for r in coloc_rows if r["pp_h4"] >= 0.80)
    verdict = "SUPPORTED" if n_h4_80 >= 3 else ("PARTIALLY_SUPPORTED" if n_h4_80 >= 1 else "CONTEXT_DEPENDENT")
    out = {
        "study_id": "CONN01vD",
        "suite": "CONN01",
        "title": "Multi-Tissue cis-eQTL/sQTL Exact ABF Colocalization & Fieller MR Audit (GTEx v2)",
        "datasets": ["GTEx Portal API v2 (singleTissueEqtl & singleTissueSqtl across 5 tissues)"],
        "eqtl_sqtl_count_matrix": count_summary,
        "enter_coloc_exact_abf_results": coloc_rows,
        "enter_mr_fieller_results": fieller_rows,
        "n_pairs_pph4_ge_080": n_h4_80,
        "bot_miss_tokens": bot_miss_loci,
        "bot_miss_count": len(bot_miss_loci),
        "verdict": verdict,
    }
    write_strict_json(RES / "studies" / "CONN01vD.json", out)
    print(f"  CONN01vD DONE: {len(coloc_rows)} cross-tissue coloc pairs ({n_h4_80} PP.H4>=0.80), {len(bot_miss_loci)} bot_MISS, verdict={verdict}")
    return out


# =====================================================================
# CONN01vE: Human PD BA9 (GSE68719) + NYGC ALS Cortex (GSE124439)
#           enter_cell.donor_clustered_ols (CR2) & Kitagawa Decomposition
# =====================================================================
def parse_geo_series_matrix_meta(path: Path) -> pd.DataFrame:
    rows = {}
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_geo_accession"):
                rows["gsm"] = [x.strip('"') for x in line.strip().split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                rows["title"] = [x.strip('"') for x in line.strip().split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [x.strip('"') for x in line.strip().split("\t")[1:]]
                k = vals[0].split(":")[0].strip().lower().replace(" ", "_") if ":" in vals[0] else f"char_{len(rows)}"
                if k in rows:
                    k = f"{k}_{len(rows)}"
                rows[k] = [v.split(":", 1)[1].strip() if ":" in v else v for v in vals]
    return pd.DataFrame(rows)


def run_vE():
    print(">>> Running CONN01vE: Human PD BA9 (GSE68719) + NYGC ALS Cortex (GSE124439) CR2 & Composition Audit")
    # 1) GSE68719 PD BA9 DESeq2 normalized counts (C_* = Control, P_* = PD)
    pd_df = pd.read_csv(CACHE / "GSE68719_norm_counts.txt.gz", sep="\t")
    sym_col = "symbol" if "symbol" in pd_df.columns else pd_df.columns[1]
    sample_cols = [c for c in pd_df.columns if c.startswith("C_") or c.startswith("P_")]
    pd_df = pd_df.dropna(subset=[sym_col]).drop_duplicates(sym_col).set_index(sym_col)[sample_cols]
    pd_log = np.log2(pd_df.astype(float) + 1.0)
    y_pd = np.array([1.0 if c.startswith("P_") else 0.0 for c in sample_cols])

    # Cell-type marker proxies for composition adjustment
    marker_sets = {
        "Neuron": ["RBFOX3", "SNAP25", "SYT1", "SYN1", "SLC17A7"],
        "Astrocyte": ["GFAP", "AQP4", "ALDH1L1", "SLC1A2", "SLC1A3"],
        "Microglia": ["CX3CR1", "P2RY12", "TYROBP", "TREM2", "C1QA"],
        "Oligo": ["MBP", "MOG", "PLP1", "MAG", "CLDN11"],
    }

    def analyze_cohort(log_expr: pd.DataFrame, disease_vec: np.ndarray, donor_ids: list, cohort_name: str):
        # Compute z-scored module scores across samples
        z_expr = (log_expr.sub(log_expr.mean(axis=1), axis=0)).div(log_expr.std(axis=1, ddof=1) + 1e-12, axis=0)
        comp_cols = []
        for cname, mgs in marker_sets.items():
            pres = [g for g in mgs if g in z_expr.index]
            if pres:
                comp_cols.append(z_expr.loc[pres].mean(axis=0).to_numpy())
        comp_mat = np.column_stack(comp_cols) if comp_cols else np.zeros((len(disease_vec), 1))

        res_mods = {}
        for mname in ["M1_POLYAMINE", "M2_HYPUSINATION", "M3_SOCE_CA2", "M4_NUCLEAR_PORE", "M5_SARM1_NAD", "M6_CCT_NEGCTRL", "M8_CGR01_NMDA_AMPA"]:
            pres = [g for g in MODULES[mname] if g in z_expr.index]
            if len(pres) < 2:
                res_mods[mname] = "bot_MISS[INSUFFICIENT_GENES]"
                continue
            y_mod = z_expr.loc[pres].mean(axis=0).to_numpy()
            # Unadjusted CR2 OLS via enter_cell.donor_clustered_ols
            X_unadj = np.column_stack([np.ones(len(disease_vec)), disease_vec])
            ols_u = enter_cell.donor_clustered_ols(X_unadj, y_mod, donor_ids)
            b_u = float(ols_u.beta[1])
            p_u = float(ols_u.p_value[1])
            # Composition-adjusted CR2 OLS via enter_cell.donor_clustered_ols
            X_adj = np.column_stack([np.ones(len(disease_vec)), disease_vec, comp_mat])
            ols_a = enter_cell.donor_clustered_ols(X_adj, y_mod, donor_ids)
            b_a = float(ols_a.beta[1])
            p_a = float(ols_a.p_value[1])
            # Kitagawa-style compositional share: (b_unadj - b_adj) / b_unadj
            comp_share = float((b_u - b_a) / b_u) if abs(b_u) > 1e-6 else 0.0
            res_mods[mname] = {
                "n_genes": len(pres),
                "beta_unadj_CR2": round(b_u, 4),
                "p_unadj_CR2": float(p_u),
                "beta_comp_adj_CR2": round(b_a, 4),
                "p_comp_adj_CR2": float(p_a),
                "compositional_share": round(comp_share, 4),
                "composition_confounded": bool(abs(comp_share) > 0.60 and p_a >= 0.05),
            }
        return {
            "cohort": cohort_name,
            "n_samples": int(len(disease_vec)),
            "n_cases": int(np.sum(disease_vec == 1)),
            "n_controls": int(np.sum(disease_vec == 0)),
            "modules": res_mods,
        }

    pd_res = analyze_cohort(pd_log, y_pd, sample_cols, "GSE68719_PD_BA9_Cortex")

    # 2) GSE124439 NYGC ALS Frontal/Motor Cortex (176 samples)
    als_meta = parse_geo_series_matrix_meta(CACHE / "GSE124439_matrix.txt.gz")
    als_files = {p.name.split("_")[0]: p for p in (CACHE / "GSE124439").glob("*.txt.gz")}
    # Inspect disease column
    dcol = [c for c in als_meta.columns if "group" in c or "disease" in c or "subject" in c or "diagnosis" in c]
    als_counts = {}
    als_labels = []
    als_donors = []
    keep_genes = set(g for gs in list(MODULES.values()) + list(marker_sets.values()) for g in gs)
    for _, row in als_meta.iterrows():
        gsm = row["gsm"]
        if gsm not in als_files:
            continue
        # Determine ALS vs Control from metadata text
        full_txt = " ".join(str(v) for v in row.values).lower()
        if "als" in full_txt and "non-neurological" not in full_txt and "control" not in full_txt:
            lbl = 1.0
        elif "non-neurological" in full_txt or "control" in full_txt:
            lbl = 0.0
        else:
            continue
        # Extract donor ID from title or char
        donor = str(row.get("subject_id", row.get("individual", row.get("title", gsm))))
        df_s = pd.read_csv(als_files[gsm], sep="\t", header=None, names=["gene", "cnt"], comment="#")
        df_s["cnt"] = pd.to_numeric(df_s["cnt"], errors="coerce")
        df_s = df_s.dropna(subset=["cnt"])
        tot = float(df_s["cnt"].sum())
        if tot <= 0:
            continue
        sub_s = df_s[df_s["gene"].isin(keep_genes)].set_index("gene")["cnt"]
        als_counts[gsm] = np.log2((sub_s / tot) * 1e6 + 1.0)
        als_labels.append(lbl)
        als_donors.append(donor)

    als_log = pd.DataFrame(als_counts).fillna(0.0)
    als_res = analyze_cohort(als_log, np.array(als_labels), als_donors, "GSE124439_NYGC_ALS_Cortex")

    # Cross-cohort summary
    n_intrinsic = 0
    for c_res in [pd_res, als_res]:
        for m in ["M1_POLYAMINE", "M2_HYPUSINATION", "M3_SOCE_CA2", "M4_NUCLEAR_PORE", "M5_SARM1_NAD"]:
            mv = c_res["modules"].get(m, {})
            if isinstance(mv, dict) and mv.get("p_comp_adj_CR2", 1.0) < 0.05:
                n_intrinsic += 1

    verdict = "SUPPORTED" if n_intrinsic >= 3 else ("PARTIALLY_SUPPORTED" if n_intrinsic >= 1 else "CONTEXT_DEPENDENT")
    out = {
        "study_id": "CONN01vE",
        "suite": "CONN01",
        "title": "Human PD BA9 (GSE68719) & NYGC ALS Cortex (GSE124439) Donor-Clustered CR2 & Composition Audit",
        "datasets": ["GSE68719 (PD BA9, N=73)", "GSE124439 (NYGC ALS Cortex)"],
        "pd_ba9": pd_res,
        "als_nygc": als_res,
        "n_intrinsic_module_hits_p05": n_intrinsic,
        "verdict": verdict,
        "bot_miss_count": 0,
    }
    write_strict_json(RES / "studies" / "CONN01vE.json", out)
    print(f"  CONN01vE DONE: PD N={pd_res['n_samples']}, ALS N={als_res['n_samples']}, intrinsic CR2 hits={n_intrinsic}, verdict={verdict}")
    return out


if __name__ == "__main__":
    vC, gtex_gids = run_vC()
    vD = run_vD(gtex_gids)
    vE = run_vE()
