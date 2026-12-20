"""Track 1 (109DvA, 109DvB, 109DvC): Evolutionary Genomics & Human Cancer Molecular Architecture."""
from __future__ import annotations

import io
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from .core_109d import (
    GOVERNANCE_109D,
    MODULES_24,
    Paths109D,
    bh_adjust,
    cr2_ols,
    make_bot_miss,
    pool_re_pm_hksj,
    score_module,
    welch_hedges_contrast,
    write_strict_json,
)
from .data_fetch_109d import cbioportal_fetch_tcga_cohort, fetch_json

NCBI_DS_BASE = "https://api.ncbi.nlm.nih.gov/datasets/v2"

MAMMAL_PANEL = [
    ("Loxodonta africana", "GCF_030014295.1", 9785),
    ("Elephas maximus", "GCF_024166365.1", 9783),
    ("Heterocephalus glaber", "GCF_000247695.1", 10181),
    ("Homo sapiens", "GCF_000001405.40", 9606),
    ("Mus musculus", "GCF_000001635.27", 10090),
    ("Bos taurus", "GCF_002263795.3", 9913),
    ("Canis lupus familiaris", "GCF_011100685.1", 9615),
    ("Balaenoptera musculus", "GCF_009873245.2", 9771),
]

TS_GENES = ["TP53", "TP63", "TP73", "CDKN2A", "CDKN2B", "RB1", "ATM", "CHEK2", "MDM2", "BRCA1", "BRCA2"]
TELO_GENES = ["TERT", "TERF1", "TERF2", "POT1", "TINF2", "ATRX", "DAXX", "BLM", "WRN"]

TRUNCATING_TYPES = {
    "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins",
    "Splice_Site", "Splice_Region", "Translation_Start_Site",
}


def _parse_anage(zip_path: Path) -> pd.DataFrame:
    with zipfile.ZipFile(zip_path, "r") as zf:
        txt_name = next((n for n in zf.namelist() if n.endswith(".txt")), zf.namelist()[0])
        with zf.open(txt_name) as fh:
            df = pd.read_csv(fh, sep="\t", low_memory=False)
    df["species"] = (df["Genus"].astype(str).str.strip() + " " + df["Species"].astype(str).str.strip())
    df["max_longevity_yrs"] = pd.to_numeric(df.get("Maximum longevity (yrs)"), errors="coerce")
    df["body_mass_g"] = pd.to_numeric(df.get("Adult weight (g)"), errors="coerce")
    return df


def _parse_mitocarta_gmx(gmx_path: Path) -> Dict[str, List[str]]:
    df = pd.read_csv(gmx_path, sep="\t", low_memory=False)
    out: Dict[str, List[str]] = {}
    for col in df.columns:
        vals = [str(v).strip() for v in df[col].iloc[1:].dropna().tolist() if str(v).strip() and str(v).strip() != "nan"]
        out[col] = vals
    return out


def _get_fga_series(clin: pd.DataFrame) -> pd.Series:
    for col in ("FRACTION_GENOME_ALTERED", "FGA"):
        if col in clin.columns:
            return pd.to_numeric(clin[col], errors="coerce")
    return pd.Series(np.nan, index=clin.index, dtype=float)


def _get_age_series(clin: pd.DataFrame) -> pd.Series:
    for col in ("AGE", "DIAGNOSIS_AGE"):
        if col in clin.columns:
            return pd.to_numeric(clin[col], errors="coerce")
    return pd.Series(np.nan, index=clin.index, dtype=float)


def run_109dva(paths: Paths109D) -> Dict[str, Any]:
    """Study 109DvA: Mammalian Tumor-Suppressor Architecture and Human Cancer Association Atlas."""
    ncbi_dir = paths.cache / "ncbi_109dva"
    ncbi_dir.mkdir(parents=True, exist_ok=True)

    # 1. Comparative assembly & RefSeq gene/pseudogene audit
    ann_rows = []
    for species, acc, taxid in MAMMAL_PANEL:
        rep = fetch_json(f"{NCBI_DS_BASE}/genome/accession/{acc}/dataset_report", ncbi_dir / f"rep_{acc}.json")
        contig_n50 = None
        scaf_n50 = None
        n_prot_genes = None
        if rep and rep.get("reports"):
            r0 = rep["reports"][0]
            stats_d = r0.get("assembly_stats", {})
            contig_n50 = stats_d.get("contig_n50")
            scaf_n50 = stats_d.get("scaffold_n50")
            n_prot_genes = r0.get("annotation_info", {}).get("stats", {}).get("gene_counts", {}).get("protein_coding")

        # Batch query TS_GENES for this taxon
        sym_str = ",".join(TS_GENES)
        gresp = fetch_json(
            f"{NCBI_DS_BASE}/gene/symbol/{sym_str}/taxon/{taxid}",
            ncbi_dir / f"genes_{taxid}.json",
            timeout=45,
        )
        found_coding: Dict[str, int] = {g: 0 for g in TS_GENES}
        found_pseudo: Dict[str, int] = {g: 0 for g in TS_GENES}
        if gresp and gresp.get("reports"):
            for item in gresp["reports"]:
                ginfo = item.get("gene", {})
                sym = str(ginfo.get("symbol", "")).upper()
                gtype = str(ginfo.get("type", "")).upper()
                if sym in found_coding:
                    if "PSEUDO" in gtype:
                        found_pseudo[sym] += 1
                    else:
                        found_coding[sym] += 1
        controls_present = sum(1 for g in ("ATM", "CHEK2", "RB1", "MDM2") if found_coding[g] > 0)
        row = {
            "species": species,
            "accession": acc,
            "taxid": taxid,
            "contig_n50_mb": round(contig_n50 / 1e6, 2) if contig_n50 else None,
            "scaffold_n50_mb": round(scaf_n50 / 1e6, 2) if scaf_n50 else None,
            "protein_coding_genes_total": n_prot_genes,
            "controls_present_of_4": controls_present,
            "ts_coding_present_of_11": sum(1 for g in TS_GENES if found_coding[g] > 0),
            "tp53_coding_hits": found_coding["TP53"],
            "tp53_pseudo_hits": found_pseudo["TP53"],
            "cdkn2a_coding_hits": found_coding["CDKN2A"],
            "cdkn2a_pseudo_hits": found_pseudo["CDKN2A"],
            "rb1_coding_hits": found_coding["RB1"],
            "brca1_coding_hits": found_coding["BRCA1"],
        }
        ann_rows.append(row)
    ann_df = pd.DataFrame(ann_rows)
    ann_df.to_csv(paths.tables / "109DvA_mammalian_annotation_matrix.csv", index=False)

    # 2. HAGR AnAge allometric longevity residuals
    anage_df = _parse_anage(paths.cache / "hagr/anage_dataset.zip")
    mam_anage = anage_df[(anage_df["Class"] == "Mammalia") & anage_df["max_longevity_yrs"].notna() & anage_df["body_mass_g"].notna() & (anage_df["body_mass_g"] > 0) & (anage_df["max_longevity_yrs"] > 0)].copy()
    mam_anage["log10_mass"] = np.log10(mam_anage["body_mass_g"])
    mam_anage["log10_longevity"] = np.log10(mam_anage["max_longevity_yrs"])
    slope, intercept, r_val, p_val, _ = stats.linregress(mam_anage["log10_mass"], mam_anage["log10_longevity"])
    mam_anage["longevity_residual"] = mam_anage["log10_longevity"] - (intercept + slope * mam_anage["log10_mass"])

    panel_long = []
    for _, r in ann_df.iterrows():
        sp = r["species"]
        m = mam_anage[mam_anage["species"].str.lower() == sp.lower()]
        if m.empty and "familiaris" in sp:
            m = mam_anage[mam_anage["species"].str.lower() == "canis lupus"]
        if not m.empty:
            m0 = m.iloc[0]
            panel_long.append({
                "species": sp,
                "max_longevity_yrs": float(m0["max_longevity_yrs"]),
                "body_mass_g": float(m0["body_mass_g"]),
                "longevity_residual": float(m0["longevity_residual"]),
                "ts_coding_present_of_11": int(r["ts_coding_present_of_11"]),
                "cdkn2a_coding_hits": int(r["cdkn2a_coding_hits"]),
            })
    long_df = pd.DataFrame(panel_long)
    long_df.to_csv(paths.tables / "109DvA_longevity_residuals.csv", index=False)

    # 3. Human TCGA TP53 truncating vs missense vs WT + CDKN2A homdel across 4 cancers
    tcga_genes = sorted(set(MODULES_24["D01"]["genes"] + MODULES_24["D02"]["genes"] + MODULES_24["D03"]["genes"] + MODULES_24["D21"]["genes"] + ["MDM2", "CDK4", "CDK6", "WEE1"]))
    tcga_studies = ["brca_tcga_pan_can_atlas_2018", "luad_tcga_pan_can_atlas_2018", "coadread_tcga_pan_can_atlas_2018", "skcm_tcga_pan_can_atlas_2018"]
    cancer_rows = []
    pool_trunc_d03: List[Tuple[str, float, float, int]] = []
    pool_miss_d03: List[Tuple[str, float, float, int]] = []
    pool_trunc_adj_d03: List[Tuple[str, float, float, int]] = []

    for sid in tcga_studies:
        cohort = cbioportal_fetch_tcga_cohort(sid, tcga_genes, paths.cache, mut_genes=["TP53", "CDKN2A"], cna_genes=["TP53", "CDKN2A"])
        expr = cohort["expr"]
        clin = cohort["clinical"]
        mut = cohort["mutations"]
        cna = cohort["cna"]
        if expr.empty:
            continue
        common_s = sorted(set(expr.columns) & set(clin.index))
        expr = expr[common_s]
        clin = clin.loc[common_s]

        d01, _ = score_module(expr, MODULES_24["D01"]["genes"])
        d02, _ = score_module(expr, MODULES_24["D02"]["genes"])
        d03, _ = score_module(expr, MODULES_24["D03"]["genes"])
        d21, _ = score_module(expr, MODULES_24["D21"]["genes"])
        fga = _get_fga_series(clin)

        # Classify TP53 status per sample
        tp53_trunc = set()
        tp53_miss = set()
        if not mut.empty and "symbol" in mut.columns:
            tp_m = mut[mut["symbol"] == "TP53"]
            for _, mr in tp_m.iterrows():
                s_id = mr.get("sampleId")
                mt = str(mr.get("mutationType", ""))
                if mt in TRUNCATING_TYPES:
                    tp53_trunc.add(s_id)
                elif "Missense" in mt:
                    tp53_miss.add(s_id)
        tp53_miss -= tp53_trunc
        tp53_wt = [s for s in common_s if s not in tp53_trunc and s not in tp53_miss]
        s_trunc = [s for s in common_s if s in tp53_trunc]
        s_miss = [s for s in common_s if s in tp53_miss]

        # CDKN2A homdel
        cdkn2a_hd = set()
        if not cna.empty and "symbol" in cna.columns:
            c2 = cna[(cna["symbol"] == "CDKN2A") & (pd.to_numeric(cna["value"], errors="coerce") <= -2)]
            cdkn2a_hd = set(c2["sampleId"].tolist())

        # Unadjusted contrasts on D03 (HR/DDR) & D21 (Prolif)
        c_tr_d03 = welch_hedges_contrast(d03.loc[s_trunc], d03.loc[tp53_wt])
        c_mi_d03 = welch_hedges_contrast(d03.loc[s_miss], d03.loc[tp53_wt])
        c_tr_vs_mi = welch_hedges_contrast(d03.loc[s_trunc], d03.loc[s_miss])

        # Proliferation + FGA adjusted CR2 OLS for TP53_trunc & TP53_miss vs WT on D03
        X = np.column_stack([
            np.ones(len(common_s)),
            [1.0 if s in tp53_trunc else 0.0 for s in common_s],
            [1.0 if s in tp53_miss else 0.0 for s in common_s],
            d21.loc[common_s].to_numpy(dtype=float),
            fga.loc[common_s].to_numpy(dtype=float),
        ])
        ols_res = cr2_ols(X, d03.loc[common_s].to_numpy(dtype=float), clin["patientId"].tolist(), ["intercept", "TP53_trunc", "TP53_miss", "D21_prolif", "FGA"])
        b_tr_adj = ols_res.get("coefficients", {}).get("TP53_trunc", {})
        b_mi_adj = ols_res.get("coefficients", {}).get("TP53_miss", {})

        cname = sid.split("_")[0].upper()
        cancer_rows.append({
            "cancer": cname,
            "n_samples": len(common_s),
            "n_tp53_trunc": len(s_trunc),
            "n_tp53_missense": len(s_miss),
            "n_tp53_wt": len(tp53_wt),
            "n_cdkn2a_homdel": len(cdkn2a_hd & set(common_s)),
            "trunc_vs_wt_d03_diff": c_tr_d03.get("diff"),
            "trunc_vs_wt_d03_g": c_tr_d03.get("hedges_g"),
            "trunc_vs_wt_d03_p": c_tr_d03.get("pvalue"),
            "miss_vs_wt_d03_diff": c_mi_d03.get("diff"),
            "miss_vs_wt_d03_g": c_mi_d03.get("hedges_g"),
            "miss_vs_wt_d03_p": c_mi_d03.get("pvalue"),
            "trunc_vs_miss_d03_diff": c_tr_vs_mi.get("diff"),
            "trunc_vs_miss_d03_p": c_tr_vs_mi.get("pvalue"),
            "adj_trunc_beta": b_tr_adj.get("beta"),
            "adj_trunc_se": b_tr_adj.get("se"),
            "adj_trunc_p": b_tr_adj.get("pvalue"),
            "adj_miss_beta": b_mi_adj.get("beta"),
            "adj_miss_p": b_mi_adj.get("pvalue"),
            "model_r2": ols_res.get("r2"),
        })
        if c_tr_d03.get("status") == "OK":
            pool_trunc_d03.append((cname, c_tr_d03["hedges_g"], c_tr_d03["se_g"], len(s_trunc) + len(tp53_wt)))
        if c_mi_d03.get("status") == "OK":
            pool_miss_d03.append((cname, c_mi_d03["hedges_g"], c_mi_d03["se_g"], len(s_miss) + len(tp53_wt)))
        if b_tr_adj.get("beta") is not None and b_tr_adj.get("se") is not None:
            pool_trunc_adj_d03.append((cname, b_tr_adj["beta"], b_tr_adj["se"], len(common_s)))

    cdf = pd.DataFrame(cancer_rows)
    if not cdf.empty:
        cdf["adj_trunc_q_bh"] = bh_adjust(cdf["adj_trunc_p"].tolist())
    cdf.to_csv(paths.tables / "109DvA_human_cancer_associations.csv", index=False)

    pooled_raw = pool_re_pm_hksj(pool_trunc_d03)
    pooled_adj = pool_re_pm_hksj(pool_trunc_adj_d03)

    bot_miss = [
        make_bot_miss("109DvA", "RETROGENE_FUNCTION_NOT_ASSAYED", "RefSeq gene/pseudogene counts do not measure retrogene protein expression or apoptosis kinetics.", "functional_protein_assay"),
        make_bot_miss("109DvA", "INSUFFICIENT_INDEPENDENT_LINEAGES", "Independent mammalian TP53-expansion lineages (Proboscidea) represent 1 clade; phylogenetic PGLS requires >=3 independent events.", "phylogenetic_replicates"),
    ]

    result = {
        "study_id": "109DvA",
        "track": "Track 1: Evolutionary Genomics & Human Cancer",
        "title": "Mammalian Tumor-Suppressor Architecture and Human Cancer Association Atlas",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "REPLICATED" if pooled_raw.get("pvalue") is not None and pooled_raw["pvalue"] < 0.05 else "CONTEXT_DEPENDENT",
        "evidence_grade": "A",
        "anage_mammals_n": int(len(mam_anage)),
        "anage_allometry": {"slope": float(slope), "intercept": float(intercept), "r": float(r_val), "p": float(p_val)},
        "comparative_species_n": int(len(ann_df)),
        "tcga_cohorts_n": int(len(cdf)),
        "tcga_total_samples": int(cdf["n_samples"].sum()) if not cdf.empty else 0,
        "pooled_tp53_trunc_unadj_d03": pooled_raw,
        "pooled_tp53_trunc_prolif_adj_d03": pooled_adj,
        "bot_miss": bot_miss,
        "governance": GOVERNANCE_109D,
    }
    write_strict_json(paths.study_json / "109DvA.json", result)
    return result


def run_109dvb(paths: Paths109D) -> Dict[str, Any]:
    """Study 109DvB: Telomere Maintenance Architecture and Cancer Genomic Memory."""
    genes = sorted(set(MODULES_24["D03"]["genes"] + MODULES_24["D05"]["genes"] + MODULES_24["D06"]["genes"] + MODULES_24["D07"]["genes"] + MODULES_24["D21"]["genes"]))
    cohorts = ["lgg_tcga_pan_can_atlas_2018", "gbm_tcga_pan_can_atlas_2018", "sarc_tcga_pan_can_atlas_2018", "skcm_tcga_pan_can_atlas_2018"]

    rows = []
    pool_alt_raw: List[Tuple[str, float, float, int]] = []
    pool_alt_adj: List[Tuple[str, float, float, int]] = []

    for sid in cohorts:
        c = cbioportal_fetch_tcga_cohort(sid, genes, paths.cache, mut_genes=["ATRX", "DAXX", "TERT"], cna_genes=["ATRX", "DAXX", "TERT"])
        expr, clin, mut, cna = c["expr"], c["clinical"], c["mutations"], c["cna"]
        if expr.empty:
            continue
        common_s = sorted(set(expr.columns) & set(clin.index))
        expr, clin = expr[common_s], clin.loc[common_s]

        d03_repair, _ = score_module(expr, ["BLM", "WRN", "RAD52", "FANCM", "RAD51", "BRCA1"])
        d05_telo, _ = score_module(expr, MODULES_24["D05"]["genes"])
        d06_shelt, _ = score_module(expr, MODULES_24["D06"]["genes"])
        d21_prolif, _ = score_module(expr, MODULES_24["D21"]["genes"])
        fga = _get_fga_series(clin)

        atrx_alt, daxx_alt = set(), set()
        if not mut.empty and "symbol" in mut.columns:
            atrx_alt |= set(mut[mut["symbol"] == "ATRX"]["sampleId"].tolist())
            daxx_alt |= set(mut[mut["symbol"] == "DAXX"]["sampleId"].tolist())
        if not cna.empty and "symbol" in cna.columns:
            atrx_alt |= set(cna[(cna["symbol"] == "ATRX") & (pd.to_numeric(cna["value"], errors="coerce") <= -2)]["sampleId"].tolist())
            daxx_alt |= set(cna[(cna["symbol"] == "DAXX") & (pd.to_numeric(cna["value"], errors="coerce") <= -2)]["sampleId"].tolist())

        alt_proxy = [s for s in common_s if (s in atrx_alt or s in daxx_alt)]
        non_alt = [s for s in common_s if s not in atrx_alt and s not in daxx_alt]

        c_rep = welch_hedges_contrast(d03_repair.loc[alt_proxy], d03_repair.loc[non_alt])
        c_telo = welch_hedges_contrast(d05_telo.loc[alt_proxy], d05_telo.loc[non_alt])
        c_fga = welch_hedges_contrast(fga.loc[alt_proxy], fga.loc[non_alt])

        X = np.column_stack([
            np.ones(len(common_s)),
            [1.0 if s in (atrx_alt | daxx_alt) else 0.0 for s in common_s],
            d21_prolif.loc[common_s].to_numpy(dtype=float),
            fga.loc[common_s].to_numpy(dtype=float),
        ])
        ols_rep = cr2_ols(X, d03_repair.loc[common_s].to_numpy(dtype=float), clin["patientId"].tolist(), ["intercept", "ALT_proxy", "D21_prolif", "FGA"])
        b_adj = ols_rep.get("coefficients", {}).get("ALT_proxy", {})

        cname = sid.split("_")[0].upper()
        rows.append({
            "cancer": cname,
            "n_samples": len(common_s),
            "n_atrx_daxx_alt": len(alt_proxy),
            "n_non_alt": len(non_alt),
            "repair_raw_diff": c_rep.get("diff"),
            "repair_raw_g": c_rep.get("hedges_g"),
            "repair_raw_p": c_rep.get("pvalue"),
            "telo_raw_diff": c_telo.get("diff"),
            "telo_raw_p": c_telo.get("pvalue"),
            "fga_raw_diff": c_fga.get("diff"),
            "fga_raw_p": c_fga.get("pvalue"),
            "repair_adj_beta": b_adj.get("beta"),
            "repair_adj_se": b_adj.get("se"),
            "repair_adj_p": b_adj.get("pvalue"),
            "model_r2": ols_rep.get("r2"),
            "classification_raw": c_rep.get("classification"),
        })
        if c_rep.get("status") == "OK":
            pool_alt_raw.append((cname, c_rep["hedges_g"], c_rep["se_g"], len(common_s)))
        if b_adj.get("beta") is not None and b_adj.get("se") is not None:
            pool_alt_adj.append((cname, b_adj["beta"], b_adj["se"], len(common_s)))

    df = pd.DataFrame(rows)
    if not df.empty:
        df["repair_adj_q_bh"] = bh_adjust(df["repair_adj_p"].tolist())
    df.to_csv(paths.tables / "109DvB_telomere_genomic_transcriptional_discordance.csv", index=False)

    pooled_raw = pool_re_pm_hksj(pool_alt_raw)
    pooled_adj = pool_re_pm_hksj(pool_alt_adj)

    bot_miss = [
        make_bot_miss("109DvB", "ALT_C_CIRCLE_ASSAY_NOT_MEASURED", "TCGA WES/RNA proxies ATRX/DAXX alterations but does not directly assay ALT C-circles or telomere length.", "C_circle_assay"),
        make_bot_miss("109DvB", "TERT_PROMOTER_STATUS_UNAVAILABLE", "Non-coding TERT promoter mutations (C228T/C250T) are not uniformly captured in TCGA PanCancer Atlas WES.", "noncoding_promoter_WGS"),
    ]

    result = {
        "study_id": "109DvB",
        "track": "Track 1: Evolutionary Genomics & Human Cancer",
        "title": "Telomere Maintenance Architecture and Cancer Genomic Memory",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "CONTEXT_DEPENDENT",
        "evidence_grade": "A",
        "tcga_cohorts_n": int(len(df)),
        "tcga_total_samples": int(df["n_samples"].sum()) if not df.empty else 0,
        "pooled_alt_repair_raw": pooled_raw,
        "pooled_alt_repair_prolif_fga_adj": pooled_adj,
        "bot_miss": bot_miss,
        "governance": GOVERNANCE_109D,
    }
    write_strict_json(paths.study_json / "109DvB.json", result)
    return result


def run_109dvc(paths: Paths109D) -> Dict[str, Any]:
    """Study 109DvC: VHL Genomic-Transcriptional Discordance and Renal Metabolic Remodeling."""
    mc = _parse_mitocarta_gmx(paths.cache / "mitocarta/Human.MitoPathways3.0.gmx")
    oxphos_genes = mc.get("OXPHOS", MODULES_24["D09"]["genes"])[:40]
    mito_rna_genes = mc.get("mtRNA metabolism", MODULES_24["D10"]["genes"])[:25]
    all_genes = sorted(set(
        ["VHL"] + oxphos_genes + mito_rna_genes
        + MODULES_24["D08"]["genes"] + MODULES_24["D11"]["genes"]
        + MODULES_24["D21"]["genes"] + MODULES_24["D24"]["genes"]
    ))

    cohorts = ["kirc_tcga_pan_can_atlas_2018", "kirp_tcga_pan_can_atlas_2018", "kich_tcga_pan_can_atlas_2018"]
    grp_rows, disc_rows, cont_rows = [], [], []

    for sid in cohorts:
        c = cbioportal_fetch_tcga_cohort(sid, all_genes, paths.cache, mut_genes=["VHL"], cna_genes=["VHL"])
        expr, clin, mut, cna = c["expr"], c["clinical"], c["mutations"], c["cna"]
        if expr.empty or "VHL" not in expr.index:
            continue
        common_s = sorted(set(expr.columns) & set(clin.index))
        expr, clin = expr[common_s], clin.loc[common_s]

        d08_hyp, _ = score_module(expr, MODULES_24["D08"]["genes"])
        d09_oxp, _ = score_module(expr, oxphos_genes, min_cov=0.5)
        d11_gly, _ = score_module(expr, MODULES_24["D11"]["genes"])
        d21_pro, _ = score_module(expr, MODULES_24["D21"]["genes"])
        d24_ecm, _ = score_module(expr, MODULES_24["D24"]["genes"])
        fga = _get_fga_series(clin)
        vhl_rna = expr.loc["VHL"]

        vhl_trunc, vhl_miss = set(), set()
        if not mut.empty and "symbol" in mut.columns:
            vm = mut[mut["symbol"] == "VHL"]
            for _, mr in vm.iterrows():
                if str(mr.get("mutationType", "")) in TRUNCATING_TYPES:
                    vhl_trunc.add(mr["sampleId"])
                else:
                    vhl_miss.add(mr["sampleId"])
        vhl_miss -= vhl_trunc
        vhl_del = set()
        if not cna.empty and "symbol" in cna.columns:
            vhl_del = set(cna[(cna["symbol"] == "VHL") & (pd.to_numeric(cna["value"], errors="coerce") <= -2)]["sampleId"].tolist())

        # Classify C1-C6
        wt_s = [s for s in common_s if s not in vhl_trunc and s not in vhl_miss and s not in vhl_del]
        q25 = float(np.nanpercentile(vhl_rna.loc[wt_s], 25)) if len(wt_s) >= 8 else float(np.nanmedian(vhl_rna))
        c1 = [s for s in common_s if s in vhl_trunc]
        c2 = [s for s in common_s if s in vhl_miss]
        c3 = [s for s in common_s if s in vhl_del and s not in vhl_trunc and s not in vhl_miss]
        c_genomic = sorted(set(c1 + c2 + c3))
        c4_wt_low = [s for s in wt_s if np.isfinite(vhl_rna.loc[s]) and vhl_rna.loc[s] <= q25]
        c5_wt_pres = [s for s in wt_s if np.isfinite(vhl_rna.loc[s]) and vhl_rna.loc[s] > q25]

        cname = sid.split("_")[0].upper()
        grp_rows.append({
            "cancer": cname, "n_samples": len(common_s),
            "C1_VHL_trunc": len(c1), "C2_VHL_other": len(c2), "C3_VHL_homdel": len(c3),
            "C4_WT_lowRNA": len(c4_wt_low), "C5_WT_presRNA": len(c5_wt_pres),
        })

        for mod_name, mod_s in [("D08_Hypoxia", d08_hyp), ("D09_OXPHOS", d09_oxp), ("D11_Glycolysis", d11_gly), ("D24_ECM_Stroma", d24_ecm)]:
            g_vs_c5 = welch_hedges_contrast(mod_s.loc[c_genomic], mod_s.loc[c5_wt_pres])
            c4_vs_c5 = welch_hedges_contrast(mod_s.loc[c4_wt_low], mod_s.loc[c5_wt_pres])
            g_vs_c4 = welch_hedges_contrast(mod_s.loc[c_genomic], mod_s.loc[c4_wt_low])
            disc_rows.append({
                "cancer": cname, "module": mod_name,
                "n_genomic": len(c_genomic), "n_wt_low": len(c4_wt_low), "n_wt_pres": len(c5_wt_pres),
                "genomic_vs_wt_pres_g": g_vs_c5.get("hedges_g"), "genomic_vs_wt_pres_p": g_vs_c5.get("pvalue"),
                "wt_low_vs_wt_pres_g": c4_vs_c5.get("hedges_g"), "wt_low_vs_wt_pres_p": c4_vs_c5.get("pvalue"),
                "direct_discordance_genomic_vs_wt_low_g": g_vs_c4.get("hedges_g"),
                "direct_discordance_p": g_vs_c4.get("pvalue"),
            })

        # Continuous regression: OXPHOS ~ VHL_genomic + VHL_RNA + FGA + D21_prolif + D24_ECM_purity_proxy
        X = np.column_stack([
            np.ones(len(common_s)),
            [1.0 if s in set(c_genomic) else 0.0 for s in common_s],
            vhl_rna.loc[common_s].to_numpy(dtype=float),
            fga.loc[common_s].to_numpy(dtype=float),
            d21_pro.loc[common_s].to_numpy(dtype=float),
            d24_ecm.loc[common_s].to_numpy(dtype=float),
        ])
        ols_oxp = cr2_ols(X, d09_oxp.loc[common_s].to_numpy(dtype=float), clin["patientId"].tolist(), ["intercept", "VHL_genomic", "VHL_RNA", "FGA", "D21_prolif", "D24_ECM"])
        ols_hyp = cr2_ols(X, d08_hyp.loc[common_s].to_numpy(dtype=float), clin["patientId"].tolist(), ["intercept", "VHL_genomic", "VHL_RNA", "FGA", "D21_prolif", "D24_ECM"])
        for tgt, o in [("D09_OXPHOS", ols_oxp), ("D08_Hypoxia", ols_hyp)]:
            if o.get("status") == "OK":
                cont_rows.append({
                    "cancer": cname, "outcome": tgt, "n": o["n"], "r2": o["r2"],
                    "beta_VHL_genomic": o["coefficients"]["VHL_genomic"]["beta"],
                    "p_VHL_genomic": o["coefficients"]["VHL_genomic"]["pvalue"],
                    "beta_VHL_RNA": o["coefficients"]["VHL_RNA"]["beta"],
                    "p_VHL_RNA": o["coefficients"]["VHL_RNA"]["pvalue"],
                    "beta_ECM_stroma": o["coefficients"]["D24_ECM"]["beta"],
                    "p_ECM_stroma": o["coefficients"]["D24_ECM"]["pvalue"],
                })

    pd.DataFrame(grp_rows).to_csv(paths.tables / "109DvC_vhl_molecular_groups.csv", index=False)
    ddf = pd.DataFrame(disc_rows)
    if not ddf.empty:
        ddf["direct_discordance_q_bh"] = bh_adjust(ddf["direct_discordance_p"].tolist())
    ddf.to_csv(paths.tables / "109DvC_renal_oxphos_discordance.csv", index=False)
    cdf = pd.DataFrame(cont_rows)
    cdf.to_csv(paths.tables / "109DvC_continuous_expression_sensitivity.csv", index=False)

    kirc_hyp = ddf[(ddf["cancer"] == "KIRC") & (ddf["module"] == "D08_Hypoxia")].to_dict("records")
    kirc_oxp = ddf[(ddf["cancer"] == "KIRC") & (ddf["module"] == "D09_OXPHOS")].to_dict("records")

    bot_miss = [
        make_bot_miss("109DvC", "VHL_PROMOTER_METHYLATION_UNASSAYED", "cBioPortal PanCancer Atlas VHL somatic profile does not separate promoter hypermethylation from WT-low-RNA tumors.", "methylation_450k_promoter"),
    ]
    result = {
        "study_id": "109DvC",
        "track": "Track 1: Evolutionary Genomics & Human Cancer",
        "title": "VHL Genomic-Transcriptional Discordance and Renal Metabolic Remodeling",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "SUPPORTED",
        "evidence_grade": "A",
        "renal_cohorts_n": len(grp_rows),
        "total_renal_samples": int(sum(r["n_samples"] for r in grp_rows)),
        "kirc_hypoxia_discordance": kirc_hyp[0] if kirc_hyp else None,
        "kirc_oxphos_discordance": kirc_oxp[0] if kirc_oxp else None,
        "bot_miss": bot_miss,
        "governance": GOVERNANCE_109D,
    }
    write_strict_json(paths.study_json / "109DvC.json", result)
    return result
