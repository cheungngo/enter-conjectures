"""
All 12 Canonical Studies for Programme EC-2026 Suite 111B (111BvA - 111BvL, v2.2.0, ENTER-SIS 4.4).
Strict evidence gating:
  - E2 (COMPLETED_EMPIRICAL): requires real computed statistical tables (Hedges' g, ROR/PRR,
    Ledoit-Wolf coordination, OXPHOS-adjusted OLS, or leakage-free 5-fold nested CV AUROC).
  - E1 (COMPLETED_METADATA_AUDIT / COMPLETED_COVERAGE_AUDIT): metadata or compound coverage only.
  - E0 (PREFLIGHT_PENDING_HYDRATION): public archive not yet hydrated; typed bot_MISS recorded.
"""
import gzip
import io
import json
import math
import re
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import openpyxl
import pandas as pd
from scipy import stats

from .core_111b import (
    API_DIR,
    CFG_DIR,
    CGR_ANCHOR_GENES,
    COLOC_PRESPECIFIED_GENES,
    COMPOUND_SYNONYMS,
    GENE_ALIASES,
    GOVERNANCE,
    MODULE_REGISTRY_111B,
    RAW_DIR,
    RES_DIR,
    WORK_DIR,
    bh_fdr,
    build_ensembl_map,
    canonical_gene,
    hedges_g,
    ledoit_wolf_corr,
    mean_offdiag,
    nested_cv_logreg_auroc,
    parse_geo_series_matrix_meta,
    score_module_z,
    sha256_file,
    write_strict_json,
    yanai_tau,
)

def _sdir(sid: str) -> Path:
    d = RES_DIR / sid
    d.mkdir(parents=True, exist_ok=True)
    return d

def _load_gse125999_donor_expr() -> Tuple[Optional[pd.DataFrame], List[str], List[str], Dict[str, Any]]:
    """Load GSE125999_TPM_15pair.xlsx.gz and collapse replicate clones to donor level using metadata."""
    p125 = RAW_DIR / "GEO" / "GSE125999" / "GSE125999_TPM_15pair.xlsx.gz"
    m125 = parse_geo_series_matrix_meta(RAW_DIR / "GEO" / "GSE125999" / "GSE125999_series_matrix.txt.gz")
    if not p125.exists() or m125.empty:
        return None, [], [], {"records": int(len(m125)), "donors": 0}
    ens_map = build_ensembl_map()
    title_to_diag = dict(zip(m125["title"].astype(str), m125.get("disease", pd.Series("", index=m125.index)).astype(str).str.lower()))
    with gzip.open(p125, "rb") as f:
        wb = openpyxl.load_workbook(io.BytesIO(f.read()), read_only=True)
        ws = wb.active
        it = ws.iter_rows(values_only=True)
        hdr = list(next(it))
        scols = [str(c) for c in hdr[1:] if c is not None]
        data_dict: Dict[str, List[float]] = {}
        for r in it:
            if not r or not r[0]:
                continue
            eid = str(r[0]).split(".")[0].strip()
            sym = ens_map.get(eid) or canonical_gene(str(r[0]))
            if not sym or sym.startswith("ENSG"):
                continue
            vals = [float(x) if x is not None else 0.0 for x in r[1:1 + len(scols)]]
            if sym not in data_dict or sum(vals) > sum(data_dict[sym]):
                data_dict[sym] = vals
    mat_log = np.log2(np.maximum(pd.DataFrame(data_dict, index=scols).T, 0.0) + 1.0)
    # Collapse replicate clones: strip trailing clone suffix (e.g. a/b, _1/_2, -1/-2, .1/.2)
    dgroups: Dict[str, List[str]] = {}
    ddiag: Dict[str, str] = {}
    for col in scols:
        did = re.sub(r"([_.-]?(?:clone)?[aAbB12]|_[aAbB])$", "", col)
        dgroups.setdefault(did, []).append(col)
        dg = title_to_diag.get(col, "")
        if dg:
            ddiag[did] = dg
    donor_df = pd.DataFrame({did: mat_log[cs].mean(axis=1) for did, cs in dgroups.items()})
    scz_d = [d for d, dg in ddiag.items() if "schiz" in dg and d in donor_df.columns]
    ctrl_d = [d for d, dg in ddiag.items() if ("ctrl" in dg or "control" in dg or "healthy" in dg) and d in donor_df.columns]
    return donor_df, scz_d, ctrl_d, {"records": len(scols), "donors": len(dgroups), "n_scz": len(scz_d), "n_ctrl": len(ctrl_d)}

def _load_gse243841_pbmc_expr() -> Tuple[Optional[pd.DataFrame], np.ndarray, Dict[str, Any]]:
    """Load GSE243841 drug-naive FES SCZ PBMC counts -> log2-CPM."""
    p243 = RAW_DIR / "GEO" / "GSE243841" / "GSE243841_raw_counts_all.txt.gz"
    m243 = parse_geo_series_matrix_meta(RAW_DIR / "GEO" / "GSE243841" / "GSE243841_series_matrix.txt.gz")
    if not p243.exists() or m243.empty:
        return None, np.array([], dtype=int), {"samples": int(len(m243))}
    ens_map = build_ensembl_map()
    raw_df = pd.read_csv(p243, sep="\t", skiprows=1, compression="gzip", encoding="latin1")
    bam_cols = [c for c in raw_df.columns if str(c).endswith(".bam") or str(c).startswith("./BAM/")]
    rmap = {c: Path(str(c)).name.replace("_sorted.bam", "").replace(".bam", "") for c in bam_cols}
    raw_df = raw_df.rename(columns=rmap)
    sids = list(rmap.values())
    raw_df["canon"] = raw_df["Geneid"].astype(str).str.split(".").str[0].map(ens_map)
    raw_df = raw_df.dropna(subset=["canon"])
    mat = raw_df.groupby("canon")[sids].sum()
    expr = np.log2(mat.div(mat.sum(axis=0).replace(0, np.nan), axis=1) * 1e6 + 1.0)
    t2d = dict(zip(m243["title"].astype(str), m243.get("disease_state", pd.Series("", index=m243.index)).astype(str).str.lower()))
    valid = [s for s in sids if s in t2d]
    expr = expr[valid]
    y = np.array([1 if ("schiz" in t2d[s] or "patient" in t2d[s] or "fes" in t2d[s]) else 0 for s in valid], dtype=int)
    return expr, y, {"samples": len(valid), "n_scz": int(y.sum()), "n_ctrl": int(len(y) - y.sum())}

def run_111bva() -> Dict[str, Any]:
    """111BvA: Sex x Age x Brain Region Receptor & Bioenergetic Atlas (GTEx v10 + BrainSpan)."""
    sid, sdir = "111BvA", _sdir("111BvA")
    bot_miss = [
        "bot_MISS[ACTUAL_MENOPAUSAL_STATUS_UNAVAILABLE]",
        "bot_MISS[RNA_NOT_RECEPTOR_ACTIVATION]",
        "bot_MISS[CROSS_SECTIONAL_NOT_LONGITUDINAL]",
    ]
    gtex_subj = RAW_DIR / "GTEx" / "GTEx_v10_SubjectPhenotypesDS.txt"
    gtex_med = RAW_DIR / "GTEx" / "GTEx_v10_gene_median_tpm.gct.gz"
    bs_zip = RAW_DIR / "BrainSpan" / "brainspan_genes_matrix_csv.zip"

    donor_audit = None
    if gtex_subj.exists():
        df = pd.read_csv(gtex_subj, sep="\t", dtype=str, keep_default_na=False)
        valid = df[df["SUBJID"].str.startswith("GTEX-")]
        donor_audit = {
            "total_rows": int(len(df)), "k562_excluded": int((df["SUBJID"] == "K-562").sum()),
            "valid_donors": int(len(valid)),
            "age_bins": valid["AGE"].value_counts().to_dict() if "AGE" in valid.columns else {},
            "sex_counts": valid["SEX"].value_counts().to_dict() if "SEX" in valid.columns else {},
        }
    else:
        bot_miss.append("bot_MISS[PUBLIC_FILE_NOT_FOUND:GTEx_v10_SubjectPhenotypesDS.txt]")

    # GTEx v10 13-brain-region median TPM + Yanai tau for key receptors & CGR anchors
    gtex_brain_rows = []
    targets_a = ["GPER1", "ESR1", "ESR2", "CYP19A1", "SIGMAR1", "ATP2A2", "GRIN1", "GRIN2A", "GRIN2B", "SLC12A5", "SLC1A2", "NR4A2", "ABCA8"]
    if gtex_med.exists():
        tset = set(targets_a)
        with gzip.open(gtex_med, "rt", errors="replace") as f:
            _ = f.readline(); _ = f.readline()
            hdr = f.readline().rstrip("\n").split("\t")
            tissues = hdr[2:]
            b_idx = [i for i, t in enumerate(tissues) if t.startswith("Brain")]
            rows_map = {}
            for line in f:
                p = line.rstrip("\n").split("\t")
                c = canonical_gene(p[1])
                if c in tset:
                    vals = np.array([float(x) for x in p[2:]], dtype=float)
                    if c not in rows_map or np.mean(vals) > np.mean(rows_map[c]):
                        rows_map[c] = vals
            for g in targets_a:
                if g in rows_map:
                    bv = rows_map[g][b_idx]
                    gtex_brain_rows.append({
                        "gene": g, "brain_median_tpm": round(float(np.median(bv)), 4),
                        "brain_max_tpm": round(float(np.max(bv)), 4),
                        "top_brain_region": tissues[b_idx[int(np.argmax(bv))]],
                        "yanai_tau_brain": yanai_tau(bv, 0.5),
                    })
        if gtex_brain_rows:
            pd.DataFrame(gtex_brain_rows).to_csv(sdir / "111BvA_gtex_v10_brain_atlas.csv", index=False)
    else:
        bot_miss.append("bot_MISS[PUBLIC_FILE_NOT_FOUND:GTEx_v10_gene_median_tpm.gct.gz]")

    bs_gper1_checked, bs_rows = False, []
    if bs_zip.exists():
        with zipfile.ZipFile(bs_zip) as zf:
            rm = pd.read_csv(io.BytesIO(zf.read("rows_metadata.csv")))
            cm = pd.read_csv(io.BytesIO(zf.read("columns_metadata.csv")))
            rm["canon"] = rm["gene_symbol"].astype(str).apply(canonical_gene)
            targets = ["GPER1", "ESR1", "ESR2", "SIGMAR1", "ATP2A2", "GRIN2A", "GRIN2B", "SLC12A5"]
            wanted = dict(zip(rm.loc[rm["canon"].isin(targets), "row_num"], rm.loc[rm["canon"].isin(targets), "canon"]))
            bs_gper1_checked = "GPER1" in set(wanted.values())
            expr = {}
            with zf.open("expression_matrix.csv") as f:
                for lb in f:
                    ln = lb.decode("utf-8", errors="replace").rstrip("\n")
                    c = ln.find(",")
                    if c > 0:
                        rn = int(ln[:c])
                        if rn in wanted:
                            g = wanted[rn]
                            vals = np.fromstring(ln[c + 1:], sep=",")
                            if g not in expr or np.mean(vals) > np.mean(expr[g]):
                                expr[g] = vals
            cm["is_prenatal"] = cm["age"].astype(str).str.lower().str.contains("pcw")
            for g, vals in expr.items():
                tmp = cm[["donor_id", "gender", "is_prenatal"]].copy()
                tmp["val"] = np.log2(vals + 1.0)
                da = tmp.groupby(["donor_id", "gender", "is_prenatal"], as_index=False)["val"].mean()
                pre = da[da["is_prenatal"]]["val"].values
                post = da[~da["is_prenatal"]]["val"].values
                bs_rows.append({
                    "gene": g, "n_donors": int(len(da)),
                    "prenatal_mean_log2_rpkm": round(float(np.mean(pre)), 4) if len(pre) else None,
                    "postnatal_mean_log2_rpkm": round(float(np.mean(post)), 4) if len(post) else None,
                    "prenatal_vs_postnatal_g": hedges_g(pre, post)["g"],
                    "sex_F_vs_M_g": hedges_g(da.loc[da["gender"] == "F", "val"].values, da.loc[da["gender"] == "M", "val"].values)["g"],
                    "sex_F_vs_M_p": hedges_g(da.loc[da["gender"] == "F", "val"].values, da.loc[da["gender"] == "M", "val"].values)["p"],
                })
        if bs_rows:
            pd.DataFrame(bs_rows).to_csv(sdir / "111BvA_brainspan_donor_summary.csv", index=False)
    else:
        bot_miss.append("bot_MISS[PUBLIC_FILE_NOT_FOUND:brainspan_genes_matrix_csv.zip]")

    is_emp = bool(bs_rows and gtex_brain_rows)
    res = {
        "study_id": sid, "title": "Sex x Age x Brain Region Receptor and Bioenergetic Atlas",
        "status": "COMPLETED_EMPIRICAL" if is_emp else "PREFLIGHT_PENDING_HYDRATION",
        "gper_alias_resolved_to_gper1": canonical_gene("GPER") == "GPER1",
        "brainspan_gper1_detected": bs_gper1_checked,
        "gtex_v10_donor_audit": donor_audit, "n_gtex_brain_genes": len(gtex_brain_rows),
        "n_brainspan_genes": len(bs_rows),
        "bot_miss_codes": bot_miss, "evidence_grade": "E2" if is_emp else "E0",
    }
    write_strict_json(sdir / f"{sid}_summary.json", res)
    return res

def run_111bvb() -> Dict[str, Any]:
    """111BvB: Schizophrenia GWAS and Brain Cell-Type eQTL Colocalization."""
    sid, sdir = "111BvB", _sdir("111BvB")
    bot_miss = ["bot_MISS[COLOC_NOT_MOLECULAR_CAUSALITY]", "bot_MISS[COLOC_NOT_SEX_SPECIFIC_CAUSALITY]"]
    pgc_auto = RAW_DIR / "PGC3" / "PGC3_SCZ_wave3.core.autosome.public.v3.vcf.tsv.gz"
    bry_meta = API_DIR / "zenodo_bryois_7276971.json"
    eqtl_cat = RAW_DIR / "eQTL_Catalogue" / "tabix_ftp_paths.tsv"
    if not pgc_auto.exists():
        bot_miss.append("bot_MISS[PUBLIC_FILE_NOT_FOUND:PGC3_SCZ_wave3.core.autosome.public.v3.vcf.tsv.gz]")
    bry_files = len(json.loads(bry_meta.read_text()).get("files", [])) if bry_meta.exists() else 0
    if bry_files == 0:
        bot_miss.append("bot_MISS[PUBLIC_FILE_NOT_FOUND:zenodo_bryois_7276971.json]")
    status = "COMPLETED_METADATA_AUDIT" if (bry_files > 0 or eqtl_cat.exists()) else "PREFLIGHT_PENDING_HYDRATION"
    grade = "E1" if status == "COMPLETED_METADATA_AUDIT" else "E0"
    res = {
        "study_id": sid, "title": "Schizophrenia GWAS and Brain Cell-Type eQTL Colocalization",
        "status": status, "prespecified_genes": COLOC_PRESPECIFIED_GENES,
        "pgc3_autosome_present": pgc_auto.exists(), "bryois_manifest_files": bry_files,
        "eqtl_catalogue_manifest_present": eqtl_cat.exists(),
        "bot_miss_codes": bot_miss, "evidence_grade": grade,
    }
    write_strict_json(sdir / f"{sid}_summary.json", res)
    return res

def run_111bvc() -> Dict[str, Any]:
    """111BvC: Spatial DLPFC Glutamatergic & Glial Architecture."""
    sid, sdir = "111BvC", _sdir("111BvC")
    bot_miss = ["bot_MISS[SHARED_DONORS_NOT_INDEPENDENT_REPLICATION]", "bot_MISS[SPATIAL_PROXIMITY_NOT_FUNCTIONAL_CONNECTIVITY]"]
    m_vis = parse_geo_series_matrix_meta(RAW_DIR / "GEO" / "GSE307403" / "GSE307403_series_matrix.txt.gz")
    m_xen = parse_geo_series_matrix_meta(RAW_DIR / "GEO" / "GSE307404" / "GSE307404_series_matrix.txt.gz")
    vis_n, xen_n = len(m_vis), len(m_xen)
    shared_n = len(set(m_vis["title"]) & set(m_xen["title"])) if (vis_n > 0 and xen_n > 0) else 0
    if vis_n == 0:
        bot_miss.append("bot_MISS[PUBLIC_FILE_NOT_FOUND:GSE307403_or_GSE307404_series_matrix]")
    res = {
        "study_id": sid, "title": "Spatial DLPFC Glutamatergic and Glial Architecture",
        "status": "COMPLETED_METADATA_AUDIT" if vis_n > 0 else "PREFLIGHT_PENDING_HYDRATION",
        "visium_donors": vis_n, "xenium_donors": xen_n, "shared_donors": shared_n,
        "independent_replication_allowed": False,
        "bot_miss_codes": bot_miss, "evidence_grade": "E1" if vis_n > 0 else "E0",
    }
    write_strict_json(sdir / f"{sid}_summary.json", res)
    return res

def run_111bvd() -> Dict[str, Any]:
    """111BvD: CGR-Inspired Pharmacological Transcriptional Perturbation (LINCS L1000 Coverage Audit)."""
    sid, sdir = "111BvD", _sdir("111BvD")
    bot_miss = ["bot_MISS[TRANSCRIPTIONAL_REVERSAL_NOT_CLINICAL_EFFICACY]", "bot_MISS[SINGLE_AGENT_SIGNATURE_NOT_COMBINATION_EVIDENCE]"]
    pert_p = RAW_DIR / "LINCS" / "GSE92742_Broad_LINCS_pert_info.txt.gz"
    coverage_rows = []
    if pert_p.exists():
        pdf = pd.read_csv(pert_p, sep="\t", compression="gzip", low_memory=False)
        names = set(pdf["pert_iname"].astype(str).str.lower()) if "pert_iname" in pdf.columns else set()
        for canon_c, (cat, syns) in COMPOUND_SYNONYMS.items():
            matched = [s for s in syns if s.lower() in names]
            found = len(matched) > 0
            coverage_rows.append({"category": cat, "compound": canon_c, "matched_synonym": matched[0] if found else None, "present_in_GSE92742": found})
            if not found:
                bot_miss.append(f"bot_MISS[COMPOUND_NOT_ASSAYED:{canon_c}]")
        pd.DataFrame(coverage_rows).to_csv(sdir / "111BvD_compound_coverage_audit.csv", index=False)
    else:
        bot_miss.append("bot_MISS[PUBLIC_FILE_NOT_FOUND:GSE92742_Broad_LINCS_pert_info.txt.gz]")
    res = {
        "study_id": sid, "title": "CGR-Inspired Pharmacological Transcriptional Perturbation",
        "status": "COMPLETED_COVERAGE_AUDIT" if coverage_rows else "PREFLIGHT_PENDING_HYDRATION",
        "n_compounds_audited": len(coverage_rows),
        "n_compounds_present": sum(1 for r in coverage_rows if r["present_in_GSE92742"]),
        "bot_miss_codes": bot_miss, "evidence_grade": "E1" if coverage_rows else "E0",
    }
    write_strict_json(sdir / f"{sid}_summary.json", res)
    return res

def run_111bve() -> Dict[str, Any]:
    """111BvE: GABAergic Interneurons & E-I / ER-Ca2+ Coordination (GSE125999 donor-level + Ledoit-Wolf)."""
    sid, sdir = "111BvE", _sdir("111BvE")
    bot_miss = ["bot_MISS[ISOGENIC_MODEL_NOT_IDIOPATHIC_SCZ]", "bot_MISS[RNA_EI_PROXY_NOT_ELECTROPHYSIOLOGY]"]
    donor_df, scz_d, ctrl_d, meta125 = _load_gse125999_donor_expr()
    mod_rows = []
    coord_m18_m11 = None
    if donor_df is not None and len(scz_d) >= 3 and len(ctrl_d) >= 3:
        for mid in ["M02", "M03", "M04", "M05", "M06", "M07", "M11", "M12", "M17", "M18", "M19", "M21"]:
            sc, cmeta = score_module_z(donor_df[scz_d + ctrl_d], MODULE_REGISTRY_111B[mid]["genes"], min_cov=0.5, min_genes=3)
            if sc is None:
                continue
            gr = hedges_g(sc[scz_d].values, sc[ctrl_d].values)
            mod_rows.append({"module_id": mid, "module_name": MODULE_REGISTRY_111B[mid]["name"], "coverage": cmeta["coverage"], **gr})
        if mod_rows:
            mdf = pd.DataFrame(mod_rows)
            mdf["q_bh"] = bh_fdr(mdf["p"].tolist())
            mdf.to_csv(sdir / "111BvE_gse125999_module_effects.csv", index=False)
        # M18 + M11 joint Ledoit-Wolf coordination shift
        joint_g = [g for g in (MODULE_REGISTRY_111B["M18"]["genes"] + MODULE_REGISTRY_111B["M11"]["genes"]) if g in donor_df.index]
        if len(joint_g) >= 5:
            r_scz = mean_offdiag(ledoit_wolf_corr(donor_df.loc[joint_g, scz_d].values.T))
            r_ctrl = mean_offdiag(ledoit_wolf_corr(donor_df.loc[joint_g, ctrl_d].values.T))
            coord_m18_m11 = {"n_genes": len(joint_g), "r_scz": round(r_scz, 4), "r_ctrl": round(r_ctrl, 4), "delta_C": round(r_scz - r_ctrl, 4)}
    else:
        bot_miss.append("bot_MISS[PUBLIC_FILE_NOT_FOUND:GSE125999_TPM_15pair.xlsx.gz]")

    is_emp = len(mod_rows) > 0
    res = {
        "study_id": sid, "title": "GABAergic Interneurons and Neurodevelopmental E-I Coordination",
        "status": "COMPLETED_EMPIRICAL" if is_emp else "PREFLIGHT_PENDING_HYDRATION",
        "gse125999_audit": meta125, "n_modules_tested": len(mod_rows),
        "m18_m11_coordination": coord_m18_m11,
        "bot_miss_codes": bot_miss, "evidence_grade": "E2" if is_emp else "E0",
    }
    write_strict_json(sdir / f"{sid}_summary.json", res)
    return res

def run_111bvf() -> Dict[str, Any]:
    """111BvF: Blood DNA Methylation & Immune-Composition Audit (GSE152027 + GSE243841)."""
    sid, sdir = "111BvF", _sdir("111BvF")
    bot_miss = ["bot_MISS[METHYLATION_NOT_DIRECT_EXPRESSION]", "bot_MISS[BLOOD_NOT_BRAIN]"]
    m152 = parse_geo_series_matrix_meta(RAW_DIR / "GEO" / "GSE152027" / "GSE152027_series_matrix.txt.gz")
    m243 = parse_geo_series_matrix_meta(RAW_DIR / "GEO" / "GSE243841" / "GSE243841_series_matrix.txt.gz")
    sig152 = RAW_DIR / "GEO" / "GSE152027" / "GSE152027_IOP_processed_signals.csv.gz"
    if not sig152.exists():
        bot_miss.append("bot_MISS[PUBLIC_FILE_NOT_FOUND:GSE152027_IOP_processed_signals.csv.gz]")
    res = {
        "study_id": sid, "title": "Blood DNA Methylation and Immune-Composition Audit",
        "status": "COMPLETED_METADATA_AUDIT" if len(m152) > 0 else "PREFLIGHT_PENDING_HYDRATION",
        "gse152027_samples": int(len(m152)), "gse243841_samples": int(len(m243)),
        "signals_2_4gb_hydrated": sig152.exists(),
        "bot_miss_codes": bot_miss, "evidence_grade": "E1" if len(m152) > 0 else "E0",
    }
    write_strict_json(sdir / f"{sid}_summary.json", res)
    return res

def run_111bvg() -> Dict[str, Any]:
    """111BvG: Bidirectional Genetic Investigation of Hormonal, Calcium and Metabolic Traits (MR)."""
    sid, sdir = "111BvG", _sdir("111BvG")
    bot_miss = ["bot_MISS[CIRCULATING_HORMONES_NOT_LOCAL_BRAIN_SIGNALING]", "bot_MISS[MR_ASSUMPTIONS_NOT_ESTABLISHED]"]
    pgc_auto = RAW_DIR / "PGC3" / "PGC3_SCZ_wave3.core.autosome.public.v3.vcf.tsv.gz"
    if not pgc_auto.exists():
        bot_miss.append("bot_MISS[PUBLIC_FILE_NOT_FOUND:PGC3_SCZ_wave3.core.autosome.public.v3.vcf.tsv.gz]")
    bot_miss.append("bot_MISS[PUBLIC_FILE_NOT_FOUND:GCST90079023_serum_calcium]")
    res = {
        "study_id": sid, "title": "Bidirectional Genetic Investigation of Hormonal, Calcium and Metabolic Traits",
        "status": "PREFLIGHT_PENDING_HYDRATION",
        "primary_exposures": ["Serum_Calcium_GCST90079023", "SHBG", "Total_Testosterone"],
        "bot_miss_codes": bot_miss, "evidence_grade": "E0",
    }
    write_strict_json(sdir / f"{sid}_summary.json", res)
    return res

def run_111bvh() -> Dict[str, Any]:
    """111BvH: Pharmacovigilance (openFDA FAERS ROR/PRR) & ChEMBL Target Bioactivity Atlas."""
    sid, sdir = "111BvH", _sdir("111BvH")
    bot_miss = ["bot_MISS[FAERS_NOT_CAUSAL_INCIDENCE]", "bot_MISS[PRIMARY_SUSPECT_ROLE_UNAVAILABLE]", "bot_MISS[IN_VITRO_BINDING_NOT_BRAIN_OCCUPANCY]"]

    # 1. ChEMBL human target pChEMBL bioactivities
    chembl_rows = []
    for gene, tid in [("SIGMAR1", "CHEMBL287"), ("ATP2A2", "CHEMBL3901"), ("GPER1", "CHEMBL5872"), ("ESR1", "CHEMBL206")]:
        ap = API_DIR / f"chembl_act_{gene}_{tid}.json"
        if not ap.exists():
            continue
        d = json.loads(ap.read_text())
        acts = d.get("activities", [])
        pvals = [float(a["pchembl_value"]) for a in acts if a.get("pchembl_value") is not None]
        chembl_rows.append({
            "gene": gene, "target_chembl_id": tid,
            "total_activities": int(d.get("page_meta", {}).get("total_count", len(acts))),
            "median_pchembl": round(float(np.median(pvals)), 2) if pvals else None,
            "max_pchembl": round(float(np.max(pvals)), 2) if pvals else None,
        })
    if chembl_rows:
        pd.DataFrame(chembl_rows).to_csv(sdir / "111BvH_chembl_targets.csv", index=False)

    # 2. openFDA FAERS ROR/PRR for VTE (DVT + PE) across CGR + Estrogenic + Antipsychotic drugs
    bg_tot_p = API_DIR / "openfda_bg_total.json"
    bg_vte_p = API_DIR / "openfda_bg_vte.json"
    faers_rows = []
    if bg_tot_p.exists() and bg_vte_p.exists():
        N_tot = int(json.loads(bg_tot_p.read_text()).get("meta", {}).get("results", {}).get("total", 0))
        N_vte = int(json.loads(bg_vte_p.read_text()).get("meta", {}).get("results", {}).get("total", 0))
        for drug in ["dextromethorphan", "bupropion", "valproic_acid", "estradiol", "raloxifene", "clozapine", "olanzapine"]:
            rx_p = API_DIR / f"openfda_{drug}_rx.json"
            sx_p = API_DIR / f"openfda_{drug}_sex.json"
            if not (rx_p.exists() and sx_p.exists()):
                continue
            rx_map = {str(x["term"]).upper(): int(x["count"]) for x in json.loads(rx_p.read_text()).get("results", [])}
            sx_map = {str(x["term"]): int(x["count"]) for x in json.loads(sx_p.read_text()).get("results", [])}
            n_drug = sum(sx_map.values())
            a = rx_map.get("DEEP VEIN THROMBOSIS", 0) + rx_map.get("PULMONARY EMBOLISM", 0)
            b = max(n_drug - a, 1); c = max(N_vte - a, 1); d_c = max(N_tot - n_drug - c, 1)
            ror = (a * d_c) / (b * c) if a > 0 else None
            ci_lo = math.exp(math.log(ror) - 1.96 * math.sqrt(1/a + 1/b + 1/c + 1/d_c)) if (ror and a >= 3) else None
            ci_hi = math.exp(math.log(ror) + 1.96 * math.sqrt(1/a + 1/b + 1/c + 1/d_c)) if (ror and a >= 3) else None
            faers_rows.append({
                "drug": drug, "total_reports": n_drug, "vte_reports": a,
                "vte_ror": round(ror, 3) if ror else None,
                "vte_ci95_lo": round(ci_lo, 3) if ci_lo else None,
                "vte_ci95_hi": round(ci_hi, 3) if ci_hi else None,
            })
        if faers_rows:
            pd.DataFrame(faers_rows).to_csv(sdir / "111BvH_faers_vte_ror.csv", index=False)
    else:
        bot_miss.append("bot_MISS[PUBLIC_FILE_NOT_FOUND:openfda_bg_or_drug_cache]")

    is_emp = bool(chembl_rows and faers_rows)
    res = {
        "study_id": sid, "title": "Pharmacovigilance and Molecular Target-Evidence Atlas",
        "status": "COMPLETED_EMPIRICAL" if is_emp else "PREFLIGHT_PENDING_HYDRATION",
        "n_chembl_targets": len(chembl_rows), "n_faers_drugs": len(faers_rows),
        "bot_miss_codes": bot_miss, "evidence_grade": "E2" if is_emp else "E0",
    }
    write_strict_json(sdir / f"{sid}_summary.json", res)
    return res

def run_111bvi() -> Dict[str, Any]:
    """111BvI: NAD+, OXPHOS-Adjusted MitoRNA & Polyamine Balances on GSE125999 & GSE243841."""
    sid, sdir = "111BvI", _sdir("111BvI")
    bot_miss = [
        "bot_MISS[RNA_NOT_NAD_CONCENTRATION]", "bot_MISS[RNA_NOT_POLYAMINE_CONCENTRATION]",
        "bot_MISS[RNA_NOT_AUTOPHAGIC_FLUX]", "bot_MISS[OXPHOS_EXPRESSION_NOT_RESPIRATION]",
    ]
    rows = []
    # Run on GSE125999 (interneurons) and GSE243841 (drug-naive PBMC) if hydrated
    d125, scz125, ctrl125, _ = _load_gse125999_donor_expr()
    e243, y243, _ = _load_gse243841_pbmc_expr()
    datasets = []
    if d125 is not None and len(scz125) >= 3 and len(ctrl125) >= 3:
        datasets.append(("GSE125999_Interneuron", d125[scz125 + ctrl125], np.array([1]*len(scz125) + [0]*len(ctrl125))))
    if e243 is not None and len(y243) >= 20:
        datasets.append(("GSE243841_PBMC_DrugNaive", e243, y243))

    for cname, expr, y in datasets:
        s_idx, c_idx = np.where(y == 1)[0], np.where(y == 0)[0]
        m05, _ = score_module_z(expr, MODULE_REGISTRY_111B["M05"]["genes"], 0.5, 3)
        m06, _ = score_module_z(expr, MODULE_REGISTRY_111B["M06"]["genes"], 0.5, 3)
        m08, _ = score_module_z(expr, MODULE_REGISTRY_111B["M08"]["genes"], 0.5, 3)
        m09, _ = score_module_z(expr, MODULE_REGISTRY_111B["M09"]["genes"], 0.5, 3)
        m14, _ = score_module_z(expr, MODULE_REGISTRY_111B["M14"]["genes"], 0.5, 3)
        if m08 is not None and m09 is not None:
            nad_bal = m08.values - m09.values
            rows.append({"cohort": cname, "metric": "NAD_Balance (M08 - M09)", **hedges_g(nad_bal[s_idx], nad_bal[c_idx])})
        if m06 is not None and m05 is not None:
            # Unadjusted vs OXPHOS-adjusted MitoRNA (108BvG model)
            rows.append({"cohort": cname, "metric": "MitoRNA_Unadjusted (M06)", **hedges_g(m06.values[s_idx], m06.values[c_idx])})
            # Residualize M06 on M05
            slope, intercept = np.polyfit(m05.values, m06.values, 1)
            m06_res = m06.values - (slope * m05.values + intercept)
            rows.append({"cohort": cname, "metric": "MitoRNA_OXPHOS_Adjusted (M06|M05)", **hedges_g(m06_res[s_idx], m06_res[c_idx])})
        if m14 is not None:
            rows.append({"cohort": cname, "metric": "Polyamine_Metabolism (M14)", **hedges_g(m14.values[s_idx], m14.values[c_idx])})
    if rows:
        pd.DataFrame(rows).to_csv(sdir / "111BvI_cellular_maintenance_balances.csv", index=False)
    else:
        bot_miss.append("bot_MISS[PUBLIC_FILE_NOT_FOUND:GSE125999_or_GSE243841_expression]")

    is_emp = len(rows) > 0
    res = {
        "study_id": sid, "title": "NAD+, Mitochondrial RNA, Polyamines and Cellular Maintenance",
        "status": "COMPLETED_EMPIRICAL" if is_emp else "PREFLIGHT_PENDING_HYDRATION",
        "n_metrics_computed": len(rows), "bot_miss_codes": bot_miss,
        "evidence_grade": "E2" if is_emp else "E0",
    }
    write_strict_json(sdir / f"{sid}_summary.json", res)
    return res

def run_111bvj() -> Dict[str, Any]:
    """111BvJ: CCT/TRiC Coordination (M21) & Chromosomal Architecture."""
    sid, sdir = "111BvJ", _sdir("111BvJ")
    bot_miss = [
        "bot_MISS[COEXPRESSION_NOT_COMPLEX_ASSEMBLY]", "bot_MISS[DNA_REPAIR_RNA_NOT_REPAIR_CAPACITY]",
        "bot_MISS[SUBTELOMERIC_ENRICHMENT_NOT_TELOMERE_LENGTH]", "bot_MISS[POSITIONAL_ASSOCIATION_NOT_TPE_OLD_PROOF]",
    ]
    cs = RAW_DIR / "Ref" / "hg38.chrom.sizes"
    cct_rows = []
    e243, y243, _ = _load_gse243841_pbmc_expr()
    if e243 is not None and len(y243) >= 20:
        cct_g = [g for g in MODULE_REGISTRY_111B["M21"]["genes"] if g in e243.index]
        if len(cct_g) >= 5:
            s_idx, c_idx = np.where(y243 == 1)[0], np.where(y243 == 0)[0]
            X = e243.loc[cct_g].values.T
            r_s = mean_offdiag(ledoit_wolf_corr(X[s_idx]))
            r_c = mean_offdiag(ledoit_wolf_corr(X[c_idx]))
            cct_rows.append({"cohort": "GSE243841_PBMC_DrugNaive", "n_subunits": len(cct_g), "r_scz": round(r_s, 4), "r_ctrl": round(r_c, 4), "delta_C": round(r_s - r_c, 4)})
    if cct_rows:
        pd.DataFrame(cct_rows).to_csv(sdir / "111BvJ_cct_tric_coordination.csv", index=False)
    if not cs.exists():
        bot_miss.append("bot_MISS[PUBLIC_FILE_NOT_FOUND:hg38.chrom.sizes]")

    is_emp = len(cct_rows) > 0
    res = {
        "study_id": sid, "title": "Proteostasis, DNA Repair and Chromosomal Architecture",
        "status": "COMPLETED_EMPIRICAL" if is_emp else ("COMPLETED_METADATA_AUDIT" if cs.exists() else "PREFLIGHT_PENDING_HYDRATION"),
        "hg38_chrom_sizes_present": cs.exists(), "cct_coordination": cct_rows,
        "bot_miss_codes": bot_miss, "evidence_grade": "E2" if is_emp else ("E1" if cs.exists() else "E0"),
    }
    write_strict_json(sdir / f"{sid}_summary.json", res)
    return res

def run_111bvk() -> Dict[str, Any]:
    """111BvK: Cross-Tissue Concordance & Leakage-Free 5-Fold Nested CV Benchmark (GSE243841)."""
    sid, sdir = "111BvK", _sdir("111BvK")
    bot_miss = ["bot_MISS[INTERNAL_CV_NOT_EXTERNAL_VALIDATION]", "bot_MISS[PREDICTION_NOT_DIAGNOSIS]", "bot_MISS[AGE_PREDICTION_NOT_ACCELERATED_AGEING]"]
    e243, y243, _ = _load_gse243841_pbmc_expr()
    cv_rows = []
    if e243 is not None and len(y243) >= 40:
        mod_mat = {}
        for mid, mdef in MODULE_REGISTRY_111B.items():
            sc, _ = score_module_z(e243, mdef["genes"], min_cov=0.5, min_genes=3)
            if sc is not None:
                mod_mat[mid] = sc.values
        model_specs = [
            ("Bioenergetic (M05,M06,M07)", ["M05", "M06", "M07"]),
            ("ER_Calcium (M11,M12)", ["M11", "M12"]),
            ("Maintenance (M08,M09,M14,M21)", ["M08", "M09", "M14", "M21"]),
            ("All_Available_Modules", sorted(mod_mat.keys())),
        ]
        for mname, mids in model_specs:
            cols = [mod_mat[m] for m in mids if m in mod_mat]
            if len(cols) >= 2:
                X = np.column_stack(cols)
                res_cv = nested_cv_logreg_auroc(X, y243, n_splits=5, seed=GOVERNANCE["RANDOM_SEED"])
                cv_rows.append({"model": mname, "n_features": len(cols), **res_cv})
        if cv_rows:
            pd.DataFrame(cv_rows).to_csv(sdir / "111BvK_nested_cv_benchmark.csv", index=False)
    else:
        bot_miss.append("bot_MISS[PUBLIC_FILE_NOT_FOUND:GSE243841_raw_counts_all.txt.gz]")

    is_emp = len(cv_rows) > 0
    res = {
        "study_id": sid, "title": "Cross-Tissue Concordance and Leakage-Free Predictive Benchmark",
        "status": "COMPLETED_EMPIRICAL" if is_emp else "PREFLIGHT_PENDING_HYDRATION",
        "nested_cv_results": cv_rows, "missing_as_zero_used": False,
        "bot_miss_codes": bot_miss, "evidence_grade": "E2" if is_emp else "E0",
    }
    write_strict_json(sdir / f"{sid}_summary.json", res)
    return res

def write_dependency_graphml_111b(path: Path) -> None:
    nodes = [
        "GTEx_v10", "GTEx_v11", "BrainSpan", "PGC3_SCZ_Auto", "PGC3_SCZ_chrX",
        "Bryois_2022_eQTL", "eQTL_Catalogue", "GSE307403_Visium", "GSE307404_Xenium",
        "GSE92742_LINCS1", "GSE125999", "GSE250482", "GSE276169",
        "GSE152027_DNAm", "GSE243841_PBMC", "openFDA_FAERS", "ChEMBL",
    ]
    edges = [
        ("GTEx_v10", "GTEx_v11", "ANNOTATION_UPDATE_SAME_DONORS"),
        ("GTEx_v10", "eQTL_Catalogue", "SAME_COHORT"),
        ("GSE307403_Visium", "GSE307404_Xenium", "SHARED_24_DONORS"),
        ("PGC3_SCZ_Auto", "PGC3_SCZ_chrX", "SAME_GWAS_WAVE"),
        ("GSE125999", "GSE243841_PBMC", "INDEPENDENT_CROSS_TISSUE"),
        ("openFDA_FAERS", "ChEMBL", "COMPLEMENTARY_PHARMACOLOGY"),
    ]
    lines = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        '<graphml xmlns="http://graphml.graphdrawing.org/xmlns">',
        '  <key id="rel" for="edge" attr.name="relationship" attr.type="string"/>',
        '  <graph id="EC2026_111B_Dependencies" edgedefault="undirected">',
    ] + [f'    <node id="{n}"/>' for n in nodes] + [
        f'    <edge id="e{i}" source="{u}" target="{v}"><data key="rel">{rel}</data></edge>'
        for i, (u, v, rel) in enumerate(edges, 1)
    ] + ['  </graph>', '</graphml>']
    path.write_text("\n".join(lines), encoding="utf-8")

def run_111bvl(summaries: Dict[str, Dict[str, Any]]) -> Dict[str, Any]:
    """111BvL: Integrated Evidence Atlas & Strict Adjudication (SCZ-19..SCZ-30)."""
    sid, sdir = "111BvL", _sdir("111BvL")
    claims = [
        ("SCZ-19", "Sigma-1 and ER-calcium transcripts show coordinated variation", "111BvA, 111BvC, 111BvE"),
        ("SCZ-20", "Glutamatergic receptor loci share cell-type-specific genetic signals", "111BvB"),
        ("SCZ-21", "GABAergic and ER-calcium transcriptional coordination differs in SCZ models", "111BvE"),
        ("SCZ-22", "Estrogen-associated transcription differs by age and sex", "111BvA"),
        ("SCZ-23", "Selected perturbation signatures oppose SCZ-associated transcription", "111BvD"),
        ("SCZ-24", "Glial and neuronal maintenance signatures have different spatial distributions", "111BvC"),
        ("SCZ-25", "Mitochondrial maintenance differences persist after OXPHOS adjustment", "111BvI"),
        ("SCZ-26", "NAD+ transcriptional balance differs across SCZ-associated contexts", "111BvI"),
        ("SCZ-27", "Polyamine and hypusination signatures covary with synaptic maintenance", "111BvI"),
        ("SCZ-28", "CCT/TRiC coordination differs independently of mean expression", "111BvJ"),
        ("SCZ-29", "DNA-maintenance and subtelomeric signals show reproducible enrichment", "111BvJ"),
        ("SCZ-30", "Molecular modules add out-of-sample information beyond covariates", "111BvK"),
    ]
    ledger_rows = []
    for cid, hyp, srcs in claims:
        grades = [summaries.get(s.strip(), {}).get("evidence_grade", "E0") for s in srcs.split(",")]
        best_g = max(grades) if grades else "E0"
        st = "ADJUDICATED_EMPIRICAL" if best_g in ("E2", "E3", "E4") else ("METADATA_OR_COVERAGE_ONLY" if best_g == "E1" else "PENDING_PUBLIC_HYDRATION")
        ledger_rows.append({"claim_id": cid, "hypothesis": hyp, "primary_studies": srcs, "evidence_grade": best_g, "status": st})
    pd.DataFrame(ledger_rows).to_csv(RES_DIR / "111B_EVIDENCE_LEDGER.csv", index=False)

    bm_rows = [{"study_id": k, "bot_miss_code": c} for k, sd in sorted(summaries.items()) for c in sd.get("bot_miss_codes", [])]
    pd.DataFrame(bm_rows).to_csv(RES_DIR / "111B_BOT_MISS_LEDGER.csv", index=False)
    write_dependency_graphml_111b(RES_DIR / "111B_DATASET_DEPENDENCY_GRAPH.graphml")
    write_strict_json(CFG_DIR / "111B_module_registry_v2.json", {
        "version": "2.2.0", "governance": GOVERNANCE, "gene_aliases": GENE_ALIASES,
        "cgr_anchors": CGR_ANCHOR_GENES, "modules": MODULE_REGISTRY_111B,
    })

    n_e2 = sum(1 for r in ledger_rows if r["evidence_grade"] in ("E2", "E3", "E4"))
    summary_l = {
        "study_id": sid, "title": "Integrated Evidence Atlas and 111A->111B Adjudication",
        "n_studies": 12, "n_new_claims": len(ledger_rows), "n_claims_empirical_e2": n_e2,
        "n_bot_miss_entries": len(bm_rows), "missing_as_zero_used": False,
        "synthetic_observations_used": 0, "evidence_grade": "E2" if n_e2 >= 4 else "E0",
    }
    write_strict_json(sdir / f"{sid}_summary.json", summary_l)

    master = {
        "programme": "EC-2026", "suite": "111B", "version": "2.2.0",
        "governance": GOVERNANCE, "generated_utc": datetime.now(timezone.utc).isoformat(),
        "studies": {**summaries, sid: summary_l},
    }
    write_strict_json(RES_DIR / "111B_MASTER_SUMMARY.json", master)

    md = [
        "# Programme EC-2026 — Suite 111B Master Summary (v2.2.0, ENTER-SIS 4.4)", "",
        "| Study | Title | Status | Evidence Grade |", "|---|---|---|---|",
    ]
    for k in [f"111Bv{c}" for c in "ABCDEFGHIJKL"]:
        sd = master["studies"].get(k, {})
        md.append(f"| `{k}` | {sd.get('title','')} | `{sd.get('status','COMPLETED')}` | `{sd.get('evidence_grade','E0')}` |")
    (RES_DIR / "111B_MASTER_SUMMARY.md").write_text("\n".join(md), encoding="utf-8")
    return summary_l
