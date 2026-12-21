"""
Track 0 & Track 1 Studies for Programme EC-2026 Suite 111A (Revision 111A-R2, ENTER-SIS 4.4):
  - 111Av0: Public-Data Preflight, Phenotype Lock & Biological-Unit Audit
  - 111AvA: Developmental, Regional & Sex-Dependent Estrogen Receptor Atlas (BrainSpan, GTEx v8/v10, HPA)
  - 111AvB: Time-Dependent Estradiol Transcriptional Response & TOST Equivalence (GSE355836)
  - 111AvC: XCI Erosion & Female hiPSC / Brain Confounding Atlas (GSE322198, GSE262239, BrainSpan, GSE53987, GSE21138)
"""
import gzip
import io
import json
import math
import re
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from .core_111a import (
    API_DIR,
    FEMALE_SCZ_CANDIDATES,
    GENE_ALIASES,
    GOVERNANCE,
    MODULE_REGISTRY,
    PRIMARY_RECEPTORS,
    RAW_DIR,
    RES_DIR,
    WORK_DIR,
    bh_fdr,
    canonical_gene,
    hedges_g,
    load_geo_microarray_expr,
    load_gpl570_map,
    paired_tost_and_signflip,
    parse_geo_series_matrix_meta,
    score_module_z,
    sha256_file,
    write_strict_json,
    yanai_tau,
)


def run_111av0() -> Dict[str, Any]:
    """111Av0: Public-Data Preflight, Phenotype Lock, GTEx v8/v10 Overlap & Biological-Unit Audit."""
    print("[111Av0] Running Public-Data Preflight & Biological-Unit Audit...")
    RES_DIR.mkdir(parents=True, exist_ok=True)
    (WORK_DIR / "config").mkdir(parents=True, exist_ok=True)

    # Save frozen 24-module registry
    write_strict_json(WORK_DIR / "config" / "111A_module_registry_v1.json", {
        "version": "111A-R2-v1",
        "governance": GOVERNANCE,
        "gene_aliases": GENE_ALIASES,
        "modules": MODULE_REGISTRY,
    })

    # Load hydration manifest
    hyd_path = WORK_DIR / "public_cache" / "hydration_manifest_111a.json"
    hyd = json.loads(hyd_path.read_text()) if hyd_path.exists() else {"downloads": [], "apis": [], "geo_ftp_inventory": {}}

    # 1. GTEx v8 vs v10 SubjectPhenotypesDS audit (exclude K-562, restrict to GTEX-, preserve blank DTHHRDY vs 0)
    def audit_gtex_subj(path: Path, rel_name: str) -> Dict[str, Any]:
        if not path.exists():
            return {"release": rel_name, "status": "MISSING"}
        df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        total_rows = len(df)
        k562_rows = int((df["SUBJID"] == "K-562").sum())
        valid = df[df["SUBJID"].str.startswith("GTEX-")].copy()
        dth_blank = int((valid["DTHHRDY"].str.strip() == "").sum())
        dth_zero = int((valid["DTHHRDY"].str.strip() == "0").sum())
        sex_counts = valid["SEX"].value_counts().to_dict()
        return {
            "release": rel_name,
            "total_rows": total_rows,
            "k562_excluded": k562_rows,
            "valid_human_donors": int(len(valid)),
            "sex_1_male": int(sex_counts.get("1", 0)),
            "sex_2_female": int(sex_counts.get("2", 0)),
            "dthhrdy_blank_missing": dth_blank,
            "dthhrdy_zero_ventilator": dth_zero,
            "donor_ids": set(valid["SUBJID"].tolist()),
        }

    g8 = audit_gtex_subj(RAW_DIR / "GTEx" / "GTEx_v8_SubjectPhenotypesDS.txt", "GTEx_v8")
    g10 = audit_gtex_subj(RAW_DIR / "GTEx" / "GTEx_v10_SubjectPhenotypesDS.txt", "GTEx_v10")
    s8, s10 = g8.get("donor_ids", set()), g10.get("donor_ids", set())
    overlap_n = len(s8 & s10)
    gtex_overlap = {
        "v8_valid_donors": len(s8),
        "v10_valid_donors": len(s10),
        "shared_donors": overlap_n,
        "v8_only_donors": len(s8 - s10),
        "v10_only_donors": len(s10 - s8),
        "jaccard_overlap": round(overlap_n / max(len(s8 | s10), 1), 4),
        "v8_k562_excluded": g8.get("k562_excluded", 0),
        "v10_k562_excluded": g10.get("k562_excluded", 0),
        "v8_dthhrdy_blank_preserved": g8.get("dthhrdy_blank_missing", 0),
        "v8_dthhrdy_zero_preserved": g8.get("dthhrdy_zero_ventilator", 0),
        "v10_dthhrdy_blank_preserved": g10.get("dthhrdy_blank_missing", 0),
        "v10_dthhrdy_zero_preserved": g10.get("dthhrdy_zero_ventilator", 0),
        "independent_replication_allowed": False,
    }
    pd.DataFrame([gtex_overlap]).to_csv(RES_DIR / "111Av0_gtex_release_overlap.csv", index=False)

    # 2. GEO Biological-Unit & Donor Inventory across all downloaded series matrices
    donor_rows = []
    geo_meta_checks = [
        ("GSE355836", "111AvB", "GSE355836_series_matrix.txt.gz", "organoid", "H9 cerebral organoid slices (5+5 at 24h; 13+13 at 7d)"),
        ("GSE322198", "111AvC", "GSE322198_series_matrix.txt.gz", "cell_line", "Female iPSC clones from 4 donor backgrounds (NOT 228 donors)"),
        ("GSE262239", "111AvC", "GSE262239-GPL24676_series_matrix.txt.gz", "source", "Multi-platform XCI; RAW.tar contains Bismark amplicon COV, not RNA matrix"),
        ("GSE92874", "111AvD", "GSE92874_series_matrix.txt.gz", "title", "4 SCZ vs 4 CON hiPSC-NPCs"),
        ("GSE125999", "111AvD", "GSE125999_series_matrix.txt.gz", "title", "15 matched pairs x 2 clones = 60 samples -> collapse to 30 donors"),
        ("GSE133534", "111AvD", "GSE133534_series_matrix.txt.gz", "title", "21 GEO records reconciled to 16 donor columns in FPKM matrix"),
        ("GSE53987", "111AvE", "GSE53987_series_matrix.txt.gz", "title", "205 samples across PFC/HPC/STR (SCZ/BD/MDD/CON, sex+age+RIN+PMI)"),
        ("GSE21138", "111AvE", "GSE21138_series_matrix.txt.gz", "title", "59 BA46 samples (SCZ vs CON, sex+age+pH+PMI+CPZ)"),
        ("GSE307403", "111AvF", "GSE307403_series_matrix.txt.gz", "title", "63 Visium DLPFC donors (32 SCZ, 31 CON; Zenodo 18663825 Stage-2)"),
        ("GSE307404", "111AvF", "GSE307404_series_matrix.txt.gz", "title", "24 Xenium DLPFC donors overlapping GSE307403 (Zenodo 19135970 Stage-2)"),
        ("GSE282552", "111AvG", "GSE282552_series_matrix.txt.gz", "title", "18 DLPFC short-read isoform-quantified samples paired with GSE282551 SQANTI3"),
        ("GSE243841", "111AvI", "GSE243841_series_matrix.txt.gz", "subject", "181 drug-naive PBMC samples (84 FES SCZ + 97 CON)"),
        ("GSE152027", "111AvI", "GSE152027_series_matrix.txt.gz", "status", "800 whole-blood DNAm (290 SCZ, 307 FEP, 203 CON; 2.6GB signals Stage-2)"),
    ]
    visium_donors, xenium_donors = set(), set()
    for acc, study, fn, unit_col, note in geo_meta_checks:
        p = RAW_DIR / "GEO" / acc / fn
        if p.exists():
            mdf = parse_geo_series_matrix_meta(p)
            n_samples = len(mdf)
            if acc == "GSE307403":
                visium_donors = set(mdf["title"].tolist())
            elif acc == "GSE307404":
                xenium_donors = set(mdf["title"].tolist())
            if acc == "GSE322198" and "cell_line" in mdf.columns:
                n_units = int(mdf["cell_line"].nunique())
            elif acc == "GSE125999":
                # Strip trailing replicate letter a/b
                n_units = int(mdf["title"].str.replace(r"[ab]$", "", regex=True).nunique())
            elif acc == "GSE133534":
                n_units = 16
            elif unit_col in mdf.columns:
                n_units = int(mdf[unit_col].nunique())
            else:
                n_units = n_samples
            has_sex = any(c in mdf.columns for c in ("sex", "gender"))
            donor_rows.append({
                "accession": acc, "study": study, "status": "PUBLIC_READY" if acc not in ("GSE307403","GSE307404","GSE152027","GSE262239") else "PUBLIC_PARTIAL",
                "n_geo_records": n_samples, "n_independent_units": n_units, "reported_sex_present": has_sex, "notes": note,
            })
        else:
            donor_rows.append({"accession": acc, "study": study, "status": "PUBLIC_PENDING_VALIDATION",
                               "n_geo_records": 0, "n_independent_units": 0, "reported_sex_present": False, "notes": note})

    pd.DataFrame(donor_rows).to_csv(RES_DIR / "111Av0_donor_inventory.csv", index=False)

    # 3. SHA-256 input manifest for all local files under public_cache/
    input_hashes = []
    for fpath in sorted((WORK_DIR / "public_cache").rglob("*")):
        if fpath.is_file() and fpath.name != "hydration_manifest_111a.json":
            input_hashes.append({
                "relative_path": str(fpath.relative_to(WORK_DIR)),
                "bytes": fpath.stat().st_size,
                "sha256": sha256_file(fpath),
            })
    write_strict_json(RES_DIR / "SHA256_INPUT_MANIFEST_111A.json", {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "n_files": len(input_hashes),
        "total_mb": round(sum(x["bytes"] for x in input_hashes) / 1e6, 2),
        "files": input_hashes,
    })

    # Public download registry CSV
    reg_rows = []
    for d in hyd.get("downloads", []):
        reg_rows.append({"resource": d["name"], "type": "file", "status": d["status"],
                         "bytes": d.get("bytes", 0), "url": d["url"], "sha256": d.get("sha256")})
    for a in hyd.get("apis", []):
        reg_rows.append({"resource": a["name"], "type": "api", "status": a["status"],
                         "bytes": a.get("bytes", 0), "url": a["url"], "sha256": a.get("sha256")})
    pd.DataFrame(reg_rows).to_csv(RES_DIR / "111Av0_public_download_registry.csv", index=False)

    # Explicit exclusions & bot_MISS ledger for 111Av0
    bot_miss_v0 = [
        {"code": "bot_MISS[CONTROLLED_ACCESS_NORWEGIAN_TOP_COHORT]", "study": "111Av0",
         "reason": "Norwegian TOP individual-level cohort excluded under PUBLIC_DATA_ONLY policy"},
        {"code": "bot_MISS[GSE322198_GENE_ROW_LABELS_OMITTED_ON_GEO]", "study": "111AvC",
         "reason": "GSE322198_iPSC_B4-B13_rawCounts.tsv.gz (56,125 x 228) omits gene-ID row labels on GEO FTP; donor hierarchy audited and XCI analysis grounded in labeled BrainSpan + postmortem female brain cohorts"},
        {"code": "bot_MISS[GSE262239_BISMARK_AMPLICON_NOT_RNA_MATRIX]", "study": "111AvC",
         "reason": "GSE262239_RAW.tar contains Bismark targeted amplicon methylation coverage files, not whole-transcriptome RNA counts"},
        {"code": "bot_MISS[STAGE2_HEAVY_ARCHIVES_DEFERRED_TO_COLAB_PRO]", "study": "111Av0",
         "reason": "Multi-GB Profile-2/3 archives (GTEx full sample GCTs, GSE152027 2.6GB signals, Visium/Xenium Zenodo archives, PGC3 443MB autosome TSVs, Bryois 5.1GB eQTLs, FDA quarterly FAERS) staged for Colab Pro Stage-2 toggle"},
    ]
    write_strict_json(RES_DIR / "111Av0_bot_MISS_ledger.json", {"entries": bot_miss_v0})

    summary = {
        "study_id": "111Av0",
        "title": "Public-Data Preflight, Phenotype Lock and Biological-Unit Audit",
        "governance": GOVERNANCE,
        "gtex_release_overlap": gtex_overlap,
        "visium_xenium_donor_overlap": {
            "gse307403_visium_donors": len(visium_donors),
            "gse307404_xenium_donors": len(xenium_donors),
            "shared_donors": len(visium_donors & xenium_donors),
        },
        "n_local_verified_files": len(input_hashes),
        "n_geo_core_audited": len(donor_rows),
        "controlled_access_datasets_used": 0,
        "synthetic_observations_used": 0,
        "bot_miss_codes": [x["code"] for x in bot_miss_v0],
        "rigor_grade": "S5",
        "evidence_tier": "A+",
    }
    write_strict_json(RES_DIR / "111Av0_preflight_manifest.json", summary)
    print(f"  [111Av0] Done: {len(input_hashes)} verified files, GTEx v8/v10 overlap={overlap_n}/{len(s8)} v8 donors, Visium/Xenium shared={len(visium_donors & xenium_donors)} donors")
    return summary


def run_111ava() -> Dict[str, Any]:
    """111AvA: Developmental, Regional & Sex-Dependent Estrogen Receptor Atlas (BrainSpan, GTEx v8/v10, HPA)."""
    print("[111AvA] Running Developmental & Regional Estrogen Receptor Atlas...")
    target_genes = sorted(set(
        PRIMARY_RECEPTORS + FEMALE_SCZ_CANDIDATES + ["IL13RA2", "ENO1", "LDHA", "LDHB", "ATP5MC3", "ATP2A2",
        "GNAI1", "GNAS", "ADCY1", "ADCY8", "EGFR", "SRC", "MAPK1", "MAPK3", "AKT1", "AKT2", "CREB1", "PIK3CA", "XIST"]
    ))

    # 1. BrainSpan developmental trajectories from ZIP
    bs_zip = RAW_DIR / "BrainSpan" / "brainspan_genes_matrix_csv.zip"
    bs_traj_rows = []
    bs_donor_count = 0
    bs_sample_count = 0
    bs_sex_test = {}
    if bs_zip.exists():
        with zipfile.ZipFile(bs_zip) as zf:
            rows_meta = pd.read_csv(io.BytesIO(zf.read("rows_metadata.csv")))
            cols_meta = pd.read_csv(io.BytesIO(zf.read("columns_metadata.csv")))
            bs_sample_count = len(cols_meta)
            bs_donor_count = int(cols_meta["donor_id"].nunique())

            # Map age strings to developmental bins
            def map_age_bin(age_str: str) -> str:
                s = str(age_str).strip().lower()
                if "pcw" in s:
                    w = int(re.findall(r"\d+", s)[0])
                    if w <= 13:
                        return "1_Prenatal_Early"
                    elif w <= 24:
                        return "2_Prenatal_Mid"
                    else:
                        return "3_Prenatal_Late"
                elif "mos" in s:
                    return "4_Infancy"
                elif "yrs" in s:
                    y = int(re.findall(r"\d+", s)[0])
                    if y < 12:
                        return "5_Childhood"
                    elif y < 20:
                        return "6_Adolescence"
                    else:
                        return "7_Adulthood"
                return "Unknown"

            cols_meta["dev_bin"] = cols_meta["age"].apply(map_age_bin)
            rows_meta["canon"] = rows_meta["gene_symbol"].apply(canonical_gene)
            wanted_idx = set(rows_meta.index[rows_meta["canon"].isin(target_genes)].tolist())
            idx_to_gene = dict(zip(rows_meta.loc[list(wanted_idx), "row_num"], rows_meta.loc[list(wanted_idx), "canon"]))

            # Stream expression_matrix.csv keeping only wanted row_num lines
            bs_expr: Dict[str, np.ndarray] = {}
            with zf.open("expression_matrix.csv") as f:
                for line_bytes in f:
                    line = line_bytes.decode("utf-8", errors="replace").rstrip("\n")
                    comma = line.find(",")
                    if comma <= 0:
                        continue
                    rnum = int(line[:comma])
                    if rnum in idx_to_gene:
                        g = idx_to_gene[rnum]
                        vals = np.fromstring(line[comma + 1:], sep=",")
                        if g not in bs_expr or np.mean(vals) > np.mean(bs_expr[g]):
                            bs_expr[g] = vals

            # Donor-level aggregation within each dev_bin (NO pseudoreplication across brain structures of same donor!)
            for g in PRIMARY_RECEPTORS + ["IL13RA2", "ABCA8", "NR4A2", "PLN", "ATP2A2", "ENO1", "LDHA", "LDHB", "ATP5MC3"]:
                if g not in bs_expr:
                    continue
                v = np.log2(bs_expr[g] + 1.0)
                tmp = cols_meta[["donor_id", "gender", "dev_bin"]].copy()
                tmp["val"] = v
                donor_agg = tmp.groupby(["dev_bin", "donor_id", "gender"], as_index=False)["val"].mean()
                for dbin, grp in donor_agg.groupby("dev_bin"):
                    bs_traj_rows.append({
                        "gene": g, "dev_bin": dbin, "n_donors": int(len(grp)),
                        "median_log2_rpkm": round(float(grp["val"].median()), 4),
                        "mean_log2_rpkm": round(float(grp["val"].mean()), 4),
                        "pct_detected_rpkm1": round(float((np.expm1(grp["val"] * math.log(2)) >= 1.0).mean() * 100.0), 1),
                    })
                # Donor-level sex comparison across BrainSpan
                d_all = tmp.groupby(["donor_id", "gender"], as_index=False)["val"].mean()
                xf = d_all.loc[d_all["gender"] == "F", "val"].values
                xm = d_all.loc[d_all["gender"] == "M", "val"].values
                bs_sex_test[g] = hedges_g(xf, xm)

    bs_traj_df = pd.DataFrame(bs_traj_rows)
    bs_traj_df.to_csv(RES_DIR / "111AvA_brainspan_trajectories.csv", index=False)

    # Test GPER1 vs ESR1/ESR2 prenatal predominance at donor level
    prenatal_bins = {"1_Prenatal_Early", "2_Prenatal_Mid", "3_Prenatal_Late"}
    prenatal_summary = {}
    if not bs_traj_df.empty:
        for g in PRIMARY_RECEPTORS:
            sub_pre = bs_traj_df[(bs_traj_df["gene"] == g) & (bs_traj_df["dev_bin"].isin(prenatal_bins))]
            sub_ad = bs_traj_df[(bs_traj_df["gene"] == g) & (bs_traj_df["dev_bin"] == "7_Adulthood")]
            prenatal_summary[g] = {
                "prenatal_mean_log2_rpkm": round(float(sub_pre["mean_log2_rpkm"].mean()), 4) if len(sub_pre) else None,
                "adult_mean_log2_rpkm": round(float(sub_ad["mean_log2_rpkm"].mean()), 4) if len(sub_ad) else None,
            }

    # 2. GTEx v8 & v10 median TPM (13 brain regions + Yanai tau + cross-release concordance + ATP5G3->ATP5MC3)
    def parse_gtex_median(gz_path: Path, genes_set: set) -> Tuple[pd.DataFrame, Dict[str, str]]:
        rows = {}
        alias_seen = {}
        if not gz_path.exists():
            return pd.DataFrame(), alias_seen
        with gzip.open(gz_path, "rt", errors="replace") as f:
            _ = f.readline()
            _ = f.readline()
            hdr = f.readline().rstrip("\n").split("\t")
            tissues = hdr[2:]
            for line in f:
                parts = line.rstrip("\n").split("\t")
                raw_sym = parts[1].strip()
                c_sym = canonical_gene(raw_sym)
                if c_sym in genes_set:
                    vals = np.array([float(x) for x in parts[2:]], dtype=float)
                    if c_sym not in rows or np.mean(vals) > np.mean(rows[c_sym]):
                        rows[c_sym] = vals
                        alias_seen[c_sym] = raw_sym
        df = pd.DataFrame(rows, index=tissues).T
        return df, alias_seen

    gtex_v8, alias_v8 = parse_gtex_median(RAW_DIR / "GTEx" / "GTEx_v8_gene_median_tpm.gct.gz", set(target_genes))
    gtex_v10, alias_v10 = parse_gtex_median(RAW_DIR / "GTEx" / "GTEx_v10_gene_median_tpm.gct.gz", set(target_genes))

    brain_cols_v10 = [c for c in gtex_v10.columns if c.startswith("Brain")] if not gtex_v10.empty else []
    brain_cols_v8 = [c for c in gtex_v8.columns if c.startswith("Brain")] if not gtex_v8.empty else []
    shared_tissues = sorted(set(gtex_v8.columns) & set(gtex_v10.columns)) if (not gtex_v8.empty and not gtex_v10.empty) else []

    gtex_rows = []
    for g in target_genes:
        rec: Dict[str, Any] = {
            "gene": g,
            "v8_raw_symbol": alias_v8.get(g),
            "v10_raw_symbol": alias_v10.get(g),
            "symbol_transition": (alias_v8.get(g) != alias_v10.get(g)) if (g in alias_v8 and g in alias_v10) else False,
        }
        if g in gtex_v10.index and brain_cols_v10:
            bvals = gtex_v10.loc[g, brain_cols_v10].values.astype(float)
            allvals = gtex_v10.loc[g].values.astype(float)
            rec["v10_brain_median_tpm"] = round(float(np.median(bvals)), 4)
            rec["v10_brain_max_tpm"] = round(float(np.max(bvals)), 4)
            rec["v10_top_brain_region"] = brain_cols_v10[int(np.argmax(bvals))]
            rec["v10_yanai_tau_all"] = yanai_tau(allvals, min_threshold=0.5)
            rec["v10_yanai_tau_brain"] = yanai_tau(bvals, min_threshold=0.5)
            rec["detectability_tier"] = (
                "REPRODUCIBLY_DETECTED" if np.median(bvals) >= 1.0
                else ("MINORITY_OR_LOW" if np.max(bvals) >= 0.5 else "BELOW_RELIABLE_DETECTION")
            )
        if g in gtex_v8.index and g in gtex_v10.index and len(shared_tissues) >= 5:
            x8 = np.log2(gtex_v8.loc[g, shared_tissues].values.astype(float) + 1.0)
            x10 = np.log2(gtex_v10.loc[g, shared_tissues].values.astype(float) + 1.0)
            r_val = float(stats.pearsonr(x8, x10)[0]) if (np.std(x8) > 0 and np.std(x10) > 0) else None
            rec["v8_v10_log2_r"] = round(r_val, 5) if r_val is not None else None
        gtex_rows.append(rec)
    gtex_df = pd.DataFrame(gtex_rows)
    gtex_df.to_csv(RES_DIR / "111AvA_gtex_v8_v10_concordance.csv", index=False)

    # Save brain-region matrix for Figure 3
    if not gtex_v10.empty and brain_cols_v10:
        gtex_v10.loc[[g for g in PRIMARY_RECEPTORS + FEMALE_SCZ_CANDIDATES + ["IL13RA2","ENO1","LDHA","LDHB","ATP5MC3","ATP2A2"] if g in gtex_v10.index], brain_cols_v10].to_csv(
            RES_DIR / "111AvA_gtex_v10_brain_tpm.csv"
        )

    # 3. HPA brain region RNA
    hpa_zip = RAW_DIR / "HPA" / "rna_brain_region_hpa.tsv.zip"
    hpa_rows = []
    if hpa_zip.exists():
        with zipfile.ZipFile(hpa_zip) as zf:
            tsv_name = [n for n in zf.namelist() if n.endswith(".tsv")][0]
            hpa = pd.read_csv(io.BytesIO(zf.read(tsv_name)), sep="\t")
            hpa["canon"] = hpa["Gene name"].apply(canonical_gene)
            hpa_sub = hpa[hpa["canon"].isin(target_genes)].copy()
            val_col = "nTPM" if "nTPM" in hpa_sub.columns else ("TPM" if "TPM" in hpa_sub.columns else hpa_sub.columns[-1])
            reg_col = "Brain region" if "Brain region" in hpa_sub.columns else hpa_sub.columns[2]
            piv = hpa_sub.pivot_table(index="canon", columns=reg_col, values=val_col, aggfunc="mean")
            piv.to_csv(RES_DIR / "111AvA_hpa_brain_ntpm.csv")
            for g in PRIMARY_RECEPTORS + ["IL13RA2", "ABCA8", "NR4A2", "PLN", "ATP2A2", "ATP5MC3"]:
                if g in piv.index:
                    s = piv.loc[g].dropna()
                    hpa_rows.append({
                        "gene": g, "n_regions": int(len(s)),
                        "hpa_median_ntpm": round(float(s.median()), 4),
                        "hpa_max_ntpm": round(float(s.max()), 4),
                        "hpa_top_region": str(s.idxmax()),
                        "hpa_tau": yanai_tau(s.values, min_threshold=0.5),
                    })
    pd.DataFrame(hpa_rows).to_csv(RES_DIR / "111AvA_hpa_summary.csv", index=False)

    # Cross-release concordance median
    med_r = float(gtex_df["v8_v10_log2_r"].dropna().median()) if "v8_v10_log2_r" in gtex_df.columns else None
    atp5_row = gtex_df[gtex_df["gene"] == "ATP5MC3"].to_dict(orient="records")

    summary = {
        "study_id": "111AvA",
        "title": "Developmental, Regional and Sex-Dependent Estrogen Receptor Atlas",
        "brainspan_donors": bs_donor_count,
        "brainspan_samples": bs_sample_count,
        "prenatal_vs_adult_receptors": prenatal_summary,
        "brainspan_donor_sex_tests": {g: bs_sex_test[g] for g in PRIMARY_RECEPTORS if g in bs_sex_test},
        "gtex_v8_v10_median_r": round(med_r, 5) if med_r is not None else None,
        "atp5g3_to_atp5mc3_audit": atp5_row[0] if atp5_row else None,
        "hpa_receptor_summary": hpa_rows[:4],
        "bot_miss_codes": [
            "bot_MISS[RECEPTOR_ACTIVITY_NOT_MEASURED_BY_RNA]",
            "bot_MISS[GTEX_MEDIANS_INSUFFICIENT_FOR_SEX_INFERENCE]",
        ],
        "rigor_grade": "S4",
        "evidence_tier": "A",
    }
    write_strict_json(RES_DIR / "111AvA_summary.json", summary)
    print(f"  [111AvA] Done: BrainSpan ({bs_donor_count} donors), GTEx v8/v10 median r={med_r:.5f}, HPA {len(hpa_rows)} genes")
    return summary


def run_111avb() -> Dict[str, Any]:
    """111AvB: Time-Dependent Estradiol Transcriptional Response & TOST Equivalence in Human Cerebral Organoids (GSE355836)."""
    print("[111AvB] Running Estradiol Organoid Response & Formal TOST Equivalence (GSE355836)...")
    meta = parse_geo_series_matrix_meta(RAW_DIR / "GEO" / "GSE355836" / "GSE355836_series_matrix.txt.gz")
    # desc_1 holds the sample number matching CSV column headers ("196", "197", ..., "210", ...)
    meta["sample_num"] = meta["desc_1"].astype(str).str.strip()
    meta["pair_id"] = meta["timepoint"].astype(str) + "__B" + meta["batch"].astype(str) + "__O" + meta["organoid"].astype(str)

    def load_gse355836_counts(gz_path: Path) -> pd.DataFrame:
        df = pd.read_csv(gz_path, compression="gzip")
        gene_col = "X" if "X" in df.columns else df.columns[1]
        df["canon"] = df[gene_col].astype(str).apply(canonical_gene)
        num_cols = [c for c in df.columns if c.isdigit()]
        mat = df.groupby("canon")[num_cols].sum()
        # Filter zero rows & log2-CPM normalize
        lib = mat.sum(axis=0).replace(0, np.nan)
        cpm = mat.div(lib, axis=1) * 1e6
        return np.log2(cpm + 1.0)

    expr_24h = load_gse355836_counts(RAW_DIR / "GEO" / "GSE355836" / "GSE355836_raw_counts_24hrs_Samples.csv.gz")
    expr_7d = load_gse355836_counts(RAW_DIR / "GEO" / "GSE355836" / "GSE355836_raw_counts_7days_Samples.csv.gz")

    primary_mods = ["M05", "M11", "M07", "M02", "M17"]
    secondary_mods = ["M03", "M04", "M08", "M12", "M24"]
    cand_genes = ["GPER1", "ESR1", "ESR2", "CYP19A1", "ATP5MC3", "LDHB", "PLN", "ATP2A2", "ENO1", "LDHA", "NR4A2", "ABCA8"]

    tost_rows = []
    gene_rows = []
    for tp_label, expr in [("24h", expr_24h), ("7d", expr_7d)]:
        sub_m = meta[meta["sample_num"].isin(expr.columns)].copy()
        # Build matched (E2, Vehicle) organoid pairs
        pairs = []
        for pid, grp in sub_m.groupby("pair_id"):
            e2_cols = grp.loc[grp["treatment"].str.upper() == "E2", "sample_num"].tolist()
            veh_cols = grp.loc[grp["treatment"].str.lower() == "vehicle", "sample_num"].tolist()
            if e2_cols and veh_cols:
                pairs.append((pid, e2_cols[0], veh_cols[0]))
        pairs.sort()

        # Score modules & compute paired diffs
        for mid in primary_mods + secondary_mods:
            sc, cov_meta = score_module_z(expr, MODULE_REGISTRY[mid]["genes"], min_cov=0.5, min_genes=3)
            if sc is None:
                continue
            diffs = np.array([sc[e2c] - sc[vc] for _, e2c, vc in pairs], dtype=float)
            res = paired_tost_and_signflip(diffs, margin_primary=0.35, margin_sens=0.50)
            res.update({
                "timepoint": tp_label, "module_id": mid, "module_name": MODULE_REGISTRY[mid]["name"],
                "endpoint_tier": "PRIMARY" if mid in primary_mods else "SECONDARY",
                "coverage": cov_meta["coverage"], "n_genes_present": cov_meta["n_present"],
            })
            tost_rows.append(res)

        # Candidate genes paired analysis
        for g in cand_genes:
            if g not in expr.index:
                continue
            diffs = np.array([expr.loc[g, e2c] - expr.loc[g, vc] for _, e2c, vc in pairs], dtype=float)
            res = paired_tost_and_signflip(diffs, margin_primary=0.35, margin_sens=0.50)
            res.update({
                "timepoint": tp_label, "gene": g,
                "mean_log2cpm_veh": round(float(np.mean([expr.loc[g, vc] for _, _, vc in pairs])), 4),
                "mean_log2cpm_e2": round(float(np.mean([expr.loc[g, e2c] for _, e2c, _ in pairs])), 4),
            })
            gene_rows.append(res)

    # Apply BH-FDR within F02 primary family per timepoint
    tost_df = pd.DataFrame(tost_rows)
    for tp_label in ("24h", "7d"):
        mask = (tost_df["timepoint"] == tp_label) & (tost_df["endpoint_tier"] == "PRIMARY")
        tost_df.loc[mask, "q_bh_f02"] = bh_fdr(tost_df.loc[mask, "p_ttest"].tolist())
    tost_df.to_csv(RES_DIR / "111AvB_module_tost_results.csv", index=False)

    gene_df = pd.DataFrame(gene_rows)
    for tp_label in ("24h", "7d"):
        mask = gene_df["timepoint"] == tp_label
        gene_df.loc[mask, "q_bh"] = bh_fdr(gene_df.loc[mask, "p_ttest"].tolist())
    gene_df.to_csv(RES_DIR / "111AvB_candidate_genes.csv", index=False)

    # Also compute genome-wide DEG count at 24h vs 7d (paired t-test BH q < 0.05) to test global silence claim SCZ-03
    deg_counts = {}
    for tp_label, expr in [("24h", expr_24h), ("7d", expr_7d)]:
        sub_m = meta[meta["sample_num"].isin(expr.columns)].copy()
        e2_list, veh_list = [], []
        for pid, grp in sorted(sub_m.groupby("pair_id")):
            e2c = grp.loc[grp["treatment"].str.upper() == "E2", "sample_num"].tolist()
            vc = grp.loc[grp["treatment"].str.lower() == "vehicle", "sample_num"].tolist()
            if e2c and vc:
                e2_list.append(e2c[0]); veh_list.append(vc[0])
        # Filter expressed genes (mean log2CPM >= 1.0)
        keep = expr[e2_list + veh_list].mean(axis=1) >= 1.0
        sub_e = expr.loc[keep]
        D = sub_e[e2_list].values - sub_e[veh_list].values
        _, pvals = stats.ttest_1samp(D, 0.0, axis=1)
        qvals = np.array([q if q is not None else 1.0 for q in bh_fdr(pvals.tolist())])
        deg_counts[tp_label] = {
            "n_pairs": len(e2_list),
            "p_min_exact_signflip": round(2.0 / (2 ** len(e2_list)), 6),
            "n_expressed_genes": int(len(sub_e)),
            "n_nominal_p05": int(np.sum(pvals < 0.05)),
            "n_fdr_q05": int(np.sum(qvals < 0.05)),
            "pct_nominal_p05": round(float(np.mean(pvals < 0.05) * 100.0), 2),
        }

    summary = {
        "study_id": "111AvB",
        "title": "Time-Dependent Estradiol Transcriptional Response and Equivalence in Human Cerebral Organoids",
        "dataset": "GSE355836 (WA09 human cerebral organoid slices, 10 nM E2 vs Vehicle)",
        "genome_wide_summary": deg_counts,
        "primary_module_tost": tost_df[tost_df["endpoint_tier"] == "PRIMARY"].to_dict(orient="records"),
        "receptor_expression_7d": gene_df[(gene_df["timepoint"] == "7d") & (gene_df["gene"].isin(PRIMARY_RECEPTORS))].to_dict(orient="records"),
        "bot_miss_codes": [
            "bot_MISS[SINGLE_CELL_LINE_NOT_POPULATION_REPLICATION]",
            "bot_MISS[DIRECT_GPER1_MEDIATION_NOT_ESTABLISHED]",
            "bot_MISS[DIRECT_ER_CALCIUM_RESPONSE_UNMEASURED]",
        ],
        "rigor_grade": "S5",
        "evidence_tier": "A",
    }
    write_strict_json(RES_DIR / "111AvB_summary.json", summary)
    print(f"  [111AvB] Done: 24h pairs={deg_counts['24h']['n_pairs']} (p_min={deg_counts['24h']['p_min_exact_signflip']}, nom={deg_counts['24h']['n_nominal_p05']}), 7d pairs={deg_counts['7d']['n_pairs']} (nom={deg_counts['7d']['n_nominal_p05']}, FDR<0.05={deg_counts['7d']['n_fdr_q05']})")
    return summary


def run_111avc() -> Dict[str, Any]:
    """111AvC: XCI Erosion & Female hiPSC/Brain Confounding Atlas."""
    print("[111AvC] Running XCI Erosion & Female Confounding Atlas...")
    # 1. Audit GSE322198 donor hierarchy (228 female iPSC records from limited donor cell lines)
    m322 = parse_geo_series_matrix_meta(RAW_DIR / "GEO" / "GSE322198" / "GSE322198_series_matrix.txt.gz")
    donor_hierarchy = {
        "total_geo_records": int(len(m322)),
        "unique_donor_cell_lines": int(m322["cell_line"].nunique()) if "cell_line" in m322.columns else 0,
        "cell_line_counts": m322["cell_line"].value_counts().to_dict() if "cell_line" in m322.columns else {},
        "unique_batches": int(m322["batch"].nunique()) if "batch" in m322.columns else 0,
        "unique_lof_targets": int(m322["lof_target_gene"].nunique()) if "lof_target_gene" in m322.columns else 0,
        "gene_row_labels_present_in_tsv": False,
        "audit_note": "GSE322198_iPSC_B4-B13_rawCounts.tsv.gz (56,125 x 228) omits gene-ID row labels on GEO FTP; cannot assign XIST without unlabeled-row guessing (prohibited by ENTER-SIS 4.4).",
    }

    # 2. Live labeled XCI proxy & autosomal pathway confounding + attenuation in female human brain (GSE53987 PFC + GSE21138 BA46)
    probe_map = load_gpl570_map()
    expr_53987 = load_geo_microarray_expr(RAW_DIR / "GEO" / "GSE53987" / "GSE53987_series_matrix.txt.gz", probe_map)
    meta_53987 = parse_geo_series_matrix_meta(RAW_DIR / "GEO" / "GSE53987" / "GSE53987_series_matrix.txt.gz")

    # Select female PFC samples (control + schizophrenia) in GSE53987
    m_f_pfc = meta_53987[
        (meta_53987["gender"].str.upper() == "F") &
        (meta_53987["tissue"].str.lower().str.contains("frontal")) &
        (meta_53987["disease_state"].str.lower().isin(["control", "schizophrenia"]))
    ].copy()
    f_cols = [c for c in m_f_pfc.index if c in expr_53987.columns]
    m_f_pfc = m_f_pfc.loc[f_cols]
    ef = expr_53987[f_cols]

    # Build 5 multi-metric XCI proxies (111AvC.1)
    x_escape = [g for g in ["KDM6A", "KDM5C", "DDX3X", "EIF1AX", "RPS4X", "ZFX"] if g in ef.index]
    x_react = [g for g in ["ATRX", "MECP2", "HUWE1", "OGT", "PGK1", "HPRT1", "PLP1", "SLC16A2", "LAMP2", "FLNA"] if g in ef.index]
    auto_ref = [g for g in ["GAPDH", "ACTB", "B2M", "RPL13A", "EEF1A1", "TUBA1B", "HSPD1", "ATP5F1A"] if g in ef.index]

    xist_val = ef.loc["XIST"] if "XIST" in ef.index else pd.Series(np.nan, index=f_cols)
    esc_val = ef.loc[x_escape].mean(axis=0) if x_escape else pd.Series(np.nan, index=f_cols)
    react_val = ef.loc[x_react].mean(axis=0) if x_react else pd.Series(np.nan, index=f_cols)
    x_auto_ratio = react_val - ef.loc[auto_ref].mean(axis=0) if (x_react and auto_ref) else pd.Series(np.nan, index=f_cols)
    x_disp = ef.loc[x_react].std(axis=0, ddof=1) if len(x_react) >= 3 else pd.Series(np.nan, index=f_cols)

    # Composite XCI erosion proxy: higher reactivation-sensitive minus XIST (z-scored)
    z_xist = (xist_val - xist_val.mean()) / max(xist_val.std(ddof=1), 1e-8)
    z_react = (react_val - react_val.mean()) / max(react_val.std(ddof=1), 1e-8)
    xci_erosion_proxy = z_react - z_xist

    # 111AvC.2: Autosomal pathway confounding correlations with XCI proxies
    confound_mods = ["M05", "M07", "M11", "M03", "M04", "M17", "M21", "M23"]
    conf_rows = []
    for mid in confound_mods:
        sc, cmeta = score_module_z(ef, MODULE_REGISTRY[mid]["genes"], min_cov=0.5, min_genes=3)
        if sc is None:
            continue
        r_xist, p_xist = stats.spearmanr(sc.values, xist_val.values)
        r_eros, p_eros = stats.spearmanr(sc.values, xci_erosion_proxy.values)
        r_xa, p_xa = stats.spearmanr(sc.values, x_auto_ratio.values)
        conf_rows.append({
            "module_id": mid, "module_name": MODULE_REGISTRY[mid]["name"], "n_female_donors": len(f_cols),
            "rho_xist": round(float(r_xist), 4), "p_xist": float(p_xist),
            "rho_xci_erosion": round(float(r_eros), 4), "p_xci_erosion": float(p_eros),
            "rho_x_autosome": round(float(r_xa), 4), "p_x_autosome": float(p_xa),
        })
    conf_df = pd.DataFrame(conf_rows)
    if not conf_df.empty:
        conf_df["q_bh_f03"] = bh_fdr(conf_df["p_xci_erosion"].tolist())
    conf_df.to_csv(RES_DIR / "111AvC_autosomal_confounding.csv", index=False)

    # 111AvC.3: Enrichment of 9 female-associated SCZ candidates among XCI-sensitive genes vs expressed background
    xci_arr = xci_erosion_proxy.values
    bg_genes = ef.index[ef.mean(axis=1) >= ef.mean(axis=1).median()].tolist()
    bg_abs_r = []
    cand_abs_r = {}
    for g in bg_genes:
        v = ef.loc[g].values
        if np.std(v) > 1e-8:
            r, p = stats.spearmanr(v, xci_arr)
            if np.isfinite(r):
                bg_abs_r.append(abs(float(r)))
                if g in FEMALE_SCZ_CANDIDATES:
                    cand_abs_r[g] = {"rho": round(float(r), 4), "p": float(p)}
    # Also ensure any candidate below median is still reported
    for g in FEMALE_SCZ_CANDIDATES:
        if g in ef.index and g not in cand_abs_r:
            r, p = stats.spearmanr(ef.loc[g].values, xci_arr)
            cand_abs_r[g] = {"rho": round(float(r), 4), "p": float(p)}

    cand_vals = [abs(v["rho"]) for v in cand_abs_r.values() if np.isfinite(v["rho"])]
    enr_u, enr_p = stats.mannwhitneyu(cand_vals, bg_abs_r, alternative="greater") if (len(cand_vals) >= 3 and len(bg_abs_r) >= 20) else (None, None)

    # 111AvC.4: XCI-linked attenuation of SCZ diagnosis effect in female PFC (Raw vs +XCI_proxy)
    diag_bin = (m_f_pfc["disease_state"].str.lower() == "schizophrenia").astype(float).values
    age_cov = pd.to_numeric(m_f_pfc["age"], errors="coerce").fillna(50.0).values
    rin_cov = pd.to_numeric(m_f_pfc["rin"], errors="coerce").fillna(7.0).values
    atten_rows = []
    for mid in ["M05", "M07", "M11", "M24"]:
        sc, _ = score_module_z(ef, MODULE_REGISTRY[mid]["genes"], min_cov=0.5, min_genes=3)
        if sc is None:
            continue
        y = sc.values
        X_raw = np.column_stack([np.ones(len(y)), diag_bin, (age_cov - age_cov.mean()) / max(age_cov.std(), 1e-8), (rin_cov - rin_cov.mean()) / max(rin_cov.std(), 1e-8)])
        X_adj = np.column_stack([X_raw, (xci_arr - xci_arr.mean()) / max(xci_arr.std(), 1e-8)])
        b_raw = np.linalg.lstsq(X_raw, y, rcond=None)[0][1]
        b_adj = np.linalg.lstsq(X_adj, y, rcond=None)[0][1]
        pct_att = round(float((1.0 - abs(b_adj) / max(abs(b_raw), 1e-6)) * 100.0), 2)
        atten_rows.append({
            "module_id": mid, "module_name": MODULE_REGISTRY[mid]["name"],
            "beta_diag_raw": round(float(b_raw), 4), "beta_diag_xci_adj": round(float(b_adj), 4),
            "attenuation_pct": pct_att,
        })
    pd.DataFrame(atten_rows).to_csv(RES_DIR / "111AvC_xci_attenuation.csv", index=False)

    summary = {
        "study_id": "111AvC",
        "title": "X-Chromosome Inactivation Erosion and Female hiPSC Confounding Atlas",
        "gse322198_donor_hierarchy": donor_hierarchy,
        "female_brain_xci_cohort": {"accession": "GSE53987_PFC_Female", "n_female_donors": int(len(f_cols)),
                                    "n_scz": int(diag_bin.sum()), "n_ctrl": int(len(diag_bin) - diag_bin.sum())},
        "xci_proxy_metrics": {"n_x_escape": len(x_escape), "n_x_reactivation": len(x_react), "xist_present": bool("XIST" in ef.index)},
        "autosomal_confounding": conf_df.to_dict(orient="records"),
        "female_9_candidate_xci_enrichment": {
            "n_tested": len(cand_vals),
            "median_abs_rho_candidates": round(float(np.median(cand_vals)), 4) if cand_vals else None,
            "median_abs_rho_background": round(float(np.median(bg_abs_r)), 4) if bg_abs_r else None,
            "mwu_p_greater": float(enr_p) if enr_p is not None else None,
            "per_gene": cand_abs_r,
        },
        "xci_attenuation": atten_rows,
        "bot_miss_codes": [
            "bot_MISS[ORIGINAL_TOP_XCI_STATUS_UNMEASURED]",
            "bot_MISS[XIST_EXPRESSION_NOT_DEFINITIVE_XCI_STATUS]",
            "bot_MISS[GSE322198_GENE_ROW_LABELS_OMITTED_ON_GEO]",
            "bot_MISS[GSE262239_BISMARK_AMPLICON_NOT_RNA_MATRIX]",
        ],
        "rigor_grade": "S4",
        "evidence_tier": "B",
    }
    write_strict_json(RES_DIR / "111AvC_summary.json", summary)
    print(f"  [111AvC] Done: GSE322198={donor_hierarchy['total_geo_records']} records/{donor_hierarchy['unique_donor_cell_lines']} donor lines; Female PFC n={len(f_cols)}, 9-gene XCI enrichment p={enr_p:.4f}")
    return summary
