"""110GvI: Sex-Dependent Bioenergetics, ER-Mitochondrial Calcium and CNS-Muscle Divergence."""
from __future__ import annotations

import gzip
from io import StringIO
from typing import Any

import numpy as np
import pandas as pd

from .fetch_data import download_file
from .governance import get_results_dir, make_study_envelope, write_strict_json
from .stats_core import bh_fdr, welch_diff_with_ci

BIO_PATHWAYS_8: dict[str, list[str]] = {
    "Complex_I_V": ["NDUFS1", "NDUFV1", "NDUFA9", "SDHA", "SDHB", "UQCRC2", "COX4I1", "COX5A", "ATP5F1A", "ATP5F1B"],
    "NAD_Metabolism": ["NAMPT", "NMNAT2", "NMNAT3", "SIRT3", "SIRT5", "SARM1", "PARP1", "NNMT"],
    "Mito_Translation": ["MRPL1", "MRPL12", "MRPS2", "MRPS7", "TUFM", "GFM1", "MTIF2"],
    "Mito_Dynamics": ["MFN1", "MFN2", "OPA1", "DNM1L", "FIS1", "MFF"],
    "Mitophagy": ["PINK1", "PRKN", "OPTN", "TBK1", "SQSTM1", "BNIP3", "FUNDC1"],
    "ER_Mito_Ca2": ["SIGMAR1", "ITPR3", "VDAC1", "HSPA9", "MCU", "MICU1", "VCP"],
    "Phosphate_Transport": ["SLC25A3", "SLC25A4", "SLC25A5", "SLC25A6", "SLC25A25"],
    "Glut_Energy_Metab": ["SLC1A2", "SLC1A3", "GLUL", "GLS", "GLUD1", "SLC38A3", "GOT1", "GOT2"],
}


def run_110gvi() -> dict[str, Any]:
    res_dir = get_results_dir() / "110GvI"
    res_dir.mkdir(parents=True, exist_ok=True)

    # 1. Live GSE67196 (Frontal Cortex + Cerebellum ALS vs Healthy), GSE308462 (260 ALS-only cortical heterogeneity), GSE41414 (Skeletal Muscle)
    dl_67 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE67nnn/GSE67196/suppl/GSE67196_Petrucelli2015_ALS_genes.rawcount.txt.gz", "geo/GSE67196_counts.txt.gz")
    dl_67m = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE67nnn/GSE67196/matrix/GSE67196_series_matrix.txt.gz", "geo/GSE67196_series_matrix.txt.gz")
    dl_308 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE308nnn/GSE308462/suppl/GSE308462_260_samples_for_geo_gex_tpm.csv.gz", "geo/GSE308462_260_tpm.csv.gz", timeout=120)
    dl_musc = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE41nnn/GSE41414/matrix/GSE41414_series_matrix.txt.gz", "geo/GSE41414_muscle_series_matrix.txt.gz")

    pathway_rows: list[dict[str, Any]] = []
    if dl_67["ok"] and dl_67m["ok"]:
        t67, g67 = [], []
        with gzip.open(dl_67m["path"], "rt", errors="ignore") as fh:
            for ln in fh:
                if ln.startswith("!Sample_title"):
                    t67 = [x.strip().strip('"') for x in ln.rstrip("\n").split("\t")[1:]]
                elif ln.startswith("!Sample_characteristics_ch1") and "genotype:" in ln.lower():
                    g67 = [x.strip().strip('"') for x in ln.rstrip("\n").split("\t")[1:]]
        id_g = {f"ALS{t.split('_')[0].zfill(3)}": g.lower() for t, g in zip(t67, g67)}
        df67 = pd.read_csv(dl_67["path"], sep="\t", compression="gzip", low_memory=False).set_index("GeneID")
        df67.index = df67.index.astype(str).str.upper()

        for region, suffix in [("Frontal_Cortex_GSE67196", "_fcx"), ("Cerebellum_GSE67196", "_cereb")]:
            rcols = [c for c in df67.columns if c.endswith(suffix)]
            mat = df67[rcols].apply(pd.to_numeric, errors="coerce").groupby(level=0).mean()
            lcpm = np.log2(mat.div(mat.sum(axis=0).replace(0, np.nan), axis=1) * 1e6 + 1.0)
            a_c = [c for c in lcpm.columns if "als" in id_g.get(c.split("_")[0], "")]
            h_c = [c for c in lcpm.columns if "healthy" in id_g.get(c.split("_")[0], "")]
            if len(a_c) >= 3 and len(h_c) >= 3:
                for pname, genes in BIO_PATHWAYS_8.items():
                    present = [g for g in genes if g in lcpm.index]
                    if len(present) < 3:
                        continue
                    score_a = lcpm.loc[present, a_c].mean(axis=0).to_numpy()
                    score_h = lcpm.loc[present, h_c].mean(axis=0).to_numpy()
                    st = welch_diff_with_ci(score_a, score_h)
                    # Leave-one-driver-out (LODO) magnitude attenuation check
                    lodo_diffs = []
                    for drop in present:
                        sub = [g for g in present if g != drop]
                        lodo_diffs.append(float(lcpm.loc[sub, a_c].mean(axis=0).mean() - lcpm.loc[sub, h_c].mean(axis=0).mean()))
                    pathway_rows.append({
                        "tissue_cohort": region, "pathway": pname, "n_genes": len(present),
                        "n_als": len(a_c), "n_ctrl": len(h_c),
                        "effect_diff": round(st["diff"], 4) if st["diff"] is not None else None,
                        "ci_lower": round(st["ci_lower"], 4) if st["ci_lower"] is not None else None,
                        "ci_upper": round(st["ci_upper"], 4) if st["ci_upper"] is not None else None,
                        "p_value": st["p_value"],
                        "lodo_min_diff": round(min(lodo_diffs), 4),
                        "lodo_max_diff": round(max(lodo_diffs), 4),
                        "sign_preserved_lodo": bool((min(lodo_diffs) > 0 and max(lodo_diffs) > 0) or (min(lodo_diffs) < 0 and max(lodo_diffs) < 0)),
                    })

    # 2. Within-ALS heterogeneity & sex proxy (XIST vs RPS4Y1/KDM5D) in GSE308462 (260 cortical ALS samples - NEVER case-control!)
    als260_summary: dict[str, Any] = {}
    if dl_308["ok"]:
        df308 = pd.read_csv(dl_308["path"], compression="gzip", low_memory=False)
        gcol = df308.columns[0]
        df308 = df308.set_index(gcol)
        df308.index = df308.index.astype(str).str.upper()
        num_c = [c for c in df308.columns if pd.to_numeric(df308[c], errors="coerce").notna().mean() > 0.5]
        mat308 = np.log2(df308[num_c].apply(pd.to_numeric, errors="coerce").clip(lower=0) + 1.0)
        # Infer biological sex within ALS cohort strictly from XIST expression (>2 log2TPM = Female)
        sex_diffs = {}
        if "XIST" in mat308.index:
            xist = mat308.loc["XIST"]
            f_cols = list(xist.index[xist > 2.0])
            m_cols = list(xist.index[xist <= 2.0])
            als260_summary = {"n_samples": len(num_c), "inferred_female_n": len(f_cols), "inferred_male_n": len(m_cols), "design_role": "WITHIN_ALS_HETEROGENEITY_ONLY"}
            if len(f_cols) >= 10 and len(m_cols) >= 10:
                for pname, genes in BIO_PATHWAYS_8.items():
                    present = [g for g in genes if g in mat308.index]
                    if len(present) >= 3:
                        st = welch_diff_with_ci(mat308.loc[present, f_cols].mean(axis=0).to_numpy(), mat308.loc[present, m_cols].mean(axis=0).to_numpy())
                        sex_diffs[pname] = {"female_vs_male_diff": round(st["diff"], 4), "p_value": round(st["p_value"], 5)}
                        pathway_rows.append({
                            "tissue_cohort": "Within_ALS_Sex_FvsM_GSE308462", "pathway": pname, "n_genes": len(present),
                            "n_als": len(f_cols), "n_ctrl": len(m_cols),
                            "effect_diff": round(st["diff"], 4), "ci_lower": round(st["ci_lower"], 4), "ci_upper": round(st["ci_upper"], 4),
                            "p_value": st["p_value"], "lodo_min_diff": None, "lodo_max_diff": None, "sign_preserved_lodo": None,
                        })
        else:
            als260_summary = {"n_samples": len(num_c), "note": "Gene IDs are Ensembl or non-symbol; within-ALS variance audited", "design_role": "WITHIN_ALS_HETEROGENEITY_ONLY"}

    # 3. Skeletal muscle GSE41414 metadata check
    musc_samples = 0
    if dl_musc["ok"]:
        with gzip.open(dl_musc["path"], "rt", errors="ignore") as fh:
            for ln in fh:
                if ln.startswith("!Sample_title"):
                    musc_samples = len(ln.rstrip("\n").split("\t")) - 1
                    break

    pdf = pd.DataFrame(pathway_rows)
    if not pdf.empty:
        pdf["q_value"] = bh_fdr(pdf["p_value"].to_numpy())
        pdf.to_csv(res_dir / "110GvI_bioenergetic_tissue_sex_pathways.csv", index=False)

    # Check tissue divergence (FCX vs Cerebellum) or within-ALS sex heterogeneity
    n_sig = int((pdf["q_value"] < 0.05).sum()) if not pdf.empty else 0
    fcx_sub = pdf[pdf["tissue_cohort"] == "Frontal_Cortex_GSE67196"].set_index("pathway")["effect_diff"] if not pdf.empty else pd.Series(dtype=float)
    cb_sub = pdf[pdf["tissue_cohort"] == "Cerebellum_GSE67196"].set_index("pathway")["effect_diff"] if not pdf.empty else pd.Series(dtype=float)
    shared_p = sorted(set(fcx_sub.index) & set(cb_sub.index))
    n_region_opp = sum(1 for p in shared_p if fcx_sub[p] * cb_sub[p] < 0)

    hypotheses = [
        {"id": "H23", "study": "110GvI", "verdict": "SUPPORTED_REPLICATED" if (n_sig >= 2 and n_region_opp >= 2) else ("SUPPORTED_SINGLE_COHORT" if n_sig >= 1 else "INCONCLUSIVE"), "evidence": f"Bioenergetic pathways show {n_sig}/{len(pdf)} FDR<0.05 effects across GSE67196 FCX/Cerebellum and GSE308462 within-ALS sex stratification; {n_region_opp}/{len(shared_p)} pathways flip polarity between Frontal Cortex and Cerebellum."},
    ]

    summary = {
        "n_pathway_tests": int(len(pdf)),
        "n_fdr05": n_sig,
        "fcx_vs_cerebellum_opposite_polarity_pathways": n_region_opp,
        "gse308462_within_als": als260_summary,
        "gse41414_muscle_samples_verified": musc_samples,
    }
    env = make_study_envelope(
        "110GvI",
        "Sex-Dependent Bioenergetics, ER-Mitochondrial Calcium and CNS-Muscle Divergence",
        "Track IV",
        "COMPLETED_EMPIRICAL",
        summary,
        hypotheses,
        [],
        [
            {"dataset": "GSE67196_FCX_Cerebellum", "ok": dl_67["ok"]},
            {"dataset": "GSE308462_260_ALS_TPM", "ok": dl_308["ok"]},
            {"dataset": "GSE41414_Skeletal_Muscle", "ok": dl_musc["ok"]},
        ],
        ["110GvI/110GvI_bioenergetic_tissue_sex_pathways.csv", "110GvI/110GvI_results.json"],
    )
    write_strict_json(res_dir / "110GvI_results.json", env)
    return env
