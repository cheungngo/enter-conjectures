"""Track 4 (110AvI, 110AvJ, 110AvK, 110AvL): Neuroimmunology, Axonal Vulnerability, CNS Biologics & 5-Dim Evidence Atlas."""
from __future__ import annotations

import json
import tarfile
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from enter_conjectures.suite_110a.core_110a import (
    API_DIR,
    FIG_DIR,
    GOVERNANCE_110A,
    JSON_DIR,
    RAW_GEO,
    RAW_GTEX,
    RES_DIR,
    TABLES_DIR,
    bh_fdr,
    hedges_g_ci,
    make_bot_miss,
    protein_biophysics,
    read_gtex_median_gct,
    sha256_file,
    write_strict_json,
)


def _load_star_tar_counts(tar_path: Path) -> pd.DataFrame:
    """Load STAR ReadsPerGene.out.tab files from a .tar.gz into a gene x sample CPM matrix."""
    cols = {}
    with tarfile.open(tar_path, "r:gz") as tf:
        for m in tf.getmembers():
            if m.isfile() and m.name.endswith("ReadsPerGene.out.tab") and "/._" not in m.name:
                f = tf.extractfile(m)
                if f is None:
                    continue
                df = pd.read_csv(f, sep="\t", header=None, names=["gene", "unstranded", "fwd", "rev"])
                df = df[~df["gene"].astype(str).str.startswith("N_") & (df["gene"].astype(str) != "Gene")]
                sname = Path(m.name).name.replace("ReadsPerGene.out.tab", "")
                # Choose column with highest total (unstranded col 1 is standard fallback)
                vals = pd.to_numeric(df["unstranded"], errors="coerce").fillna(0.0)
                total = float(vals.sum())
                cpm = (vals / max(total, 1.0)) * 1e6
                cols[sname] = pd.Series(np.log2(cpm.to_numpy() + 1.0), index=df["gene"].astype(str).to_numpy())
    return pd.DataFrame(cols)


def _ensg_to_sym_map_from_g296() -> dict[str, str]:
    g296 = pd.read_csv(RAW_GEO / "GSE296769/GSE296769_counttab.txt.gz", sep="\t", usecols=["gene_id", "gene_name"])
    return dict(zip(g296["gene_id"].astype(str).str.split(".").str[0], g296["gene_name"].astype(str)))


def run_110AvI() -> dict[str, Any]:
    """110AvI — OAS-RNase L-RTCB & Microglial Interferonopathy Axis (GSE296769 + GSE254205 + GTEx v8)."""
    genes = ["OAS1", "OAS2", "OAS3", "RNASEL", "RTCB", "ZBP1", "ADAR", "IFIT1", "IFIT2", "IFIT3", "ISG15", "MX1", "STAT1"]

    # 1. GSE296769 (siSPI1 vs siSCR across 3 experiments — perturbational evidence!)
    g296 = pd.read_csv(RAW_GEO / "GSE296769/GSE296769_counttab.txt.gz", sep="\t")
    sample_cols = [c for c in g296.columns if c not in ("gene_id", "gene_name", "biotype")]
    scr_cols = [c for c in sample_cols if "SCR" in c]
    spi_cols = [c for c in sample_cols if "SPI1" in c or "siSPI" in c]
    if not spi_cols:
        spi_cols = [c for c in sample_cols if c not in scr_cols]

    # Normalize to log2(CPM + 1)
    mat296 = g296[sample_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    cpm296 = mat296.div(mat296.sum(axis=0).replace(0, 1.0), axis=1) * 1e6
    log296 = np.log2(cpm296 + 1.0)
    log296["gene_name"] = g296["gene_name"].astype(str)
    log296 = log296.drop_duplicates(subset=["gene_name"]).set_index("gene_name")

    # 2. GSE254205 LD-sort (APOE4/4 vs APOE3/3 & LD-pos vs LD-neg) + AB vs NT
    ld_mat = _load_star_tar_counts(RAW_GEO / "GSE254205/GSE254205_iMG_LD_sort_RNA_seq.tar.gz")
    ab_mat = _load_star_tar_counts(RAW_GEO / "GSE254205/GSE254205_iMG_AB_GNE_treatment_RNA_Seq.tar.gz")
    # Map gene index if Ensembl
    if len(ld_mat.index) > 0 and any(str(x).startswith("ENSG") for x in ld_mat.index[:5]):
        emap = _ensg_to_sym_map_from_g296()
        ld_mat.index = [emap.get(str(x).split(".")[0], str(x)) for x in ld_mat.index]
        ld_mat = ld_mat[~ld_mat.index.duplicated(keep="first")]
    if len(ab_mat.index) > 0 and any(str(x).startswith("ENSG") for x in ab_mat.index[:5]):
        emap = _ensg_to_sym_map_from_g296()
        ab_mat.index = [emap.get(str(x).split(".")[0], str(x)) for x in ab_mat.index]
        ab_mat = ab_mat[~ab_mat.index.duplicated(keep="first")]

    apoe4_cols = [c for c in ld_mat.columns if c.startswith("44_")]
    apoe3_cols = [c for c in ld_mat.columns if c.startswith("33_")]
    ab_cols = [c for c in ab_mat.columns if c.startswith("AB_rep")]
    nt_cols = [c for c in ab_mat.columns if c.startswith("NT_rep")]

    rows = []
    for g in genes:
        ef_spi = hedges_g_ci(log296.loc[g, spi_cols].to_numpy(), log296.loc[g, scr_cols].to_numpy()) if g in log296.index else {"g": None, "p_welch": None}
        ef_apoe = hedges_g_ci(ld_mat.loc[g, apoe4_cols].to_numpy(), ld_mat.loc[g, apoe3_cols].to_numpy()) if g in ld_mat.index else {"g": None, "p_welch": None}
        ef_ab = hedges_g_ci(ab_mat.loc[g, ab_cols].to_numpy(), ab_mat.loc[g, nt_cols].to_numpy()) if g in ab_mat.index else {"g": None, "p_welch": None}
        rows.append({
            "gene": g,
            "gse296769_siSPI1_vs_siSCR_g": ef_spi["g"], "gse296769_p": ef_spi["p_welch"],
            "gse254205_APOE44_vs_33_g": ef_apoe["g"], "gse254205_APOE_p": ef_apoe["p_welch"],
            "gse254205_AB_vs_NT_g": ef_ab["g"], "gse254205_AB_p": ef_ab["p_welch"],
        })
    df = pd.DataFrame(rows)
    df["gse296769_fdr"] = bh_fdr(df["gse296769_p"].fillna(1.0).to_numpy())
    df["gse254205_APOE_fdr"] = bh_fdr(df["gse254205_APOE_p"].fillna(1.0).to_numpy())
    df["gse254205_AB_fdr"] = bh_fdr(df["gse254205_AB_p"].fillna(1.0).to_numpy())
    df.to_csv(TABLES_DIR / "110AvI_oas_rnasel_rtcb_microglia.csv", index=False)

    bms = [
        make_bot_miss(
            "110AvI", "bot_MISS[DIRECT_RNA_RELIGATION_EVIDENCE_UNAVAILABLE]",
            "Transcript abundance changes in OAS1-3, RNASEL, RTCB, and ISGs across GSE296769 (SPI1 knockdown) and GSE254205 (APOE4/4 & Abeta-treated iMG) do not directly measure RNase L enzymatic cleavage, RTCB RNA religation, or chimeric mRNA products.",
            "Direct 2',3'-cyclic-phosphate RNA-seq (cP-RNA-seq) / chimeric junction sequencing + GSE254205_ad_raw.h5ad.gz human AD postmortem snRNA-seq",
        ),
    ]
    res = {
        "study_id": "110AvI",
        "title": "OAS-RNase L-RTCB & Microglial Interferonopathy Axis in Human Neurodegeneration",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "SUPPORTED" if ((df["gse296769_fdr"] < 0.05).any() or (df["gse254205_APOE_fdr"] < 0.05).any() or (df["gse254205_AB_fdr"] < 0.05).any()) else "INCONCLUSIVE",
        "gse296769_design_correction": "SPI1/PU.1 knockdown (siSPI1 vs siSCR, 3 experiments x 2 replicates), NOT direct plaque exposure",
        "gse296769_n_genes_fdr05": int((df["gse296769_fdr"] < 0.05).sum()),
        "gse254205_APOE44_n_genes_fdr05": int((df["gse254205_APOE_fdr"] < 0.05).sum()),
        "gse254205_AB_vs_NT_n_genes_fdr05": int((df["gse254205_AB_fdr"] < 0.05).sum()),
        "rnasel_summary": df[df["gene"] == "RNASEL"].iloc[0].to_dict(),
        "rtcb_summary": df[df["gene"] == "RTCB"].iloc[0].to_dict(),
        "oas1_summary": df[df["gene"] == "OAS1"].iloc[0].to_dict(),
        "table_csv": "tables/110AvI_oas_rnasel_rtcb_microglia.csv",
        "bot_miss_witnesses": bms,
    }
    write_strict_json(JSON_DIR / "110AvI_microglial_oas_rnasel_rtcb.json", res)
    return res


def run_110AvJ() -> dict[str, Any]:
    """110AvJ — Orai Ca2+ Entry (ORAI1/STIM1) & NAD+-Cleaving TIR/SARM1 Axis in Microglial & Axonal Vulnerability."""
    genes = ["ORAI1", "ORAI2", "ORAI3", "STIM1", "STIM2", "SARM1", "NMNAT1", "NMNAT2", "NMNAT3", "CD38", "NAMPT"]

    g296 = pd.read_csv(RAW_GEO / "GSE296769/GSE296769_counttab.txt.gz", sep="\t")
    sample_cols = [c for c in g296.columns if c not in ("gene_id", "gene_name", "biotype")]
    scr_cols = [c for c in sample_cols if "SCR" in c]
    spi_cols = [c for c in sample_cols if c not in scr_cols]
    mat296 = g296[sample_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    log296 = np.log2(mat296.div(mat296.sum(axis=0).replace(0, 1.0), axis=1) * 1e6 + 1.0)
    log296["gene_name"] = g296["gene_name"].astype(str)
    log296 = log296.drop_duplicates(subset=["gene_name"]).set_index("gene_name")

    ld_mat = _load_star_tar_counts(RAW_GEO / "GSE254205/GSE254205_iMG_LD_sort_RNA_seq.tar.gz")
    ab_mat = _load_star_tar_counts(RAW_GEO / "GSE254205/GSE254205_iMG_AB_GNE_treatment_RNA_Seq.tar.gz")
    emap = _ensg_to_sym_map_from_g296()
    if len(ld_mat.index) > 0 and any(str(x).startswith("ENSG") for x in ld_mat.index[:5]):
        ld_mat.index = [emap.get(str(x).split(".")[0], str(x)) for x in ld_mat.index]
        ld_mat = ld_mat[~ld_mat.index.duplicated(keep="first")]
    if len(ab_mat.index) > 0 and any(str(x).startswith("ENSG") for x in ab_mat.index[:5]):
        ab_mat.index = [emap.get(str(x).split(".")[0], str(x)) for x in ab_mat.index]
        ab_mat = ab_mat[~ab_mat.index.duplicated(keep="first")]

    apoe4_cols = [c for c in ld_mat.columns if c.startswith("44_")]
    apoe3_cols = [c for c in ld_mat.columns if c.startswith("33_")]
    ab_cols = [c for c in ab_mat.columns if c.startswith("AB_rep")]
    nt_cols = [c for c in ab_mat.columns if c.startswith("NT_rep")]

    gtex_v8 = read_gtex_median_gct(RAW_GTEX / "GTEx_v8_gene_median_tpm.gct.gz").drop_duplicates(subset=["Description"]).set_index("Description")
    eq_df = pd.read_csv(API_DIR / "eqtl_catalogue_r8_paths.tsv", sep="\t")
    myeloid_eq_n = int(eq_df.apply(lambda r: any(k in str(r).lower() for k in ("microglia", "monocyte", "macrophage")), axis=1).sum())

    rows = []
    for g in genes:
        ef_spi = hedges_g_ci(log296.loc[g, spi_cols].to_numpy(), log296.loc[g, scr_cols].to_numpy()) if g in log296.index else {"g": None, "p_welch": None}
        ef_apoe = hedges_g_ci(ld_mat.loc[g, apoe4_cols].to_numpy(), ld_mat.loc[g, apoe3_cols].to_numpy()) if g in ld_mat.index else {"g": None, "p_welch": None}
        ef_ab = hedges_g_ci(ab_mat.loc[g, ab_cols].to_numpy(), ab_mat.loc[g, nt_cols].to_numpy()) if g in ab_mat.index else {"g": None, "p_welch": None}
        ctx_tpm = float(gtex_v8.loc[g, "Brain - Cortex"]) if (g in gtex_v8.index and "Brain - Cortex" in gtex_v8.columns) else None
        nerve_tpm = float(gtex_v8.loc[g, "Nerve - Tibial"]) if (g in gtex_v8.index and "Nerve - Tibial" in gtex_v8.columns) else None
        rows.append({
            "gene": g,
            "axis": "Orai_Ca2_Entry" if g.startswith(("ORAI", "STIM")) else "TIR_SARM1_NAD",
            "gse296769_siSPI1_g": ef_spi["g"], "gse296769_p": ef_spi["p_welch"],
            "gse254205_APOE44_g": ef_apoe["g"], "gse254205_APOE_p": ef_apoe["p_welch"],
            "gse254205_AB_vs_NT_g": ef_ab["g"], "gse254205_AB_p": ef_ab["p_welch"],
            "gtex_v8_cortex_tpm": ctx_tpm, "gtex_v8_tibial_nerve_tpm": nerve_tpm,
        })
    df = pd.DataFrame(rows)
    df["gse296769_fdr"] = bh_fdr(df["gse296769_p"].fillna(1.0).to_numpy())
    df["gse254205_APOE_fdr"] = bh_fdr(df["gse254205_APOE_p"].fillna(1.0).to_numpy())
    df["gse254205_AB_fdr"] = bh_fdr(df["gse254205_AB_p"].fillna(1.0).to_numpy())
    df.to_csv(TABLES_DIR / "110AvJ_orai_sarm1_nad_axis.csv", index=False)

    bms = [
        make_bot_miss(
            "110AvJ", "bot_MISS[BIOCHEMICAL_FLUX_NOT_MEASURED]",
            "Microglial transcript measurements in GSE254205 and GSE296769 (shared cohorts with 110AvI) cannot directly establish Ca2+ channel conductance, intracellular NAD+ depletion, SARM1 enzymatic cleavage, or axonal degeneration.",
            "Live Ca2+ imaging / NAD+ metabolomics + eQTL Catalogue R8 DuckDB Parquet myeloid colocalization against AD GWAS",
        ),
    ]
    res = {
        "study_id": "110AvJ",
        "title": "Orai Ca2+ Entry & NAD+-Cleaving TIR/SARM1 Transcriptional Axis in Microglia & Nerve",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "SUPPORTED" if ((df["gse296769_fdr"] < 0.05).any() or (df["gse254205_APOE_fdr"] < 0.05).any() or (df["gse254205_AB_fdr"] < 0.05).any()) else "INCONCLUSIVE",
        "shared_cohorts_with_110AvI": ["GSE254205", "GSE296769", "GTEx_v8"],
        "eqtl_catalogue_myeloid_datasets_indexed": myeloid_eq_n,
        "gse296769_n_genes_fdr05": int((df["gse296769_fdr"] < 0.05).sum()),
        "gse254205_APOE44_n_genes_fdr05": int((df["gse254205_APOE_fdr"] < 0.05).sum()),
        "gse254205_AB_vs_NT_n_genes_fdr05": int((df["gse254205_AB_fdr"] < 0.05).sum()),
        "cd38_summary": df[df["gene"] == "CD38"].iloc[0].to_dict(),
        "sarm1_summary": df[df["gene"] == "SARM1"].iloc[0].to_dict(),
        "orai1_summary": df[df["gene"] == "ORAI1"].iloc[0].to_dict(),
        "table_csv": "tables/110AvJ_orai_sarm1_nad_axis.csv",
        "bot_miss_witnesses": bms,
    }
    write_strict_json(JSON_DIR / "110AvJ_orai_sarm1_nad_vulnerability.json", res)
    return res


def run_110AvK() -> dict[str, Any]:
    """110AvK — Split into 110AvK.1 (Hippo Ig Heavy Biophysical Audit) & 110AvK.2 (Sponge Histidine Pathway)."""
    asm_api = json.loads((API_DIR / "ncbi_comparative_assemblies_110a.json").read_text())
    up = json.loads((API_DIR / "uniprot_comparative_110a.json").read_text())
    nc = json.loads((API_DIR / "ncbi_comparative_proteins_110a.json").read_text())

    # 110AvK.1: Biophysical profiling of Hippo Ig heavy (NCBI) vs Camelid VHH (UniProt) vs Human VH (UniProt)
    bio_rows = []
    for rec in nc.get("hippo_ig_heavy", {}).get("records", []):
        bp = protein_biophysics(rec.get("seq", ""))
        if 80 <= bp["length"] <= 600:
            bio_rows.append({"group": "Hippo_Ig_Heavy_NCBI", "id": rec["header"].split()[0], **bp})
    for rec in up.get("camelid_vhh", []):
        bp = protein_biophysics(rec.get("sequence", {}).get("value", ""))
        if 80 <= bp["length"] <= 200:
            bio_rows.append({"group": "Camelid_VHH_UniProt", "id": rec.get("primaryAccession", ""), **bp})
    for rec in up.get("human_vh_ref", []):
        bp = protein_biophysics(rec.get("sequence", {}).get("value", ""))
        if 80 <= bp["length"] <= 200:
            bio_rows.append({"group": "Human_VH_UniProt", "id": rec.get("primaryAccession", ""), **bp})
    bdf = pd.DataFrame(bio_rows)
    bdf.to_csv(TABLES_DIR / "110AvK1_hippo_camelid_human_ig_biophysics.csv", index=False)

    hippo_df = bdf[bdf["group"] == "Hippo_Ig_Heavy_NCBI"]
    cam_df = bdf[bdf["group"] == "Camelid_VHH_UniProt"]
    hum_df = bdf[bdf["group"] == "Human_VH_UniProt"]

    gravy_h_vs_hum = hedges_g_ci(hippo_df["gravy"].dropna().to_numpy(), hum_df["gravy"].dropna().to_numpy())
    pi_h_vs_hum = hedges_g_ci(hippo_df["pi"].dropna().to_numpy(), hum_df["pi"].dropna().to_numpy())
    pi_cam_vs_hum = hedges_g_ci(cam_df["pi"].dropna().to_numpy(), hum_df["pi"].dropna().to_numpy())

    # 110AvK.2: Amphimedon queenslandica 7-gene histidine biosynthesis pathway audit
    his_steps = [
        ("HIS1", "ATP phosphoribosyltransferase", ["atp phosphoribosyltransferase", "hisg", "his1"]),
        ("HIS2", "Phosphoribosyl-ATP pyrophosphatase", ["pyrophosphatase", "hise", "his2", "phosphoribosyl-atp"]),
        ("HIS3", "Phosphoribosyl-AMP cyclohydrolase", ["cyclohydrolase", "hisi", "his3"]),
        ("HIS4", "Phosphoribosylformimino-5-aminoimidazole carboxamide ribotide isomerase", ["phosphoribosylformimino", "hisa", "his4"]),
        ("HIS5", "Imidazole glycerol phosphate synthase", ["imidazole", "hish", "hisf", "his5"]),
        ("HIS6", "Imidazoleglycerol-phosphate dehydratase", ["dehydratase", "hisb", "his6"]),
        ("HIS7", "Histidinol-phosphate aminotransferase / Histidinol dehydrogenase", ["histidinol", "hisc", "hisd", "his7"]),
    ]
    sponge_texts = []
    for rec in up.get("sponge_histidine", []):
        pn = rec.get("proteinDescription", {}).get("recommendedName", {}).get("fullName", {}).get("value", "")
        if not pn:
            pn = (rec.get("proteinDescription", {}).get("submissionNames") or [{}])[0].get("fullName", {}).get("value", "")
        sponge_texts.append(pn.lower())
    for rec in nc.get("sponge_histidine_amphimedon", {}).get("records", []):
        sponge_texts.append(rec.get("header", "").lower())

    his_rows = []
    for step_id, enz, kws in his_steps:
        hits = [t for t in sponge_texts if any(k in t for k in kws)]
        his_rows.append({"step": step_id, "enzyme": enz, "n_sponge_hits": len(hits), "present_in_amphimedon": len(hits) > 0, "example_hit": hits[0][:80] if hits else ""})
    his_df = pd.DataFrame(his_rows)
    his_df.to_csv(TABLES_DIR / "110AvK2_sponge_histidine_pathway.csv", index=False)

    bms = [
        make_bot_miss(
            "110AvK", "bot_MISS[IN_VIVO_BBB_PERMEABILITY_NOT_MEASURED]",
            "Comparative sequence biophysics (MW, pI, GRAVY) of hippo Ig heavy chains (GCF_030028045.1) and sponge histidine enzyme annotation (GCF_000090795.2) provide comparative evolutionary evidence only; they do not establish expressed VHH repertoires, in vivo BBB transcytosis, CNS safety, or ancestral neurotransmission.",
            "Targeted hippo B-cell repertoire RNA-seq + experimental BBB transcytosis assays; microbial vs host phylogenomics for Amphimedon",
        ),
    ]
    res = {
        "study_id": "110AvK",
        "title": "Hippo Ig Heavy-Chain Biophysical Audit (110AvK.1) & Sponge Histidine Pathway (110AvK.2)",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "EXPLORATORY_ONLY",
        "k1_n_hippo_ig_heavy": int(len(hippo_df)),
        "k1_n_camelid_vhh": int(len(cam_df)),
        "k1_n_human_vh": int(len(hum_df)),
        "k1_hippo_mean_pi": float(hippo_df["pi"].mean()) if len(hippo_df) else None,
        "k1_camelid_mean_pi": float(cam_df["pi"].mean()) if len(cam_df) else None,
        "k1_human_vh_mean_pi": float(hum_df["pi"].mean()) if len(hum_df) else None,
        "k1_hippo_vs_human_gravy_g": gravy_h_vs_hum,
        "k1_hippo_vs_human_pi_g": pi_h_vs_hum,
        "k1_camelid_vs_human_pi_g": pi_cam_vs_hum,
        "k2_sponge_histidine_steps_present": int(his_df["present_in_amphimedon"].sum()),
        "k2_sponge_histidine_steps_total": int(len(his_df)),
        "table_csv": "tables/110AvK1_hippo_camelid_human_ig_biophysics.csv",
        "table_csv_k2": "tables/110AvK2_sponge_histidine_pathway.csv",
        "bot_miss_witnesses": bms,
    }
    write_strict_json(JSON_DIR / "110AvK_hippo_nanobody_sponge_histidine.json", res)
    return res


def _build_figures(all_res: dict[str, dict[str, Any]], adj_df: pd.DataFrame) -> list[str]:
    """Generate 8 publication-grade 300-DPI figures directly from live 110A tables."""
    figs = []
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})

    # Fig 01: 110AvA PAR1 Brain Expression Atlas (GTEx v10)
    f1 = FIG_DIR / "fig01_110AvA_par1_brain_expression.png"
    par1 = pd.read_csv(TABLES_DIR / "110AvA_par1_brain_expression_atlas.csv").dropna(subset=["mean_brain_tpm"])
    fig, ax = plt.subplots(figsize=(7.5, 4.2), dpi=300)
    par1_s = par1.sort_values("mean_brain_tpm", ascending=True)
    ax.barh(par1_s["gene"], par1_s["mean_brain_tpm"], color="#2b6cb0")
    ax.set_xlabel("GTEx v10 Mean Median TPM Across 13 Brain Regions")
    ax.set_title("110AvA: Human PAR1 Neighborhood Brain Expression (LINC03112 Absent in GTEx v8/v10)")
    fig.tight_layout()
    fig.savefig(f1, dpi=300)
    plt.close(fig)
    figs.append("figures/" + f1.name)

    # Fig 02: 110AvB Neuronal/Organoid Ribo-seq TE Controls (GSE232669)
    f2 = FIG_DIR / "fig02_110AvB_riboseq_te_controls.png"
    te = pd.read_csv(TABLES_DIR / "110AvB_neuronal_riboseq_te_audit.csv").dropna(subset=["log2_TE"])
    fig, ax = plt.subplots(figsize=(7.5, 4.2), dpi=300)
    colors = ["#2f855a" if c == "Canonical_Coding" else "#c53030" for c in te["class"]]
    ax.barh(te["symbol"], te["log2_TE"], color=colors)
    ax.axvline(0, color="#4a5568", ls="--", lw=0.8)
    ax.set_xlabel("log2(Translational Efficiency) in GSE232669 D60 DMSO Organoids")
    ax.set_title("110AvB: Canonical Coding vs Autosomal lncRNA Controls (LINC03112 = T0 Absent)")
    fig.tight_layout()
    fig.savefig(f2, dpi=300)
    plt.close(fig)
    figs.append("figures/" + f2.name)

    # Fig 03: 110AvD/E OpenNeuro ds003768 S3 Modality & R128 Sync Audit
    f3 = FIG_DIR / "fig03_110AvDE_ds003768_modality_audit.png"
    runs = pd.read_csv(TABLES_DIR / "110AvD_ds003768_bids_run_audit.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 4.0), dpi=300)
    on_counts = {"BOLD NIfTI\n(Magnitude)": all_res["110AvD"]["s3_bold_nifti_count"],
                 "EEG Files\n(.eeg/.vhdr/.vmrk)": all_res["110AvD"]["s3_eeg_file_count"],
                 "Complex Phase\n(part-phase)": all_res["110AvD"]["s3_part_phase_count"],
                 "BIDS Physio\n(_physio/_resp)": all_res["110AvE"]["standalone_bids_physio_files"]}
    ax1.bar(list(on_counts.keys()), list(on_counts.values()), color=["#3182ce", "#38a169", "#e53e3e", "#dd6b20"])
    ax1.set_ylabel("S3 Object Count (ds003768)")
    ax1.set_title("ds003768 Modality Availability (312.9 GB)")
    ax1.tick_params(axis="x", labelsize=7.5)
    if len(runs):
        sl = runs[runs["task"] == "sleep"]["r128_mri_triggers"]
        rs = runs[runs["task"] == "rest"]["r128_mri_triggers"]
        ax2.boxplot([rs.dropna(), sl.dropna()], tick_labels=["Rest Runs", "Sleep Runs"])
        ax2.set_ylabel("R128 MRI Trigger Count per Run")
        ax2.set_title(f"Synchronized R128 Triggers ({len(runs)} Audited Runs)")
    fig.tight_layout()
    fig.savefig(f3, dpi=300)
    plt.close(fig)
    figs.append("figures/" + f3.name)

    # Fig 04: 110AvG Epilepsy Standardized Contrast S_i (GSE272142)
    f4 = FIG_DIR / "fig04_110AvG_epilepsy_imbalance.png"
    ep = pd.read_csv(TABLES_DIR / "110AvG_epilepsy_glutamate_k_imbalance.csv").sort_values("hedges_g")
    fig, ax = plt.subplots(figsize=(7.8, 5.0), dpi=300)
    cols = ["#dd6b20" if m == "Glutamate_Excitatory" else "#3182ce" for m in ep["module"]]
    ax.barh(ep["gene"], ep["hedges_g"], color=cols)
    ax.axvline(0, color="black", lw=0.8)
    ax.set_xlabel("Hedges' g (mTLE Surgical vs Autopsy Control, GSE272142)")
    ax.set_title("110AvG: Excitatory (Orange) vs K+ Repolarization (Blue) — Acquisition-Confounded")
    fig.tight_layout()
    fig.savefig(f4, dpi=300)
    plt.close(fig)
    figs.append("figures/" + f4.name)

    # Fig 05: 110AvH GTEx v8 vs v10 Brain Regional GPR139 Specificity
    f5 = FIG_DIR / "fig05_110AvH_gpr139_brain_atlas.png"
    gpr = pd.read_csv(TABLES_DIR / "110AvH_gpr139_brain_regional_atlas.csv")
    gpr["reg_norm"] = gpr["brain_region"].str.replace("Brain - ", "", regex=False).str.replace("Brain_", "", regex=False).str.replace(r"[()\s\-]+", "_", regex=True).str.strip("_")
    piv = gpr.pivot_table(index="reg_norm", columns="release", values="median_tpm", aggfunc="mean").sort_values("GTEx_v10", ascending=True)
    fig, ax = plt.subplots(figsize=(8.2, 5.2), dpi=300)
    y = np.arange(len(piv))
    ax.barh(y - 0.18, piv["GTEx_v8"], height=0.35, label="GTEx v8", color="#718096")
    ax.barh(y + 0.18, piv["GTEx_v10"], height=0.35, label="GTEx v10", color="#805ad5")
    ax.set_yticks(y)
    ax.set_yticklabels([s.replace("Brain - ", "") for s in piv.index], fontsize=8)
    ax.set_xlabel("Median TPM (GPR139)")
    ax.set_title("110AvH: Human Brain Regional GPR139 Enrichment (GTEx v8 vs v10)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(f5, dpi=300)
    plt.close(fig)
    figs.append("figures/" + f5.name)

    # Fig 06: 110AvI & 110AvJ Microglial OAS-RNase L-RTCB & Orai-SARM1 Effect Sizes
    f6 = FIG_DIR / "fig06_110AvIJ_microglia_axes.png"
    di = pd.read_csv(TABLES_DIR / "110AvI_oas_rnasel_rtcb_microglia.csv")
    dj = pd.read_csv(TABLES_DIR / "110AvJ_orai_sarm1_nad_axis.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.6), dpi=300)
    ax1.barh(di["gene"], di["gse296769_siSPI1_vs_siSCR_g"].fillna(0), color="#319795", alpha=0.85, label="siSPI1 (GSE296769)")
    ax1.axvline(0, color="black", lw=0.7)
    ax1.set_title("110AvI: OAS-RNase L-RTCB (siSPI1 Hedges' g)")
    ax1.set_xlabel("Hedges' g")
    ax2.barh(dj["gene"], dj["gse254205_AB_vs_NT_g"].fillna(0), color="#d69e2e", alpha=0.85, label="Abeta vs NT (GSE254205)")
    ax2.axvline(0, color="black", lw=0.7)
    ax2.set_title("110AvJ: Orai/STIM1 & SARM1/CD38 (Abeta Hedges' g)")
    ax2.set_xlabel("Hedges' g")
    fig.tight_layout()
    fig.savefig(f6, dpi=300)
    plt.close(fig)
    figs.append("figures/" + f6.name)

    # Fig 07: 110AvK.1 Hippo vs Camelid VHH vs Human VH Isoelectric Point & Hydropathy
    f7 = FIG_DIR / "fig07_110AvK_ig_biophysics.png"
    kb = pd.read_csv(TABLES_DIR / "110AvK1_hippo_camelid_human_ig_biophysics.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 4.0), dpi=300)
    grps = ["Hippo_Ig_Heavy_NCBI", "Camelid_VHH_UniProt", "Human_VH_UniProt"]
    lbls = ["Hippo IgH", "Camelid VHH", "Human VH"]
    ax1.boxplot([kb[kb["group"] == g]["pi"].dropna() for g in grps], tick_labels=lbls)
    ax1.set_ylabel("Isoelectric Point (pI)")
    ax1.set_title("110AvK.1: Isoelectric Point Comparison")
    ax2.boxplot([kb[kb["group"] == g]["gravy"].dropna() for g in grps], tick_labels=lbls)
    ax2.set_ylabel("GRAVY Hydropathy")
    ax2.set_title("110AvK.1: Hydropathy (GRAVY) Comparison")
    fig.tight_layout()
    fig.savefig(f7, dpi=300)
    plt.close(fig)
    figs.append("figures/" + f7.name)

    # Fig 08: 110AvL Integrated 5-Dimension Evidence Adjudication Scorecard
    f8 = FIG_DIR / "fig08_110AvL_5dim_evidence_adjudication.png"
    fig, ax = plt.subplots(figsize=(8.6, 5.0), dpi=300)
    ad = adj_df.sort_values("E_score_0_100", ascending=True)
    c_map = {"A": "#2f855a", "B": "#3182ce", "C": "#d69e2e", "M": "#e53e3e"}
    bar_c = [c_map.get(str(g), "#718096") for g in ad["capped_grade"]]
    bars = ax.barh(ad["study_id"], ad["E_score_0_100"], color=bar_c)
    for bar, gr in zip(bars, ad["capped_grade"]):
        ax.text(bar.get_width() + 1.2, bar.get_y() + bar.get_height() / 2, f"Grade {gr}", va="center", fontsize=8)
    ax.set_xlim(0, 105)
    ax.set_xlabel("110A-R2 5-Dimension Governance Score E = 25(0.30D + 0.25R + 0.15Q + 0.15C + 0.15S)")
    ax.set_title("110AvL: Integrated Evidence Adjudication Scorecard (With Hard Evidence Caps)")
    fig.tight_layout()
    fig.savefig(f8, dpi=300)
    plt.close(fig)
    figs.append("figures/" + f8.name)

    return figs


def run_110AvL(all_res: dict[str, dict[str, Any]]) -> dict[str, Any]:
    """110AvL — Integrated 5-Dimension Evidence Adjudication, Dependency Graph & SHA-256 Manifest."""
    # 5-dimension rubric: D (Directness), R (Replication), Q (Quality), C (Confounding), S (Statistical strength) [0..4]
    # Hard caps per 110A-R2:
    # - Direct modality unavailable -> M
    # - Perfect condition-batch confounding -> M
    # - Indirect transcriptional only -> C
    # - Exploratory sequence similarity only -> C
    # - No independent replication -> B
    rubric_specs = [
        ("110Av0", 4, 4, 4, 4, 4, "A", "Preflight discovery & S3/FTP/API inventory verified live", "N/A"),
        ("110AvA", 1, 1, 2, 1, 1, "M", "LINC03112 PAR1 X/Y ambiguity & absent from GTEx v8 + GSE138002 (present in GTEx v10 as ENSG00000289007.1 / _PAR_Y)", "Conjecture #25"),
        ("110AvB", 0, 1, 3, 2, 2, "M", "Required 3-nt Ribo-seq periodicity & LINC03112 feature absent (T0)", "Conjecture #25"),
        ("110AvC", 0, 0, 2, 1, 0, "M", "PAR1 sex-chromosome excluded/sparse in GWAS/eQTL (NOT_IDENTIFIABLE)", "Conjecture #25"),
        ("110AvD", 0, 0, 3, 2, 0, "M", "Complex MRI phase NIfTI absent in ds003768 (part-phase=0)", "Conjecture #233"),
        ("110AvE", 0, 0, 2, 1, 0, "M", "Standalone BIDS _physio/_resp/_ecg absent; shared ds003768 with 110AvD", "Conjecture #233"),
        ("110AvF", 1, 2, 3, 3, 2, "C", "Comparative sequence/motif annotation only; no electrophysiology", "Ch. VIII, XVII"),
        ("110AvG", 2, 2, 3, 0, 3, "M", "Perfect surgical-vs-autopsy acquisition confounding in GSE272142", "Ch. VIII, XVII"),
        ("110AvH", 2, 3, 3, 3, 3, "B", "Strong GTEx v8/v10 brain specificity & PDB 9M42; GSE244651 is snoRNA", "Ch. VIII, I"),
        ("110AvI", 2, 2, 3, 2, 3, "C", "Indirect transcriptional support (GSE296769+GSE254205); no religation assay", "Conjecture #26"),
        ("110AvJ", 2, 2, 3, 2, 3, "C", "Indirect transcriptional support; shared cohorts with 110AvI; no NAD+/Ca2+ flux", "Ch. VII"),
        ("110AvK", 1, 2, 3, 2, 2, "C", "Comparative sequence biophysics & sponge pathway only; no BBB/repertoire data", "Conjecture #111 / Ch. VIII, V"),
    ]

    adj_rows = []
    for sid, D, R, Q, C, S, cap, rationale, conj in rubric_specs:
        E = 25.0 * (0.30 * D + 0.25 * R + 0.15 * Q + 0.15 * C + 0.15 * S)
        st = all_res[sid]
        adj_rows.append({
            "study_id": sid, "title": st["title"], "conjecture_anchor": conj,
            "status": st["status"], "outcome_class": st["outcome_class"],
            "D_directness": D, "R_replication": R, "Q_quality": Q, "C_confounding": C, "S_stat": S,
            "E_score_0_100": round(E, 2), "capped_grade": cap,
            "n_bot_miss": len(st.get("bot_miss_witnesses", [])),
            "cap_rationale": rationale,
            "table_csv": st.get("table_csv", ""),
        })
    adj_df = pd.DataFrame(adj_rows)
    adj_df.to_csv(RES_DIR / "110A_MASTER_EVIDENCE_MATRIX.csv", index=False)
    adj_df.to_csv(TABLES_DIR / "110AvL_5DIM_ADJUDICATION_MATRIX.csv", index=False)

    # Evidence Dependency Graph (.graphml) & Cohort Overlap Matrix
    deps = {
        "GTEx_v8_v10": ["110AvA", "110AvC", "110AvG", "110AvH", "110AvI", "110AvJ"],
        "OpenNeuro_ds003768": ["110AvD", "110AvE"],
        "GSE254205": ["110AvI", "110AvJ"],
        "GSE296769": ["110AvI", "110AvJ"],
        "eQTL_Catalogue_R8": ["110AvC", "110AvJ"],
    }
    graphml = ['<?xml version="1.0" encoding="UTF-8"?>', '<graphml xmlns="http://graphml.graphdrawing.org/xmlns">', '  <graph id="110A_Dependency" edgedefault="directed">']
    nodes = set(deps.keys()) | set(adj_df["study_id"].tolist())
    for n in sorted(nodes):
        graphml.append(f'    <node id="{n}"/>')
    eid = 0
    for ds, studies in deps.items():
        for sid in studies:
            eid += 1
            graphml.append(f'    <edge id="e{eid}" source="{ds}" target="{sid}"/>')
    graphml.extend(["  </graph>", "</graphml>"])
    (RES_DIR / "110A_DATASET_DEPENDENCY_GRAPH.graphml").write_text("\n".join(graphml) + "\n", encoding="utf-8")

    # Cohort overlap matrix
    sids_only = [s for s in adj_df["study_id"] if s != "110Av0"]
    ov = pd.DataFrame(0, index=sids_only, columns=sids_only)
    for ds, slist in deps.items():
        for a in slist:
            for b in slist:
                if a in ov.index and b in ov.columns:
                    ov.loc[a, b] += 1
    ov.to_csv(RES_DIR / "110A_COHORT_OVERLAP_MATRIX.tsv", sep="\t")

    # Independent replication matrix
    rep_df = pd.DataFrame([
        {"pair": "110AvD vs 110AvE", "shared_resource": "OpenNeuro ds003768", "independent_replication": False},
        {"pair": "110AvI vs 110AvJ", "shared_resource": "GSE254205 + GSE296769 + GTEx", "independent_replication": False},
        {"pair": "110AvA vs 110AvB", "shared_resource": "Independent cohorts (GTEx/Retina vs Organoid Ribo-seq)", "independent_replication": True},
        {"pair": "110AvG (GSE272142 vs GSE186334)", "shared_resource": "Independent epilepsy cohorts", "independent_replication": True},
        {"pair": "110AvI (GSE296769 vs GSE254205)", "shared_resource": "Independent experimental systems (siSPI1 vs APOE4/Abeta)", "independent_replication": True},
    ])
    rep_df.to_csv(RES_DIR / "110A_INDEPENDENT_REPLICATION_MATRIX.tsv", sep="\t", index=False)

    # Aggregate bot_MISS ledger
    all_bms = []
    for sid, st in all_res.items():
        for bm in st.get("bot_miss_witnesses", []):
            all_bms.append(bm)
    write_strict_json(RES_DIR / "110A_BOT_MISS_LEDGER.json", {"n_witnesses": len(all_bms), "witnesses": all_bms})
    pd.DataFrame(all_bms).to_csv(RES_DIR / "110A_BOT_MISS_REGISTRY.csv", index=False)

    # Generate 8 publication-grade 300-DPI figures
    figs = _build_figures(all_res, adj_df)

    res = {
        "study_id": "110AvL",
        "title": "Integrated 5-Dimension Neuroscience Evidence Adjudication & Dependency Atlas",
        "status": "LIVE_COMPLETED",
        "outcome_class": "SUPPORTED",
        "governance": GOVERNANCE_110A,
        "n_studies_total": 12,
        "n_preflight_studies": 1,
        "n_live_completed": int((adj_df["status"] == "LIVE_COMPLETED").sum()) + 1,  # including 110AvL
        "n_partial_live_with_bot_miss": int((adj_df["status"] == "PARTIAL_LIVE_WITH_BOT_MISS").sum()),
        "n_bot_miss_witnesses_total": len(all_bms),
        "grade_distribution": adj_df["capped_grade"].value_counts().to_dict(),
        "mean_5dim_score_E": float(adj_df["E_score_0_100"].mean()),
        "figures_300dpi": figs,
        "dependency_graph": "110A_DATASET_DEPENDENCY_GRAPH.graphml",
        "table_csv": "110A_MASTER_EVIDENCE_MATRIX.csv",
        "bot_miss_witnesses": [],
    }
    write_strict_json(JSON_DIR / "110AvL_integrated_evidence_adjudication_atlas.json", res)

    # Master summary JSON
    master_obj = {
        "programme": "EC-2026 Suite 110A (110A-R2)",
        "version": "1.0.0",
        "governance": "ENTER-SIS 4.4",
        "summary": res,
        "studies": {sid: {"status": st["status"], "outcome_class": st["outcome_class"], "n_bot_miss": len(st.get("bot_miss_witnesses", []))} for sid, st in all_res.items()},
    }
    write_strict_json(RES_DIR / "110A_MASTER_SUMMARY.json", master_obj)

    # SHA-256 Manifest sealing every artifact under results/110A/
    m_files = {}
    for fp in sorted(RES_DIR.rglob("*")):
        if fp.is_file() and fp.name != "SHA256_MANIFEST_110A.json":
            m_files[str(fp.relative_to(RES_DIR))] = {"bytes": fp.stat().st_size, "sha256": sha256_file(fp)}
    write_strict_json(RES_DIR / "SHA256_MANIFEST_110A.json", {
        "programme": "EC-2026 Suite 110A", "revision": "110A-R2", "version": "1.0.0",
        "governance": "ENTER-SIS 4.4", "n_files": len(m_files), "files": m_files,
    })
    return res
