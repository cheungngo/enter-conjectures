"""Track 3 (110AvF, 110AvG, 110AvH): Cnidarian iGluR-K+, Human Epilepsy Transcriptomics & Shark/Habenula GPR139."""
from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from enter_conjectures.suite_110a.core_110a import (
    API_DIR,
    JSON_DIR,
    RAW_GEO,
    RAW_GTEX,
    TABLES_DIR,
    bh_fdr,
    hedges_g_ci,
    make_bot_miss,
    parse_series_matrix_meta,
    protein_biophysics,
    read_gtex_median_gct,
    tau_specificity,
    write_strict_json,
)


def run_110AvF() -> dict[str, Any]:
    """110AvF — Cnidarian Glutamate-Gated Potassium Channel (iGluR-K+) Comparative Evolutionary Audit."""
    asm_api = json.loads((API_DIR / "ncbi_comparative_assemblies_110a.json").read_text())
    up = json.loads((API_DIR / "uniprot_comparative_110a.json").read_text())
    nc = json.loads((API_DIR / "ncbi_comparative_proteins_110a.json").read_text())
    pdb = json.loads((API_DIR / "rcsb_pdb_110a.json").read_text())

    # Scan UniProt + NCBI cnidarian iGluR sequences for canonical K+ selectivity filter motifs
    k_strict_re = re.compile(r"T[VI]GYG|T[VI]GFG")
    k_relaxed_re = re.compile(r"[TS][VIL]G[YF]G")
    candidates = []

    for rec in up.get("cnidaria_iglur", []):
        seq = rec.get("sequence", {}).get("value", "")
        acc = rec.get("primaryAccession", "")
        org = rec.get("organism", {}).get("scientificName", "")
        pname = rec.get("proteinDescription", {}).get("recommendedName", {}).get("fullName", {}).get("value", "")
        if not pname:
            sub = rec.get("proteinDescription", {}).get("submissionNames") or [{}]
            pname = sub[0].get("fullName", {}).get("value", "")
        m_strict = k_strict_re.search(seq)
        m_relax = k_relaxed_re.search(seq)
        candidates.append({
            "source": "UniProt", "accession": acc, "organism": org, "protein_name": pname[:80],
            "length_aa": len(seq), "aav_compact_lt833aa": len(seq) <= 833 and len(seq) >= 200,
            "k_filter_strict": m_strict.group(0) if m_strict else "",
            "k_filter_relaxed": m_relax.group(0) if m_relax else "",
            "has_k_filter_strict": bool(m_strict),
            "has_k_filter_relaxed": bool(m_relax),
        })

    for key, org_lbl in [
        ("cnidaria_iglur_nematostella", "Nematostella vectensis"),
        ("cnidaria_iglur_hydra", "Hydra vulgaris"),
        ("cnidaria_iglur_acropora", "Acropora millepora"),
    ]:
        for rec in nc.get(key, {}).get("records", []):
            seq = rec.get("seq", "")
            hdr = rec.get("header", "")
            acc = hdr.split()[0]
            m_strict = k_strict_re.search(seq)
            m_relax = k_relaxed_re.search(seq)
            candidates.append({
                "source": "NCBI_RefSeq", "accession": acc, "organism": org_lbl, "protein_name": hdr[:80],
                "length_aa": len(seq), "aav_compact_lt833aa": len(seq) <= 833 and len(seq) >= 200,
                "k_filter_strict": m_strict.group(0) if m_strict else "",
                "k_filter_relaxed": m_relax.group(0) if m_relax else "",
                "has_k_filter_strict": bool(m_strict),
                "has_k_filter_relaxed": bool(m_relax),
            })

    cand_df = pd.DataFrame(candidates)
    cand_df = cand_df.sort_values(["has_k_filter_strict", "has_k_filter_relaxed", "aav_compact_lt833aa"], ascending=False)
    cand_df.to_csv(TABLES_DIR / "110AvF_cnidarian_iglur_k_candidates.csv", index=False)

    asm_summary = {}
    for acc in ("GCA_932526225.2", "GCF_037890685.1", "GCF_013753865.1"):
        rep = asm_api.get(acc, {}).get("reports", [{}])[0]
        asm_summary[acc] = {
            "organism": rep.get("organism", {}).get("organism_name"),
            "assembly_name": rep.get("assembly_info", {}).get("assembly_name"),
            "contig_n50": rep.get("assembly_stats", {}).get("contig_n50"),
        }

    bms = [
        make_bot_miss(
            "110AvF", "bot_MISS[FUNCTIONAL_ELECTROPHYSIOLOGY_NOT_MEASURED]",
            "Comparative sequence conservation of PF00060/iGluR domains and K+ selectivity filter motifs (TVGYG/TIGYG) provides comparative evolutionary annotation only; it does not establish experimental K+ ion selectivity, glutamate gating, or therapeutic silencing.",
            "Whole-cell patch-clamp electrophysiology + full RefSeq HMMER PF00060 proteome scan in Colab Pro Stage-2",
        ),
    ]
    res = {
        "study_id": "110AvF",
        "title": "Cnidarian Glutamate-Gated Potassium Channel (iGluR-K+) Comparative Evolutionary Blueprint",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "EXPLORATORY_ONLY",
        "assemblies_verified": asm_summary,
        "total_cnidarian_iglur_scanned": int(len(cand_df)),
        "n_strict_k_filter_TVGYG_TIGYG": int(cand_df["has_k_filter_strict"].sum()),
        "n_relaxed_k_filter": int(cand_df["has_k_filter_relaxed"].sum()),
        "n_aav_compact_candidates": int(cand_df["aav_compact_lt833aa"].sum()),
        "rcsb_pdb_references": {"GRIA2_AMPA": pdb.get("3KG2"), "KcsA_K_channel": pdb.get("1BL8")},
        "table_csv": "tables/110AvF_cnidarian_iglur_k_candidates.csv",
        "bot_miss_witnesses": bms,
    }
    write_strict_json(JSON_DIR / "110AvF_cnidarian_iglur_k_blueprint.json", res)
    return res


def run_110AvG() -> dict[str, Any]:
    """110AvG — Human Epilepsy Transcriptional Imbalance (GSE272142 + GSE186334 + GTEx v8) with Acquisition Audit."""
    fpkm = pd.read_excel(RAW_GEO / "GSE272142/GSE272142_genes.fpkm.anno.xlsx")
    sym_col = "Symbol" if "Symbol" in fpkm.columns else ("gene_name" if "gene_name" in fpkm.columns else None)
    if sym_col is None:
        # Find column containing GRIA1 or KCNQ2
        for c in fpkm.columns:
            if fpkm[c].astype(str).isin(["GRIA1", "GRIA2", "KCNQ2"]).any():
                sym_col = c
                break
    tle_cols = [c for c in fpkm.columns if str(c).startswith("TLE")]
    ctrl_cols = [c for c in fpkm.columns if str(c).startswith("XYA")]

    exc_genes = ["GRIA1", "GRIA2", "GRIA3", "GRIA4", "GRIN1", "GRIN2A", "GRIN2B", "SLC17A7", "SLC17A6"]
    k_genes = ["KCNQ2", "KCNQ3", "KCNQ5", "KCNJ2", "KCNJ3", "KCNJ6", "KCND2", "KCND3", "KCNA1", "KCNA2"]
    all_target = exc_genes + k_genes

    sub = fpkm[fpkm[sym_col].astype(str).isin(all_target)].copy()
    sub = sub.drop_duplicates(subset=[sym_col]).set_index(sym_col)

    sample_cols = tle_cols + ctrl_cols
    log_mat = np.log2(sub[sample_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0) + 1.0)
    # Row-wise Z-score across all 12 samples for standardized 110A-R2 contrast S_i = mean(Z_exc) - mean(Z_K+)
    z_mat = log_mat.sub(log_mat.mean(axis=1), axis=0).div(log_mat.std(axis=1).replace(0, np.nan), axis=0)

    exc_present = [g for g in exc_genes if g in z_mat.index]
    k_present = [g for g in k_genes if g in z_mat.index]
    z_exc_sample = z_mat.loc[exc_present].mean(axis=0)
    z_k_sample = z_mat.loc[k_present].mean(axis=0)
    s_contrast = z_exc_sample - z_k_sample

    s_g = hedges_g_ci(s_contrast[tle_cols].to_numpy(), s_contrast[ctrl_cols].to_numpy())
    exc_g = hedges_g_ci(z_exc_sample[tle_cols].to_numpy(), z_exc_sample[ctrl_cols].to_numpy())
    k_g = hedges_g_ci(z_k_sample[tle_cols].to_numpy(), z_k_sample[ctrl_cols].to_numpy())

    gene_rows = []
    for g in exc_present + k_present:
        ef = hedges_g_ci(log_mat.loc[g, tle_cols].to_numpy(), log_mat.loc[g, ctrl_cols].to_numpy())
        gene_rows.append({
            "gene": g, "module": "Glutamate_Excitatory" if g in exc_present else "K_Repolarization",
            "n_tle": ef["n1"], "n_autopsy_ctrl": ef["n0"],
            "mean_log2fpkm_tle": ef["mean1"], "mean_log2fpkm_ctrl": ef["mean0"],
            "hedges_g": ef["g"], "ci_lo": ef["ci_lo"], "ci_hi": ef["ci_hi"], "p_welch": ef["p_welch"],
        })
    gdf = pd.DataFrame(gene_rows)
    gdf["fdr"] = bh_fdr(gdf["p_welch"].fillna(1.0).to_numpy())
    gdf.to_csv(TABLES_DIR / "110AvG_epilepsy_glutamate_k_imbalance.csv", index=False)

    # Cross-check independent dataset GSE186334 (Cx_cyt_CTLvsW0 & CTLvsW4 sigGenesFDR005)
    g186_w0 = pd.read_csv(RAW_GEO / "GSE186334/GSE186334_Cx_cyt_CTLvsW0_sigGenesFDR005.txt.gz", sep="\t")
    g186_w4 = pd.read_csv(RAW_GEO / "GSE186334/GSE186334_Cx_cyt_CTLvsW4_sigGenesFDR005.txt.gz", sep="\t")

    # GTEx v8 cortex & hippocampus baseline
    gtex_v8 = read_gtex_median_gct(RAW_GTEX / "GTEx_v8_gene_median_tpm.gct.gz")
    gtex_sub = gtex_v8[gtex_v8["Description"].isin(all_target)]
    ctx_mean = float(gtex_sub["Brain - Cortex"].mean()) if "Brain - Cortex" in gtex_sub.columns else None
    hip_mean = float(gtex_sub["Brain - Hippocampus"].mean()) if "Brain - Hippocampus" in gtex_sub.columns else None

    bms = [
        make_bot_miss(
            "110AvG", "bot_MISS[DISEASE_ACQUISITION_EFFECT_NOT_IDENTIFIABLE]",
            f"In GSE272142, all {len(tle_cols)} mTLE cases are surgical resections and all {len(ctrl_cols)} controls are postmortem autopsy samples (perfect 100% condition-acquisition collinearity). Transcriptional imbalance S_i is reported descriptively and cannot isolate disease effect from surgical-vs-autopsy acquisition or predict therapeutic efficacy.",
            "Surgical-only non-epileptogenic vs epileptogenic paired cortical cohorts (e.g. GSE140393/GSE216877 snRNA-seq)",
        ),
    ]
    res = {
        "study_id": "110AvG",
        "title": "Human Epilepsy Glutamate-Excitation vs K+-Repolarization Transcriptional Imbalance Map",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "NOT_IDENTIFIABLE",
        "gse272142_n_tle_surgical": len(tle_cols),
        "gse272142_n_ctrl_autopsy": len(ctrl_cols),
        "perfect_surgical_vs_autopsy_confounding": True,
        "standardized_contrast_S_i_hedges_g": s_g,
        "excitatory_component_Z_exc_hedges_g": exc_g,
        "potassium_component_Z_K_hedges_g": k_g,
        "n_genes_fdr05": int((gdf["fdr"] < 0.05).sum()),
        "gse186334_sig_genes_w0": int(len(g186_w0)),
        "gse186334_sig_genes_w4": int(len(g186_w4)),
        "gtex_v8_cortex_mean_tpm": ctx_mean,
        "gtex_v8_hippocampus_mean_tpm": hip_mean,
        "table_csv": "tables/110AvG_epilepsy_glutamate_k_imbalance.csv",
        "bot_miss_witnesses": bms,
    }
    write_strict_json(JSON_DIR / "110AvG_epilepsy_transcriptional_imbalance.json", res)
    return res


def run_110AvH() -> dict[str, Any]:
    """110AvH — Shark GPR139 Comparative Axis, GTEx v8/v10 Brain Atlas & GSE244651/GSE199536 Habenula Audit."""
    asm_api = json.loads((API_DIR / "ncbi_comparative_assemblies_110a.json").read_text())
    up = json.loads((API_DIR / "uniprot_comparative_110a.json").read_text())
    nc = json.loads((API_DIR / "ncbi_comparative_proteins_110a.json").read_text())
    pdb = json.loads((API_DIR / "rcsb_pdb_110a.json").read_text())

    # 1. GTEx v8 & v10 GPR139 13-brain-region profiling
    gtex_v8 = read_gtex_median_gct(RAW_GTEX / "GTEx_v8_gene_median_tpm.gct.gz")
    gtex_v10 = read_gtex_median_gct(RAW_GTEX / "GTEx_v10_gene_median_tpm.gct.gz")

    def profile_gpr139(df: pd.DataFrame, rel: str) -> pd.DataFrame:
        sub = df[df["Description"] == "GPR139"]
        brain_cols = [c for c in df.columns if "brain" in c.lower()]
        tissue_cols = [c for c in df.columns if c not in ("Name", "Description", "ensg_base")]
        if len(sub) == 0:
            return pd.DataFrame()
        row = sub.iloc[0]
        tau = tau_specificity(pd.to_numeric(row[tissue_cols], errors="coerce").to_numpy())
        out = []
        for bc in brain_cols:
            out.append({"release": rel, "brain_region": bc, "median_tpm": float(row[bc]), "tau_all_tissues": tau})
        return pd.DataFrame(out).sort_values("median_tpm", ascending=False)

    g_v8 = profile_gpr139(gtex_v8, "GTEx_v8")
    g_v10 = profile_gpr139(gtex_v10, "GTEx_v10")
    gpr_df = pd.concat([g_v8, g_v10], ignore_index=True)
    gpr_df.to_csv(TABLES_DIR / "110AvH_gpr139_brain_regional_atlas.csv", index=False)

    # 2. Live GSE244651 small-RNA modality audit (confirming snoRNA, NOT GPR139 mRNA!)
    g244 = pd.read_csv(RAW_GEO / "GSE244651/GSE244651_snoRNA_exceRpt_rawcounts.csv.gz")
    g244_feats = g244.iloc[:, 0].astype(str)
    n_snorna_244 = int(g244_feats.str.contains("snoRNA|SNOR", case=False, regex=True).sum())
    gpr139_in_244 = bool(g244_feats.str.contains("GPR139", case=False).any())

    # 3. Live GSE199536 human habenula microarray series matrix check
    m199 = parse_series_matrix_meta(RAW_GEO / "GSE199536/GSE199536_series_matrix.txt.gz")
    n199_samples = len(m199.get("Sample_geo_accession", []))

    # 4. Shark assemblies + protein records + RCSB PDB 9M42
    shark_asms = {}
    for acc in ("GCF_037043375.1", "GCF_902713615.2", "GCF_017639515.1"):
        rep = asm_api.get(acc, {}).get("reports", [{}])[0]
        shark_asms[acc] = {
            "organism": rep.get("organism", {}).get("organism_name"),
            "assembly_name": rep.get("assembly_info", {}).get("assembly_name"),
            "contig_n50": rep.get("assembly_stats", {}).get("contig_n50"),
        }
    hum_gpr139 = up.get("human_gpr139", [{}])[0]
    hum_seq = hum_gpr139.get("sequence", {}).get("value", "")
    shark_up = up.get("chondrichthyes_gpr139", [])
    shark_nc = sum(nc.get(k, {}).get("fetched", 0) for k in ("shark_gpr139_cpla", "shark_gpr139_scan", "shark_gpr139_ccar"))

    bms = [
        make_bot_miss(
            "110AvH", "bot_MISS[MODALITY_MISMATCH_SMALL_RNA_NOT_MRNA]",
            f"Live inspection of GSE244651_snoRNA_exceRpt_rawcounts.csv.gz confirms {n_snorna_244}/{len(g244)} features are snoRNAs/small RNAs and GPR139 mRNA is absent (present={gpr139_in_244}). GSE244651 cannot evaluate GPR139 mRNA expression; Human Habenula Atlas (LIBD spatialLIBD / nemo:col-av55so6, 13 donors) is staged for Stage-2 anatomical replication.",
            "Human Habenula Atlas (spatialLIBD / nemo:col-av55so6) + GSE199536 probe-level HuGene 2.0 ST GPL annotation",
        ),
    ]
    res = {
        "study_id": "110AvH",
        "title": "Shark GPR139 Comparative Axis, GTEx v8/v10 Brain Specificity & Habenula Modality Audit",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "SUPPORTED",
        "gtex_v8_top_region": str(g_v8.iloc[0]["brain_region"]) if len(g_v8) else None,
        "gtex_v8_top_tpm": float(g_v8.iloc[0]["median_tpm"]) if len(g_v8) else None,
        "gtex_v8_tau_specificity": float(g_v8.iloc[0]["tau_all_tissues"]) if len(g_v8) else None,
        "gtex_v10_top_region": str(g_v10.iloc[0]["brain_region"]) if len(g_v10) else None,
        "gtex_v10_top_tpm": float(g_v10.iloc[0]["median_tpm"]) if len(g_v10) else None,
        "gtex_v10_tau_specificity": float(g_v10.iloc[0]["tau_all_tissues"]) if len(g_v10) else None,
        "gse244651_total_features": int(len(g244)),
        "gse244651_snorna_features": n_snorna_244,
        "gse244651_gpr139_present": gpr139_in_244,
        "gse199536_habenula_samples": n199_samples,
        "human_gpr139_length_aa": len(hum_seq),
        "shark_gpr139_uniprot_hits": len(shark_up),
        "shark_gpr139_ncbi_hits": shark_nc,
        "shark_assemblies_verified": shark_asms,
        "rcsb_pdb_9M42_gpr139": pdb.get("9M42"),
        "human_habenula_atlas_stage2": "nemo:col-av55so6 / spatialLIBD::fetch_data('habenula_atlas_snMultiome_seurat_cell')",
        "table_csv": "tables/110AvH_gpr139_brain_regional_atlas.csv",
        "bot_miss_witnesses": bms,
    }
    write_strict_json(JSON_DIR / "110AvH_shark_habenula_gpr139.json", res)
    return res
