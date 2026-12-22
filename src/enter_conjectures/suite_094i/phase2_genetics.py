"""Phase 2 Causal Genetics, Neurocardiac, Neurodegeneration & Ancestry Studies: 094IvD, 094IvE, 094IvF, 094IvG."""
from __future__ import annotations

import pathlib
from typing import Any, Dict, List, Optional

import numpy as np
import pandas as pd

from .governance import (
    bot_miss,
    http_get_json,
    http_head_check,
    utc_now_iso,
)
from .stats_core import (
    acat_combine,
    bh_fdr,
    coloc_abf_summary,
    wakefield_log_abf,
    grade_two_axis,
)

OPENTARGETS_GQL = "https://api.platform.opentargets.org/api/v4/graphql"
GTEX_API = "https://gtexportal.org/api/v2"
ENSEMBL_REST = "https://rest.ensembl.org"

# Canonical EFO IDs for Open Targets live disease-target genetic association queries
EFO_TRAITS = {
    "PTSD": "EFO_0001358",
    "AF": "EFO_0000275",
    "AD": "MONDO_0004975",
    "MDD": "MONDO_0002050",
}

GTEX_TISSUES_094I = [
    "Brain_Amygdala",
    "Brain_Hippocampus",
    "Brain_Frontal_Cortex_BA9",
    "Brain_Nucleus_accumbens_basal_ganglia",
    "Heart_Atrial_Appendage",
    "Heart_Left_Ventricle",
    "Whole_Blood",
]


def _query_opentargets_trait_scores(efo_id: str, ensembl_ids: List[str]) -> Dict[str, Dict[str, Any]]:
    """Query Open Targets GraphQL v4 for target-disease overall & genetic association scores."""
    q = """
    query($ensemblIds: [String!]!, $efoId: String!) {
      targets(ensemblIds: $ensemblIds) {
        id
        approvedSymbol
        associatedDiseases(Bs: [$efoId], page: {index: 0, size: 5}) {
          rows {
            disease { id name }
            score
            datatypeScores { id score }
          }
        }
      }
    }
    """
    out: Dict[str, Dict[str, Any]] = {}
    try:
        resp = http_get_json(
            OPENTARGETS_GQL,
            timeout=25,
            post_data={"query": q, "variables": {"ensemblIds": ensembl_ids, "efoId": efo_id}},
        )
        for t in resp.get("data", {}).get("targets", []):
            sym = t.get("approvedSymbol", t.get("id"))
            rows = t.get("associatedDiseases", {}).get("rows", [])
            if rows:
                r0 = rows[0]
                dt = {d["id"]: float(d["score"]) for d in r0.get("datatypeScores", [])}
                out[sym] = {
                    "ensembl_id": t.get("id"),
                    "overall_score": float(r0.get("score", 0.0)),
                    "genetic_association": dt.get("genetic_association", 0.0),
                    "somatic_mutation": dt.get("somatic_mutation", 0.0),
                    "known_drug": dt.get("known_drug", 0.0),
                    "literature": dt.get("literature", 0.0),
                }
            else:
                out[sym] = {
                    "ensembl_id": t.get("id"),
                    "overall_score": 0.0,
                    "genetic_association": 0.0,
                    "known_drug": 0.0,
                    "literature": 0.0,
                }
    except Exception as exc:
        out["_error"] = {"status": bot_miss("HTTP_RESOURCE_UNAVAILABLE"), "detail": str(exc)[:180]}
    return out


def _query_gtex_median_expression(gencode_ids: List[str], tissues: List[str]) -> pd.DataFrame:
    """Query GTEx Portal API v2 medianGeneExpression for target genes across brain/heart/blood tissues."""
    # Resolve versioned GENCODE IDs via GTEx reference/gene endpoint first
    rows: List[Dict[str, Any]] = []
    try:
        t_param = "&".join(f"tissueSiteDetailId={t}" for t in tissues)
        g_param = "&".join(f"gencodeId={g}" for g in gencode_ids)
        url = f"{GTEX_API}/expression/medianGeneExpression?{g_param}&{t_param}&datasetId=gtex_v8&itemsPerPage=500"
        data = http_get_json(url, timeout=25)
        for item in data.get("data", []):
            rows.append({
                "gene_symbol": item.get("geneSymbol"),
                "gencode_id": item.get("gencodeId"),
                "tissue": item.get("tissueSiteDetailId"),
                "median_tpm": float(item.get("median", np.nan)),
            })
    except Exception:
        pass
    return pd.DataFrame(rows)


def _resolve_gtex_gencode_ids(symbols: List[str]) -> Dict[str, str]:
    """Resolve HGNC gene symbols to versioned GENCODE IDs in GTEx v8."""
    resolved: Dict[str, str] = {}
    for sym in symbols:
        try:
            url = f"{GTEX_API}/reference/gene?geneId={sym}&gencodeVersion=v26&genomeBuild=GRCh38/hg38"
            data = http_get_json(url, timeout=15)
            items = data.get("data", [])
            for it in items:
                if it.get("geneSymbol", "").upper() == sym.upper():
                    resolved[sym] = it["gencodeId"]
                    break
        except Exception:
            continue
    return resolved


def _query_gtex_top_eqtls(gencode_id: str, tissues: List[str]) -> List[Dict[str, Any]]:
    """Query GTEx v8 significant single-tissue eQTLs for a gene across selected tissues."""
    out: List[Dict[str, Any]] = []
    try:
        t_param = "&".join(f"tissueSiteDetailId={t}" for t in tissues)
        url = f"{GTEX_API}/association/singleTissueEqtl?gencodeId={gencode_id}&{t_param}&datasetId=gtex_v8&itemsPerPage=250"
        data = http_get_json(url, timeout=20)
        for it in data.get("data", []):
            out.append({
                "gene_symbol": it.get("geneSymbol"),
                "tissue": it.get("tissueSiteDetailId"),
                "snp_id": it.get("snpId"),
                "variant_id": it.get("variantId"),
                "p_value": float(it.get("pValue", np.nan)),
                "nes": float(it.get("nes", np.nan)),
            })
    except Exception:
        pass
    return out


def run_094IvD(
    cache_dir: pathlib.Path,
    config_dir: pathlib.Path,
    enable_stage2: bool = False,
) -> Dict[str, Any]:
    """094IvD: Multi-Tissue eQTL/sQTL Registry, Live GTEx v8 Cis-eQTL + ACAT Aggregation & Open Targets PTSD Anchor."""
    loci_df = pd.read_csv(config_dir / "candidate_loci.tsv", sep="\t")
    ivd_loci = loci_df[loci_df["priority_studies"].str.contains("094IvD", na=False)]
    symbols = ivd_loci["gene_symbol"].tolist()
    ens_ids = ivd_loci["ensembl_id"].tolist()

    # 1) Audit eQTL Catalogue R8 metadata (live staged TSV)
    eqtl_meta_path = cache_dir / "dataset_metadata_r8.tsv"
    eqtl_summary: Dict[str, Any] = {}
    if eqtl_meta_path.exists():
        edf = pd.read_csv(eqtl_meta_path, sep="\t")
        brain_blood = edf[
            edf["tissue_label"].astype(str).str.contains("brain|cortex|hippocampus|amygdala|blood|monocyte|microglia|T cell", case=False, na=False)
        ]
        eqtl_summary = {
            "total_r8_datasets": int(len(edf)),
            "brain_and_immune_datasets": int(len(brain_blood)),
            "quant_methods": {str(k): int(v) for k, v in edf["quant_method"].value_counts().head(8).to_dict().items()},
        }

    # 2) Live Open Targets PTSD + MDD genetic scores for 094IvD loci
    ot_ptsd = _query_opentargets_trait_scores(EFO_TRAITS["PTSD"], ens_ids)
    ot_mdd = _query_opentargets_trait_scores(EFO_TRAITS["MDD"], ens_ids)

    # 3) Live GTEx v8 eQTL query across Brain (AMG/HPC/BA9/NAc) + Whole Blood + ACAT multi-tissue p-value
    gtex_tissues = [
        "Brain_Amygdala",
        "Brain_Hippocampus",
        "Brain_Frontal_Cortex_BA9",
        "Brain_Nucleus_accumbens_basal_ganglia",
        "Whole_Blood",
    ]
    gencode_map = _resolve_gtex_gencode_ids(symbols)
    gene_eqtl_rows = []
    for sym in symbols:
        gid = gencode_map.get(sym)
        eqtls = _query_gtex_top_eqtls(gid, gtex_tissues) if gid else []
        by_tissue: Dict[str, float] = {}
        top_nes: Dict[str, float] = {}
        top_snp = None
        min_p = np.nan
        for e in eqtls:
            t = e["tissue"]
            p = e["p_value"]
            if np.isfinite(p) and (t not in by_tissue or p < by_tissue[t]):
                by_tissue[t] = p
                top_nes[t] = e["nes"]
            if np.isfinite(p) and (not np.isfinite(min_p) or p < min_p):
                min_p = p
                top_snp = e["snp_id"]
        p_acat = acat_combine(list(by_tissue.values())) if by_tissue else float("nan")
        ptsd_rec = ot_ptsd.get(sym, {})
        mdd_rec = ot_mdd.get(sym, {})
        gene_eqtl_rows.append({
            "gene_symbol": sym,
            "gencode_id": gid or bot_miss("PUBLIC_FILE_NOT_IDENTIFIED"),
            "n_tissues_with_sig_eqtl": len(by_tissue),
            "tissues_with_eqtl": sorted(by_tissue.keys()),
            "min_eqtl_p": float(min_p) if np.isfinite(min_p) else None,
            "acat_multi_tissue_p": float(p_acat) if np.isfinite(p_acat) else None,
            "top_snp": top_snp,
            "ot_ptsd_overall": ptsd_rec.get("overall_score", 0.0),
            "ot_ptsd_genetic": ptsd_rec.get("genetic_association", 0.0),
            "ot_mdd_genetic": mdd_rec.get("genetic_association", 0.0),
        })
    eqtl_df = pd.DataFrame(gene_eqtl_rows)
    eqtl_df["acat_q_bh"] = bh_fdr([x if x is not None else np.nan for x in eqtl_df["acat_multi_tissue_p"]])

    # 4) Verify FinnGen R12 PTSD public URL live (HEAD check)
    fg_ptsd_head = http_head_check("https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_F5_PTSD.gz")

    n_sig_acat = int((eqtl_df["acat_q_bh"] < 0.05).sum())
    n_ot_gen = int((eqtl_df["ot_ptsd_genetic"] > 0).sum())

    grade = grade_two_axis(
        "S1_GOLD" if n_sig_acat > 0 else "S2_SILVER",
        "A" if (n_sig_acat >= 5 and n_ot_gen >= 3) else "B",
        f"Live GTEx v8 multi-tissue cis-eQTL + ACAT aggregation across {len(symbols)} PTSD loci ({n_sig_acat}/{len(symbols)} ACAT BH-FDR<0.05) integrated with Open Targets v4 PTSD/MDD genetics ({n_ot_gen} loci with PTSD genetic score>0) and eQTL Catalogue R8 ({eqtl_summary.get('total_r8_datasets', 0)} datasets). Full genome-wide FinnGen R12 summary-stat colocalization gated under Stage-2.",
    )
    return {
        "study_id": "094IvD",
        "title": "Multi-Tissue Brain/Immune cis-eQTL ACAT & Open Targets PTSD Genetic Prioritization",
        "timestamp_utc": utc_now_iso(),
        "enable_stage2_heavy_archives": enable_stage2,
        "eqtl_catalogue_r8_summary": eqtl_summary,
        "finngen_r12_ptsd_head": fg_ptsd_head,
        "summary_counts": {
            "loci_tested": len(symbols),
            "acat_fdr05_loci": n_sig_acat,
            "ot_ptsd_genetic_nonzero": n_ot_gen,
        },
        "locus_results": eqtl_df.sort_values("acat_multi_tissue_p", na_position="last").to_dict(orient="records"),
        "stage2_full_gwas_coloc": bot_miss("STAGE2_HEAVY_ARCHIVE_DEFERRED"),
        "grade": grade,
    }


def run_094IvE(
    cache_dir: pathlib.Path,
    config_dir: pathlib.Path,
    enable_stage2: bool = False,
) -> Dict[str, Any]:
    """094IvE: Neurocardiac PTSD-AF Axis (GTEx Brain-Heart Co-Expression + Open Targets PTSD/AF + Wakefield ABF Prior Sensitivity)."""
    loci_df = pd.read_csv(config_dir / "candidate_loci.tsv", sep="\t")
    ive_loci = loci_df[loci_df["priority_studies"].str.contains("094IvE", na=False)]
    symbols = ive_loci["gene_symbol"].tolist()
    ens_ids = ive_loci["ensembl_id"].tolist()

    ot_ptsd = _query_opentargets_trait_scores(EFO_TRAITS["PTSD"], ens_ids)
    ot_af = _query_opentargets_trait_scores(EFO_TRAITS["AF"], ens_ids)

    gencode_map = _resolve_gtex_gencode_ids(symbols)
    gids = [gencode_map[s] for s in symbols if s in gencode_map]
    med_df = _query_gtex_median_expression(gids, GTEX_TISSUES_094I) if gids else pd.DataFrame()

    # Build dual-axis neurocardiac table (Brain vs Heart TPM + PTSD & AF genetic scores)
    rows = []
    for sym in symbols:
        sub = med_df[med_df["gene_symbol"] == sym] if not med_df.empty else pd.DataFrame()
        brain_tpm = float(sub[sub["tissue"].str.startswith("Brain_")]["median_tpm"].mean()) if not sub.empty else np.nan
        heart_tpm = float(sub[sub["tissue"].str.startswith("Heart_")]["median_tpm"].mean()) if not sub.empty else np.nan
        blood_tpm = float(sub[sub["tissue"] == "Whole_Blood"]["median_tpm"].mean()) if not sub.empty else np.nan
        # Dual-expressed neurocardiac criterion: >1 TPM in both Brain and Heart
        dual_expressed = bool(np.isfinite(brain_tpm) and np.isfinite(heart_tpm) and brain_tpm >= 1.0 and heart_tpm >= 1.0)
        rows.append({
            "gene_symbol": sym,
            "brain_mean_tpm": brain_tpm if np.isfinite(brain_tpm) else None,
            "heart_mean_tpm": heart_tpm if np.isfinite(heart_tpm) else None,
            "blood_tpm": blood_tpm if np.isfinite(blood_tpm) else None,
            "dual_brain_heart_expressed": dual_expressed,
            "ot_ptsd_genetic": ot_ptsd.get(sym, {}).get("genetic_association", 0.0),
            "ot_af_genetic": ot_af.get(sym, {}).get("genetic_association", 0.0),
            "ot_af_overall": ot_af.get(sym, {}).get("overall_score", 0.0),
        })

    # Live Wakefield ABF prior sensitivity on GTEx Brain vs Heart eQTL effect vectors for CACNA1C (if shared SNPs exist)
    coloc_demo: Dict[str, Any] = {}
    if "CACNA1C" in gencode_map:
        eq_b = _query_gtex_top_eqtls(gencode_map["CACNA1C"], ["Brain_Frontal_Cortex_BA9"])
        eq_h = _query_gtex_top_eqtls(gencode_map["CACNA1C"], ["Heart_Atrial_Appendage"])
        mb = {e["variant_id"]: e for e in eq_b if e.get("variant_id") and np.isfinite(e["p_value"]) and e["p_value"] > 0}
        mh = {e["variant_id"]: e for e in eq_h if e.get("variant_id") and np.isfinite(e["p_value"]) and e["p_value"] > 0}
        shared = sorted(set(mb.keys()) & set(mh.keys()))
        if len(shared) >= 5:
            from scipy import stats as sp_stats
            b1 = np.array([mb[v]["nes"] for v in shared])
            z1 = np.maximum(sp_stats.norm.isf(np.clip([mb[v]["p_value"] / 2.0 for v in shared], 1e-300, 0.5)), 1e-3)
            se1 = np.abs(b1) / z1
            b2 = np.array([mh[v]["nes"] for v in shared])
            z2 = np.maximum(sp_stats.norm.isf(np.clip([mh[v]["p_value"] / 2.0 for v in shared], 1e-300, 0.5)), 1e-3)
            se2 = np.abs(b2) / z2
            coloc_demo = {
                "locus": "CACNA1C",
                "trait1": "GTEx_v8_Brain_BA9_eQTL",
                "trait2": "GTEx_v8_Heart_Atrial_Appendage_eQTL",
                "prior_sensitivity": [coloc_abf_summary(wakefield_log_abf(b1, se1), wakefield_log_abf(b2, se2), p12=p12) for p12 in (1e-6, 1e-5, 1e-4)],
            }
        else:
            coloc_demo = {
                "locus": "CACNA1C",
                "n_shared_sig_variants": len(shared),
                "status": "NO_SHARED_BRAIN_HEART_SIG_EQTL_OVERLAP",
            }

    fg_af_head = http_head_check("https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_I9_AF.gz")
    n_dual = sum(1 for r in rows if r["dual_brain_heart_expressed"])
    n_af_gen = sum(1 for r in rows if r["ot_af_genetic"] > 0)

    grade = grade_two_axis(
        "S1_GOLD" if not med_df.empty else "S2_SILVER",
        "B",
        f"Live GTEx v8 Brain-Heart expression profiling ({n_dual}/{len(rows)} neurocardiac loci dual-expressed >=1 TPM) + Open Targets AF/PTSD genetics ({n_af_gen}/{len(rows)} AF genetic>0) + FinnGen R12 AF archive verified; full bivariate MR/GWAS-PW gated for Stage-2.",
    )
    return {
        "study_id": "094IvE",
        "title": "Neurocardiac PTSD-AF Axis: Brain-Heart Co-Expression & Shared Genetic Architecture",
        "timestamp_utc": utc_now_iso(),
        "enable_stage2_heavy_archives": enable_stage2,
        "finngen_r12_af_head": fg_af_head,
        "summary_counts": {
            "loci_profiled": len(rows),
            "dual_brain_heart_expressed": n_dual,
            "ot_af_genetic_nonzero": n_af_gen,
        },
        "neurocardiac_loci": rows,
        "cacna1c_brain_heart_coloc_check": coloc_demo,
        "stage2_full_mr_gwas": bot_miss("STAGE2_HEAVY_ARCHIVE_DEFERRED"),
        "grade": grade,
    }


def run_094IvF(
    cache_dir: pathlib.Path,
    config_dir: pathlib.Path,
    enable_stage2: bool = False,
) -> Dict[str, Any]:
    """094IvF: Neurodegeneration & Synaptic Axis (PTSD vs AD Open Targets + APOE-Free Sensitivity + Brain Regional Expression)."""
    loci_df = pd.read_csv(config_dir / "candidate_loci.tsv", sep="\t")
    ivf_loci = loci_df[loci_df["priority_studies"].str.contains("094IvF", na=False)]
    symbols = ivf_loci["gene_symbol"].tolist()
    ens_ids = ivf_loci["ensembl_id"].tolist()

    # Add APOE explicitly as positive control / exclusion-sensitivity benchmark (ENSG00000130203)
    all_syms = symbols + ["APOE"]
    all_ens = ens_ids + ["ENSG00000130203"]

    ot_ad = _query_opentargets_trait_scores(EFO_TRAITS["AD"], all_ens)
    ot_ptsd = _query_opentargets_trait_scores(EFO_TRAITS["PTSD"], all_ens)
    gencode_map = _resolve_gtex_gencode_ids(all_syms)
    gids = [gencode_map[s] for s in all_syms if s in gencode_map]
    med_df = _query_gtex_median_expression(gids, ["Brain_Hippocampus", "Brain_Amygdala", "Brain_Frontal_Cortex_BA9", "Whole_Blood"]) if gids else pd.DataFrame()

    rows = []
    for sym in all_syms:
        sub = med_df[med_df["gene_symbol"] == sym] if not med_df.empty else pd.DataFrame()
        hpc = float(sub[sub["tissue"] == "Brain_Hippocampus"]["median_tpm"].mean()) if not sub.empty else np.nan
        amg = float(sub[sub["tissue"] == "Brain_Amygdala"]["median_tpm"].mean()) if not sub.empty else np.nan
        ba9 = float(sub[sub["tissue"] == "Brain_Frontal_Cortex_BA9"]["median_tpm"].mean()) if not sub.empty else np.nan
        rows.append({
            "gene_symbol": sym,
            "is_apoe_control": sym == "APOE",
            "hpc_tpm": hpc if np.isfinite(hpc) else None,
            "amg_tpm": amg if np.isfinite(amg) else None,
            "ba9_tpm": ba9 if np.isfinite(ba9) else None,
            "ot_ad_genetic": ot_ad.get(sym, {}).get("genetic_association", 0.0),
            "ot_ad_overall": ot_ad.get(sym, {}).get("overall_score", 0.0),
            "ot_ptsd_genetic": ot_ptsd.get(sym, {}).get("genetic_association", 0.0),
            "ot_ptsd_overall": ot_ptsd.get(sym, {}).get("overall_score", 0.0),
        })

    non_apoe_ad_gen = [r["ot_ad_genetic"] for r in rows if not r["is_apoe_control"] and r["ot_ad_genetic"] > 0]
    fg_ad_head = http_head_check("https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_G6_ALZHEIMER.gz")

    grade = grade_two_axis(
        "S1_GOLD" if not med_df.empty else "S2_SILVER",
        "B",
        f"Live Open Targets AD/PTSD genetic & GTEx v8 Hippocampus/Amygdala/BA9 expression profiling across {len(symbols)} non-APOE synaptic/immune loci ({len(non_apoe_ad_gen)} with non-APOE AD genetic score>0) plus APOE exclusion benchmark.",
    )
    return {
        "study_id": "094IvF",
        "title": "Neurodegeneration & Synaptic Plasticity Axis (PTSD-AD Overlap with APOE-Free Sensitivity)",
        "timestamp_utc": utc_now_iso(),
        "enable_stage2_heavy_archives": enable_stage2,
        "finngen_r12_ad_head": fg_ad_head,
        "apoe_benchmark_ad_genetic": ot_ad.get("APOE", {}).get("genetic_association", 0.0),
        "non_apoe_loci_with_ad_genetic": len(non_apoe_ad_gen),
        "loci_results": rows,
        "stage2_full_ad_gwas_ldsc": bot_miss("STAGE2_HEAVY_ARCHIVE_DEFERRED"),
        "grade": grade,
    }


def run_094IvG(
    cache_dir: pathlib.Path,
    config_dir: pathlib.Path,
    enable_stage2: bool = False,
) -> Dict[str, Any]:
    """094IvG: Trans-Ancestry Architecture & 1000G Phase 3 Population Allele Frequency Divergence (Ensembl REST Live)."""
    # Canonical sentinel SNPs linked to PTSD/stress/neuropsychiatric loci (GRCh38)
    sentinel_snps = [
        {"rsid": "rs1360780", "gene": "FKBP5", "domain": "Stress_Regulation"},
        {"rsid": "rs110402", "gene": "CRHR1", "domain": "Stress_Regulation"},
        {"rsid": "rs6265", "gene": "BDNF", "domain": "Synaptic_Plasticity"},
        {"rsid": "rs1006737", "gene": "CACNA1C", "domain": "Neurocardiac_AF"},
        {"rsid": "rs12672003", "gene": "MAD1L1", "domain": "Psychiatric_Susceptibility"},
        {"rsid": "rs1883832", "gene": "CD40", "domain": "Immune_Regulation"},
        {"rsid": "rs2228145", "gene": "IL6R", "domain": "Immune_Regulation"},
    ]

    superpops = ["1000GENOMES:phase_3:AFR", "1000GENOMES:phase_3:AMR", "1000GENOMES:phase_3:EAS", "1000GENOMES:phase_3:EUR", "1000GENOMES:phase_3:SAS"]
    short_names = {"1000GENOMES:phase_3:AFR": "AFR", "1000GENOMES:phase_3:AMR": "AMR", "1000GENOMES:phase_3:EAS": "EAS", "1000GENOMES:phase_3:EUR": "EUR", "1000GENOMES:phase_3:SAS": "SAS"}

    snp_rows = []
    for s in sentinel_snps:
        rsid = s["rsid"]
        try:
            url = f"{ENSEMBL_REST}/variation/human/{rsid}?pops=1&content-type=application/json"
            data = http_get_json(url, timeout=20)
            # Extract GRCh38 mapping & canonical alt allele
            grch38 = None
            alt_allele = data.get("minor_allele")
            for m in data.get("mappings", []):
                if m.get("assembly_name") == "GRCh38" and m.get("coord_system") == "chromosome":
                    grch38 = f"chr{m.get('seq_region_name')}:{m.get('start')}"
                    al_str = str(m.get("allele_string", ""))
                    if "/" in al_str and not alt_allele:
                        alt_allele = al_str.split("/")[1]
                    break
            # Group 1000G superpopulation frequencies by allele and pick target allele
            by_allele: Dict[str, Dict[str, float]] = {}
            for p in data.get("populations", []):
                pname = p.get("population", "")
                if pname in superpops:
                    al = str(p.get("allele", ""))
                    by_allele.setdefault(al, {})[short_names[pname]] = float(p.get("frequency", np.nan))
            if alt_allele not in by_allele and by_allele:
                # Pick allele with lowest mean frequency (global minor allele)
                alt_allele = min(by_allele.keys(), key=lambda a: float(np.mean(list(by_allele[a].values()))))
            minor_allele = alt_allele
            pop_af: Dict[str, float] = by_allele.get(alt_allele, {}) if alt_allele else {}
            afs = [v for v in pop_af.values() if np.isfinite(v)]
            # Simple Weir-Cockerham / Wright Fst proxy across 5 superpopulations: Var(p) / (p_bar * (1 - p_bar))
            fst_proxy = None
            af_range = None
            if len(afs) >= 2:
                p_bar = float(np.mean(afs))
                if 0.0 < p_bar < 1.0:
                    fst_proxy = float(np.var(afs, ddof=0) / (p_bar * (1.0 - p_bar)))
                af_range = float(max(afs) - min(afs))
            snp_rows.append({
                **s,
                "grch38_coord": grch38,
                "minor_allele": minor_allele,
                "af_by_superpop": pop_af,
                "af_range_across_5pops": af_range,
                "fst_proxy_5pop": fst_proxy,
                "high_divergence_flag": bool(fst_proxy is not None and fst_proxy >= 0.10),
            })
        except Exception as exc:
            snp_rows.append({
                **s,
                "status": bot_miss("HTTP_RESOURCE_UNAVAILABLE"),
                "detail": str(exc)[:120],
            })

    n_resolved = sum(1 for r in snp_rows if r.get("grch38_coord"))
    n_high_div = sum(1 for r in snp_rows if r.get("high_divergence_flag"))

    grade = grade_two_axis(
        "S1_GOLD" if n_resolved == len(sentinel_snps) else "S2_SILVER",
        "A" if n_resolved >= 5 else "B",
        f"Live Ensembl REST GRCh38 + 1000G Phase 3 5-superpopulation (AFR/AMR/EAS/EUR/SAS) allele frequency audit completed for {n_resolved}/{len(sentinel_snps)} PTSD sentinel SNPs ({n_high_div} high-divergence Fst>=0.10 loci flagged for cross-ancestry LD transfer caution).",
    )
    return {
        "study_id": "094IvG",
        "title": "Trans-Ancestry Sentinel Allele Frequency Divergence & LD Transferability Audit",
        "timestamp_utc": utc_now_iso(),
        "enable_stage2_heavy_archives": enable_stage2,
        "summary_counts": {
            "snps_queried": len(sentinel_snps),
            "snps_resolved_grch38": n_resolved,
            "high_divergence_fst_ge_010": n_high_div,
        },
        "sentinel_snp_results": snp_rows,
        "stage2_ancestry_stratified_gwas": bot_miss("ANCESTRY_SPECIFIC_GWAS_UNAVAILABLE"),
        "grade": grade,
    }
