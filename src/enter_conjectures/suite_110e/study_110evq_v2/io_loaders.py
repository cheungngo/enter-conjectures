"""Live data loaders for 24 eQTL Catalogue R8 SuSiE datasets, GCST90027164 GRCh38 ALS GWAS, and GSE116622."""

from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path
from typing import Any, Dict, List, Set, Tuple

import numpy as np
import pandas as pd

from .config import BLOOD_QTDS, CNS_GE_QTDS, CNS_SQTL_QTDS


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_gene_ensembl_map() -> Dict[str, str]:
    p = Path(__file__).resolve().parent / "gene_ensembl_map.json"
    return json.loads(p.read_text(encoding="utf-8"))


def _parse_variant_key(var_str: str) -> Tuple[str, str, str, str] | None:
    """Parse eQTL Catalogue variant 'chr1_1023775_G_A' -> ('1', '1023775', 'G', 'A')."""
    if not isinstance(var_str, str) or "_" not in var_str:
        return None
    toks = var_str.split("_")
    if len(toks) != 4:
        return None
    chrom = toks[0].replace("chr", "")
    return chrom, toks[1], toks[2].upper(), toks[3].upper()


def load_susie_datasets(
    data_dir: Path,
    ensg_to_sym: Dict[str, str],
) -> Dict[str, Any]:
    """Load all 24 eQTL Catalogue R8 SuSiE credible-set files filtered to the 228 ALS20+CGR12+P35 genes."""
    susie_dir = data_dir / "susie"
    target_ensgs = set(ensg_to_sym.keys())

    def _load_group(specs: List[tuple], category: str) -> Tuple[pd.DataFrame, List[Dict[str, Any]]]:
        frames = []
        manifest_rows = []
        for spec in specs:
            qtd, study, context, qm, n_samp = spec[:5]
            in_r2 = bool(spec[5]) if len(spec) > 5 else False
            fpath = susie_dir / f"{qtd}.credible_sets.tsv.gz"
            if not fpath.exists():
                raise FileNotFoundError(f"Missing SuSiE credible-set file: {fpath}")
            df = pd.read_csv(fpath, sep="\t", low_memory=False)
            n_total_rows = len(df)
            df["gene_base"] = df["gene_id"].astype(str).str.split(".").str[0]
            sub = df[df["gene_base"].isin(target_ensgs)].copy()
            sub["gene"] = sub["gene_base"].map(ensg_to_sym)
            sub["dataset_id"] = qtd
            sub["study"] = study
            sub["context"] = context
            sub["quant_method"] = qm
            sub["sample_size"] = int(n_samp)
            sub["category"] = category
            sub["in_110e_r2"] = in_r2
            frames.append(sub)
            manifest_rows.append({
                "dataset_id": qtd,
                "category": category,
                "study": study,
                "context": context,
                "quant_method": qm,
                "sample_size": int(n_samp),
                "in_110e_r2": in_r2,
                "total_cs_rows_genomewide": int(n_total_rows),
                "target228_cs_rows": int(len(sub)),
                "target228_unique_cs": int(sub[["gene_base", "cs_id"]].drop_duplicates().shape[0]) if len(sub) else 0,
                "target228_unique_genes": int(sub["gene"].nunique()) if len(sub) else 0,
                "bytes": int(fpath.stat().st_size),
                "sha256": sha256_file(fpath),
            })
        out_df = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
        return out_df, manifest_rows

    cns_sqtl_df, m_sqtl = _load_group(CNS_SQTL_QTDS, "CNS_sQTL")
    cns_ge_df, m_ge = _load_group(CNS_GE_QTDS, "CNS_eQTL")
    blood_df, m_bl = _load_group(BLOOD_QTDS, "Blood_Control")

    return {
        "cns_sqtl": cns_sqtl_df,
        "cns_ge": cns_ge_df,
        "blood": blood_df,
        "dataset_manifest": pd.DataFrame(m_sqtl + m_ge + m_bl),
    }


def stream_als_gwas_for_variants(
    gwas_path: Path,
    needed_variants: Set[str],
) -> Tuple[Dict[str, Dict[str, Any]], Dict[str, Any]]:
    """Stream GCST90027164.h.tsv.gz once and extract harmonized GRCh38 stats for all needed variants."""
    if not gwas_path.exists():
        raise FileNotFoundError(f"Missing ALS GWAS file: {gwas_path}")

    # Build set of (chrom, pos) keys for fast O(1) filtering during streaming
    needed_cp: Set[Tuple[str, str]] = set()
    for v in needed_variants:
        parsed = _parse_variant_key(v)
        if parsed is not None:
            needed_cp.add((parsed[0], parsed[1]))

    gwas_by_cp_alleles: Dict[Tuple[str, str, str, str], Dict[str, Any]] = {}
    n_rows_scanned = 0
    with gzip.open(gwas_path, "rt", errors="replace") as f:
        header = f.readline().rstrip("\n").split("\t")
        idx = {col: i for i, col in enumerate(header)}
        i_chr = idx["hm_chrom"]
        i_pos = idx["hm_pos"]
        i_oa = idx["hm_other_allele"]
        i_ea = idx["hm_effect_allele"]
        i_beta = idx["hm_beta"]
        i_se = idx["standard_error"]
        i_p = idx["p_value"]
        i_eaf = idx["hm_effect_allele_frequency"]
        i_rs = idx["hm_rsid"]

        for line in f:
            n_rows_scanned += 1
            parts = line.rstrip("\n").split("\t")
            cp = (parts[i_chr], parts[i_pos])
            if cp not in needed_cp:
                continue
            oa = parts[i_oa].upper()
            ea = parts[i_ea].upper()
            try:
                beta = float(parts[i_beta])
                se = float(parts[i_se])
                pval = float(parts[i_p])
                eaf = float(parts[i_eaf]) if parts[i_eaf] not in ("NA", "", "nan") else np.nan
            except ValueError:
                continue
            if not (np.isfinite(beta) and np.isfinite(se) and se > 0 and np.isfinite(pval)):
                continue
            gwas_by_cp_alleles[(cp[0], cp[1], oa, ea)] = {
                "hm_rsid": parts[i_rs],
                "hm_other_allele": oa,
                "hm_effect_allele": ea,
                "hm_beta": beta,
                "se": se,
                "p_value": pval,
                "eaf": eaf,
            }

    # Harmonize each eQTL variant ('chrC_POS_REF_ALT', where ALT is the eQTL effect allele)
    matched: Dict[str, Dict[str, Any]] = {}
    n_flipped = 0
    for v in needed_variants:
        parsed = _parse_variant_key(v)
        if parsed is None:
            continue
        chrom, pos, ref, alt = parsed
        direct = gwas_by_cp_alleles.get((chrom, pos, ref, alt))
        if direct is not None:
            matched[v] = {
                "gwas_beta_aligned": float(direct["hm_beta"]),
                "gwas_se": float(direct["se"]),
                "gwas_p": float(direct["p_value"]),
                "gwas_eaf": float(direct["eaf"]) if np.isfinite(direct["eaf"]) else None,
                "gwas_rsid": direct["hm_rsid"],
                "allele_flipped": False,
            }
            continue
        flipped = gwas_by_cp_alleles.get((chrom, pos, alt, ref))
        if flipped is not None:
            n_flipped += 1
            matched[v] = {
                "gwas_beta_aligned": float(-flipped["hm_beta"]),
                "gwas_se": float(flipped["se"]),
                "gwas_p": float(flipped["p_value"]),
                "gwas_eaf": float(1.0 - flipped["eaf"]) if np.isfinite(flipped["eaf"]) else None,
                "gwas_rsid": flipped["hm_rsid"],
                "allele_flipped": True,
            }

    witness = {
        "gwas_file": gwas_path.name,
        "bytes": int(gwas_path.stat().st_size),
        "sha256": sha256_file(gwas_path),
        "n_rows_scanned": int(n_rows_scanned),
        "n_unique_qtl_variants_queried": int(len(needed_variants)),
        "n_variants_matched_in_gwas": int(len(matched)),
        "n_variants_allele_flipped": int(n_flipped),
    }
    return matched, witness


def load_gse116622_spliced_genes(sig_path: Path) -> Dict[str, Dict[str, Any]]:
    """Optional cross-study triangulation with 110EvM (GSE116622 ALS-FTD LeafCutter splice junctions)."""
    if not sig_path.exists():
        return {}
    jdf = pd.read_csv(sig_path, sep="\t")
    jdf["gene"] = jdf.index.astype(str).str.split().str[-1].str.split(",").str[0].str.upper()
    jdf["max_abs_dpsi"] = np.maximum.reduce([
        jdf["ALShigh"].abs().to_numpy(dtype=float),
        jdf["C9"].abs().to_numpy(dtype=float),
        jdf["FTD"].abs().to_numpy(dtype=float),
    ])
    grp = jdf.groupby("gene").agg(
        n_gse116622_sig_junctions=("max_abs_dpsi", "size"),
        max_abs_dpsi_gse116622=("max_abs_dpsi", "max"),
    )
    return {
        str(g): {
            "n_gse116622_sig_junctions": int(r["n_gse116622_sig_junctions"]),
            "max_abs_dpsi_gse116622": float(r["max_abs_dpsi_gse116622"]),
        }
        for g, r in grp.iterrows()
    }
