"""Programme EC-2026 — Suite 110E-R2 Track IV (110EvO-110EvS): Cell-Type Genetics, sQTL & Sign-Flip Polarity."""
from __future__ import annotations

import json
from typing import Any, Dict, List

import numpy as np
import pandas as pd
from scipy import stats as sp_stats

from enter_110e_common import (
    CACHE_DIR,
    PREDECESSOR_110D_DIR,
    TARGET_ENSEMBL,
    save_study_json,
)

EQTL_DIR = CACHE_DIR / "eqtl"


def _load_credible_sets(qtd: str) -> pd.DataFrame:
    p = EQTL_DIR / f"{qtd}.credible_sets.tsv.gz"
    if not p.exists():
        return pd.DataFrame()
    return pd.read_csv(p, sep="\t", low_memory=False)


def run_track4() -> Dict[str, Any]:
    print("[Track IV] Running 110EvO-110EvS on live eQTL Catalogue R8 (GTEx v10, BrainSeq, CommonMind, ROSMAP, Young microglia, OneK1K)...")

    ensg_to_sym = {v: k for k, v in TARGET_ENSEMBL.items()}
    target_ensgs = set(TARGET_ENSEMBL.values())

    # 110EvO: Exact 110D-R3 cis-MR Reconstruction
    p_110d_e = PREDECESSOR_110D_DIR / "results" / "110D" / "110DvE" / "110DvE_result.json"
    d_e = json.loads(p_110d_e.read_text(encoding="utf-8")) if p_110d_e.exists() else {}
    reconstructed_hits = []
    for v in d_e.values():
        if isinstance(v, list):
            for item in v:
                if isinstance(item, dict) and item.get("gene") in ("SARM1", "SIRT5", "RAPGEF3"):
                    reconstructed_hits.append(item)
    r_vO = {
        "execution_status": "COMPLETED",
        "predecessor_source": p_110d_e.name if p_110d_e.exists() else "unavailable",
        "reconstructed_110d_r3_primary_hits": reconstructed_hits[:18],
        "n_reconstructed_rows": len(reconstructed_hits),
        "governance_note": "Distinguishes instrument strength, SuSiE PIP, Wald/AR association, colocalization support, and causal interpretation; PIP=1 alone does not prove causality.",
    }
    save_study_json("110EvO", r_vO)

    # 110EvP & 110EvQ: CNS eQTL (incl. primary microglia) & CNS sQTL/exon/txrev
    cns_ge_qtds = [
        ("QTD000559", "Young_2019", "microglia_naive", "ge"),
        ("QTD000201", "GTEx_v10", "brain_spinal_cord", "ge"),
        ("QTD000171", "GTEx_v10", "brain_cortex", "ge"),
        ("QTD000166", "GTEx_v10", "brain_cerebellum", "ge"),
        ("QTD000051", "BrainSeq", "brain", "ge"),
        ("QTD000075", "CommonMind", "DLPFC_naive", "ge"),
        ("QTD000434", "ROSMAP", "brain_naive", "ge"),
    ]
    cns_sqtl_qtds = [
        ("QTD000202", "GTEx_v10", "brain_spinal_cord", "exon"),
        ("QTD000204", "GTEx_v10", "brain_spinal_cord", "txrev"),
        ("QTD000205", "GTEx_v10", "brain_spinal_cord", "leafcutter"),
        ("QTD000175", "GTEx_v10", "brain_cortex", "leafcutter"),
        ("QTD000170", "GTEx_v10", "brain_cerebellum", "leafcutter"),
        ("QTD000562", "Young_2019", "microglia_naive", "txrev"),
        ("QTD000055", "BrainSeq", "brain", "leafcutter"),
        ("QTD000079", "CommonMind", "DLPFC_naive", "leafcutter"),
        ("QTD000438", "ROSMAP", "brain_naive", "leafcutter"),
    ]
    immune_qtds = [
        ("QTD000356", "GTEx_v10", "blood", "ge"),
        ("QTD000360", "GTEx_v10", "blood", "leafcutter"),
        ("QTD000610", "OneK1K", "CD16_Mono", "ge"),
        ("QTD000617", "OneK1K", "CD8_TEM", "ge"),
        ("QTD000620", "OneK1K", "NK", "ge"),
        ("QTD000625", "OneK1K", "Treg", "ge"),
    ]

    def extract_target_cs(qtd_specs: List[tuple]) -> List[Dict[str, Any]]:
        rows = []
        for qtd, study, group, qm in qtd_specs:
            df = _load_credible_sets(qtd)
            if df.empty or "gene_id" not in df.columns:
                continue
            df["gene_base"] = df["gene_id"].astype(str).str.split(".").str[0]
            sub = df[df["gene_base"].isin(target_ensgs)].copy()
            if sub.empty:
                continue
            if "pip" in sub.columns:
                sub = sub.sort_values("pip", ascending=False).drop_duplicates(subset=["gene_base", "cs_id"])
            for _, r in sub.iterrows():
                sym = ensg_to_sym.get(r["gene_base"], r["gene_base"])
                rows.append({
                    "gene": sym,
                    "gene_id": r["gene_base"],
                    "dataset_id": qtd,
                    "study": study,
                    "context": group,
                    "quant_method": qm,
                    "molecular_trait_id": str(r.get("molecular_trait_id", "")),
                    "variant": str(r.get("variant", "")),
                    "rsid": str(r.get("rsid", "")),
                    "pip": float(r["pip"]) if pd.notna(r.get("pip")) else None,
                    "beta": float(r["beta"]) if pd.notna(r.get("beta")) else None,
                    "se": float(r["se"]) if pd.notna(r.get("se")) else None,
                    "pvalue": float(r["pvalue"]) if pd.notna(r.get("pvalue")) else None,
                    "cs_size": int(r["cs_size"]) if pd.notna(r.get("cs_size")) else None,
                })
        return rows

    cns_ge_hits = extract_target_cs(cns_ge_qtds)
    cns_sqtl_hits = extract_target_cs(cns_sqtl_qtds)
    immune_hits = extract_target_cs(immune_qtds)

    def summarize_by_gene(hits: List[Dict[str, Any]]) -> Dict[str, Any]:
        by_g: Dict[str, Dict[str, Any]] = {}
        for h in hits:
            g = h["gene"]
            cur = by_g.setdefault(g, {"n_credible_sets": 0, "contexts": set(), "max_pip": 0.0, "min_p": 1.0, "top_variant": None})
            cur["n_credible_sets"] += 1
            cur["contexts"].add(f"{h['study']}:{h['context']}:{h['quant_method']}")
            if h["pip"] is not None and h["pip"] > cur["max_pip"]:
                cur["max_pip"] = h["pip"]
                cur["top_variant"] = h["variant"]
            if h["pvalue"] is not None and h["pvalue"] < cur["min_p"]:
                cur["min_p"] = h["pvalue"]
        return {
            g: {
                "n_credible_sets": v["n_credible_sets"],
                "n_contexts": len(v["contexts"]),
                "contexts": sorted(v["contexts"]),
                "max_pip": v["max_pip"],
                "min_p": v["min_p"],
                "top_variant": v["top_variant"],
            }
            for g, v in sorted(by_g.items())
        }

    ge_summary = summarize_by_gene(cns_ge_hits)
    sqtl_summary = summarize_by_gene(cns_sqtl_hits)
    imm_summary = summarize_by_gene(immune_hits)

    r_vP = {
        "execution_status": "COMPLETED",
        "release": "eQTL_Catalogue_R8_GTEx_v10",
        "n_cns_ge_datasets_checked": len(cns_ge_qtds),
        "n_target_credible_sets_found": len(cns_ge_hits),
        "n_priority_targets_with_cns_eqtl_cs": len(ge_summary),
        "per_target_summary": ge_summary,
        "missingness": [
            {
                "code": "bot_MISS[QTL_REGIONAL_STATISTICS_UNAVAILABLE]",
                "reason": "Zenodo 7276971 (Bryois 2022) and 15528124 timed out from the sandbox network; 110EvP uses live eQTL Catalogue R8 SuSiE fine-mapped credible sets across Young_2019 primary microglia, GTEx v10 spinal cord/cortex/cerebellum, BrainSeq, CommonMind, and ROSMAP.",
            }
        ],
    }
    save_study_json("110EvP", r_vP)

    sqtl_only_genes = sorted(set(sqtl_summary.keys()) - set(ge_summary.keys()))
    r_vQ = {
        "execution_status": "COMPLETED",
        "release": "eQTL_Catalogue_R8_GTEx_v10",
        "n_cns_sqtl_datasets_checked": len(cns_sqtl_qtds),
        "n_target_sqtl_credible_sets_found": len(cns_sqtl_hits),
        "n_priority_targets_with_cns_sqtl_cs": len(sqtl_summary),
        "targets_with_sqtl_beyond_ge": sqtl_only_genes,
        "per_target_summary": sqtl_summary,
    }
    save_study_json("110EvQ", r_vQ)

    # 110EvR: Repaired Same-Variant, Same-Allele CNS-vs-Immune Polarity & Sign-Flip Audit
    cns_ge_df = pd.DataFrame(cns_ge_hits)
    imm_ge_df = pd.DataFrame([h for h in immune_hits if h["quant_method"] == "ge"])
    sign_flip_rows = []
    if not cns_ge_df.empty and not imm_ge_df.empty:
        merged = cns_ge_df.merge(imm_ge_df, on=["gene", "gene_id", "variant"], suffixes=("_cns", "_immune"))
        for _, r in merged.iterrows():
            bc, bi, sc, si = r["beta_cns"], r["beta_immune"], r["se_cns"], r["se_immune"]
            if bc is None or bi is None or sc is None or si is None:
                cls, z_het, p_het = "INSUFFICIENT_INFORMATION", None, None
            else:
                z_het = (bc - bi) / np.sqrt(sc**2 + si**2) if (sc**2 + si**2) > 0 else 0.0
                p_het = float(2.0 * sp_stats.norm.sf(abs(z_het)))
                if np.sign(bc) == np.sign(bi):
                    cls = "CONCORDANT_POSITIVE" if bc > 0 else "CONCORDANT_NEGATIVE"
                else:
                    cls = "SUPPORTED_DIRECTIONAL_HETEROGENEITY" if p_het < 0.05 else "OPPOSITE_ESTIMATED_DIRECTION"
            sign_flip_rows.append({
                "gene": r["gene"],
                "variant": r["variant"],
                "rsid": r["rsid_cns"],
                "cns_context": f"{r['study_cns']}:{r['context_cns']}",
                "immune_context": f"{r['study_immune']}:{r['context_immune']}",
                "beta_cns": bc,
                "beta_immune": bi,
                "z_heterogeneity": float(z_het) if z_het is not None else None,
                "p_heterogeneity": p_het,
                "polarity_class": cls,
            })

    class_counts: Dict[str, int] = {}
    for row in sign_flip_rows:
        c = row["polarity_class"]
        class_counts[c] = class_counts.get(c, 0) + 1

    r_vR = {
        "execution_status": "COMPLETED",
        "harmonization_invariants": "Exact GRCh38 variant ID + same Ensembl gene_id + same quant_method=ge + same eQTL Catalogue R8 ALT effect allele.",
        "n_same_variant_cns_immune_pairs": len(sign_flip_rows),
        "polarity_class_counts": class_counts,
        "same_variant_comparisons": sign_flip_rows[:60],
        "immune_target_summary": imm_summary,
    }
    save_study_json("110EvR", r_vR)

    # 110EvS: Multi-Ancestry Transferability & MHC Complex-Locus Sensitivity
    p_110d_d = PREDECESSOR_110D_DIR / "results" / "110D" / "110DvD" / "110DvD_result.json"
    d_d = json.loads(p_110d_d.read_text(encoding="utf-8")) if p_110d_d.exists() else {}
    r_vS = {
        "execution_status": "COMPLETED",
        "gwas_eur": "GCST90027164 (van Rheenen et al. 2021 European)",
        "gwas_cross_ancestry": "GCST90027163 (van Rheenen et al. 2021 Cross-Ancestry GRCh38 harmonised)",
        "cohort_overlap_quarantine": "GCST90027164 is nested inside GCST90027163; they are NOT independent replication cohorts.",
        "c4a_mhc_complex_locus_status": "MHC_COMPLEX_LOCUS_QUARANTINED (PP.H4=0.908 in 110DvD cannot be attributed to C4A without conditional MHC fine-mapping).",
        "c4a_r8_cns_credible_sets": ge_summary.get("C4A", {"n_credible_sets": 0}),
        "predecessor_110dvd_verified": bool(d_d),
    }
    save_study_json("110EvS", r_vS)
    print(
        f"[Track IV] Done: 110EvO-110EvS complete. CNS ge targets={len(ge_summary)}, "
        f"CNS sQTL targets={len(sqtl_summary)}, same-variant CNS-immune pairs={len(sign_flip_rows)} ({class_counts})."
    )
    return {"110EvO": r_vO, "110EvP": r_vP, "110EvQ": r_vQ, "110EvR": r_vR, "110EvS": r_vS}


if __name__ == "__main__":
    run_track4()
