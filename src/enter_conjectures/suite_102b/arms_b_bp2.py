"""Study 102B vNext — Arms 102BvB (v3.0) & 102BvBp2 (v2.0):
Live eQTL Catalogue R8 (GTEx v10) SuSiE Fine-Mapped cis-eQTL/sQTL & Open Targets v4.
"""
from __future__ import annotations

import gzip
import json
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd

from .governance import GOVERNANCE_FLAGS, bh_fdr, bot_miss, dump_strict_json

QTD_DATASETS = {
    "BA9_PFC_ge": ("QTD000176", "brain_frontal_cortex", "ge", 268),
    "BA9_PFC_sQTL": ("QTD000180", "brain_frontal_cortex", "leafcutter", 268),
    "Hippocampus_ge": ("QTD000181", "brain_hippocampus", "ge", 254),
    "Amygdala_ge": ("QTD000146", "brain_amygdala", "ge", 180),
    "ACC_BA24_ge": ("QTD000147", "brain_anterior_cingulate_cortex", "ge", 213),
}


def _scan_susie_credible_sets(
    cs_dir: Path,
    ensg_to_sym: Dict[str, str],
) -> pd.DataFrame:
    """Scan all 5 genome-wide GTEx v10 SuSiE credible-set files for all 159 CGR anchor genes."""
    rows: List[Dict[str, Any]] = []
    for ds_label, (qtd, tissue, qm, nsamp) in QTD_DATASETS.items():
        fpath = cs_dir / f"{qtd}.credible_sets.tsv.gz"
        with gzip.open(fpath, "rt", encoding="utf-8", errors="replace") as fh:
            header = fh.readline().rstrip("\r\n").split("\t")
            idx = {c: i for i, c in enumerate(header)}
            for line in fh:
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) < 11:
                    continue
                gid = parts[idx["gene_id"]].split(".")[0]
                sym = ensg_to_sym.get(gid)
                if not sym:
                    continue
                try:
                    pip = float(parts[idx["pip"]])
                    pv = float(parts[idx["pvalue"]])
                    beta = float(parts[idx["beta"]])
                    se = float(parts[idx["se"]])
                    z = float(parts[idx["z"]])
                    cs_size = int(float(parts[idx["cs_size"]]))
                    cs_r2 = float(parts[idx["cs_min_r2"]])
                except ValueError:
                    continue
                rows.append(
                    {
                        "dataset": ds_label,
                        "dataset_id": qtd,
                        "tissue": tissue,
                        "quant_method": qm,
                        "sample_size": nsamp,
                        "gene": sym,
                        "gene_id": gid,
                        "molecular_trait_id": parts[idx["molecular_trait_id"]],
                        "cs_id": parts[idx["cs_id"]],
                        "variant": parts[idx["variant"]],
                        "rsid": parts[idx["rsid"]],
                        "cs_size": cs_size,
                        "pip": pip,
                        "pvalue": pv,
                        "beta": beta,
                        "se": se,
                        "z": z,
                        "f_stat": z * z,
                        "cs_min_r2": cs_r2,
                    }
                )
    return pd.DataFrame(rows)


def run_102bvB_and_Bp2(
    cache_dir: Path,
    cgr_modules: Dict[str, List[str]],
    out_dir: Path,
) -> Dict[str, Dict[str, Any]]:
    api_dir = cache_dir / "api_live"
    ens_all = json.loads((api_dir / "ensembl_all159_102b.json").read_text())
    ot_raw = json.loads((api_dir / "opentargets_102b_live.json").read_text())
    ot_scores = ot_raw["scores"]

    ensg_to_sym = {v["ensembl_id"]: sym for sym, v in ens_all.items()}
    gene_to_mods: Dict[str, List[str]] = {}
    for m, gs in cgr_modules.items():
        for g in gs:
            gene_to_mods.setdefault(g, []).append(m)

    cs_all = _scan_susie_credible_sets(api_dir / "credible_sets", ensg_to_sym)
    cs_all["primary_module"] = cs_all["gene"].map(lambda g: gene_to_mods.get(g, ["Other"])[0])
    cs_all.to_csv(out_dir / "102BvBp2_v2_susie_all_cs_variants.csv", index=False)

    # Lead variant per (dataset, gene, cs_id)
    cs_leads = (
        cs_all.sort_values(["pip", "pvalue"], ascending=[False, True])
        .drop_duplicates(subset=["dataset", "gene", "cs_id"], keep="first")
        .copy()
    )
    cs_leads["q_bh"] = bh_fdr(cs_leads["pvalue"].tolist())
    cs_leads["ot_MDD"] = cs_leads["gene"].map(lambda g: ot_scores["MDD"].get(g, 0.0))
    cs_leads["ot_BIP"] = cs_leads["gene"].map(lambda g: ot_scores["BIP"].get(g, 0.0))
    cs_leads["ot_SCZ"] = cs_leads["gene"].map(lambda g: ot_scores["SCZ"].get(g, 0.0))
    cs_leads["ot_OCD"] = cs_leads["gene"].map(lambda g: ot_scores["OCD"].get(g, 0.0))
    cs_leads["ot_mean_4dis"] = cs_leads[["ot_MDD", "ot_BIP", "ot_SCZ", "ot_OCD"]].mean(axis=1)
    cs_leads.to_csv(out_dir / "102BvB_v3_eqtl_susie_leads.csv", index=False)

    # 102BvB v3.0: Gene-level causal backbone combining GTEx v10 cis-eQTL/sQTL + Open Targets 4-disorder scores
    all_anchors = sorted(ens_all.keys())
    gene_backbone = []
    for g in all_anchors:
        sub = cs_leads[cs_leads["gene"] == g]
        n_regions = int(sub["dataset"].nunique()) if len(sub) else 0
        n_cs = int(len(sub))
        max_pip = float(sub["pip"].max()) if len(sub) else None
        min_p = float(sub["pvalue"].min()) if len(sub) else None
        max_f = float(sub["f_stat"].max()) if len(sub) else None
        ot_m = float(np.mean([ot_scores[d].get(g, 0.0) for d in ("MDD", "BIP", "SCZ", "OCD")]))
        gene_backbone.append(
            {
                "gene": g,
                "primary_module": gene_to_mods.get(g, ["Other"])[0],
                "n_brain_datasets_with_cs": n_regions,
                "n_credible_sets": n_cs,
                "max_susie_pip": max_pip,
                "min_eqtl_p": min_p,
                "max_f_stat": max_f,
                "ot_MDD": ot_scores["MDD"].get(g, 0.0),
                "ot_BIP": ot_scores["BIP"].get(g, 0.0),
                "ot_SCZ": ot_scores["SCZ"].get(g, 0.0),
                "ot_OCD": ot_scores["OCD"].get(g, 0.0),
                "ot_mean_4dis": ot_m,
            }
        )
    bb_df = pd.DataFrame(gene_backbone).sort_values(["ot_mean_4dis", "n_credible_sets"], ascending=[False, False])
    bb_df.to_csv(out_dir / "102BvB_v3_gene_causal_backbone.csv", index=False)

    # Module-level summary
    mod_summ = []
    for m, gs in cgr_modules.items():
        sub = bb_df[bb_df["gene"].isin(gs)]
        mod_summ.append(
            {
                "module": m,
                "n_genes": int(len(sub)),
                "n_with_susie_cs": int((sub["n_credible_sets"] > 0).sum()),
                "pct_with_susie_cs": float(100.0 * (sub["n_credible_sets"] > 0).mean()),
                "mean_ot_4dis": float(sub["ot_mean_4dis"].mean()),
                "n_high_pip_ge05": int((sub["max_susie_pip"].fillna(0) >= 0.5).sum()),
            }
        )

    ds_summary = {}
    for ds_label, grp in cs_leads.groupby("dataset"):
        ds_summary[ds_label] = {
            "dataset_id": str(grp["dataset_id"].iloc[0]),
            "sample_size": int(grp["sample_size"].iloc[0]),
            "n_cgr_genes_with_cs": int(grp["gene"].nunique()),
            "n_credible_sets": int(len(grp)),
            "n_strong_iv_f_ge_10": int((grp["f_stat"] >= 10.0).sum()),
            "n_high_pip_ge_05": int((grp["pip"] >= 0.50).sum()),
            "top_gene": str(grp.sort_values("pvalue").iloc[0]["gene"]),
            "top_pvalue": float(grp.sort_values("pvalue").iloc[0]["pvalue"]),
            "top_pip": float(grp.sort_values("pip", ascending=False).iloc[0]["pip"]),
        }

    summary_B = {
        "arm": "102BvB",
        "version": "v3.0",
        "governance": GOVERNANCE_FLAGS,
        "n_cgr_anchors_mapped": int(len(all_anchors)),
        "n_genes_with_brain_susie_cs": int((bb_df["n_credible_sets"] > 0).sum()),
        "n_total_brain_credible_sets": int(len(cs_leads)),
        "n_strong_iv_f_ge_10": int((cs_leads["f_stat"] >= 10.0).sum()),
        "dataset_summary": ds_summary,
        "module_causal_density": mod_summ,
        "top_15_convergent_anchors": bb_df[bb_df["n_credible_sets"] > 0].head(15).to_dict(orient="records"),
        "stage2_drive_archive_gates": {
            "brainmeta_cis_eqtl_smr_heidi": bot_miss("STAGE2_DRIVE_BRAINMETA_SMR_ARCHIVE"),
            "pgc_mdd_bip_scz_ocd_gwas_sumstats": bot_miss("STAGE2_DRIVE_PGC_GWAS_ARCHIVE"),
        },
        "status": "PASS",
    }
    dump_strict_json(summary_B, out_dir / "102BvB_v3_summary.json")

    # 102BvBp2 v2.0: High-confidence fine-mapping (PIP >= 0.50 or cs_size <= 5) & cross-region shared-variant replication
    high_conf = cs_leads[(cs_leads["pip"] >= 0.50) | (cs_leads["cs_size"] <= 5)].sort_values("pip", ascending=False)
    high_conf.to_csv(out_dir / "102BvBp2_v2_high_confidence_finemap.csv", index=False)

    # Multi-region shared credible-set variants (same gene + same rsid across >= 2 brain datasets)
    shared_var = (
        cs_all.groupby(["gene", "rsid", "variant"])
        .agg(
            n_datasets=("dataset", "nunique"),
            datasets=("dataset", lambda s: ",".join(sorted(set(s)))),
            max_pip=("pip", "max"),
            min_p=("pvalue", "min"),
            min_cs_size=("cs_size", "min"),
        )
        .reset_index()
    )
    shared_multi = shared_var[shared_var["n_datasets"] >= 2].sort_values(["n_datasets", "max_pip"], ascending=[False, False])
    shared_multi.to_csv(out_dir / "102BvBp2_v2_cross_region_shared_variants.csv", index=False)

    summary_Bp2 = {
        "arm": "102BvBp2",
        "version": "v2.0",
        "governance": GOVERNANCE_FLAGS,
        "n_susie_cs_variants_scanned": int(len(cs_all)),
        "n_credible_sets_total": int(len(cs_leads)),
        "n_high_confidence_cs_pip05_or_size5": int(len(high_conf)),
        "n_pip_ge_05_variants": int((cs_leads["pip"] >= 0.50).sum()),
        "n_single_variant_cs_size1": int((cs_leads["cs_size"] == 1).sum()),
        "n_cross_region_shared_variants": int(len(shared_multi)),
        "n_genes_with_cross_region_replication": int(shared_multi["gene"].nunique()) if len(shared_multi) else 0,
        "top_15_high_pip_finemapped": high_conf[
            ["dataset", "gene", "primary_module", "rsid", "cs_size", "pip", "pvalue", "f_stat", "cs_min_r2", "ot_mean_4dis"]
        ]
        .head(15)
        .to_dict(orient="records"),
        "top_10_cross_region_replicated": shared_multi.head(10).to_dict(orient="records"),
        "stage2_drive_archive_gates": {
            "bryois_2022_8celltype_eqtl_susie": bot_miss("STAGE2_DRIVE_BRYOIS_ARCHIVE"),
            "1kg_eur_in_sample_ld_panel": bot_miss("STAGE2_DRIVE_1KG_EUR_LD"),
        },
        "status": "PASS",
    }
    dump_strict_json(summary_Bp2, out_dir / "102BvBp2_v2_summary.json")

    return {"102BvB": summary_B, "102BvBp2": summary_Bp2}
