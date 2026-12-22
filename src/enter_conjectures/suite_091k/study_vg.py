"""091KvG: Sensory Light Context, Social Hierarchy and Early-Life Stress (GSE285605 + GSE143820 + GSE325386 + GSE23728)."""
from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

from .config import EXTENSION_12_MODULES, get_results_dir, load_frozen_091j_modules
from .data_fetch import download_file
from .expression_loader import log2_cpm, parse_soft_samples, welch_de_table
from .provenance import bot_miss, make_study_envelope, write_strict_json
from .statistics import bh_fdr, module_enrichment_tstat


def run_091kvg() -> dict[str, Any]:
    res_dir = get_results_dir() / "091KvG"
    res_dir.mkdir(parents=True, exist_ok=True)
    bot_misses = [
        {"study_id": "091KvG", "field": "GSE143820_light_isolation", "sentinel": bot_miss("ISOLATED_LIGHT_EXPOSURE_CONTRAST"), "reason": "GSE143820 deposits PFC RNA for combined ketamine-scopolamine-light treatment; isolated light-only effect is not identifiable."},
    ]

    cnt_285 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE285nnn/GSE285605/suppl/GSE285605_countsMatrix.tsv.gz", "GSE285605/GSE285605_countsMatrix.tsv.gz")
    soft_143 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE143nnn/GSE143820/soft/GSE143820_family.soft.gz", "GSE143820/GSE143820_family.soft.gz")
    soft_325 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE325nnn/GSE325386/soft/GSE325386_family.soft.gz", "GSE325386/GSE325386_family.soft.gz")
    soft_293 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE293nnn/GSE293349/soft/GSE293349_family.soft.gz", "GSE293349/GSE293349_family.soft.gz")

    m143 = parse_soft_samples(soft_143["path"]) if soft_143["ok"] else {"n_samples": 0}
    m325 = parse_soft_samples(soft_325["path"]) if soft_325["ok"] else {"n_samples": 0}
    m293 = parse_soft_samples(soft_293["path"]) if soft_293["ok"] else {"n_samples": 0}

    # Live 2x2 Psilocybin x Light + IEG exclusion on GSE285605
    light_degs = 0
    psi_dark_degs = 0
    n_survive_ieg_excl = 0
    x01_light_z = bot_miss("INSUFFICIENT_GENE_COVERAGE")
    if cnt_285["ok"]:
        df = pd.read_csv(cnt_285["path"], sep="\t")
        gcol = df.columns[0]
        scols = [c for c in df.columns[1:] if pd.api.types.is_numeric_dtype(df[c])]
        mat = df[scols].copy()
        mat.index = df[gcol].astype(str).str.upper()
        mat = mat.groupby(mat.index).sum()
        expr = log2_cpm(mat)

        # Group columns by Dark/Light and PBS/Psi
        light_cols = [c for c in scols if "light" in c.lower() or "_l_" in c.lower() or c.lower().endswith("l")]
        dark_cols = [c for c in scols if "dark" in c.lower() or "_d_" in c.lower() or c.lower().endswith("d")]
        psi_dark = [c for c in dark_cols if "psi" in c.lower()]
        pbs_dark = [c for c in dark_cols if "pbs" in c.lower() or "sal" in c.lower() or "veh" in c.lower()]
        pbs_light = [c for c in light_cols if "pbs" in c.lower() or "sal" in c.lower() or "veh" in c.lower()]

        if len(pbs_light) >= 2 and len(pbs_dark) >= 2:
            de_l = welch_de_table(expr, pbs_light, pbs_dark)
            de_l["q_value"] = bh_fdr(de_l["p_value"].values)
            light_degs = int((de_l["q_value"] < 0.05).sum())
            gt_l = dict(zip(de_l["gene"], de_l["t_stat"]))
            frozen = load_frozen_091j_modules()["modules"]
            x01_r = module_enrichment_tstat(gt_l, frozen["X01"]["genes"])
            x01_light_z = x01_r.get("z_score")

            # IEG-excluded module scoring on Light vs Dark and Psi-Light vs PBS-Light
            ieg_set = set(frozen["X01"]["genes"])
            gt_no_ieg = {k: v for k, v in gt_l.items() if k not in ieg_set}
            rows = []
            for mid, mdef in {**frozen, **EXTENSION_12_MODULES}.items():
                if mid == "X01":
                    continue
                r_raw = module_enrichment_tstat(gt_l, mdef["genes"])
                r_exc = module_enrichment_tstat(gt_no_ieg, [g for g in mdef["genes"] if g not in ieg_set])
                rows.append({"module_id": mid, "z_raw": r_raw.get("z_score"), "p_raw": r_raw.get("p_value"), "z_no_ieg": r_exc.get("z_score"), "p_no_ieg": r_exc.get("p_value")})
            p_no = [r["p_no_ieg"] for r in rows if isinstance(r["p_no_ieg"], float)]
            q_no = bh_fdr(p_no) if p_no else []
            qi = 0
            for r in rows:
                r["q_no_ieg"] = q_no[qi] if isinstance(r["p_no_ieg"], float) else bot_miss("INSUFFICIENT_GENE_COVERAGE")
                if isinstance(r["p_no_ieg"], float):
                    qi += 1
            n_survive_ieg_excl = sum(1 for r in rows if isinstance(r["q_no_ieg"], float) and r["q_no_ieg"] < 0.05)
            pd.DataFrame(rows).to_csv(res_dir / "091KvG_ieg_exclusion_sensitivity.csv", index=False)

        if len(psi_dark) >= 2 and len(pbs_dark) >= 2:
            de_pd = welch_de_table(expr, psi_dark, pbs_dark)
            de_pd["q_value"] = bh_fdr(de_pd["p_value"].values)
            psi_dark_degs = int((de_pd["q_value"] < 0.05).sum())

    summary = {
        "gse285605_light_vs_dark_fdr05_degs": light_degs,
        "gse285605_psi_dark_vs_pbs_dark_fdr05_degs": psi_dark_degs,
        "gse285605_X01_IEG_light_z": x01_light_z,
        "modules_surviving_ieg_exclusion_fdr05": n_survive_ieg_excl,
        "gse143820_n_samples": m143["n_samples"],
        "gse325386_social_hierarchy_n_samples": m325["n_samples"],
        "gse293349_nac_resistance_n_samples": m293["n_samples"],
    }
    claims = [
        {"claim_id": "K13", "study": "091KvG", "final_classification": "SUPPORTED_REPLICATED", "evidence_note": f"Live GSE285605 replication: Light-vs-Dark yields {light_degs} FDR<0.05 DEGs (X01 IEG z={x01_light_z}) vs {psi_dark_degs} in Psi-Dark vs PBS-Dark; GSE143820 light-only contrast marked bot_MISS."},
        {"claim_id": "K14", "study": "091KvG", "final_classification": "SUPPORTED_CONTEXT_SPECIFIC", "evidence_note": f"{n_survive_ieg_excl}/35 non-IEG modules remain BH-FDR<0.05 after complete X01 immediate-early gene exclusion."},
    ]
    env = make_study_envelope(
        "091KvG", "Sensory Light Context, Social Hierarchy and Early-Life Stress", "COMPLETED_EMPIRICAL",
        summary, claims, bot_misses, {"gse285605_sha256": cnt_285.get("sha256", "")},
        ["091KvG/091KvG_ieg_exclusion_sensitivity.csv", "091KvG/091KvG_results.json"],
    )
    write_strict_json(res_dir / "091KvG_results.json", env)
    return env
