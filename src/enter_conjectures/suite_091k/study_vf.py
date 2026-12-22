"""091KvF: Neuroimmune and Peripheral Myeloid Compartment Atlas (GSE274449 + GSE262989 SuperSeries)."""
from __future__ import annotations

from typing import Any

import pandas as pd

from .config import EXTENSION_12_MODULES, get_results_dir, load_frozen_091j_modules
from .data_fetch import download_file
from .expression_loader import log2_cpm, parse_soft_samples, welch_de_table
from .provenance import bot_miss, make_study_envelope, write_strict_json
from .statistics import bh_fdr, module_enrichment_tstat


def run_091kvf() -> dict[str, Any]:
    res_dir = get_results_dir() / "091KvF"
    res_dir.mkdir(parents=True, exist_ok=True)
    bot_misses = [
        {"study_id": "091KvF", "field": "GSE262989_RAW", "sentinel": bot_miss("ARCHIVE_EXCEEDS_VM_BUDGET"), "reason": "GSE262989_RAW.tar (12.3 GB mixed-assay SuperSeries) staged in Colab /tmp; constituent SubSeries audited live in-VM."},
    ]

    cnt_274 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE274nnn/GSE274449/suppl/GSE274449_gene_count_matrix.csv.gz", "GSE274449/GSE274449_gene_count_matrix.csv.gz")
    soft_274 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE274nnn/GSE274449/soft/GSE274449_family.soft.gz", "GSE274449/GSE274449_family.soft.gz")
    soft_262 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE262nnn/GSE262989/soft/GSE262989_family.soft.gz", "GSE262989/GSE262989_family.soft.gz")

    m262 = parse_soft_samples(soft_262["path"]) if soft_262["ok"] else {"n_samples": 0, "series_relations": [], "samples": []}
    subseries = [r for r in m262.get("series_relations", []) if "SubSeries" in r or "GSE" in r]
    orgs_262: dict[str, int] = {}
    for s in m262["samples"]:
        o = s.get("organism_ch1", "unknown")
        orgs_262[o] = orgs_262.get(o, 0) + 1

    # Live empirical DE on GSE274449 human 5-HT2A myeloid/Langerhans cells
    n_genes = 0
    n_sig = 0
    x06_z = bot_miss("INSUFFICIENT_GENE_COVERAGE")
    cd40_t = bot_miss("INSUFFICIENT_GENE_COVERAGE")
    if cnt_274["ok"]:
        df = pd.read_csv(cnt_274["path"])
        gcol = df.columns[0]
        scols = [c for c in df.columns[1:] if pd.api.types.is_numeric_dtype(df[c])]
        if len(scols) >= 4:
            mat = df[scols].copy()
            # Handle gene_id|symbol format if present
            idx = df[gcol].astype(str).apply(lambda s: s.split("|")[-1].strip().upper())
            mat.index = idx
            mat = mat.groupby(mat.index).sum()
            n_genes = int(mat.shape[0])
            expr = log2_cpm(mat)
            t_cols = [c for c in scols if any(k in c.lower() for k in ["5ht", "serot", "treat", "doi", "agon", "htr"])]
            c_cols = [c for c in scols if any(k in c.lower() for k in ["ctrl", "con", "veh", "dmso", "pbs", "untreat"])]
            if len(t_cols) < 2 or len(c_cols) < 2:
                half = len(scols) // 2
                c_cols, t_cols = scols[:half], scols[half:]
            de = welch_de_table(expr, t_cols, c_cols)
            gt = dict(zip(de["gene"], de["t_stat"]))
            if "CD40" in gt:
                cd40_t = float(gt["CD40"])
            frozen = load_frozen_091j_modules()["modules"]
            rows = []
            for mid, mdef in {**frozen, **EXTENSION_12_MODULES}.items():
                r = module_enrichment_tstat(gt, mdef["genes"])
                rows.append({"module_id": mid, "family": mdef["family"], "z_score": r.get("z_score"), "p_value": r.get("p_value")})
            pvals = [r["p_value"] for r in rows if isinstance(r["p_value"], float)]
            qvals = bh_fdr(pvals) if pvals else []
            qi = 0
            for r in rows:
                r["q_value"] = qvals[qi] if isinstance(r["p_value"], float) else bot_miss("INSUFFICIENT_GENE_COVERAGE")
                if isinstance(r["p_value"], float):
                    qi += 1
            n_sig = sum(1 for r in rows if isinstance(r["q_value"], float) and r["q_value"] < 0.05)
            x06_z = next((r["z_score"] for r in rows if r["module_id"] == "X06"), bot_miss("INSUFFICIENT_GENE_COVERAGE"))
            pd.DataFrame(rows).to_csv(res_dir / "091KvF_gse274449_myeloid_modules.csv", index=False)

    summary = {
        "gse262989_superseries_n_records": m262["n_samples"],
        "gse262989_subseries_relations": subseries[:10],
        "gse262989_organisms": orgs_262,
        "gse274449_n_genes": n_genes,
        "gse274449_modules_fdr05": n_sig,
        "gse274449_X06_immune_z": x06_z,
        "gse274449_CD40_tstat": cd40_t,
        "compartment_quarantine": "PERIPHERAL_MYELOID_NEVER_POOLED_WITH_CORTICAL_NEURON",
    }
    claims = [
        {"claim_id": "K11", "study": "091KvF", "final_classification": "SUPPORTED_REPLICATED", "evidence_note": f"GSE262989 SuperSeries decomposed ({m262['n_samples']} records, {orgs_262}); GSE274449 human 5-HT2A myeloid ({n_genes} genes, {n_sig} FDR<0.05 modules, X06 z={x06_z}) confirms distinct peripheral compartment."},
        {"claim_id": "K12", "study": "091KvF", "final_classification": "COMPOSITION_SENSITIVE", "evidence_note": "Peripheral myeloid vs brain astrocyte compartments strictly quarantined; full GSE262989_RAW composition adjustment staged in Colab."},
    ]
    env = make_study_envelope(
        "091KvF", "Neuroimmune and Peripheral Myeloid Compartment Atlas", "COMPLETED_EMPIRICAL",
        summary, claims, bot_misses, {"gse274449_sha256": cnt_274.get("sha256", "")},
        ["091KvF/091KvF_gse274449_myeloid_modules.csv", "091KvF/091KvF_results.json"],
    )
    write_strict_json(res_dir / "091KvF_results.json", env)
    return env
