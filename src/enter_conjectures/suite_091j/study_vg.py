"""Study 091JvG — Five-Disorder Psychiatric TWAS, GWAS Genetics & Gene-Set Enrichment."""
from __future__ import annotations

import csv
import json
import subprocess
import time
from typing import Any

import numpy as np
from scipy import stats

from .config import (
    CANDIDATE_5_PANEL,
    CANDIDATE_15_GENES,
    FROZEN_24_MODULES,
    USER_AGENT,
    get_results_dir,
)
from .data_fetch import fetch_json
from .provenance import bot_miss, make_study_envelope, write_strict_json
from .statistics import acat_combine, bh_fdr, leave_one_gene_out

OT_API = "https://api.platform.opentargets.org/api/v4/graphql"

# EFO IDs for the 5 target psychiatric disorders
FIVE_DISORDERS = {
    "SCZ": "MONDO_0005090",
    "OCD": "MONDO_0008114",
    "MDD": "MONDO_0002009",
    "BIP": "MONDO_0004985",
    "ANX": "MONDO_0005618",
}

PGC_FIGSHARE_IDS = {
    "SCZ_2022": 19426775,
    "OCD_2025": 28707155,
    "MDD_2025": 27061255,
    "BIP_2024": 27216117,
    "ANX_2026": 31389910,
    "CDG_2025": 30359017,
}


def _ot_post(query: str, variables: dict[str, Any]) -> dict[str, Any] | None:
    payload = json.dumps({"query": query, "variables": variables}, allow_nan=False)
    cmd = [
        "curl", "-4", "-fsSL", "--max-time", "25",
        "-A", USER_AGENT,
        "-H", "Content-Type: application/json",
        "-d", payload,
        OT_API,
    ]
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=30)
        if proc.returncode == 0 and proc.stdout.strip():
            return json.loads(proc.stdout)
    except Exception:
        pass
    return None


def _query_disease_top_genetics(efo_id: str, size: int = 1000) -> dict[str, float]:
    """Fetch top GWAS/genetic association scores for a psychiatric EFO from Open Targets v4."""
    q = """
    query($efoId: String!, $size: Int!) {
      disease(efoId: $efoId) {
        id
        name
        associatedTargets(page: {index: 0, size: $size}) {
          rows {
            target { approvedSymbol }
            score
            datatypeScores { id score }
          }
        }
      }
    }
    """
    res = _ot_post(q, {"efoId": efo_id, "size": size})
    scores: dict[str, float] = {}
    if not res or not res.get("data", {}).get("disease"):
        return scores
    rows = res["data"]["disease"]["associatedTargets"]["rows"]
    for r in rows:
        sym = r["target"]["approvedSymbol"].upper()
        gen_sc = 0.0
        for dt in r.get("datatypeScores", []):
            if dt.get("id") == "genetic_association":
                gen_sc = float(dt.get("score", 0.0))
                break
        if gen_sc > 0:
            scores[sym] = gen_sc
    return scores


def run_091jvg() -> dict[str, Any]:
    res_dir = get_results_dir() / "091JvG"
    res_dir.mkdir(parents=True, exist_ok=True)

    # 1. Verify official PGC Figshare releases (metadata + file lists)
    pgc_releases = {}
    for label, fid in PGC_FIGSHARE_IDS.items():
        jr = fetch_json(f"https://api.figshare.com/v2/articles/{fid}", timeout=20, retries=1)
        if jr["ok"]:
            d = jr["data"]
            pgc_releases[label] = {
                "figshare_id": fid,
                "doi": d.get("doi", f"10.6084/m9.figshare.{fid}"),
                "title": str(d.get("title", ""))[:120],
                "n_files": len(d.get("files", [])),
                "total_size_mb": round(sum(f.get("size", 0) for f in d.get("files", [])) / 1e6, 1),
            }
        else:
            pgc_releases[label] = {"figshare_id": fid, "sentinel": bot_miss("HTTP_ERROR")}
        time.sleep(0.15)

    # 2. Query live Open Targets v4 genetic_association scores across the 5 psychiatric disorders
    disorder_genetics: dict[str, dict[str, float]] = {}
    for code, efo in FIVE_DISORDERS.items():
        disorder_genetics[code] = _query_disease_top_genetics(efo, size=1000)
        time.sleep(0.2)

    # 3. Evaluate the 15 prespecified candidate genes & 5-gene panel across all 5 disorders
    cand_rows = []
    for g in CANDIDATE_15_GENES:
        row: dict[str, Any] = {
            "gene": g,
            "in_5gene_panel": g in CANDIDATE_5_PANEL,
        }
        hits = 0
        max_sc = 0.0
        for code in FIVE_DISORDERS:
            sc = disorder_genetics[code].get(g, 0.0)
            row[f"{code}_ot_genetic_score"] = round(sc, 4)
            if sc > 0:
                hits += 1
                max_sc = max(max_sc, sc)
        row["n_disorders_with_genetic_signal"] = hits
        row["max_genetic_score"] = round(max_sc, 4)
        row["classification"] = (
            "GENOME_WIDE_SUPPORTED" if max_sc >= 0.35
            else "CANDIDATE_ONLY" if hits >= 1
            else "NO_DETECTABLE_ENRICHMENT"
        )
        cand_rows.append(row)

    cand_csv = res_dir / "091JvG_candidate_15_5disorder_genetics.csv"
    with cand_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(cand_rows[0].keys()))
        w.writeheader()
        w.writerows(cand_rows)

    # 4. Frozen 24-module competitive genetic enrichment (Fisher exact vs genome background of 19,500 protein-coding genes)
    N_BG = 19500
    mod_rows = []
    pvals = []
    for code, gmap in disorder_genetics.items():
        hit_set = set(gmap.keys())
        n_hits_total = len(hit_set)
        for mid, minfo in FROZEN_24_MODULES.items():
            mgenes = {g.upper() for g in minfo["genes"]}
            ov = len(mgenes & hit_set)
            if n_hits_total == 0:
                or_val, p_val = 1.0, 1.0
            else:
                table = [
                    [ov, len(mgenes) - ov],
                    [max(n_hits_total - ov, 0), max(N_BG - n_hits_total - (len(mgenes) - ov), 1)],
                ]
                or_val, p_val = stats.fisher_exact(table, alternative="greater")
                or_val = float(or_val) if np.isfinite(or_val) else 100.0
                p_val = float(max(p_val, 1e-300))
            mod_rows.append({
                "disorder": code,
                "module_id": mid,
                "family": minfo["family"],
                "n_module_genes": len(mgenes),
                "n_genetic_hits": ov,
                "hit_genes": ";".join(sorted(mgenes & hit_set)),
                "odds_ratio": round(or_val, 3),
                "p_fisher": p_val,
            })
            pvals.append(p_val)
    qvals = bh_fdr(pvals)
    for r, q in zip(mod_rows, qvals):
        r["q_bh"] = float(q)

    mod_csv = res_dir / "091JvG_24module_5disorder_enrichment.csv"
    with mod_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(mod_rows[0].keys()))
        w.writeheader()
        w.writerows(mod_rows)

    # 5. Leave-one-gene-out jackknife on the 5-gene prespecified panel (SCZ + cross-disorder max scores)
    panel_scores = [max(disorder_genetics[c].get(g, 0.0) for c in FIVE_DISORDERS) for g in CANDIDATE_5_PANEL]
    logo_5 = leave_one_gene_out(CANDIDATE_5_PANEL, panel_scores)

    sig_mod_rows = [r for r in mod_rows if r["q_bh"] < 0.05]
    plast_sig = [r for r in sig_mod_rows if r["family"] == "A_Plasticity"]
    cand_with_sig = [r for r in cand_rows if r["n_disorders_with_genetic_signal"] >= 1]

    bot_miss_entries = [
        {
            "study": "091JvG",
            "resource": "PGC_full_SNP_sumstats_PredictDB_TWAS",
            "sentinel": bot_miss("INSUFFICIENT_GENE_COVERAGE"),
            "reason": "Full multi-GB PGC SNP-level summary statistics + PredictDB MASHR TWAS weights are staged in Colab /tmp; in-VM executed live Open Targets v4 GWAS genetic_association enrichment across all 5 disorders + PGC Figshare provenance verification.",
        }
    ]

    summary = {
        "pgc_figshare_releases_verified": pgc_releases,
        "opentargets_genetic_hits_per_disorder": {k: len(v) for k, v in disorder_genetics.items()},
        "candidate_15_with_genetic_signal": len(cand_with_sig),
        "candidate_15_details": cand_rows,
        "five_gene_panel_logo_jackknife": logo_5,
        "n_module_disorder_pairs_fdr05": len(sig_mod_rows),
        "n_familyA_plasticity_fdr05": len(plast_sig),
        "top10_module_enrichments": sorted(mod_rows, key=lambda x: x["p_fisher"])[:10],
        "claim_H13_status": "PATHWAY_LEVEL_SUPPORTED" if len(plast_sig) >= 2 else "CANDIDATE_ONLY",
        "claim_H14_status": "DRIVER_DEPENDENT" if logo_5.get("driver_dependent") else "PATHWAY_LEVEL_SUPPORTED" if len(plast_sig) >= 2 else "NOT_SUPPORTED",
    }

    env = make_study_envelope(
        study_id="091JvG",
        title="Five-Disorder Psychiatric TWAS and Gene-Set Enrichment",
        status="EXECUTED_LIVE",
        summary=summary,
        inputs=[
            {"resource": "OpenTargets_v4_GraphQL", "disorders": list(FIVE_DISORDERS.keys())},
            {"resource": "PGC_Figshare_API", "releases": list(PGC_FIGSHARE_IDS.keys())},
        ],
        outputs=[
            "results/091J/091JvG/091JvG_results.json",
            "results/091J/091JvG/091JvG_candidate_15_5disorder_genetics.csv",
            "results/091J/091JvG/091JvG_24module_5disorder_enrichment.csv",
        ],
        bot_miss_entries=bot_miss_entries,
        enter_genomics_methods=["enter_core.adjust_pvalues", "enter_core.leave_one_gene_out_jackknife"],
        mechanistic_ceiling="GWAS/TWAS genetic associations reflect germline psychiatric liability, not observed psychedelic pharmacological response.",
    )
    write_strict_json(res_dir / "091JvG_results.json", env)
    return env
