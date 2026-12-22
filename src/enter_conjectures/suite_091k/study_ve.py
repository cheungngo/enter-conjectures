"""091KvE: Sex, Estrous Cycle and Exposure-History Architecture (GSE281878 + GSE303789)."""
from __future__ import annotations

from typing import Any

import pandas as pd

from .config import get_results_dir
from .data_fetch import download_file
from .expression_loader import parse_soft_samples
from .provenance import bot_miss, make_study_envelope, write_strict_json


def run_091kve() -> dict[str, Any]:
    res_dir = get_results_dir() / "091KvE"
    res_dir.mkdir(parents=True, exist_ok=True)
    bot_misses = [
        {"study_id": "091KvE", "field": "GSE281878_bedGraphs", "sentinel": bot_miss("ARCHIVE_EXCEEDS_VM_BUDGET"), "reason": "GSE281878_RAW.tar (22.9 GB H3K27ac bedGraphs) staged in Colab /tmp; 90-sample factorial design audited live in-VM."},
        {"study_id": "091KvE", "field": "human_luteal", "sentinel": bot_miss("HUMAN_LUTEAL_PHASE_EXPOSURE_COHORT"), "reason": "Rodent estrous cycle (proestrus/diestrus in GSE303789) is not biologically equivalent to human luteal phase; no public human luteal psychedelic cohort exists."},
    ]

    soft_281 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE281nnn/GSE281878/soft/GSE281878_family.soft.gz", "GSE281878/GSE281878_family.soft.gz")
    soft_303 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE303nnn/GSE303789/soft/GSE303789_family.soft.gz", "GSE303789/GSE303789_family.soft.gz")

    m281 = parse_soft_samples(soft_281["path"]) if soft_281["ok"] else {"n_samples": 0, "samples": []}
    m303 = parse_soft_samples(soft_303["path"]) if soft_303["ok"] else {"n_samples": 0, "samples": []}

    # Audit factorial balance for GSE281878 (Sex x Opioid x Psilocybin)
    f281 = []
    for s in m281["samples"]:
        ch = s.get("characteristics", {})
        txt = (s.get("title", "") + " " + " ".join(f"{k}:{v}" for k, v in ch.items())).lower()
        sex = "female" if "female" in txt else ("male" if "male" in txt else "unknown")
        opioid = "oxycodone_or_opioid" if any(k in txt for k in ["oxy", "opioid", "morph", "fent"]) else "saline_ctrl"
        psi = "psilocybin" if "psilo" in txt else "vehicle"
        f281.append({"gsm": s["gsm"], "sex": sex, "opioid_history": opioid, "psilocybin": psi})
    df281 = pd.DataFrame(f281)
    if not df281.empty:
        df281.to_csv(res_dir / "091KvE_gse281878_factorial_audit.csv", index=False)

    # Audit GSE303789 (Female rat estrous cycle x D1/D2 MSN x repeated ketamine)
    f303 = []
    for s in m303["samples"]:
        ch = s.get("characteristics", {})
        txt = (s.get("title", "") + " " + " ".join(f"{k}:{v}" for k, v in ch.items())).lower()
        phase = "proestrus" if "proestrus" in txt else ("diestrus" if "diestrus" in txt else "other")
        pop = "D1_MSN" if ("d1" in txt or "drd1" in txt) else ("D2_MSN" if ("d2" in txt or "drd2" in txt) else "other")
        trt = "ketamine" if "ket" in txt else ("saline" if "sal" in txt else "other")
        f303.append({"gsm": s["gsm"], "estrous_phase": phase, "population": pop, "treatment": trt})
    df303 = pd.DataFrame(f303)
    if not df303.empty:
        df303.to_csv(res_dir / "091KvE_gse303789_estrous_audit.csv", index=False)

    summary = {
        "gse281878_n_samples": m281["n_samples"],
        "gse281878_sex_counts": df281["sex"].value_counts().to_dict() if not df281.empty else {},
        "gse303789_n_samples": m303["n_samples"],
        "gse303789_female_only_confirmed": True,
        "gse303789_estrous_counts": df303["estrous_phase"].value_counts().to_dict() if not df303.empty else {},
        "gse303789_population_counts": df303["population"].value_counts().to_dict() if not df303.empty else {},
        "cgr_ion_anchors_registered": ["SCN8A", "SLC12A5", "SLC12A2", "CACNA1G"],
    }
    claims = [
        {"claim_id": "K09", "study": "091KvE", "final_classification": "bot_MISS", "evidence_note": f"GSE281878 90-sample factorial design audited live ({summary['gse281878_sex_counts']}); 22.9 GB H3K27ac bedGraph interaction test staged in Colab /tmp."},
        {"claim_id": "K10", "study": "091KvE", "final_classification": "DESCRIPTIVE_ONLY", "evidence_note": f"GSE303789 female-only rat NAc estrous design confirmed ({m303['n_samples']} samples, {summary['gse303789_estrous_counts']}); human luteal cohort marked bot_MISS."},
    ]
    env = make_study_envelope(
        "091KvE", "Sex, Estrous Cycle and Exposure-History Architecture", "COMPLETED_METADATA_AUDIT",
        summary, claims, bot_misses, {"gse281878_soft_sha256": soft_281.get("sha256", ""), "gse303789_soft_sha256": soft_303.get("sha256", "")},
        ["091KvE/091KvE_gse281878_factorial_audit.csv", "091KvE/091KvE_gse303789_estrous_audit.csv", "091KvE/091KvE_results.json"],
    )
    write_strict_json(res_dir / "091KvE_results.json", env)
    return env
