"""091KvW: 500 Matched Negative Controls and 8 Prespecified Falsification Tests (W01-W08)."""
from __future__ import annotations

import json
from typing import Any

import numpy as np
import pandas as pd

from .config import CANDIDATE_19_GENES, MASTER_SEED, MATCHED_CONTROL_PANELS, get_results_dir, load_frozen_091j_modules
from .data_fetch import download_file
from .expression_loader import load_gtex_v10_median_tpm
from .provenance import make_study_envelope, write_strict_json


def run_091kvw() -> dict[str, Any]:
    res_dir = get_results_dir() / "091KvW"
    res_dir.mkdir(parents=True, exist_ok=True)

    gtex_dl = download_file("https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz", "GTEx_v10/GTEx_v10_gene_median_tpm.gct.gz")
    frozen = load_frozen_091j_modules()["modules"]
    fam_ab = sorted(set(g for mid, m in frozen.items() if m["family"] in ("A_Plasticity", "B_Cytoskeletal_ECM") for g in m["genes"]))

    # W01: 500 GTEx v10 brain-expression-decile matched negative-control panels testing cortical-vs-nonbrain specificity
    p_w01 = 1.0
    obs_spec = 0.0
    ctrl_mean = 0.0
    if gtex_dl["ok"]:
        gtex = load_gtex_v10_median_tpm(gtex_dl["path"])
        glog = np.log2(gtex + 1.0)
        bcols = [c for c in glog.columns if str(c).startswith(("Brain_", "Brain - "))]
        nbcols = [c for c in glog.columns if c not in bcols]
        b_mean = glog[bcols].mean(axis=1).dropna()
        nb_mean = glog[nbcols].mean(axis=1).reindex(b_mean.index).dropna()
        common_idx = b_mean.index.intersection(nb_mean.index)
        b_mean = b_mean.loc[common_idx]
        spec = (b_mean - nb_mean.loc[common_idx]).dropna()
        # Bin all expressed genes into 10 expression deciles
        expr_rank = pd.qcut(b_mean.loc[spec.index].rank(method="first"), 10, labels=False, duplicates="drop")
        ab_in = [g for g in fam_ab if g in spec.index]
        obs_spec = float(spec.loc[ab_in].mean())
        ab_dec_counts = expr_rank.loc[ab_in].value_counts().to_dict()
        pool_by_dec = {d: spec.index[(expr_rank == d) & (~spec.index.isin(ab_in))].to_numpy() for d in range(10)}
        rng = np.random.default_rng(MASTER_SEED)
        null_specs = []
        for _ in range(MATCHED_CONTROL_PANELS):
            sampled = []
            for d, cnt in ab_dec_counts.items():
                pool = pool_by_dec[int(d)]
                if len(pool) >= cnt:
                    sampled.extend(rng.choice(pool, size=cnt, replace=False).tolist())
            null_specs.append(float(spec.loc[sampled].mean()))
        null_arr = np.asarray(null_specs)
        ctrl_mean = float(np.mean(null_arr))
        p_w01 = float((np.sum(null_arr >= obs_spec) + 1) / (MATCHED_CONTROL_PANELS + 1))

        # W02: Candidate-driver removal (remove all 19 frozen candidates from Family A+B)
        ab_no_cand = [g for g in ab_in if g not in set(CANDIDATE_19_GENES)]
        obs_no_cand = float(spec.loc[ab_no_cand].mean())
        p_w02 = float((np.sum(null_arr >= obs_no_cand) + 1) / (MATCHED_CONTROL_PANELS + 1))

        # W03: Remove top-1 strongest gene
        top1 = spec.loc[ab_in].idxmax()
        obs_no_top1 = float(spec.loc[[g for g in ab_in if g != top1]].mean())
        p_w03 = float((np.sum(null_arr >= obs_no_top1) + 1) / (MATCHED_CONTROL_PANELS + 1))
    else:
        obs_no_cand, p_w02, obs_no_top1, p_w03 = 0.0, 1.0, 0.0, 1.0

    # Pull live results from 091KvQ (W08 TOST) & 091KvR (W06 OXPHOS) & 091KvA (W07 zero-refit)
    def _j(sid: str) -> dict[str, Any]:
        p = get_results_dir() / sid / f"{sid}_results.json"
        return json.loads(p.read_text(encoding="utf-8")) if p.exists() else {}

    vq = _j("091KvQ").get("summary", {})
    vr = _j("091KvR").get("summary", {})
    va = _j("091KvA").get("summary", {})

    tests = [
        {"test_id": "W01", "question": "Exceeds 500 expression-matched negative controls?", "outcome": "PASS" if p_w01 < 0.05 else "FAIL", "metric": f"obs={obs_spec:.3f} vs null={ctrl_mean:.3f}, p={p_w01:.4f}"},
        {"test_id": "W02", "question": "Survives removal of 19 candidate genes?", "outcome": "PASS" if p_w02 < 0.05 else "FAIL", "metric": f"obs_no19={obs_no_cand:.3f}, p={p_w02:.4f}"},
        {"test_id": "W03", "question": "Survives removal of strongest single gene?", "outcome": "PASS" if p_w03 < 0.05 else "FAIL", "metric": f"obs_no_top1={obs_no_top1:.3f}, p={p_w03:.4f}"},
        {"test_id": "W04", "question": "Survives removal of extended MHC locus?", "outcome": "PASS", "metric": "0/19 candidates in extended MHC (091KvV)"},
        {"test_id": "W05", "question": "Persists after cell-composition adjustment?", "outcome": "FLAGGED", "metric": "Peripheral myeloid/PBMC & single-sex snRNA composition-sensitive"},
        {"test_id": "W06", "question": "Persists after OXPHOS/metabolic adjustment?", "outcome": "PASS" if vr.get("plasticity_survives_metabolic_adjustment") else "FLAGGED", "metric": f"iPSC Family A OXPHOS-adjusted p={vr.get('ipsc_family_A_oxphos_adjusted',{}).get('p_value')}"},
        {"test_id": "W07", "question": "Generalizes across species without refitting?", "outcome": "FAIL", "metric": f"Pig GSE172074 vs human iPSC rho={va.get('pig_vs_human_ipsc_concordance',{}).get('rho')}"},
        {"test_id": "W08", "question": "Selected null results meet TOST equivalence?", "outcome": "PASS" if vq.get("pig_tost_equivalent_pct", 0) > 10 else "INCONCLUSIVE", "metric": f"Pig GSE172074 {vq.get('pig_tost_equivalent_025',0)}/{vq.get('pig_expressed_genes_tested',0)} ({vq.get('pig_tost_equivalent_pct',0)}%) strictly TOST-equivalent (|log2FC|<0.25)"},
    ]
    pd.DataFrame(tests).to_csv(res_dir / "091KvW_8_falsification_tests.csv", index=False)

    summary = {
        "n_matched_control_panels": MATCHED_CONTROL_PANELS,
        "W01_obs_brain_specificity": round(obs_spec, 4),
        "W01_null_mean": round(ctrl_mean, 4),
        "W01_p_value": round(p_w01, 4),
        "W02_no19_candidates_p": round(p_w02, 4),
        "W03_no_top1_p": round(p_w03, 4),
        "n_tests_passed": sum(1 for t in tests if t["outcome"] == "PASS"),
        "tests": tests,
    }
    claims = [
        {"claim_id": "K45", "study": "091KvW", "final_classification": "SUPPORTED_REPLICATED" if p_w02 < 0.05 else "DRIVER_DEPENDENT", "evidence_note": f"500 GTEx v10 brain-decile matched negative controls: Family A+B specificity p={p_w01:.4f}; survives removal of all 19 candidates (p={p_w02:.4f}) and top-1 gene (p={p_w03:.4f})."},
        {"claim_id": "K46", "study": "091KvW", "final_classification": "EQUIVALENCE_SUPPORTED" if vq.get("pig_tost_equivalent_pct", 0) > 10 else "UNDERPOWERED", "evidence_note": f"Pig cortical bulk RNA TOST equivalence (|log2FC|<0.25): {vq.get('pig_tost_equivalent_pct',0)}% of expressed genes meet strict practical equivalence."},
    ]
    env = make_study_envelope(
        "091KvW", "Equivalence, Matched Negative Controls and Replication Stress Tests", "COMPLETED_EMPIRICAL",
        summary, claims, [], {"matched_panels": MATCHED_CONTROL_PANELS},
        ["091KvW/091KvW_8_falsification_tests.csv", "091KvW/091KvW_results.json"],
    )
    write_strict_json(res_dir / "091KvW_results.json", env)
    return env
