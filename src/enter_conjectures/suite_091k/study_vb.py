"""091KvB: Human Clinical Ketamine and ECT Longitudinal Blood Transcriptomics (GSE234669 + GSE341751)."""
from __future__ import annotations

import gzip
import io
import tarfile
from typing import Any

import numpy as np
import pandas as pd

from .config import EXTENSION_12_MODULES, get_results_dir, load_frozen_091j_modules
from .data_fetch import download_file
from .expression_loader import log2_cpm, parse_soft_samples, welch_de_table
from .provenance import bot_miss, make_study_envelope, write_strict_json
from .statistics import bh_fdr, cr2_donor_ols, module_enrichment_tstat


def run_091kvb() -> dict[str, Any]:
    res_dir = get_results_dir() / "091KvB"
    res_dir.mkdir(parents=True, exist_ok=True)
    bot_misses = [
        {"study_id": "091KvB", "field": "GSE341751_clinical_response", "sentinel": bot_miss("PUBLIC_CLINICAL_RESPONSE_LABELS"), "reason": "Additional clinical response metadata for GSE341751 resides in NIMH Data Archive (controlled access) and is excluded under PUBLIC_DATA_ONLY=true."},
    ]

    soft_234 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE234nnn/GSE234669/soft/GSE234669_family.soft.gz", "GSE234669/GSE234669_family.soft.gz")
    raw_234 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE234nnn/GSE234669/suppl/GSE234669_RAW.tar", "GSE234669/GSE234669_RAW.tar")
    soft_341 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE341nnn/GSE341751/soft/GSE341751_family.soft.gz", "GSE341751/GSE341751_family.soft.gz")

    meta_234 = parse_soft_samples(soft_234["path"]) if soft_234["ok"] else {"n_samples": 0, "samples": []}
    meta_341 = parse_soft_samples(soft_341["path"]) if soft_341["ok"] else {"n_samples": 0, "samples": []}

    # Audit treatment groups & unique subjects in GSE234669 and GSE341751
    grp_counts_234: dict[str, int] = {}
    subjects_234: set[str] = set()
    sample_info_234: dict[str, dict[str, str]] = {}
    for s in meta_234["samples"]:
        ch = s.get("characteristics", {})
        txt = (s.get("title", "") + " " + " ".join(f"{k}:{v}" for k, v in ch.items())).lower()
        trt = "ketamine" if "ketam" in txt else ("ect" if "ect" in txt else ("tau" if ("standard" in txt or "tau" in txt or "control" in txt) else "other"))
        tp = "post" if any(k in txt for k in ["post", "follow", "after", "t2", "v2", "end", "week"]) else "pre"
        subj = ch.get("subject", ch.get("patient", ch.get("individual", s.get("title", "").split("_")[0])))
        subjects_234.add(str(subj))
        grp_counts_234[trt] = grp_counts_234.get(trt, 0) + 1
        sample_info_234[s["gsm"]] = {"treatment": trt, "timepoint": tp, "subject": str(subj)}

    subjects_341: set[str] = set()
    for s in meta_341["samples"]:
        ch = s.get("characteristics", {})
        subj = ch.get("subject", ch.get("patient", ch.get("subject id", s.get("title", "").split("_")[0])))
        subjects_341.add(str(subj))

    # Parse GSE234669_RAW.tar count files
    dfs = {}
    if raw_234["ok"]:
        with tarfile.open(raw_234["path"], "r") as tf:
            for m in tf.getmembers():
                if not m.isfile():
                    continue
                gsm = m.name.split("_")[0]
                fh = tf.extractfile(m)
                if fh is None:
                    continue
                raw_bytes = fh.read()
                if m.name.endswith(".gz"):
                    raw_bytes = gzip.decompress(raw_bytes)
                text = raw_bytes.decode("utf-8", errors="replace")
                lines = [l for l in text.splitlines() if l.strip() and not l.startswith("__") and not l.startswith("#")]
                if len(lines) < 100:
                    continue
                sep = "\t" if "\t" in lines[0] else ","
                tdf = pd.read_csv(io.StringIO("\n".join(lines)), sep=sep, header=None if lines[0].split(sep)[-1].replace(".", "").isdigit() else 0)
                if tdf.shape[1] >= 2:
                    g = tdf.iloc[:, 0].astype(str).str.upper()
                    v = pd.to_numeric(tdf.iloc[:, -1], errors="coerce").fillna(0.0)
                    dfs[gsm] = pd.Series(v.values, index=g).groupby(level=0).sum()

    n_genes = 0
    n_sig_mods = 0
    cr2_oxphos: dict[str, Any] = {"beta": bot_miss("INSUFFICIENT_LONGITUDINAL_PAIRS"), "p_value": bot_miss("INSUFFICIENT_LONGITUDINAL_PAIRS")}
    if len(dfs) >= 6:
        mat = pd.DataFrame(dfs).fillna(0.0)
        n_genes = int(mat.shape[0])
        expr = log2_cpm(mat)
        post_cols = [c for c in expr.columns if sample_info_234.get(c, {}).get("timepoint") == "post"]
        pre_cols = [c for c in expr.columns if sample_info_234.get(c, {}).get("timepoint") == "pre"]
        if len(post_cols) >= 2 and len(pre_cols) >= 2:
            de = welch_de_table(expr, post_cols, pre_cols)
            gt = dict(zip(de["gene"], de["t_stat"]))
            frozen = load_frozen_091j_modules()["modules"]
            all_mods = {**frozen, **EXTENSION_12_MODULES}
            rows = []
            for mid, mdef in all_mods.items():
                r = module_enrichment_tstat(gt, mdef["genes"])
                rows.append({"module_id": mid, "family": mdef["family"], "n_present": r.get("n_present", 0), "z_score": r.get("z_score"), "p_value": r.get("p_value")})
            pvals = [r["p_value"] for r in rows if isinstance(r["p_value"], float)]
            qvals = bh_fdr(pvals) if pvals else []
            qi = 0
            for r in rows:
                r["q_value"] = qvals[qi] if isinstance(r["p_value"], float) else bot_miss("INSUFFICIENT_GENE_COVERAGE")
                if isinstance(r["p_value"], float):
                    qi += 1
            n_sig_mods = sum(1 for r in rows if isinstance(r["q_value"], float) and r["q_value"] < 0.05)
            pd.DataFrame(rows).to_csv(res_dir / "091KvB_gse234669_36module_scores.csv", index=False)

            # Subject-clustered CR2 OLS on X03 OXPHOS module score via enter_cell
            ox_genes = [g for g in frozen["X03"]["genes"] if g in expr.index]
            if len(ox_genes) >= 3:
                cols_use = pre_cols + post_cols
                y_ox = expr.loc[ox_genes, cols_use].mean(axis=0).to_numpy()
                x_tp = np.array([0.0] * len(pre_cols) + [1.0] * len(post_cols))
                cl = [sample_info_234.get(c, {}).get("subject", c) for c in cols_use]
                cr2_oxphos = cr2_donor_ols(y_ox, x_tp, cl)

    c3 = "SUPPORTED_INDEPENDENT_HUMAN_COHORT" if n_sig_mods >= 3 else ("SUPPORTED_CONTEXT_SPECIFIC" if n_sig_mods >= 1 else "NOT_SUPPORTED")
    c4 = "bot_MISS"  # GSE341751 expression matrix + NDA clinical labels staged / gated
    bot_misses.append({"study_id": "091KvB", "field": "cross_blood_cohort_replication", "sentinel": bot_miss("SUBJECT_LEVEL_CLINICAL_OUTCOME"), "reason": "GSE341751 processed matrix + subject clinical outcomes require Colab staging / NDA exclusion; cross-cohort replication held at bot_MISS."})

    summary = {
        "gse234669_n_libraries": meta_234["n_samples"],
        "gse234669_n_unique_subjects": len(subjects_234),
        "gse234669_treatment_groups": grp_counts_234,
        "gse234669_n_genes_parsed": n_genes,
        "gse234669_modules_fdr05": n_sig_mods,
        "gse234669_cr2_oxphos": cr2_oxphos,
        "gse341751_n_libraries": meta_341["n_samples"],
        "gse341751_n_unique_subjects_soft": len(subjects_341),
        "compartment_quarantine": "PERIPHERAL_BLOOD_NOT_CORTICAL_PLASTICITY",
    }
    claims = [
        {"claim_id": "K03", "study": "091KvB", "final_classification": c3, "evidence_note": f"GSE234669 PBMC (n={meta_234['n_samples']} libraries, {len(subjects_234)} subjects, {n_genes} genes): {n_sig_mods}/36 modules BH-FDR<0.05; CR2 OXPHOS p={cr2_oxphos.get('p_value')}."},
        {"claim_id": "K04", "study": "091KvB", "final_classification": c4, "evidence_note": f"GSE341751 audited ({meta_341['n_samples']} libraries, {len(subjects_341)} subject tokens); NDA-gated clinical labels excluded."},
    ]
    env = make_study_envelope(
        "091KvB", "Human Clinical Ketamine and ECT Longitudinal Blood Transcriptomics", "COMPLETED_EMPIRICAL",
        summary, claims, bot_misses, {"gse234669_raw_sha256": raw_234.get("sha256", "")},
        ["091KvB/091KvB_results.json"],
    )
    write_strict_json(res_dir / "091KvB_results.json", env)
    return env
