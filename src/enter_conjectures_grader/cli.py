"""Command-line interface for enter-conjectures-grader v2.0.0 (Programme EC-2026 v16.0.0).

Usage:
    enter-grade run --repo /path/to/enter-conjectures --out outputs/
    enter-grade audit --repo /path/to/enter-conjectures
"""

from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import asdict
from datetime import datetime, timezone
from pathlib import Path
import sys
from typing import Any, Dict, List

import pandas as pd

from . import __version__
from .atlas_adjudicator import adjudicate_atlas_v9, audit_legacy_drift
from .extractors import extract_all_conjectures, extract_all_studies
from .rubric import grade_conjecture_hypothesis, grade_finding, grade_study
from .schemas import GOVERNANCE_CONTRACT, sha256_file, write_strict_json


def run_grading_pipeline(repo_path: Path, out_dir: Path) -> Dict[str, Any]:
    """Execute the full deterministic two-axis grading pipeline across all 17 suites (371 studies)."""
    repo = Path(repo_path).resolve()
    out = Path(out_dir).resolve()
    out.mkdir(parents=True, exist_ok=True)

    # Remove stale v1 filenames if upgrading an existing outputs/ directory
    for stale in (
        "study_grades_259.csv",
        "study_grades_259.json",
        "finding_grades_all_studies.csv",
        "finding_grades_all_studies.json",
        "study_grades_371.csv",
        "study_grades_371.json",
        "finding_grades_all_371_studies.csv",
        "finding_grades_all_371_studies.json",
        "new_suites_112_findings.csv",
        "new_suites_112_findings.json",
        "conjecture_hypothesis_grades_37.csv",
        "conjecture_hypothesis_grades_37.json",
    ):
        sp = out / stale
        if sp.exists():
            sp.unlink()

    raw_studies = extract_all_studies(repo)
    study_grades = [grade_study(ev) for ev in raw_studies]
    finding_grades = [grade_finding(ev, sg) for ev, sg in zip(raw_studies, study_grades)]
    new_suite_findings = [f for f in finding_grades if f.cohort_wave == "NEW_V11_TO_V16"]

    raw_conjectures = extract_all_conjectures(repo)
    conjecture_grades = [grade_conjecture_hypothesis(c) for c in raw_conjectures]

    atlas_v9 = adjudicate_atlas_v9(repo)
    drift_audit = audit_legacy_drift(repo)

    # 1. Write CSV artifacts
    n_s = len(study_grades)
    n_new = len(new_suite_findings)
    n_c = len(conjecture_grades)
    pd.DataFrame([s.to_flat_dict() for s in study_grades]).to_csv(out / f"study_grades_{n_s}.csv", index=False)
    pd.DataFrame([f.to_flat_dict() for f in finding_grades]).to_csv(out / f"finding_grades_all_{n_s}_studies.csv", index=False)
    pd.DataFrame([f.to_flat_dict() for f in new_suite_findings]).to_csv(out / f"new_suites_{n_new}_findings.csv", index=False)
    pd.DataFrame([asdict(c) for c in conjecture_grades]).to_csv(out / f"conjecture_hypothesis_grades_{n_c}.csv", index=False)
    pd.DataFrame([t.to_flat_dict() for t in atlas_v9]).to_csv(out / "atlas_v9_target_grades_29.csv", index=False)
    pd.DataFrame([asdict(d) for d in drift_audit]).to_csv(out / "legacy_drift_audit.csv", index=False)

    # 2. Write strict RFC 8259 JSON artifacts
    generated_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    meta = {
        "grader_version": __version__,
        "governance": GOVERNANCE_CONTRACT,
        "generated_utc": generated_utc,
        "n_studies": len(study_grades),
        "n_new_v11_v16_studies": len(new_suite_findings),
        "n_findings": len(finding_grades),
        "n_conjecture_hypotheses": len(conjecture_grades),
        "n_atlas_targets": len(atlas_v9),
        "n_legacy_drift_issues": len(drift_audit),
    }

    write_strict_json(out / f"study_grades_{n_s}.json", {**meta, "studies": [asdict(s) for s in study_grades]})
    write_strict_json(out / f"finding_grades_all_{n_s}_studies.json", {**meta, "findings": [asdict(f) for f in finding_grades]})
    write_strict_json(out / f"new_suites_{n_new}_findings.json", {**meta, "findings": [asdict(f) for f in new_suite_findings]})
    write_strict_json(out / f"conjecture_hypothesis_grades_{n_c}.json", {**meta, "conjectures": [asdict(c) for c in conjecture_grades]})
    write_strict_json(out / "atlas_v9_target_grades_29.json", {**meta, "targets": [asdict(t) for t in atlas_v9]})
    write_strict_json(out / "legacy_drift_audit.json", {**meta, "issues": [asdict(d) for d in drift_audit]})

    # 3. Summary statistics
    suite_counts = Counter(s.suite for s in study_grades)
    exec_counts = Counter(s.execution_status for s in study_grades)
    audit_counts = Counter(s.audit_status for s in study_grades)
    rigor_counts = Counter(s.rigor_tier for s in study_grades)
    tier_counts = Counter(f.finding_tier for f in finding_grades)
    new_tier_counts = Counter(f.finding_tier for f in new_suite_findings)
    conj_tier_counts = Counter(c.finding_tier for c in conjecture_grades)
    conflation_fixes = [s.study_id for s in study_grades if s.conflation_fixed]

    # Per-suite breakdown table
    suite_order = [
        "108B", "108Cv", "108Dv", "108F", "108Ev", "108Hv", "108G", "083D", "ENTERGENO", "CROSSWALK_ENTERGENO", "108I",
        "083E", "083F", "083G", "083H", "109A", "109B", "109C", "109D", "ENTERGENO3", "110A", "110C", "110B", "110D", "111A", "111B", "111C", "111D", "106A", "105A", "105B", "106B", "086S", "103B", "103E", "082A", "074D", "104A", "084C", "087G", "094I", "107A", "104B", "011C", "091J", "104C", "091L", "091K", "104D", "102B", "102C", "107B", "102D", "084D", "102E", "110E", "108J", "110G", "110H", "112A", "110F", "112B", "112C", "011D", "112D", "011E", "113A", "084E", "109E", "113B", "113C", "REV001", "CONN01", "CONN02",
    "REV001B",
    "CONN03",
    "REV002A",
    "CONN04",
    "CONN05",
    "REV002B",
    "CONN06",
    "REV001C",
    "CONN01B",
    ]
    by_suite_f: Dict[str, List[Any]] = {s: [] for s in suite_order}
    for f in finding_grades:
        by_suite_f.setdefault(f.suite, []).append(f)

    # 4. Write GRADING_MASTER_REPORT.md
    lines: List[str] = [
        f"# Programme EC-2026 (`v54.0.0`) Unified Grading Master Report (`grader v{__version__}`)",
        "",
        f"- **Generated (UTC)**: `{generated_utc}`",
        f"- **Governance**: `{GOVERNANCE_CONTRACT['standard']}` (`TWO_AXIS_DECOUPLING=true`, `BAR_INCREMENT=0`, `bot_MISS != 0.0`)",
        f"- **Total Coverage**: **{len(study_grades)} studies** across **{len(suite_counts)} suites** (**259** Core v1–v10 + **{len(new_suite_findings)}** New v11–v54), **{len(conjecture_grades)} sub-study conjectures/hypotheses** (`083H` H01–H17 + `109B` H01–H20 + `109C` H01–H24 + `109D` C01–C36 + `110A` H01–H11 + `110C` H01–H12 + `110B` H01–H12 + `110D` H01–H12 + `111A` H01–H12 + `111B` H01–H12 + `111C` H01–H30 + `111D` H01–H48 + `105B` H01–H48 + `106B` H01–H48), and **{len(atlas_v9)} Atlas v9.0 targets/modules**",
        f"- **Legacy & Cross-Suite Drift Issues Flagged**: **{len(drift_audit)}** (Study/Finding Conflations Fixed: `{', '.join(conflation_fixes) or 'None'}`)",
        "",
        f"## 1. Suite-by-Suite Finding Tier Matrix (All {len(suite_counts)} Suites, {len(study_grades)} Studies)",
        "",
        "| Suite | Wave | N | A++ | A+ | A | B | C | D | X | U | M | Mean Priority |",
        "| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for s in suite_order:
        flist = by_suite_f.get(s, [])
        if not flist:
            continue
        tc = Counter(x.finding_tier for x in flist)
        wave = "NEW (v11-v75)" if flist[0].cohort_wave == "NEW_V11_TO_V16" else "CORE (v1-v10)"
        mean_p = sum(x.composite_priority_score for x in flist) / len(flist)
        lines.append(
            f"| **{s}** | {wave} | {len(flist)} | {tc['A++']} | {tc['A+']} | {tc['A']} | {tc['B']} | {tc['C']} | {tc['D']} | {tc['X']} | {tc['U']} | {tc['M']} | {mean_p:.1f} |"
        )

    lines += [
        "",
        f"## 2. Study-Level Distributions (Axis 1 — All {len(study_grades)} Studies)",
        "",
        "| Execution Status | Count | | Audit Status | Count | | Rigor Tier | Count |",
        "| :--- | ---: | :---: | :--- | ---: | :---: | :--- | ---: |",
        f"| `LIVE_COMPLETE` | {exec_counts.get('LIVE_COMPLETE', 0)} | | `CERTIFIED` | {audit_counts.get('CERTIFIED', 0)} | | `S1_GOLD` | {rigor_counts.get('S1_GOLD', 0)} |",
        f"| `PARTIAL_BOT_MISS` | {exec_counts.get('PARTIAL_BOT_MISS', 0)} | | `GUARDED` | {audit_counts.get('GUARDED', 0)} | | `S2_HIGH` | {rigor_counts.get('S2_HIGH', 0)} |",
        f"| `STAGED_COLAB` | {exec_counts.get('STAGED_COLAB', 0)} | | `CAPPED` | {audit_counts.get('CAPPED', 0)} | | `S3_STANDARD` | {rigor_counts.get('S3_STANDARD', 0)} |",
        f"| | | | `CONFOUNDED` | {audit_counts.get('CONFOUNDED', 0)} | | `S5_STAGED_ONLY` | {rigor_counts.get('S5_STAGED_ONLY', 0)} |",
        f"| | | | `UNAUDITED` | {audit_counts.get('UNAUDITED', 0)} | | | |",
        "",
        f"## 3. Finding-Level Tier Totals (All {len(study_grades)} Studies vs. {len(new_suite_findings)} New v11–v54 Studies vs. {len(conjecture_grades)} Conjectures)",
        "",
        f"| Finding Tier | All {len(study_grades)} Studies | New {len(new_suite_findings)} Studies (`083E`–`011E`) | {len(conjecture_grades)} Sub-Study Conjectures (`083H`+`109B`+`109C`+`109D`+`110A`+`110C`+`110B`+`110D`+`111A`+`111B`+`111C`+`111D`+`105B`+`106B`) |",
        "| :---: | ---: | ---: | ---: |",
    ]
    for k in ("A++", "A+", "A", "B", "C", "D", "X", "U", "M"):
        lines.append(f"| **{k}** | {tier_counts.get(k, 0)} | {new_tier_counts.get(k, 0)} | {conj_tier_counts.get(k, 0)} |")

    lines += [
        "",
        f"## 4. Spotlight: Top Findings from the 55 New Suites (`083E`–`011E`, {len(new_suite_findings)} Studies)",
        "",
        "| Study | Suite | Tier | Confounder Flag | Novelty | Impact | Robustness | Priority | Claim Summary |",
        "| :--- | :--- | :---: | :--- | ---: | ---: | ---: | ---: | :--- |",
    ]
    top_new = sorted(new_suite_findings, key=lambda x: (-x.composite_priority_score, x.study_id))[:20]
    for f in top_new:
        lines.append(
            f"| `{f.study_id}` | {f.suite} | **{f.finding_tier}** | `{f.confounder_flag}` | {f.novelty_score:.1f} | {f.impact_score:.1f} | {f.robustness_score:.1f} | **{f.composite_priority_score:.1f}** | {f.claim_summary[:95]} |"
        )

    lines += [
        "",
        f"## 5. Sub-Study Conjecture & Hypothesis Ledger (`083H` H01–H17, `109B` H01–H20, `109C` H01–H24 & `109D` C01–C36, {len(conjecture_grades)} Claims)",
        "",
        "| Conjecture ID | Suite | Linked Studies | Raw Status | Tier | Confounder | Priority | Statement |",
        "| :--- | :--- | :--- | :--- | :---: | :--- | ---: | :--- |",
    ]
    for c in conjecture_grades:
        lines.append(
            f"| `{c.conjecture_id}` | {c.suite} | `{c.linked_studies}` | `{c.raw_status}` | **{c.finding_tier}** | `{c.confounder_flag}` | {c.composite_priority_score:.1f} | {c.statement[:80]} |"
        )

    lines += [
        "",
        f"## 6. Legacy & Cross-Suite Drift Audit (`DRIFT-01`–`DRIFT-{len(drift_audit):02d}`)",
        "",
        "| Issue ID | Category | Affected Entity | Severity | Resolution |",
        "| :--- | :--- | :--- | :---: | :--- |",
    ]
    for d in drift_audit:
        lines.append(f"| `{d.issue_id}` | `{d.category}` | {d.affected_entity} | **{d.severity}** | {d.resolution_in_grader} |")

    (out / "GRADING_MASTER_REPORT.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    # 5. Compute SHA256_MANIFEST.json
    manifest_files: Dict[str, Dict[str, Any]] = {}
    for fp in sorted(out.glob("*")):
        if fp.is_file() and fp.name != "SHA256_MANIFEST.json":
            manifest_files[fp.name] = {
                "sha256": sha256_file(fp),
                "bytes": fp.stat().st_size,
            }
    write_strict_json(
        out / "SHA256_MANIFEST.json",
        {
            "grader_version": __version__,
            "governance": GOVERNANCE_CONTRACT,
            "generated_utc": generated_utc,
            "n_files": len(manifest_files),
            "files": manifest_files,
        },
    )

    return {
        "n_studies": len(study_grades),
        "n_new_studies": len(new_suite_findings),
        "n_findings": len(finding_grades),
        "n_conjectures": len(conjecture_grades),
        "n_atlas_targets": len(atlas_v9),
        "n_legacy_drift_issues": len(drift_audit),
        "suite_counts": dict(suite_counts),
        "exec_counts": dict(exec_counts),
        "audit_counts": dict(audit_counts),
        "rigor_counts": dict(rigor_counts),
        "finding_tier_counts": dict(tier_counts),
        "new_tier_counts": dict(new_tier_counts),
        "conj_tier_counts": dict(conj_tier_counts),
        "conflation_fixes": conflation_fixes,
    }


def main(argv: List[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="enter-grade",
        description="Deterministic two-axis Study Rigor, Finding Evidence & Conjecture Grader for Programme EC-2026 v16.0.0.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_run = sub.add_parser("run", help="Run full grading pipeline against a local enter-conjectures checkout.")
    p_run.add_argument("--repo", required=True, type=Path, help="Path to local cheungngo/enter-conjectures repository.")
    p_run.add_argument("--out", default=Path("outputs"), type=Path, help="Output directory for graded CSV/JSON/MD artifacts.")

    p_audit = sub.add_parser("audit", help="Run legacy & cross-suite grading drift audit only.")
    p_audit.add_argument("--repo", required=True, type=Path, help="Path to local cheungngo/enter-conjectures repository.")

    args = parser.parse_args(argv)

    if args.command == "run":
        summary = run_grading_pipeline(args.repo, args.out)
        print(
            f"[enter-grade v{__version__}] Graded {summary['n_studies']} studies ({summary['n_new_studies']} new v11-v75), "
            f"{summary['n_findings']} study findings, {summary['n_conjectures']} conjectures/hypotheses, "
            f"{summary['n_atlas_targets']} Atlas v9 targets, and logged {summary['n_legacy_drift_issues']} drift issues -> {args.out}"
        )
        return 0

    if args.command == "audit":
        issues = audit_legacy_drift(args.repo)
        for d in issues:
            print(f"[{d.severity}] {d.issue_id} ({d.category}) {d.affected_entity}: {d.reported_value} -> {d.verified_value}")
        return 0

    return 1


if __name__ == "__main__":
    sys.exit(main())
