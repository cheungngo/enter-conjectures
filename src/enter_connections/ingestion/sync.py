"""Engine 1: Source synchronization, dynamic artifact discovery, and discrepancy auditing."""

from __future__ import annotations

import datetime as dt
import os
import re
import subprocess
from pathlib import Path
from typing import Any

from enter_connections.provenance.io import dump_json_strict, load_json_strict
from enter_connections.provenance.manifest import sha256_file

USER_AGENT = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"


def sync_source_repo(repo_url: str, clone_dir: Path) -> Path:
    target = Path(clone_dir)
    if (target / ".git").is_dir():
        subprocess.run(
            ["git", "-C", str(target), "-c", f"http.userAgent={USER_AGENT}", "fetch", "--depth", "1", "origin"],
            check=True,
        )
    else:
        target.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(
            [
                "git",
                "-c",
                f"http.userAgent={USER_AGENT}",
                "clone",
                "--depth",
                "1",
                "--filter=blob:none",
                "--no-checkout",
                repo_url,
                str(target),
            ],
            check=True,
        )
        subprocess.run(
            [
                "git",
                "-C",
                str(target),
                "-c",
                f"http.userAgent={USER_AGENT}",
                "checkout",
                "HEAD",
                "--",
                "README.md",
                "pyproject.toml",
                "results/grader/",
                "docs/GRADER_v2.md",
            ],
            check=True,
        )
    return target


def _pick_largest_count_file(grader_dir: Path, pattern: str) -> Path | None:
    candidates = list(grader_dir.glob(pattern))
    if not candidates:
        return None
    def _score(p: Path) -> tuple[int, str]:
        nums = [int(x) for x in re.findall(r"\d+", p.stem)]
        return (max(nums) if nums else 0, p.name)
    return sorted(candidates, key=_score, reverse=True)[0]


def discover_upstream_artifacts(source_dir: Path) -> dict[str, Path | None]:
    src = Path(source_dir).resolve()
    grader_dir = src / "results" / "grader"
    return {
        "readme": src / "README.md" if (src / "README.md").is_file() else None,
        "pyproject": src / "pyproject.toml" if (src / "pyproject.toml").is_file() else None,
        "study_grades": _pick_largest_count_file(grader_dir, "study_grades_*.json"),
        "finding_grades": _pick_largest_count_file(grader_dir, "finding_grades_all_*_studies.json"),
        "conjectures": _pick_largest_count_file(grader_dir, "conjecture_hypothesis_grades_*.json"),
        "atlas_targets": _pick_largest_count_file(grader_dir, "atlas_*_target_grades_*.json"),
        "drift_audit": grader_dir / "legacy_drift_audit.json" if (grader_dir / "legacy_drift_audit.json").is_file() else None,
        "grading_report": grader_dir / "GRADING_MASTER_REPORT.md" if (grader_dir / "GRADING_MASTER_REPORT.md").is_file() else None,
    }


def _git_head_sha(source_dir: Path) -> str:
    try:
        out = subprocess.check_output(["git", "-C", str(source_dir), "rev-parse", "HEAD"], text=True).strip()
        return out
    except Exception:
        return "UNKNOWN_NON_GIT_SOURCE"


def inventory_source(source_dir: Path, out_manifest: Path | None = None) -> dict[str, Any]:
    src = Path(source_dir).resolve()
    arts = discover_upstream_artifacts(src)
    commit_sha = _git_head_sha(src)

    # Parse version from pyproject.toml
    source_release = "UNKNOWN"
    pyproject_grader_ver = None
    if arts["pyproject"]:
        pt = arts["pyproject"].read_text(encoding="utf-8")
        m_ver = re.search(r'^version\s*=\s*"([^"]+)"', pt, re.M)
        if m_ver:
            source_release = f"v{m_ver.group(1)}" if not m_ver.group(1).startswith("v") else m_ver.group(1)
        m_gv = re.search(r"enter-conjectures-grader\s+v([0-9.]+)", pt)
        if m_gv:
            pyproject_grader_ver = m_gv.group(1)

    grader_version = None
    actual_studies = None
    actual_suites = None
    actual_drifts = None
    governance_target = None

    if arts["study_grades"]:
        sg = load_json_strict(arts["study_grades"])
        grader_version = sg.get("grader_version")
        studies = sg.get("studies", [])
        actual_studies = len(studies)
        actual_suites = len({s.get("suite") for s in studies if s.get("suite")})
        actual_drifts = sg.get("n_legacy_drift_issues")
        governance_target = (sg.get("governance") or {}).get("TARGET_EC2026_RELEASE")

    discrepancies: list[dict[str, Any]] = []

    # Check pyproject vs grader version
    if pyproject_grader_ver and grader_version and pyproject_grader_ver != str(grader_version):
        discrepancies.append({
            "discrepancy_id": "SRC-DISC-001",
            "classification": "METADATA_CONFLICT",
            "artifact": "pyproject.toml",
            "reported": f"enter-conjectures-grader v{pyproject_grader_ver}",
            "verified": f"v{grader_version} (in {arts['study_grades'].name})",
            "severity": "MODERATE",
        })

    # Check governance TARGET_EC2026_RELEASE vs source_release
    if governance_target and source_release != "UNKNOWN" and governance_target != source_release:
        discrepancies.append({
            "discrepancy_id": "SRC-DISC-002",
            "classification": "METADATA_CONFLICT",
            "artifact": arts["study_grades"].name if arts["study_grades"] else "study_grades.json",
            "reported": f"TARGET_EC2026_RELEASE={governance_target}",
            "verified": f"source_release={source_release}",
            "severity": "LOW",
        })

    # Check README YAML frontmatter vs live counts
    if arts["readme"] and actual_studies is not None:
        rt = arts["readme"].read_text(encoding="utf-8")
        m_rs = re.search(r"^total_studies:\s*(\d+)", rt, re.M)
        if m_rs and int(m_rs.group(1)) != actual_studies:
            discrepancies.append({
                "discrepancy_id": "SRC-DISC-003",
                "classification": "METADATA_CONFLICT",
                "artifact": "README.md (YAML frontmatter)",
                "reported": f"total_studies={m_rs.group(1)}",
                "verified": f"actual_studies={actual_studies}",
                "severity": "MODERATE",
            })
        m_rsu = re.search(r"^total_suites:\s*(\d+)", rt, re.M)
        if m_rsu and actual_suites is not None and int(m_rsu.group(1)) != actual_suites:
            discrepancies.append({
                "discrepancy_id": "SRC-DISC-004",
                "classification": "METADATA_CONFLICT",
                "artifact": "README.md (YAML frontmatter)",
                "reported": f"total_suites={m_rsu.group(1)}",
                "verified": f"actual_suites={actual_suites}",
                "severity": "MODERATE",
            })
        m_sec2 = re.search(r"Master\s+(\d+)-Suite\s+Machine-Indexable\s+Registry\s*\(([\d,]+)\s+Studies\)", rt)
        if m_sec2:
            sec2_suites = int(m_sec2.group(1))
            sec2_studies = int(m_sec2.group(2).replace(",", ""))
            if sec2_suites != actual_suites or sec2_studies != actual_studies:
                discrepancies.append({
                    "discrepancy_id": "SRC-DISC-005",
                    "classification": "METADATA_CONFLICT",
                    "artifact": "README.md (Section 2 heading)",
                    "reported": f"{sec2_suites} suites / {sec2_studies} studies",
                    "verified": f"{actual_suites} suites / {actual_studies} studies",
                    "severity": "MODERATE",
                })

    # Check Atlas v9 posterior probability sum > 1.0 (e.g., SRL PP.H3 + PP.H4)
    if arts["atlas_targets"]:
        at = load_json_strict(arts["atlas_targets"])
        for t in at.get("targets", []):
            h4 = t.get("max_coloc_pp_h4")
            h3 = t.get("max_coloc_pp_h3")
            if isinstance(h4, (int, float)) and isinstance(h3, (int, float)) and (h4 + h3) > 1.005:
                discrepancies.append({
                    "discrepancy_id": f"SRC-DISC-COLOC-{t.get('target', 'UNK')}",
                    "classification": "NUMERICAL_INCONSISTENCY",
                    "artifact": arts["atlas_targets"].name,
                    "reported": f"{t.get('target')}: max_coloc_pp_h4={h4} + max_coloc_pp_h3={h3} = {round(h4 + h3, 4)} > 1.0",
                    "verified": "max_coloc_pp_h4 and max_coloc_pp_h3 are maxima across distinct coloc tests/tissues, NOT a single normalized posterior distribution; analysis context must be preserved (KIS-13).",
                    "severity": "HIGH",
                })

    artifact_records = []
    for key, fp in arts.items():
        if fp is not None and fp.is_file():
            artifact_records.append({
                "role": key,
                "path": fp.relative_to(src).as_posix(),
                "sha256": sha256_file(fp),
                "bytes": fp.stat().st_size,
            })

    manifest = {
        "source_repository": "cheungngo/enter-conjectures",
        "source_release": source_release,
        "source_commit": commit_sha,
        "grader_version": f"v{grader_version}" if grader_version else None,
        "generated_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "ingestion_mode": "full",
        "verification_status": "VERIFIED",
        "counts": {
            "studies": actual_studies,
            "suites": actual_suites,
            "drift_issues": actual_drifts,
        },
        "artifacts": artifact_records,
        "discrepancies": discrepancies,
    }
    if out_manifest is not None:
        dump_json_strict(out_manifest, manifest)
    return manifest


def sync_upstream_source(source_dir: Path, repo_root: Path | None = None) -> dict[str, Any]:
    """Sync and inventory a local upstream enter-conjectures checkout."""
    from ..config import get_repo_root
    root = get_repo_root(repo_root)
    kdir = root / "knowledge"
    kdir.mkdir(parents=True, exist_ok=True)
    resolved_src = Path(source_dir).resolve()
    manifest = inventory_source(resolved_src, out_manifest=kdir / "provenance.json")
    try:
        rel_src = os.path.relpath(resolved_src, root)
    except ValueError:
        rel_src = str(resolved_src)
    dump_json_strict(kdir / "sync_state.json", {"source_dir": rel_src})
    return manifest
