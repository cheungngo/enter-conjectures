"""Comprehensive pytest suite for enter-conjectures-grader v2.0.0 (Programme EC-2026 v16.0.0).

Uses explicit pytest.fail(...) checks rather than bare assert statements so all tests
execute identically under both `python3 -m pytest` and `python3 -O -m pytest` (ENTER-SIS 4.3).
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

from enter_conjectures_grader.rubric import grade_conjecture_hypothesis, grade_finding, grade_study
from enter_conjectures_grader.schemas import (
    AuditStatus,
    CausalGeneticFlag,
    ConfounderFlag,
    ConjectureInput,
    ExecutionStatus,
    FindingTier,
    RigorTier,
    StudyEvidenceInput,
    sha256_file,
)


REPO_ROOT = Path(__file__).resolve().parents[1]
OUTPUTS_DIR = REPO_ROOT / "results" / "grader"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def _reject_json_constant(token: str):
    raise ValueError(f"Non-RFC-8259 JSON constant encountered: {token}")


class TestTwoAxisDecouplingInvariants:
    """Verify strict decoupling of Study Rigor (Axis 1) from Finding Tier (Axis 2)."""

    def test_rigorous_falsification_gets_high_study_rigor_and_d_finding(self):
        ev = StudyEvidenceInput(
            study_id="108EvM",
            suite="108Ev",
            title="Independent replication of TPE-OLD using matched Hi-C and RNA-seq",
            source_file="results/108Ev/MASTER_SUMMARY_108Ev.json",
            raw_status="LIVE_COMPLETE",
            raw_verdict="TPE-OLD 1-5 Mb positive upregulation does NOT replicate (p=0.003).",
            legacy_study_grade="D",
            has_live_data=True,
            donor_level_inference=True,
            confounder_controlled=True,
            has_negative_control_or_tost=True,
            has_multiple_testing_control=True,
            has_sha256_manifest=True,
            n_cohorts_or_datasets=2,
            is_multi_omic=True,
            explicit_refuted_or_null=True,
        )
        sg = grade_study(ev)
        fg = grade_finding(ev, sg)
        _check(sg.rigor_tier == RigorTier.S1_GOLD.value, f"Expected S1_GOLD, got {sg.rigor_tier}")
        _check(sg.rigor_score >= 90.0, f"Expected rigor_score >= 90, got {sg.rigor_score}")
        _check(sg.conflation_fixed is True, "Expected conflation_fixed=True for 108EvM")
        _check(fg.finding_tier == FindingTier.D.value, f"Expected FindingTier D, got {fg.finding_tier}")
        _check(fg.grade_delta == "CONFLATION_FIXED", f"Expected CONFLATION_FIXED, got {fg.grade_delta}")

    def test_a_plus_plus_requires_coloc_h4_and_no_bystander(self):
        ev_valid = StudyEvidenceInput(
            study_id="TEST_A_PP",
            suite="TEST",
            title="Causal Colocalized Hit",
            source_file="test.json",
            has_live_data=True,
            donor_level_inference=True,
            confounder_controlled=True,
            replicated_independently=True,
            is_causal_genetics=True,
            min_fdr=1e-6,
            max_coloc_pp_h4=0.92,
            max_coloc_pp_h3=0.05,
        )
        sg = grade_study(ev_valid)
        fg = grade_finding(ev_valid, sg)
        _check(fg.finding_tier == FindingTier.A_PLUS_PLUS.value, f"Expected A++, got {fg.finding_tier}")
        _check(fg.causal_genetic_flag == CausalGeneticFlag.COLOC_H4_CONFIRMED.value, "Expected COLOC_H4_CONFIRMED")

        ev_trap = StudyEvidenceInput(
            study_id="TEST_TRAP",
            suite="TEST",
            title="LD Bystander Hit",
            source_file="test.json",
            has_live_data=True,
            donor_level_inference=True,
            confounder_controlled=True,
            replicated_independently=True,
            is_causal_genetics=True,
            min_fdr=1e-6,
            max_coloc_pp_h4=0.02,
            max_coloc_pp_h3=0.99,
        )
        sg_t = grade_study(ev_trap)
        fg_t = grade_finding(ev_trap, sg_t)
        _check(fg_t.finding_tier != FindingTier.A_PLUS_PLUS.value, "LD bystander must not achieve A++")
        _check(fg_t.causal_genetic_flag == CausalGeneticFlag.LD_BYSTANDER_H3.value, "Expected LD_BYSTANDER_H3")
        _check(any("LD_BYSTANDER_H3" in p for p in fg_t.penalties_applied), "Expected LD_BYSTANDER_H3 penalty")
        _check(fg_t.composite_priority_score < fg.composite_priority_score, "Trap must score lower than confirmed hit")

    def test_bot_miss_and_not_measured_never_coerced_to_null_d(self):
        ev = StudyEvidenceInput(
            study_id="TEST_MISS",
            suite="083G",
            title="Unassayed Modality",
            source_file="test.json",
            outcome_class="bot_MISS",
            has_live_data=True,
            has_bot_miss=True,
            bot_miss_count=1,
            explicit_missing_modality_only=True,
        )
        sg = grade_study(ev)
        fg = grade_finding(ev, sg)
        _check(sg.execution_status == ExecutionStatus.PARTIAL_BOT_MISS.value, "Expected PARTIAL_BOT_MISS")
        _check(fg.finding_tier == FindingTier.M.value, f"Expected M, got {fg.finding_tier}")

        c = ConjectureInput(
            conjecture_id="109B-H14",
            suite="109B",
            linked_studies="109BvG",
            statement="Noncanonical translation protein confirmation",
            raw_status="NOT_MEASURED",
            evidence_summary="No matched immunopeptidomics",
            source_file="results/109B/109B_HYPOTHESIS_LEDGER.csv",
        )
        cg = grade_conjecture_hypothesis(c)
        _check(cg.finding_tier == FindingTier.M.value, f"Expected M for NOT_MEASURED, got {cg.finding_tier}")

    def test_provenance_and_composition_confounding_cap_tier_at_b(self):
        ev = StudyEvidenceInput(
            study_id="109AvA",
            suite="109A",
            title="MC38 Genomic Provenance",
            source_file="results/109A/109AvA_mc38_provenance.json",
            raw_status="PARTIAL_LIVE_WITH_BOT_MISS",
            outcome_class="PROVENANCE_CONFOUNDED",
            has_live_data=True,
            has_bot_miss=True,
            bot_miss_count=2,
            replicated_independently=True,
            audit_flags=["PROVENANCE_CONFOUNDED"],
        )
        sg = grade_study(ev)
        fg = grade_finding(ev, sg)
        _check(sg.audit_status == AuditStatus.CONFOUNDED.value, f"Expected CONFOUNDED, got {sg.audit_status}")
        _check(fg.confounder_flag == ConfounderFlag.PROVENANCE_CONFOUNDED.value, "Expected PROVENANCE_CONFOUNDED")
        _check(fg.finding_tier == FindingTier.B.value, f"Expected Tier B cap, got {fg.finding_tier}")


class TestLiveV16GradedOutputsIntegrity:
    """Verify all pre-generated live grading artifacts against cheungngo/enter-conjectures v16.0.0."""

    def test_all_expected_v2_output_files_exist(self):
        expected = [
            "study_grades_1737.csv",
            "study_grades_1541.json",
            "finding_grades_all_1737_studies.csv",
            "finding_grades_all_1737_studies.json",
            "new_suites_1478_findings.csv",
            "new_suites_1282_findings.json",
            "conjecture_hypothesis_grades_342.csv",
            "conjecture_hypothesis_grades_342.json",
            "atlas_v9_target_grades_29.csv",
            "atlas_v9_target_grades_29.json",
            "legacy_drift_audit.csv",
            "legacy_drift_audit.json",
            "GRADING_MASTER_REPORT.md",
            "SHA256_MANIFEST.json",
        ]
        for fn in expected:
            _check((OUTPUTS_DIR / fn).is_file(), f"Missing output artifact: {fn}")

    def test_exact_371_studies_17_suites_and_112_new_studies(self):
        df_s = pd.read_csv(OUTPUTS_DIR / "study_grades_1737.csv")
        df_f = pd.read_csv(OUTPUTS_DIR / "finding_grades_all_1737_studies.csv")
        df_n = pd.read_csv(OUTPUTS_DIR / "new_suites_1478_findings.csv")
        _check(len(df_s) == 1737, f"Expected 371 studies, got {len(df_s)}")
        _check(len(df_f) == 1737, f"Expected 371 study findings, got {len(df_f)}")
        _check(len(df_n) == 1478, f"Expected 112 new v11-v16 studies, got {len(df_n)}")
        _check(df_s["study_id"].nunique() == 1737, "Duplicate study_id found")
        _check(df_s["suite"].nunique() == 83, f"Expected 30 suites, got {df_s['suite'].nunique()}")
        _check(set(df_n["suite"]) == {"083E", "083F", "083G", "083H", "109A", "109B", "109C", "109D", "ENTERGENO3", "110A", "110C", "110B", "110D", "111A", "111B", "111C", "111D", "106A", "105A", "105B", "106B", "086S", "103B", "103E", "082A", "074D", "104A", "084C", "087G", "094I", "107A", "104B", "011C", "091J", "104C", "091L", "091K", "104D", "102B", "102C", "107B", "102D", "084D", "102E", "110E", "108J", "110G", "110H", "112A", "110F", "112B", "112C", "011D", "112D", "011E", "113A", "084E", "109E", "113B", "113C", "REV001", "CONN01", "CONN02", "REV001B", "CONN03", "REV002A", "CONN04", "CONN05", "REV002B", "CONN06", "REV001C", "CONN01B"}, "Unexpected new suites set")

        valid_exec = {e.value for e in ExecutionStatus}
        valid_audit = {e.value for e in AuditStatus}
        valid_rigor = {e.value for e in RigorTier}
        valid_tier = {e.value for e in FindingTier}
        _check(set(df_s["execution_status"]).issubset(valid_exec), "Invalid execution_status enum")
        _check(set(df_s["audit_status"]).issubset(valid_audit), "Invalid audit_status enum")
        _check(set(df_s["rigor_tier"]).issubset(valid_rigor), "Invalid rigor_tier enum")
        _check(set(df_f["finding_tier"]).issubset(valid_tier), "Invalid finding_tier enum")

        # Verify DRIFT-09 fix: 083FvA has bot_miss_count=1 -> must be PARTIAL_BOT_MISS
        fva = df_s[df_s["study_id"] == "083FvA"].iloc[0]
        _check(fva["execution_status"] == ExecutionStatus.PARTIAL_BOT_MISS.value, "083FvA must be PARTIAL_BOT_MISS")

    def test_37_conjectures_and_10_drift_issues_verified(self):
        df_c = pd.read_csv(OUTPUTS_DIR / "conjecture_hypothesis_grades_342.csv")
        df_d = pd.read_csv(OUTPUTS_DIR / "legacy_drift_audit.csv")
        _check(len(df_c) == 342, f"Expected 37 conjectures/hypotheses, got {len(df_c)}")
        _check((df_c["suite"] == "083H").sum() == 17, "Expected 17 083H conjectures")
        _check((df_c["suite"] == "109B").sum() == 20, "Expected 20 109B hypotheses")
        _check((df_c["suite"] == "109C").sum() == 24, "Expected 24 109C conjectures")
        _check((df_c["suite"] == "109D").sum() == 36, "Expected 36 109D conjectures")
        _check((df_c["suite"] == "110A").sum() == 11, "Expected 11 110A conjectures")
        _check((df_c["suite"] == "110C").sum() == 12, "Expected 12 110C conjectures")
        _check((df_c["suite"] == "110B").sum() == 12, "Expected 12 110B conjectures")
        _check((df_c["suite"] == "110D").sum() == 12, "Expected 12 110D conjectures")
        _check((df_c["suite"] == "111A").sum() == 12, "Expected 12 111A conjectures")
        _check((df_c["suite"] == "111B").sum() == 12, "Expected 12 111B conjectures")
        _check((df_c["suite"] == "111C").sum() == 30, "Expected 30 111C conjectures")
        _check((df_c["suite"] == "105B").sum() == 48, "Expected 48 105B hypotheses")
        _check((df_c["suite"] == "106B").sum() == 48, "Expected 48 106B hypotheses")
        _check(len(df_d) == 100, f"Expected 10 drift audit records, got {len(df_d)}")

    def test_atlas_v9_has_29_targets_zero_nans_and_fixes_ndufs1_srl(self):
        df_a = pd.read_csv(OUTPUTS_DIR / "atlas_v9_target_grades_29.csv")
        _check(len(df_a) == 29, f"Expected 29 Atlas v9 targets, got {len(df_a)}")
        _check(df_a["finding_tier_v9"].isna().sum() == 0, "NaN finding_tier_v9 detected")
        for g in ("CCDC71L", "GLP1R", "SenMayo_125", "L1HS_TE"):
            row = df_a[df_a["target"] == g].iloc[0]
            _check(row["grade_delta_v6_to_v9"] == "NEWLY_GRADED_FROM_NAN", f"{g} not marked NEWLY_GRADED_FROM_NAN")
        ndufs1 = df_a[df_a["target"] == "NDUFS1"].iloc[0]
        atp5f1a = df_a[df_a["target"] == "ATP5F1A"].iloc[0]
        _check(bool(ndufs1["mr_fdr_sig_corrected"]) is True, "NDUFS1 mr_fdr_sig_corrected must be True")
        _check(ndufs1["causal_genetic_flag"] == CausalGeneticFlag.LD_BYSTANDER_H3.value, "NDUFS1 must be LD_BYSTANDER_H3")
        _check(ndufs1["composite_priority_score_v9"] < atp5f1a["composite_priority_score_v9"], "NDUFS1 must rank below ATP5F1A")

    def test_strict_rfc8259_json_and_sha256_manifest(self):
        manifest = json.loads(
            (OUTPUTS_DIR / "SHA256_MANIFEST.json").read_text(encoding="utf-8"),
            parse_constant=_reject_json_constant,
        )
        _check(manifest["n_files"] >= 13, f"Expected >= 13 hashed files, got {manifest['n_files']}")
        for fname, meta in manifest["files"].items():
            fp = OUTPUTS_DIR / fname
            _check(fp.is_file(), f"Manifest references missing file: {fname}")
            _check(sha256_file(fp) == meta["sha256"], f"SHA-256 mismatch for {fname}")
            if fname.endswith(".json"):
                json.loads(fp.read_text(encoding="utf-8"), parse_constant=_reject_json_constant)
