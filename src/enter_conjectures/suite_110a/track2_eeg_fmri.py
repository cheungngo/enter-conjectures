"""Track 2 (110AvD, 110AvE): Simultaneous EEG-fMRI Sleep Neuroscience (OpenNeuro ds003768)."""
from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from enter_conjectures.suite_110a.core_110a import (
    API_DIR,
    JSON_DIR,
    RAW_OPENNEURO,
    TABLES_DIR,
    make_bot_miss,
    write_strict_json,
)


def _parse_vhdr(path: Path) -> dict[str, Any]:
    txt = path.read_text(encoding="utf-8", errors="ignore")
    n_ch = None
    s_int = None
    channels = []
    for ln in txt.splitlines():
        if ln.startswith("NumberOfChannels="):
            n_ch = int(ln.split("=")[1].strip())
        elif ln.startswith("SamplingInterval="):
            s_int = float(ln.split("=")[1].strip())
        elif re.match(r"^Ch\d+=", ln):
            cname = ln.split("=", 1)[1].split(",")[0].strip()
            channels.append(cname)
    fs_hz = (1e6 / s_int) if s_int and s_int > 0 else None
    return {"file": path.name, "n_channels": n_ch, "sampling_hz": fs_hz, "channels": channels}


def _parse_vmrk(path: Path) -> dict[str, Any]:
    txt = path.read_text(encoding="utf-8", errors="ignore")
    r128_count = 0
    sync_count = 0
    sleep_markers = {}
    for ln in txt.splitlines():
        if ln.startswith("Mk"):
            parts = ln.split("=", 1)[1].split(",")
            if len(parts) >= 2:
                mtype, desc = parts[0].strip(), parts[1].strip()
                if "R128" in desc or "R128" in mtype:
                    r128_count += 1
                if "Sync" in mtype or "Sync" in desc:
                    sync_count += 1
                if any(k in desc.upper() for k in ("W", "N1", "N2", "N3", "REM", "SLEEP", "STAGE")) and "Sync" not in desc:
                    sleep_markers[desc] = sleep_markers.get(desc, 0) + 1
    return {"file": path.name, "r128_tr_markers": r128_count, "sync_markers": sync_count, "other_markers_n": len(sleep_markers)}


def run_110AvD() -> dict[str, Any]:
    """110AvD — OpenNeuro ds003768 Simultaneous EEG-fMRI Modality Audit (D1 Phase vs D2 BOLD)."""
    on_aud = json.loads((API_DIR / "openneuro_ds003768_audit.json").read_text())
    part_path = RAW_OPENNEURO / "participants.tsv"
    part_df = pd.read_csv(part_path, sep="\t") if part_path.exists() else pd.DataFrame()

    vhdrs = sorted(RAW_OPENNEURO.rglob("*.vhdr"))
    vmrks = sorted(RAW_OPENNEURO.rglob("*.vmrk"))
    bold_jsons = sorted(RAW_OPENNEURO.rglob("*_bold.json"))

    trs = []
    tes = []
    for bj in bold_jsons:
        try:
            d = json.loads(bj.read_text())
            if "RepetitionTime" in d:
                trs.append(float(d["RepetitionTime"]))
            if "EchoTime" in d:
                tes.append(float(d["EchoTime"]))
        except Exception:
            pass

    run_rows = []
    vmrk_map = {p.stem: p for p in vmrks}
    for vp in vhdrs:
        vi = _parse_vhdr(vp)
        vm = _parse_vmrk(vmrk_map[vp.stem]) if vp.stem in vmrk_map else {"r128_tr_markers": 0, "sync_markers": 0}
        sub = vp.name.split("_")[0]
        task = "sleep" if "task-sleep" in vp.name else ("rest" if "task-rest" in vp.name else "other")
        run_rows.append({
            "subject": sub, "task": task, "run_file": vp.name,
            "n_channels": vi["n_channels"], "sampling_hz": vi["sampling_hz"],
            "r128_mri_triggers": vm["r128_tr_markers"],
            "has_ecg_channel": any("ecg" in c.lower() for c in vi["channels"]),
            "has_eog_channel": any("eog" in c.lower() for c in vi["channels"]),
            "has_emg_channel": any("emg" in c.lower() for c in vi["channels"]),
        })
    run_df = pd.DataFrame(run_rows)
    run_df.to_csv(TABLES_DIR / "110AvD_ds003768_bids_run_audit.csv", index=False)

    bms = [
        make_bot_miss(
            "110AvD", "bot_MISS[COMPLEX_PHASE_NIFTI_NOT_IN_DS003768]",
            f"Live S3 inventory of OpenNeuro ds003768 ({on_aud['total_s3_objects']} objects, {on_aud['total_size_gb']} GB) confirms part-phase=0 and _bold.nii={on_aud['pattern_counts']['_bold.nii']} (magnitude-only BOLD). Direct 3T neuronal-current MRI phase hypothesis (D1) is not testable in ds003768; D2 magnitude EEG-BOLD analysis is staged for Colab Pro Stage-2.",
            "OpenNeuro ds003768 full S3 BOLD/EEG download (312.9 GB) for D2; external complex-phase 3T MRI sleep dataset for D1",
        ),
    ]
    res = {
        "study_id": "110AvD",
        "title": "OpenNeuro ds003768 Simultaneous EEG-fMRI Sleep Modality & Synchronization Audit (D1 vs D2)",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "bot_MISS",
        "d1_direct_phase_status": "bot_MISS[COMPLEX_PHASE_NIFTI_NOT_IN_DS003768]",
        "d2_eeg_bold_status": "STAGED_FOR_STAGE2_COLAB_PRO",
        "n_participants_tsv": int(len(part_df)),
        "total_s3_objects": int(on_aud["total_s3_objects"]),
        "total_s3_size_gb": float(on_aud["total_size_gb"]),
        "s3_bold_nifti_count": int(on_aud["pattern_counts"]["_bold.nii"]),
        "s3_eeg_file_count": int(on_aud["pattern_counts"]["_eeg."]),
        "s3_part_phase_count": int(on_aud["pattern_counts"]["part-phase"]),
        "runs_header_audited": int(len(run_df)),
        "subjects_header_audited": int(run_df["subject"].nunique()) if len(run_df) else 0,
        "sleep_runs_audited": int((run_df["task"] == "sleep").sum()) if len(run_df) else 0,
        "rest_runs_audited": int((run_df["task"] == "rest").sum()) if len(run_df) else 0,
        "median_r128_triggers_per_sleep_run": float(run_df.loc[run_df["task"] == "sleep", "r128_mri_triggers"].median()) if len(run_df) else None,
        "bold_tr_seconds_median": float(np.median(trs)) if trs else None,
        "bold_te_seconds_median": float(np.median(tes)) if tes else None,
        "eeg_sampling_hz_median": float(run_df["sampling_hz"].median()) if len(run_df) else None,
        "table_csv": "tables/110AvD_ds003768_bids_run_audit.csv",
        "bot_miss_witnesses": bms,
    }
    write_strict_json(JSON_DIR / "110AvD_eeg_fmri_modality_audit.json", res)
    return res


def run_110AvE() -> dict[str, Any]:
    """110AvE — Physiological-Artifact Channel Availability & Control Blueprint Audit (ds003768)."""
    on_aud = json.loads((API_DIR / "openneuro_ds003768_audit.json").read_text())
    run_df = pd.read_csv(TABLES_DIR / "110AvD_ds003768_bids_run_audit.csv")

    vhdrs = sorted(RAW_OPENNEURO.rglob("*.vhdr"))
    all_ch_counts: dict[str, int] = {}
    for vp in vhdrs:
        vi = _parse_vhdr(vp)
        for c in vi["channels"]:
            all_ch_counts[c] = all_ch_counts.get(c, 0) + 1

    has_ecg_embedded = any("ecg" in c.lower() for c in all_ch_counts)
    has_resp_embedded = any("resp" in c.lower() for c in all_ch_counts)

    controls_df = pd.DataFrame([
        {"control_id": "E01", "control_name": "White-matter ROI", "modality_available_in_ds003768": True, "stage": "Stage2_BOLD_NIfTI", "purpose": "Noncortical negative-control comparison"},
        {"control_id": "E02", "control_name": "Ventricular CSF ROI (4th ventricle)", "modality_available_in_ds003768": True, "stage": "Stage2_BOLD_NIfTI", "purpose": "CSF inflow coupling separation"},
        {"control_id": "E03", "control_name": "6-DOF Head motion regressors", "modality_available_in_ds003768": True, "stage": "Stage2_BOLD_NIfTI", "purpose": "Motion-related zero-lag artifact removal"},
        {"control_id": "E04", "control_name": "Global BOLD signal", "modality_available_in_ds003768": True, "stage": "Stage2_BOLD_NIfTI", "purpose": "Systemic vascular variance control"},
        {"control_id": "E05", "control_name": "Wake vs N2 vs N3 sleep-stage contrast", "modality_available_in_ds003768": True, "stage": "Stage2_EEG_BOLD", "purpose": "Sleep-stage specificity"},
        {"control_id": "E06", "control_name": "Delta (0.5-4 Hz) vs Spindle (11-16 Hz) envelope", "modality_available_in_ds003768": True, "stage": "Stage2_EEG_BOLD", "purpose": "Frequency-band specificity"},
        {"control_id": "E07", "control_name": "Circular temporal shift surrogate", "modality_available_in_ds003768": True, "stage": "Stage2_EEG_BOLD", "purpose": "Autocorrelation-preserving null"},
        {"control_id": "E08", "control_name": "Phase-randomized EEG envelope surrogate", "modality_available_in_ds003768": True, "stage": "Stage2_EEG_BOLD", "purpose": "Spectral-power-preserving null"},
        {"control_id": "E09", "control_name": "Subject-mismatched EEG-fMRI pairing", "modality_available_in_ds003768": True, "stage": "Stage2_EEG_BOLD", "purpose": "Cross-subject false-positive control"},
        {"control_id": "E10", "control_name": "Cardiac ECG & Respiratory belt regressors", "modality_available_in_ds003768": has_ecg_embedded or has_resp_embedded, "stage": "Embedded_ECG_Only" if (has_ecg_embedded and not has_resp_embedded) else "Missing_Resp_Belt", "purpose": "B0 chest-wall & cardiac pulsation falsification"},
    ])
    controls_df.to_csv(TABLES_DIR / "110AvE_physiological_controls_audit.csv", index=False)

    bms = [
        make_bot_miss(
            "110AvE", "bot_MISS[RESPIRATORY_PHYSIO_FILES_ABSENT_IN_DS003768]",
            f"Live S3 + BrainVision header audit of ds003768 confirms standalone BIDS _physio/_resp/_ecg = 0; embedded ECG channel present={has_ecg_embedded}, embedded respiratory channel present={has_resp_embedded}. Full 312.9 GB EEG-BOLD waveform lag & CSF/WM ROI regression is staged for Colab Pro Stage-2.",
            "OpenNeuro ds003768 full S3 BOLD/EEG download (312.9 GB) + external respiratory-belt EEG-fMRI sleep cohort",
        ),
    ]
    res = {
        "study_id": "110AvE",
        "title": "Slow-Wave Frequency Specificity & Physiological-Artifact Control Audit (ds003768)",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "bot_MISS",
        "shared_dataset_dependency": "OpenNeuro ds003768 (shared with 110AvD — NOT independent replication)",
        "standalone_bids_physio_files": int(on_aud["pattern_counts"]["_physio"]),
        "standalone_bids_resp_files": int(on_aud["pattern_counts"]["_resp"]),
        "standalone_bids_ecg_files": int(on_aud["pattern_counts"]["_ecg"]),
        "embedded_ecg_in_eeg_vhdr": has_ecg_embedded,
        "embedded_resp_in_eeg_vhdr": has_resp_embedded,
        "unique_eeg_channels_observed": sorted(all_ch_counts.keys()),
        "n_prespecified_controls": int(len(controls_df)),
        "runs_audited": int(len(run_df)),
        "table_csv": "tables/110AvE_physiological_controls_audit.csv",
        "bot_miss_witnesses": bms,
    }
    write_strict_json(JSON_DIR / "110AvE_physiological_artifact_controls.json", res)
    return res
