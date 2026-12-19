#!/usr/bin/env python3
"""
Phase 3 of Suite 108Ev: Epigenomic Validation & Longitudinal Trajectories
Studies: 108EvI (STIM1 calcium DNAm), 108EvJ (Epigenetic memory T0-T3),
         108EvP (Longitudinal 10-year validation of 108DvQ centenarian CpGs).
ENTER-SIS 4.2 compliant: zero synthetic data, strict participant-level pairing
after technical-replicate averaging, TOST equivalence, explicit bot_MISS sentinels.
"""
import gzip
import json
import os
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import core_108ev as core

DATA_DIR = Path(os.environ.get("SUITE_108EV_DATA", Path(__file__).resolve().parents[3] / "data" / "108Ev"))
RES_DIR = Path(os.environ.get("SUITE_108EV_RESULTS", Path(__file__).resolve().parents[3] / "results" / "108Ev"))
STUDIES_DIR = RES_DIR / "studies"
STUDIES_DIR.mkdir(parents=True, exist_ok=True)

PRESPEC_CA_CPGS = [
    ("STIM1", "cg16105258", 0.000263, "PRIMARY"),
    ("ATP2A2", "cg25593258", 0.0628, "SECONDARY"),
    ("ORAI1", "cg16973694", 0.0719, "SECONDARY"),
    ("JPH2", "cg17423264", 0.0719, "SECONDARY"),
    ("CACNA1S", "cg13362272", 0.0783, "SECONDARY"),
]

PRESPEC_CENT_CPGS = [
    ("PDCD1", "cg07281781", 0.0114),
    ("NFKB1", "cg21583111", 0.0119),
    ("TCF7", "cg06175418", 0.0223),
    ("CD28", "cg20725586", 0.0287),
    ("LAG3", "cg01820374", 0.0287),
]


def parse_meta_txt(path: Path) -> pd.DataFrame:
    """Parse !Sample_ headers from plain text or .gz series matrix."""
    opener = gzip.open if str(path).endswith(".gz") else open
    rows = {}
    char_idx = 0
    with opener(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith("!Sample_"):
                parts = [p.strip().strip('"') for p in line.rstrip("\n").split("\t")]
                key = parts[0].replace("!Sample_", "")
                vals = parts[1:]
                if key == "characteristics_ch1":
                    key = f"char_{char_idx}"
                    char_idx += 1
                rows[key] = vals
    return pd.DataFrame(rows)


def paired_delta_beta_stats(b0: np.ndarray, b1: np.ndarray, equiv_margin: float = 0.02) -> dict:
    """Paired delta-beta statistics (b1 - b0), exact sign-flip p, TOST equivalence."""
    mask = np.isfinite(b0) & np.isfinite(b1)
    x0, x1 = b0[mask], b1[mask]
    n = len(x0)
    if n < 3:
        return {
            "n_pairs": int(n), "mean_b0": np.nan, "mean_b1": np.nan,
            "delta_beta": np.nan, "sd_delta": np.nan, "se_delta": np.nan,
            "ci95_lo": np.nan, "ci95_hi": np.nan, "dz": np.nan,
            "t_stat": np.nan, "p_paired": np.nan, "p_signflip": np.nan,
            "p_tost": np.nan, "tost_equiv": False,
        }
    d = x1 - x0
    mean_d = float(np.mean(d))
    sd_d = float(np.std(d, ddof=1))
    se_d = sd_d / np.sqrt(n) if sd_d > 0 else 0.0
    t_crit = float(stats.t.ppf(0.975, df=n - 1))
    ci_lo = mean_d - t_crit * se_d
    ci_hi = mean_d + t_crit * se_d
    dz = mean_d / sd_d if sd_d > 0 else 0.0
    t_stat, p_val = stats.ttest_1samp(d, 0.0)
    # Exact sign-flip for n <= 16, Monte Carlo for n > 16
    if n <= 16:
        signs = np.array(np.meshgrid(*[[-1, 1]] * n)).T.reshape(-1, n)
        perm_means = (signs @ d) / n
        p_sf = float(np.mean(np.abs(perm_means) >= abs(mean_d) - 1e-12))
    else:
        rng = np.random.default_rng(108)
        signs = rng.choice([-1.0, 1.0], size=(20000, n))
        perm_means = (signs @ d) / n
        p_sf = float((np.sum(np.abs(perm_means) >= abs(mean_d) - 1e-12) + 1) / 20001)
    # TOST equivalence against +/- equiv_margin
    if se_d > 0:
        t_lo = (mean_d - (-equiv_margin)) / se_d
        t_hi = (mean_d - equiv_margin) / se_d
        p_lo = float(1.0 - stats.t.cdf(t_lo, df=n - 1))
        p_hi = float(stats.t.cdf(t_hi, df=n - 1))
        p_tost = max(p_lo, p_hi)
    else:
        p_tost = 0.0 if abs(mean_d) < equiv_margin else 1.0
    return {
        "n_pairs": int(n),
        "mean_b0": round(float(np.mean(x0)), 5),
        "mean_b1": round(float(np.mean(x1)), 5),
        "delta_beta": round(mean_d, 5),
        "sd_delta": round(sd_d, 5),
        "se_delta": round(se_d, 5),
        "ci95_lo": round(ci_lo, 5),
        "ci95_hi": round(ci_hi, 5),
        "dz": round(dz, 4),
        "t_stat": round(float(t_stat), 4) if np.isfinite(t_stat) else np.nan,
        "p_paired": float(p_val) if np.isfinite(p_val) else np.nan,
        "p_signflip": round(p_sf, 6),
        "p_tost": round(p_tost, 5),
        "tost_equiv": bool(p_tost < 0.05),
    }


def load_gse114763():
    """Load GSE114763 (Resistance training, unloading, reloading; 8 participants, 40 samples)."""
    meta = parse_meta_txt(DATA_DIR / "GSE114763_meta_headers.txt")
    # Parse participant & timepoint from title
    # e.g. "SkM_Epi_Mem_1: Muscle_Baseline_Participant_001_Rep1"
    # Note: "Muscle_Acute_P006_Rep1" and "Muscle_7wk_Re-oading_Participant_001_Rep1"
    def parse_title(t):
        m_p = re.search(r'(?:Participant_|P)(\d+)', t)
        pid = f"P{int(m_p.group(1)):03d}" if m_p else "UNK"
        tl = t.lower()
        if "baseline" in tl:
            tp = "T0_Baseline"
        elif "acute" in tl:
            tp = "T0b_Acute"
        elif "re-oading" in tl or "reloading" in tl:
            tp = "T3_Reloading"
        elif "unloading" in tl:
            tp = "T2_Unloading"
        elif "loading" in tl:
            tp = "T1_Loading"
        else:
            tp = "UNK"
        return pid, tp

    parsed = meta["title"].apply(parse_title)
    meta["participant"] = [p[0] for p in parsed]
    meta["timepoint"] = [p[1] for p in parsed]

    df = pd.read_csv(DATA_DIR / "GSE114763_target_cpgs.tsv", sep="\t", index_col=0)
    # Average technical duplicates (e.g., P001 Baseline Rep1 & Rep2) by (participant, timepoint)
    meta_idx = meta.set_index("geo_accession")
    common = [c for c in df.columns if c in meta_idx.index]
    df = df[common].apply(pd.to_numeric, errors="coerce")
    meta_sub = meta_idx.loc[common].copy()
    meta_sub["pt_key"] = meta_sub["participant"] + "|" + meta_sub["timepoint"]
    # Collapse replicates by mean
    grouped = df.T.groupby(meta_sub["pt_key"]).mean().T
    pt_meta = pd.DataFrame([k.split("|") for k in grouped.columns], columns=["participant", "timepoint"], index=grouped.columns)
    return grouped, pt_meta, meta_sub


def load_gse268211():
    """Load GSE268211 (HIIT, detraining, retraining; 5 participants × 4 timepoints)."""
    meta = parse_meta_txt(DATA_DIR / "GSE268211_series_matrix.txt.gz")
    # Title: "1_204963470004_R01C01_Participant 1_Male_1 Baseline"
    def parse_row(r):
        t = r["title"]
        m_sid = re.search(r'(\d+_R\d+C\d+)', t)
        sid = m_sid.group(1) if m_sid else ""
        m_p = re.search(r'Participant\s+(\d+)', t)
        pid = f"P{int(m_p.group(1)):02d}" if m_p else "UNK"
        tl = t.lower()
        if "retraining" in tl:
            tp = "T3_Retraining"
        elif "detraining" in tl:
            tp = "T2_Detraining"
        elif "training" in tl:
            tp = "T1_Training"
        elif "baseline" in tl:
            tp = "T0_Baseline"
        else:
            tp = "UNK"
        m_chip = re.search(r'(\d+)_(R\d+)(C\d+)', sid)
        chip = m_chip.group(1) if m_chip else ""
        row_pos = m_chip.group(2) if m_chip else ""
        return pd.Series({"sample_id": sid, "participant": pid, "timepoint": tp, "chip": chip, "row_pos": row_pos})

    parsed = meta.apply(parse_row, axis=1)
    meta = pd.concat([meta, parsed], axis=1)

    raw = pd.read_csv(DATA_DIR / "GSE268211_target_cpgs_fixed.csv")
    raw["Sample ID"] = raw["Sample ID"].astype(str).str.strip()
    raw = raw.set_index("Sample ID").apply(pd.to_numeric, errors="coerce").T  # CpGs x samples
    meta_idx = meta.set_index("sample_id")
    common = [c for c in raw.columns if c in meta_idx.index]
    raw = raw[common]
    meta_sub = meta_idx.loc[common].copy()
    meta_sub["pt_key"] = meta_sub["participant"] + "|" + meta_sub["timepoint"]
    raw.columns = meta_sub["pt_key"].values
    pt_meta = meta_sub.set_index("pt_key")
    return raw, pt_meta


def load_gse60655():
    """Load GSE60655 (3-month endurance training; Illumina 450K; deduplicating subject 13 rep1/rep2)."""
    meta = parse_meta_txt(DATA_DIR / "GSE60655_meta_headers.txt")
    # Title: "muscle_T1_1_rep1", "muscle_T2_1_rep1"
    def parse_title(t):
        m = re.match(r'muscle_(T[12])_(\d+)_rep(\d+)', t)
        if m:
            return f"S{int(m.group(2)):02d}", ("T0_Pre" if m.group(1) == "T1" else "T1_Post")
        return "UNK", "UNK"

    parsed = meta["title"].apply(parse_title)
    meta["participant"] = [p[0] for p in parsed]
    meta["timepoint"] = [p[1] for p in parsed]

    df = pd.read_csv(DATA_DIR / "GSE60655_target_cpgs.tsv", sep="\t", index_col=0)
    meta_idx = meta.set_index("geo_accession")
    common = [c for c in df.columns if c in meta_idx.index]
    df = df[common].apply(pd.to_numeric, errors="coerce")
    meta_sub = meta_idx.loc[common].copy()
    meta_sub["pt_key"] = meta_sub["participant"] + "|" + meta_sub["timepoint"]
    grouped = df.T.groupby(meta_sub["pt_key"]).mean().T
    pt_meta = pd.DataFrame([k.split("|") for k in grouped.columns], columns=["participant", "timepoint"], index=grouped.columns)
    return grouped, pt_meta, meta_sub


def load_gse73115():
    """Load GSE73115 (10-year longitudinal blood DNAm 1997 vs 2007; 86 individuals)."""
    meta = parse_meta_txt(DATA_DIR / "GSE73115_meta_headers.txt")
    # Title: "Individual_1_1997", "Individual_79_1997-1", "Individual_79_2007-2"
    def parse_title(t):
        m = re.match(r'Individual_(\d+)_(1997|2007)', t)
        if m:
            return f"Ind_{int(m.group(1)):02d}", m.group(2)
        return "UNK", "UNK"

    parsed = meta["title"].apply(parse_title)
    meta["participant"] = [p[0] for p in parsed]
    meta["year"] = [p[1] for p in parsed]
    meta["sample_order"] = np.arange(len(meta))

    df = pd.read_csv(DATA_DIR / "GSE73115_target_cpgs.tsv", sep="\t", index_col=0)
    meta_idx = meta.set_index("geo_accession")
    common = [c for c in df.columns if c in meta_idx.index]
    df = df[common].apply(pd.to_numeric, errors="coerce")
    meta_sub = meta_idx.loc[common].copy()
    meta_sub["pt_key"] = meta_sub["participant"] + "|" + meta_sub["year"]
    # Collapse technical duplicates (Individuals 79-82 have -1 and -2)
    grouped = df.T.groupby(meta_sub["pt_key"]).mean().T
    pt_meta = pd.DataFrame([k.split("|") for k in grouped.columns], columns=["participant", "year"], index=grouped.columns)
    return grouped, pt_meta, meta_sub


def get_paired_arrays(mat: pd.DataFrame, pt_meta: pd.DataFrame, tp0: str, tp1: str, cpg: str):
    """Extract aligned participant-level arrays for tp0 and tp1."""
    if cpg not in mat.index:
        return None, None, []
    p0 = set(pt_meta.loc[pt_meta["timepoint"] == tp0, "participant"])
    p1 = set(pt_meta.loc[pt_meta["timepoint"] == tp1, "participant"])
    shared = sorted(p0 & p1)
    if not shared:
        return None, None, []
    b0 = np.array([mat.loc[cpg, f"{p}|{tp0}"] for p in shared], dtype=float)
    b1 = np.array([mat.loc[cpg, f"{p}|{tp1}"] for p in shared], dtype=float)
    return b0, b1, shared


# =============================================================================
# Study 108EvI — Independent evaluation of STIM1 calcium methylation finding
# =============================================================================
def run_108EvI(g114, m114, g268, m268, g606, m606):
    print("\n--- Running 108EvI: STIM1 & Calcium CpG Training Responsiveness ---")
    out_dir = STUDIES_DIR / "108EvI"
    out_dir.mkdir(exist_ok=True)

    cohorts = [
        ("GSE114763_Resistance_7wk", g114, m114, "T0_Baseline", "T1_Loading", "EPIC"),
        ("GSE268211_HIIT_Training", g268, m268, "T0_Baseline", "T1_Training", "EPIC"),
        ("GSE60655_Endurance_3mo", g606, m606, "T0_Pre", "T1_Post", "450K"),
    ]

    prespec_rows = []
    for gene, cpg, prev_q, tier in PRESPEC_CA_CPGS:
        for cname, mat, ptm, tp0, tp1, plat in cohorts:
            b0, b1, shared = get_paired_arrays(mat, ptm, tp0, tp1, cpg)
            if b0 is None:
                prespec_rows.append({
                    "gene": gene, "cpg": cpg, "tier": tier, "prev_108DvI_q": prev_q,
                    "cohort": cname, "platform": plat, "probe_present": False,
                    "n_pairs": 0, "delta_beta": np.nan, "se_delta": np.nan,
                    "ci95_lo": np.nan, "ci95_hi": np.nan, "dz": np.nan,
                    "p_paired": np.nan, "p_signflip": np.nan, "p_tost": np.nan,
                    "tost_equiv": False, "note": "bot_MISS[PROBE_NOT_ON_450K]" if plat == "450K" else "bot_MISS[PROBE_MISSING]",
                })
            else:
                st = paired_delta_beta_stats(b0, b1, equiv_margin=0.02)
                st.update({
                    "gene": gene, "cpg": cpg, "tier": tier, "prev_108DvI_q": prev_q,
                    "cohort": cname, "platform": plat, "probe_present": True,
                    "note": "EXPLORATORY_N5" if "GSE268211" in cname else "PRIMARY_PAIRED",
                })
                prespec_rows.append(st)

    prespec_df = pd.DataFrame(prespec_rows)
    # Apply BH-FDR within each cohort for the 4 secondary CpGs
    prespec_df["q_secondary_within_cohort"] = np.nan
    for cname in prespec_df["cohort"].unique():
        mask = (prespec_df["cohort"] == cname) & (prespec_df["tier"] == "SECONDARY") & prespec_df["p_paired"].notna()
        if mask.sum() > 0:
            prespec_df.loc[mask, "q_secondary_within_cohort"] = core.bh_fdr(prespec_df.loc[mask, "p_paired"].values)

    # Meta-analysis across available cohorts for each prespecified CpG (on delta_beta and dz)
    meta_rows = []
    for gene, cpg, prev_q, tier in PRESPEC_CA_CPGS:
        sub = prespec_df[(prespec_df["cpg"] == cpg) & prespec_df["probe_present"] & prespec_df["se_delta"].notna() & (prespec_df["se_delta"] > 0)]
        if len(sub) >= 2:
            effs = sub["delta_beta"].values
            ses = sub["se_delta"].values
            re_res = core.dersimonian_laird(effs, ses)
            re_res.update({"gene": gene, "cpg": cpg, "tier": tier, "k_cohorts": int(len(sub)),
                           "cohorts": ";".join(sub["cohort"].tolist()),
                           "all_same_sign": bool(np.all(effs > 0) or np.all(effs < 0))})
            meta_rows.append(re_res)
    meta_df = pd.DataFrame(meta_rows)
    if len(meta_df) > 0:
        sec_mask = meta_df["tier"] == "SECONDARY"
        meta_df["q_secondary_meta"] = np.nan
        if sec_mask.sum() > 0:
            meta_df.loc[sec_mask, "q_secondary_meta"] = core.bh_fdr(meta_df.loc[sec_mask, "p"].values)

    # Full 660-CpG calcium panel scan across each cohort
    panel_summary = {}
    for cname, mat, ptm, tp0, tp1, plat in cohorts:
        rows = []
        p0 = set(ptm.loc[ptm["timepoint"] == tp0, "participant"])
        p1 = set(ptm.loc[ptm["timepoint"] == tp1, "participant"])
        shared = sorted(p0 & p1)
        c0 = [f"{p}|{tp0}" for p in shared]
        c1 = [f"{p}|{tp1}" for p in shared]
        m0 = mat[c0].values
        m1 = mat[c1].values
        diff = m1 - m0
        mean_d = np.nanmean(diff, axis=1)
        sd_d = np.nanstd(diff, axis=1, ddof=1)
        n_eff = np.sum(np.isfinite(diff), axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            t_vals = mean_d / (sd_d / np.sqrt(n_eff))
        p_vals = 2.0 * stats.t.sf(np.abs(t_vals), df=np.maximum(n_eff - 1, 1))
        valid = np.isfinite(p_vals)
        q_vals = np.full_like(p_vals, np.nan)
        q_vals[valid] = core.bh_fdr(p_vals[valid])
        panel_df = pd.DataFrame({
            "cpg": mat.index, "n_pairs": n_eff, "delta_beta": np.round(mean_d, 5),
            "sd_delta": np.round(sd_d, 5), "p_paired": p_vals, "q_fdr": q_vals,
        })
        panel_df.to_csv(out_dir / f"108EvI_panel_{cname}.csv", index=False)
        panel_summary[cname] = {
            "n_cpgs_tested": int(valid.sum()),
            "n_pairs": int(len(shared)),
            "n_nom_p05": int(np.sum(p_vals[valid] < 0.05)),
            "n_fdr05": int(np.sum(q_vals[valid] < 0.05)),
            "median_delta_beta": round(float(np.nanmedian(mean_d)), 5),
            "frac_hypomethylated": round(float(np.nanmean(mean_d < 0)), 4),
        }

    # Sensitivity check: chip/row position in GSE268211
    chip_check = {
        "GSE268211_unique_chips": int(m268["chip"].nunique()),
        "GSE268211_timepoints_per_chip": {str(k): int(v) for k, v in m268.groupby("chip")["timepoint"].nunique().items()},
        "design_note": "Within-participant pairing absorbs participant-level and chip-level baseline offsets where all 4 timepoints of a participant sit on the same array chip.",
    }

    prespec_df.to_csv(out_dir / "108EvI_prespecified_cpgs.csv", index=False)
    meta_df.to_csv(out_dir / "108EvI_prespecified_meta.csv", index=False)

    # Adjudication for STIM1 cg16105258
    stim1_meta = meta_df[meta_df["cpg"] == "cg16105258"].iloc[0].to_dict() if len(meta_df[meta_df["cpg"] == "cg16105258"]) else {}
    stim1_rows = prespec_df[prespec_df["cpg"] == "cg16105258"]
    n_tost_equiv = int(stim1_rows["tost_equiv"].sum())
    stim1_p_re = stim1_meta.get("p", np.nan)
    if np.isfinite(stim1_p_re) and stim1_p_re < 0.05:
        grade = "B"
        verdict = "STIM1 cg16105258 shows nominally significant cross-cohort training responsiveness in mature human muscle."
    elif n_tost_equiv >= 2:
        grade = "C"
        verdict = "STIM1 cg16105258 shows null/equivalent training delta-beta (|Δβ| < 0.02) in mature muscle cohorts; developmental myoblast interaction (108DvI) does not generalize to adult exercise adaptation."
    else:
        grade = "U"
        verdict = "STIM1 cg16105258 shows no significant training responsiveness in mature human muscle cohorts (small-sample CIs remain open; cross-context test does not confirm exercise sensitivity)."

    summary = {
        "study_id": "108EvI",
        "title": "Independent evaluation of the STIM1 calcium methylation finding",
        "grade": grade,
        "verdict": verdict,
        "primary_cpg": "STIM1 cg16105258",
        "stim1_meta": stim1_meta,
        "prespecified_results": prespec_df.to_dict(orient="records"),
        "prespecified_meta": meta_df.to_dict(orient="records"),
        "panel_summary": panel_summary,
        "chip_sensitivity": chip_check,
        "bot_miss": [
            "bot_MISS[STIM1_cg16105258_NOT_ON_450K_GSE60655]"
            if not bool(prespec_df[(prespec_df["cpg"] == "cg16105258") & (prespec_df["cohort"] == "GSE60655_Endurance_3mo")]["probe_present"].iloc[0])
            else None
        ],
    }
    summary["bot_miss"] = [x for x in summary["bot_miss"] if x]
    with open(out_dir / "108EvI_summary.json", "w") as f:
        json.dump(summary, f, indent=2, default=str)
    print(f"  108EvI Grade={grade} | STIM1 RE delta_beta={stim1_meta.get('re_est', np.nan):.5f} (p={stim1_meta.get('p', np.nan):.4f}) | GSE114763 n={panel_summary['GSE114763_Resistance_7wk']['n_pairs']} pairs, GSE268211 n={panel_summary['GSE268211_HIIT_Training']['n_pairs']} pairs, GSE60655 n={panel_summary['GSE60655_Endurance_3mo']['n_pairs']} pairs")
    return summary


# =============================================================================
# Study 108EvJ — Persistence of calcium epigenetic memory (T0 -> T1 -> T2 -> T3)
# =============================================================================
def classify_trajectory(st1, st2, st3, margin=0.02):
    """Classify 4-timepoint methylation trajectory under prespecified 108EvJ rules."""
    d1, p1 = st1["delta_beta"], st1["p_paired"]
    d2, p2, eq2 = st2["delta_beta"], st2["p_paired"], st2["tost_equiv"]
    d3, p3 = st3["delta_beta"], st3["p_paired"]
    if not (np.isfinite(d1) and np.isfinite(d2) and np.isfinite(d3)):
        return "Unresolved"
    sig1 = (p1 < 0.05)
    sig2 = (p2 < 0.05)
    sig3 = (p3 < 0.05)
    same_12 = (d1 * d2 > 0)
    same_13 = (d1 * d3 > 0)
    if sig1 and sig3 and same_13 and abs(d3) > abs(d1) * 1.15:
        return "Enhanced_Retraining"
    if sig1 and sig2 and same_12:
        return "Persistent"
    if sig1 and eq2:
        return "Transient"
    if (not sig1) and (sig2 or sig3):
        return "Delayed"
    if sig1 and ((sig2 and not same_12) or (sig3 and not same_13)):
        return "Opposite_Direction"
    if st1["tost_equiv"] and st2["tost_equiv"] and st3["tost_equiv"]:
        return "Stable_Null_Equiv"
    return "Unresolved"


def run_108EvJ(g114, m114, g268, m268):
    print("\n--- Running 108EvJ: Calcium Epigenetic Memory Trajectories (T0-T3) ---")
    out_dir = STUDIES_DIR / "108EvJ"
    out_dir.mkdir(exist_ok=True)

    datasets = [
        ("GSE114763_Resistance", g114, m114, "T0_Baseline", "T1_Loading", "T2_Unloading", "T3_Reloading", "PRIMARY"),
        ("GSE268211_HIIT", g268, m268, "T0_Baseline", "T1_Training", "T2_Detraining", "T3_Retraining", "EXPLORATORY_N5"),
    ]

    prespec_traj = []
    panel_class_counts = {}

    for dname, mat, ptm, t0, t1, t2, t3, role in datasets:
        # 5 prespecified CpGs
        for gene, cpg, _, tier in PRESPEC_CA_CPGS:
            b0_1, b1, _ = get_paired_arrays(mat, ptm, t0, t1, cpg)
            b0_2, b2, _ = get_paired_arrays(mat, ptm, t0, t2, cpg)
            b0_3, b3, _ = get_paired_arrays(mat, ptm, t0, t3, cpg)
            st1 = paired_delta_beta_stats(b0_1, b1, equiv_margin=0.02)
            st2 = paired_delta_beta_stats(b0_2, b2, equiv_margin=0.02)
            st3 = paired_delta_beta_stats(b0_3, b3, equiv_margin=0.02)
            cls = classify_trajectory(st1, st2, st3)
            prespec_traj.append({
                "cohort": dname, "role": role, "gene": gene, "cpg": cpg, "tier": tier,
                "n_T1": st1["n_pairs"], "dB_T1": st1["delta_beta"], "p_T1": st1["p_paired"], "tost_T1": st1["tost_equiv"],
                "n_T2": st2["n_pairs"], "dB_T2": st2["delta_beta"], "p_T2": st2["p_paired"], "tost_T2": st2["tost_equiv"],
                "n_T3": st3["n_pairs"], "dB_T3": st3["delta_beta"], "p_T3": st3["p_paired"], "tost_T3": st3["tost_equiv"],
                "trajectory_class": cls,
            })

        # Full 660-CpG calcium panel trajectory classification (vectorized paired t + TOST)
        def vec_paired(tp_a, tp_b):
            pa = set(ptm.loc[ptm["timepoint"] == tp_a, "participant"])
            pb = set(ptm.loc[ptm["timepoint"] == tp_b, "participant"])
            sh = sorted(pa & pb)
            xa = mat[[f"{p}|{tp_a}" for p in sh]].values
            xb = mat[[f"{p}|{tp_b}" for p in sh]].values
            d = xb - xa
            md = np.nanmean(d, axis=1)
            sd = np.nanstd(d, axis=1, ddof=1)
            n = np.sum(np.isfinite(d), axis=1)
            se = sd / np.sqrt(np.maximum(n, 1))
            with np.errstate(divide="ignore", invalid="ignore"):
                tv = md / se
                t_lo = (md + 0.02) / se
                t_hi = (md - 0.02) / se
            pv = 2.0 * stats.t.sf(np.abs(tv), df=np.maximum(n - 1, 1))
            p_tost = np.maximum(1.0 - stats.t.cdf(t_lo, df=np.maximum(n - 1, 1)),
                                stats.t.cdf(t_hi, df=np.maximum(n - 1, 1)))
            return md, pv, (p_tost < 0.05), len(sh)

        d1, p1, eq1, n1 = vec_paired(t0, t1)
        d2, p2, eq2, n2 = vec_paired(t0, t2)
        d3, p3, eq3, n3 = vec_paired(t0, t3)
        classes = []
        for i in range(len(mat.index)):
            st1_i = {"delta_beta": d1[i], "p_paired": p1[i], "tost_equiv": bool(eq1[i])}
            st2_i = {"delta_beta": d2[i], "p_paired": p2[i], "tost_equiv": bool(eq2[i])}
            st3_i = {"delta_beta": d3[i], "p_paired": p3[i], "tost_equiv": bool(eq3[i])}
            classes.append(classify_trajectory(st1_i, st2_i, st3_i))
        panel_traj_df = pd.DataFrame({
            "cpg": mat.index, "dB_T1": np.round(d1, 5), "p_T1": p1,
            "dB_T2": np.round(d2, 5), "p_T2": p2, "tost_T2": eq2,
            "dB_T3": np.round(d3, 5), "p_T3": p3, "trajectory_class": classes,
        })
        panel_traj_df.to_csv(out_dir / f"108EvJ_panel_trajectories_{dname}.csv", index=False)
        vc = panel_traj_df["trajectory_class"].value_counts().to_dict()
        # Cross-timepoint correlation (persistence r(dB_T1, dB_T2) and memory r(dB_T1, dB_T3))
        m12 = np.isfinite(d1) & np.isfinite(d2)
        m13 = np.isfinite(d1) & np.isfinite(d3)
        r12, p12 = stats.spearmanr(d1[m12], d2[m12])
        r13, p13 = stats.spearmanr(d1[m13], d3[m13])
        panel_class_counts[dname] = {
            "role": role, "n_cpgs": int(len(mat.index)),
            "n_pairs_T1": n1, "n_pairs_T2": n2, "n_pairs_T3": n3,
            "class_counts": {str(k): int(v) for k, v in vc.items()},
            "spearman_T1_vs_T2": round(float(r12), 4), "p_T1_vs_T2": float(p12),
            "spearman_T1_vs_T3": round(float(r13), 4), "p_T1_vs_T3": float(p13),
            "frac_persistent_or_enhanced": round(float((vc.get("Persistent", 0) + vc.get("Enhanced_Retraining", 0)) / len(mat.index)), 4),
        }

    # Cross-cohort concordance of T2 persistence (GSE114763 vs GSE268211)
    p114 = pd.read_csv(out_dir / "108EvJ_panel_trajectories_GSE114763_Resistance.csv").set_index("cpg")
    p268 = pd.read_csv(out_dir / "108EvJ_panel_trajectories_GSE268211_HIIT.csv").set_index("cpg")
    shared_cpgs = p114.index.intersection(p268.index)
    r_cross_t1, p_cross_t1 = stats.spearmanr(p114.loc[shared_cpgs, "dB_T1"], p268.loc[shared_cpgs, "dB_T1"])
    r_cross_t2, p_cross_t2 = stats.spearmanr(p114.loc[shared_cpgs, "dB_T2"], p268.loc[shared_cpgs, "dB_T2"])
    r_cross_t3, p_cross_t3 = stats.spearmanr(p114.loc[shared_cpgs, "dB_T3"], p268.loc[shared_cpgs, "dB_T3"])

    prespec_traj_df = pd.DataFrame(prespec_traj)
    prespec_traj_df.to_csv(out_dir / "108EvJ_prespecified_trajectories.csv", index=False)

    # Adjudicate
    n_pers_114 = panel_class_counts["GSE114763_Resistance"]["class_counts"].get("Persistent", 0) + panel_class_counts["GSE114763_Resistance"]["class_counts"].get("Enhanced_Retraining", 0)
    if panel_class_counts["GSE114763_Resistance"]["spearman_T1_vs_T2"] > 0.3 and panel_class_counts["GSE114763_Resistance"]["p_T1_vs_T2"] < 0.001 and n_pers_114 >= 10:
        grade = "B"
        verdict = f"Within-cohort calcium-panel epigenetic retention is strongly correlated across T1→T2 (r={panel_class_counts['GSE114763_Resistance']['spearman_T1_vs_T2']:.3f}) with {n_pers_114}/660 Persistent/Enhanced CpGs in GSE114763, though cross-modality concordance with exploratory HIIT (n=5) is modest (T2 r={r_cross_t2:.3f})."
    else:
        grade = "C"
        verdict = f"Limited persistent calcium-panel epigenetic memory after detraining ({n_pers_114}/660 Persistent/Enhanced in GSE114763); HIIT cohort (n=5) remains exploratory."

    summary = {
        "study_id": "108EvJ",
        "title": "Persistence of calcium and nuclear-envelope epigenetic memory",
        "grade": grade,
        "verdict": verdict,
        "panel_summary": panel_class_counts,
        "cross_cohort_concordance": {
            "n_shared_cpgs": int(len(shared_cpgs)),
            "spearman_T1": round(float(r_cross_t1), 4), "p_T1": float(p_cross_t1),
            "spearman_T2": round(float(r_cross_t2), 4), "p_T2": float(p_cross_t2),
            "spearman_T3": round(float(r_cross_t3), 4), "p_T3": float(p_cross_t3),
        },
        "prespecified_trajectories": prespec_traj,
        "bot_miss": [
            "bot_MISS[GSE180433_MOUSE_RRBS_RAW_NOT_STAGED]: Secondary cross-species mouse myonuclear RRBS raw BEDs (>1 GB) not staged; human EPIC longitudinal trajectories (GSE114763 + GSE268211) fully evaluated."
        ],
    }
    with open(out_dir / "108EvJ_summary.json", "w") as f:
        json.dump(summary, f, indent=2, default=str)
    print(f"  108EvJ Grade={grade} | GSE114763 T1-T2 r={panel_class_counts['GSE114763_Resistance']['spearman_T1_vs_T2']:.3f} (p={panel_class_counts['GSE114763_Resistance']['p_T1_vs_T2']:.2e}), Pers+Enh={n_pers_114}/660 | Cross-cohort T2 r={r_cross_t2:.3f}")
    return summary


# =============================================================================
# Study 108EvP — Longitudinal 10-year validation of centenarian-associated CpGs
# =============================================================================
def run_108EvP(g731, m731, raw_meta731):
    print("\n--- Running 108EvP: Longitudinal 10-Year Validation of Centenarian CpGs (GSE73115) ---")
    out_dir = STUDIES_DIR / "108EvP"
    out_dir.mkdir(exist_ok=True)

    # Check if 108DvQ results exist in enter-conjectures repo for cross-sectional direction comparison
    dvq_dirs = {}
    dvq_path = Path(__file__).resolve().parents[3] / "results" / "108Dv"
    if dvq_path.exists():
        for fp in dvq_path.rglob("*108DvQ*"):
            if fp.suffix == ".csv":
                try:
                    tdf = pd.read_csv(fp)
                    cpg_col = [c for c in tdf.columns if "cpg" in c.lower() or "probe" in c.lower() or "id" in c.lower()]
                    eff_col = [c for c in tdf.columns if "delta" in c.lower() or "diff" in c.lower() or "logfc" in c.lower() or "effect" in c.lower() or "beta" in c.lower()]
                    if cpg_col and eff_col:
                        for _, r in tdf.iterrows():
                            cid = str(r[cpg_col[0]])
                            if cid.startswith("cg"):
                                dvq_dirs[cid] = float(r[eff_col[0]])
                except Exception:
                    pass
            elif fp.suffix == ".json":
                try:
                    jd = json.loads(fp.read_text())
                    s_txt = json.dumps(jd)
                    for gene, cpg, _ in PRESPEC_CENT_CPGS:
                        if cpg in s_txt and cpg not in dvq_dirs:
                            pass
                except Exception:
                    pass

    # Paired 1997 vs 2007 across all 86 individuals
    p97 = set(m731.loc[m731["year"] == "1997", "participant"])
    p07 = set(m731.loc[m731["year"] == "2007", "participant"])
    shared_ind = sorted(p97 & p07)
    print(f"  GSE73115 unique paired individuals (1997 vs 2007): n={len(shared_ind)} (after averaging technical duplicates)")

    # Check batch/order vs collection year identifiability
    # In GSE73115 titles, samples are ordered in blocks of 6: 6×1997 then 6×2007 (matched beadchip/plate blocks!)
    order_97 = raw_meta731.loc[raw_meta731["year"] == "1997", "sample_order"].values
    order_07 = raw_meta731.loc[raw_meta731["year"] == "2007", "sample_order"].values
    u_stat, p_order = stats.mannwhitneyu(order_97, order_07)
    batch_identifiability = {
        "n_raw_samples": int(len(raw_meta731)),
        "n_unique_paired_individuals": int(len(shared_ind)),
        "n_technical_duplicate_samples": int(len(raw_meta731) - 2 * len(shared_ind)),
        "sample_order_pattern": "Interleaved blocks of 6 individuals (1997 followed immediately by matched 2007 on same 12-sample BeadChip block)",
        "mannwhitney_order_p": round(float(p_order), 4),
        "year_batch_confounding_note": "Paired 1997/2007 samples are interleaved in 6+6 BeadChip blocks, reducing global plate-year confounding, though row-position within chip is not separately annotated in GEO headers.",
    }

    # Evaluate the 5 prespecified 108DvQ centenarian CpGs
    prespec_rows = []
    bot_miss = []
    for gene, cpg, prev_fdr in PRESPEC_CENT_CPGS:
        if cpg not in g731.index:
            bot_miss.append(f"bot_MISS[450K_PROBE_UNAVAILABLE:{gene}_{cpg}]")
            prespec_rows.append({
                "gene": gene, "cpg": cpg, "prev_108DvQ_fdr": prev_fdr,
                "probe_on_450k": False, "n_pairs": 0,
                "mean_1997": np.nan, "mean_2007": np.nan,
                "delta_beta_10yr": np.nan, "se_delta": np.nan,
                "ci95_lo": np.nan, "ci95_hi": np.nan, "dz": np.nan,
                "p_paired": np.nan, "p_signflip": np.nan, "p_tost_01": np.nan,
                "tost_equiv_01": False, "dvq_direction": dvq_dirs.get(cpg, np.nan),
                "interpretation": "Probe_Unavailable_450K",
            })
        else:
            b97 = np.array([g731.loc[cpg, f"{p}|1997"] for p in shared_ind], dtype=float)
            b07 = np.array([g731.loc[cpg, f"{p}|2007"] for p in shared_ind], dtype=float)
            st = paired_delta_beta_stats(b97, b07, equiv_margin=0.01)
            # Interpret under 108EvP framework
            if st["tost_equiv"]:
                interp = "Equivalent_to_Zero_10yr"
            elif st["p_paired"] < 0.05:
                interp = "Significant_10yr_Longitudinal_Change"
            elif (st["ci95_hi"] - st["ci95_lo"]) > 0.02:
                interp = "Unresolved_Wide_CI"
            else:
                interp = "NonSignificant_Small_Effect"
            prespec_rows.append({
                "gene": gene, "cpg": cpg, "prev_108DvQ_fdr": prev_fdr,
                "probe_on_450k": True, "n_pairs": st["n_pairs"],
                "mean_1997": st["mean_b0"], "mean_2007": st["mean_b1"],
                "delta_beta_10yr": st["delta_beta"], "se_delta": st["se_delta"],
                "ci95_lo": st["ci95_lo"], "ci95_hi": st["ci95_hi"], "dz": st["dz"],
                "p_paired": st["p_paired"], "p_signflip": st["p_signflip"],
                "p_tost_01": st["p_tost"], "tost_equiv_01": st["tost_equiv"],
                "dvq_direction": dvq_dirs.get(cpg, np.nan),
                "interpretation": interp,
            })

    prespec_df = pd.DataFrame(prespec_rows)
    valid_m = prespec_df["probe_on_450k"] & prespec_df["p_paired"].notna()
    prespec_df["q_fdr_prespec"] = np.nan
    if valid_m.sum() > 0:
        prespec_df.loc[valid_m, "q_fdr_prespec"] = core.bh_fdr(prespec_df.loc[valid_m, "p_paired"].values)

    # Full 155-CpG centenarian panel longitudinal scan in GSE73115
    c97 = [f"{p}|1997" for p in shared_ind]
    c07 = [f"{p}|2007" for p in shared_ind]
    m97 = g731[c97].values
    m07 = g731[c07].values
    diff = m07 - m97
    md = np.nanmean(diff, axis=1)
    sd = np.nanstd(diff, axis=1, ddof=1)
    n_eff = np.sum(np.isfinite(diff), axis=1)
    se = sd / np.sqrt(np.maximum(n_eff, 1))
    with np.errstate(divide="ignore", invalid="ignore"):
        tv = md / se
        t_lo = (md + 0.01) / se
        t_hi = (md - 0.01) / se
    pv = 2.0 * stats.t.sf(np.abs(tv), df=np.maximum(n_eff - 1, 1))
    p_tost = np.maximum(1.0 - stats.t.cdf(t_lo, df=np.maximum(n_eff - 1, 1)),
                        stats.t.cdf(t_hi, df=np.maximum(n_eff - 1, 1)))
    valid = np.isfinite(pv)
    qv = np.full_like(pv, np.nan)
    qv[valid] = core.bh_fdr(pv[valid])
    panel_df = pd.DataFrame({
        "cpg": g731.index, "n_pairs": n_eff,
        "mean_1997": np.round(np.nanmean(m97, axis=1), 5),
        "mean_2007": np.round(np.nanmean(m07, axis=1), 5),
        "delta_beta_10yr": np.round(md, 5), "se_delta": np.round(se, 5),
        "dz": np.round(md / np.where(sd > 0, sd, np.nan), 4),
        "p_paired": pv, "q_fdr": qv, "tost_equiv_01": p_tost < 0.05,
    })
    panel_df.to_csv(out_dir / "108EvP_panel_155cpgs_10yr.csv", index=False)
    prespec_df.to_csv(out_dir / "108EvP_prespecified_5cpgs.csv", index=False)

    n_present = int(prespec_df["probe_on_450k"].sum())
    n_sig_prespec = int((prespec_df["q_fdr_prespec"] < 0.05).sum()) if valid_m.sum() > 0 else 0
    n_equiv_prespec = int(prespec_df["tost_equiv_01"].sum())
    n_panel_fdr05 = int(np.sum(qv[valid] < 0.05))
    n_panel_equiv = int(np.sum(p_tost[valid] < 0.05))

    if n_present == 0:
        grade = "M"
        verdict = "None of the 5 prespecified EPICv2 centenarian CpGs overlap Illumina 450K in GSE73115 (explicit platform gap), while 155/290 broader centenarian-panel CpGs were evaluated longitudinally."
    elif n_sig_prespec >= 1:
        grade = "B"
        verdict = f"{n_present}/5 prespecified centenarian CpGs overlap 450K in GSE73115 (n={len(shared_ind)} paired 10-year trajectories); {n_sig_prespec} show FDR<0.05 within-person 10-year drift and {n_equiv_prespec} are TOST-equivalent to zero (|Δβ|<0.01). Broader 155-CpG panel: {n_panel_fdr05} FDR<0.05 longitudinal drift sites."
    elif n_equiv_prespec >= 1:
        grade = "B"
        verdict = f"{n_present}/5 prespecified centenarian CpGs overlap 450K in GSE73115 (n={len(shared_ind)} paired 10-year trajectories); {n_equiv_prespec} are statistically equivalent to zero over 10 years (|Δβ|<0.01), challenging an ordinary-ageing drift explanation for those loci, while {n_panel_fdr05}/155 broader panel CpGs drift over 10 years."
    else:
        grade = "U"
        verdict = f"{n_present}/5 prespecified centenarian CpGs overlap 450K in GSE73115 (n={len(shared_ind)}); longitudinal direction remains unresolved."

    summary = {
        "study_id": "108EvP",
        "title": "Longitudinal validation of centenarian-associated methylation loci",
        "grade": grade,
        "verdict": verdict,
        "n_prespec_on_450k": n_present,
        "n_prespec_fdr05": n_sig_prespec,
        "n_prespec_tost_equiv_01": n_equiv_prespec,
        "panel_155_summary": {
            "n_cpgs_tested": int(valid.sum()),
            "n_nom_p05": int(np.sum(pv[valid] < 0.05)),
            "n_fdr05": n_panel_fdr05,
            "n_tost_equiv_01": n_panel_equiv,
            "median_delta_beta_10yr": round(float(np.nanmedian(md)), 5),
        },
        "batch_identifiability": batch_identifiability,
        "prespecified_5cpgs": prespec_df.to_dict(orient="records"),
        "bot_miss": bot_miss + [
            "bot_MISS[GSE73115_BLOOD_CELL_DECONV_PROXY_ONLY]: Whole-blood cell counts are not included in GSE73115 GEO metadata; paired within-individual 1997-2007 analysis controls fixed individual baseline."
        ],
    }
    with open(out_dir / "108EvP_summary.json", "w") as f:
        json.dump(summary, f, indent=2, default=str)
    print(f"  108EvP Grade={grade} | {n_present}/5 prespecified on 450K (FDR<0.05: {n_sig_prespec}, TOST-equiv: {n_equiv_prespec}) | 155-panel FDR<0.05: {n_panel_fdr05}/155")
    for r in prespec_rows:
        print(f"    {r['gene']} ({r['cpg']}): on450K={r['probe_on_450k']} dB10yr={r['delta_beta_10yr']} p={r['p_paired']} tost={r['tost_equiv_01']} -> {r['interpretation']}")
    return summary


def main():
    print("=== PHASE 3: EPIGENOMICS & LONGITUDINAL TRAJECTORIES (108EvI, 108EvJ, 108EvP) ===")
    g114, m114, _ = load_gse114763()
    g268, m268 = load_gse268211()
    g606, m606, _ = load_gse60655()
    g731, m731, raw_m731 = load_gse73115()

    sI = run_108EvI(g114, m114, g268, m268, g606, m606)
    sJ = run_108EvJ(g114, m114, g268, m268)
    sP = run_108EvP(g731, m731, raw_m731)

    phase3_summary = {
        "phase": "Phase 3 — Epigenomics & Longitudinal Trajectories",
        "studies": {"108EvI": sI, "108EvJ": sJ, "108EvP": sP},
    }
    with open(RES_DIR / "phase3_summary.json", "w") as f:
        json.dump(phase3_summary, f, indent=2, default=str)
    print("\nPhase 3 COMPLETE -> results/phase3_summary.json")


if __name__ == "__main__":
    main()
