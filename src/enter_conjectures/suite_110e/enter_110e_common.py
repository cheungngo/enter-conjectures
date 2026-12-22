"""Programme EC-2026 — Suite 110E-R2 Common Governance, Registries & Statistical Engine.

ENTER-SIS 4.4 invariants:
- PUBLIC_DATA_ONLY = True, CONTROLLED_ACCESS_DATA = False, SYNTHETIC_BIOLOGICAL_OBSERVATIONS = False
- Strict RFC 8259 JSON serialization (rejects NaN / Infinity)
- Typed bot_MISS[...] witnesses (never imputes missing as 0 or p = 1)
- Frozen 20 ALS modules (ALS01-ALS20), 35 priority targets, 20 evidence dimensions, 30 hypotheses (H01-H30)
"""
from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
import subprocess
import tempfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import stats

SUITE_ID = "110E"
SUITE_REVISION = "110E-R2"
SUITE_VERSION = "56.0.0"
ENTER_SIS = "4.4"
GRADER_VERSION = "2.41.0"

PUBLIC_DATA_ONLY = True
CONTROLLED_ACCESS_DATA = False
PRIVATE_DRIVE_ALLOWED = False
REQUEST_ONLY_DATA_ALLOWED = False
AUTHENTICATION_REQUIRED = False

SYNTHETIC_BIOLOGICAL_OBSERVATIONS = False
MISSING_AS_ZERO = False
MISSING_AS_P_ONE = False
BAR_INCREMENT = 0

RANDOM_SEED = 11005
BH_FDR_ALPHA = 0.05
N_PERMUTATIONS = 2000

COMPARTMENT_QUARANTINE = True
PHENOTYPE_QUARANTINE = True
DIRECT_COMPOUND_QUARANTINE = True
ANCESTRY_QUARANTINE = True
GENOTYPE_QUARANTINE = True
DIAGNOSIS_QUARANTINE = True

DONOR_LEVEL_INFERENCE = True
CELL_LINE_BACKGROUND_AUDIT = True
COHORT_OVERLAP_AUDIT = True
TECHNICAL_REPLICATE_GUARD = True

STATE_TRAIT_FIREWALL = True
ONSET_DEATH_FIREWALL = True
EXPRESSION_FUNCTION_FIREWALL = True
PBA_ALS_PROGRESSION_FIREWALL = True

STRICT_RFC8259_JSON = True
FINITE_ESTIMATE_GUARD = True
REQUIRE_SHA256 = True
REQUIRE_DUAL_MODE_PYTEST = True

USER_AGENT = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)

WORK_ROOT = Path(
    os.environ.get(
        "SUITE_110E_WORK_ROOT",
        str(Path(__file__).resolve().parents[3]),
    )
)
CACHE_DIR = Path(
    os.environ.get(
        "SUITE_110E_CACHE_DIR",
        str(Path(tempfile.gettempdir()) / "cache_110e"),
    )
)
RESULTS_DIR = WORK_ROOT / "results" / "110E"
FIGURES_DIR = RESULTS_DIR / "figures"
TABLES_DIR = RESULTS_DIR / "tables"
PREDECESSOR_110D_DIR = Path(
    os.environ.get(
        "PREDECESSOR_110D_DIR",
        str(WORK_ROOT),
    )
)

STUDY_IDS: List[str] = (
    ["110Ev0"]
    + [f"110Ev{chr(c)}" for c in range(ord("A"), ord("Z") + 1)]
    + [f"110EvA{chr(c)}" for c in range(ord("A"), ord("F") + 1)]
)

STUDY_TRACKS: Dict[str, str] = {
    "110Ev0": "Track 0 — Governance & Predecessor Regression",
    "110EvA": "Track I — CNS Spatial & Single-Nucleus",
    "110EvB": "Track I — CNS Spatial & Single-Nucleus",
    "110EvC": "Track I — CNS Spatial & Single-Nucleus",
    "110EvD": "Track I — CNS Spatial & Single-Nucleus",
    "110EvE": "Track I — CNS Spatial & Single-Nucleus",
    "110EvF": "Track II — C9orf72 Neuronal Specificity & Maintenance",
    "110EvG": "Track II — C9orf72 Neuronal Specificity & Maintenance",
    "110EvH": "Track II — C9orf72 Neuronal Specificity & Maintenance",
    "110EvI": "Track II — C9orf72 Neuronal Specificity & Maintenance",
    "110EvJ": "Track II — C9orf72 Neuronal Specificity & Maintenance",
    "110EvK": "Track III — RNA Processing, Synaptic & ALS-FTD",
    "110EvL": "Track III — RNA Processing, Synaptic & ALS-FTD",
    "110EvM": "Track III — RNA Processing, Synaptic & ALS-FTD",
    "110EvN": "Track III — RNA Processing, Synaptic & ALS-FTD",
    "110EvO": "Track IV — Cell-Type Genetics, sQTL & Causal Evidence",
    "110EvP": "Track IV — Cell-Type Genetics, sQTL & Causal Evidence",
    "110EvQ": "Track IV — Cell-Type Genetics, sQTL & Causal Evidence",
    "110EvR": "Track IV — Cell-Type Genetics, sQTL & Causal Evidence",
    "110EvS": "Track IV — Cell-Type Genetics, sQTL & Causal Evidence",
    "110EvT": "Track V — Peripheral Immune, Methylation & Serum EV",
    "110EvU": "Track V — Peripheral Immune, Methylation & Serum EV",
    "110EvV": "Track V — Peripheral Immune, Methylation & Serum EV",
    "110EvW": "Track V — Peripheral Immune, Methylation & Serum EV",
    "110EvX": "Track VI — Synapse Ledger x ALS Architecture",
    "110EvY": "Track VI — Synapse Ledger x ALS Architecture",
    "110EvZ": "Track VI — Synapse Ledger x ALS Architecture",
    "110EvAA": "Track VII — Pharmacology, Trials & Pharmacovigilance",
    "110EvAB": "Track VII — Pharmacology, Trials & Pharmacovigilance",
    "110EvAC": "Track VII — Pharmacology, Trials & Pharmacovigilance",
    "110EvAD": "Track VII — Pharmacology, Trials & Pharmacovigilance",
    "110EvAE": "Track VIII — Falsification & Integrated Evidence",
    "110EvAF": "Track VIII — Falsification & Integrated Evidence",
}

ALS_MODULES: Dict[str, Dict[str, Any]] = {
    "ALS01": {"name": "Axonal maintenance", "genes": ["SARM1", "NMNAT2", "MAP3K12", "NEFL", "NEFM", "NEFH", "STMN2"]},
    "ALS02": {"name": "NAD+ metabolism", "genes": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NADSYN1", "NAPRT", "CD38", "PARP1"]},
    "ALS03": {"name": "Sirtuin-associated metabolism", "genes": ["SIRT1", "SIRT2", "SIRT3", "SIRT4", "SIRT5", "SIRT6", "SIRT7"]},
    "ALS04": {"name": "ER-mitochondrial communication", "genes": ["SIGMAR1", "ITPR3", "VDAC1", "HSPA9", "MFN2", "VAPB", "RMDN3"]},
    "ALS05": {"name": "ER stress and protein folding", "genes": ["HSPA5", "XBP1", "ATF6", "EIF2AK3", "DDIT3", "ATF4", "ERN1", "DNAJB9"]},
    "ALS06": {"name": "Astrocyte glutamate recycling", "genes": ["SLC1A2", "SLC1A3", "GLUL", "SLC38A3", "SLC38A5", "AQP4", "ALDH1L1"]},
    "ALS07": {"name": "Glutamatergic signaling", "genes": ["GRIN1", "GRIN2A", "GRIN2B", "GRIA1", "GRIA2", "GRM5", "DLG4", "SHANK3"]},
    "ALS08": {"name": "Chloride and inhibitory balance", "genes": ["SLC12A5", "SLC12A2", "WNK1", "STK39", "GABRA1", "GABRB2", "GAD1", "GAD2"]},
    "ALS09": {"name": "TDP-43-associated RNA processing", "genes": ["TARDBP", "STMN2", "UNC13A", "POLDIP3", "KALRN", "RANBP1", "KCNQ2", "ACTL6B"]},
    "ALS10": {"name": "ALS-associated RNA-binding proteins", "genes": ["FUS", "HNRNPA1", "HNRNPA2B1", "MATR3", "TIA1", "TAF15", "EWSR1"]},
    "ALS11": {"name": "Autophagy and proteostasis", "genes": ["TBK1", "OPTN", "SQSTM1", "VCP", "UBQLN2", "BECN1", "MAP1LC3B", "ATG5"]},
    "ALS12": {"name": "Lysosomal trafficking", "genes": ["C9orf72", "SMCR8", "WDR41", "GRN", "LAMP1", "LAMP2", "CTSD", "TFEB"]},
    "ALS13": {"name": "Chaperonin coordination", "genes": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"]},
    "ALS14": {"name": "Glutathione and redox", "genes": ["GCLC", "GCLM", "GSS", "GSR", "GPX4", "SLC7A11", "SOD1", "NFE2L2"]},
    "ALS15": {"name": "Oligodendrocyte maintenance", "genes": ["MBP", "PLP1", "MOG", "MAG", "CNP", "MOBP", "OLIG2"]},
    "ALS16": {"name": "Axonal metabolic support", "genes": ["SLC16A1", "SLC16A7", "LDHA", "LDHB", "SLC25A3", "SLC2A1", "BSG"]},
    "ALS17": {"name": "Microglial state", "genes": ["TREM2", "CX3CR1", "P2RY12", "AIF1", "APOE", "TYROBP", "CD68", "C1QA"]},
    "ALS18": {"name": "Complement and innate immunity", "genes": ["C1QA", "C1QB", "C1QC", "C3", "C4A", "C4B", "OAS1", "OAS2", "OAS3", "RNASEL", "RTCB"]},
    "ALS19": {"name": "Neurovascular signaling", "genes": ["CD40", "CLDN5", "PECAM1", "VWF", "RGS5", "FLT1", "KDR"]},
    "ALS20": {"name": "cAMP and EPAC signaling", "genes": ["RAPGEF3", "RAPGEF4", "RAP1A", "RAP1B", "PRKACA", "PRKACB", "PDE4D", "CREB1"]},
}

CELL_CONTROLS: Dict[str, List[str]] = {
    "MOTOR_NEURON": ["CHAT", "MNX1", "ISL1", "SLC18A3", "ACHE", "PRPH"],
    "NEURON_GENERAL": ["RBFOX3", "SNAP25", "SYT1", "STMN1", "TUBB3", "MAP2"],
    "ASTROCYTE": ["GFAP", "S100B", "SOX9", "GJA1", "FGFR3"],
    "MICROGLIA": ["CSF1R", "ITGAM", "PTPRC", "HEXB", "GPR34", "TMEM119"],
    "OLIGODENDROCYTE": ["SOX10", "OPALIN", "ERMN", "KLK6", "CLDN11"],
    "ENDOTHELIAL": ["CDH5", "TIE1", "ENG", "ESAM", "ABCB1"],
}

PRIORITY_TARGETS_35: List[str] = [
    "SARM1", "NMNAT2", "NEFL", "NEFM",
    "SIRT5", "SIRT3", "NAMPT", "SLC25A3",
    "SIGMAR1", "ITPR3", "VDAC1",
    "SLC1A2", "SLC1A3", "GLUL", "GRIN1", "SLC12A5",
    "C9orf72", "SOD1", "FUS", "TARDBP",
    "STMN2", "UNC13A", "KALRN",
    "TBK1", "OPTN", "SQSTM1", "VCP",
    "CD40", "TREM2", "CX3CR1", "C4A",
    "RAPGEF3", "MAPK3",
    "MTHFR", "ASAP1",
]

EVIDENCE_DIMENSIONS_20: List[str] = [
    "germline_association",
    "fine_mapping_evidence",
    "gene_expression_colocalization",
    "splicing_colocalization",
    "genetic_instrument_support",
    "cns_immune_regulatory_polarity",
    "motor_neuron_expression",
    "astrocyte_expression",
    "oligodendrocyte_expression",
    "microglial_expression",
    "spatial_localization",
    "c9orf72_genotype_association",
    "maturation_sensitivity",
    "als_ftd_specificity",
    "dna_methylation",
    "peripheral_immune_evidence",
    "serum_ev_protein_evidence",
    "pharmacological_evidence",
    "clinical_evidence",
    "independent_replication_robustness",
]

LODO_DRIVERS_15: List[str] = [
    "NEFL", "NEFM", "C4A", "C4B", "SARM1", "SIRT5", "RAPGEF3",
    "SLC1A2", "GLUL", "SIGMAR1", "TARDBP", "STMN2", "UNC13A", "C9orf72", "APOE",
]

TARGET_ENSEMBL: Dict[str, str] = {
    "SARM1": "ENSG00000004139",
    "SIRT5": "ENSG00000124523",
    "RAPGEF3": "ENSG00000079337",
    "SIGMAR1": "ENSG00000147955",
    "TBK1": "ENSG00000183735",
    "UNC13A": "ENSG00000130477",
    "STMN2": "ENSG00000104435",
    "C9orf72": "ENSG00000147894",
    "SOD1": "ENSG00000142168",
    "FUS": "ENSG00000089280",
    "TARDBP": "ENSG00000120948",
    "OPTN": "ENSG00000123240",
    "SQSTM1": "ENSG00000161011",
    "VCP": "ENSG00000165280",
    "SLC1A2": "ENSG00000110436",
    "GLUL": "ENSG00000135821",
    "GRIN1": "ENSG00000176884",
    "SLC12A5": "ENSG00000124140",
    "NAMPT": "ENSG00000105835",
    "CD40": "ENSG00000101017",
    "TREM2": "ENSG00000095970",
    "CX3CR1": "ENSG00000168329",
    "C4A": "ENSG00000244731",
    "MTHFR": "ENSG00000177000",
    "ASAP1": "ENSG00000153317",
    "MAPK3": "ENSG00000102882",
    "NMNAT2": "ENSG00000157064",
    "NEFL": "ENSG00000277586",
    "NEFM": "ENSG00000104722",
    "SIRT3": "ENSG00000142082",
    "SLC25A3": "ENSG00000075415",
    "ITPR3": "ENSG00000096433",
    "VDAC1": "ENSG00000213585",
    "SLC1A3": "ENSG00000079215",
    "KALRN": "ENSG00000160145",
}


def utc_now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _sanitize_json(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): _sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_json(v) for v in obj]
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        return None if not math.isfinite(v) else v
    if isinstance(obj, Path):
        return str(obj)
    return obj


def write_strict_json(path: Path, payload: Any) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = _sanitize_json(payload)
    text = json.dumps(clean, indent=2, allow_nan=False, sort_keys=False)
    path.write_text(text + "\n", encoding="utf-8")
    return path


def save_study_json(study_id: str, payload: Dict[str, Any]) -> Path:
    base = {
        "schema": "ENTER-110E-STUDY/1.0",
        "suite_id": SUITE_ID,
        "suite_revision": SUITE_REVISION,
        "enter_sis": ENTER_SIS,
        "study_id": study_id,
        "track": STUDY_TRACKS.get(study_id, "Unknown"),
        "timestamp_utc": utc_now_iso(),
        "public_data_only": PUBLIC_DATA_ONLY,
        "synthetic_biological_observations": SYNTHETIC_BIOLOGICAL_OBSERVATIONS,
    }
    base.update(payload)
    out = RESULTS_DIR / study_id / f"{study_id}_result.json"
    return write_strict_json(out, base)


def load_study_json(study_id: str) -> Dict[str, Any]:
    p = RESULTS_DIR / study_id / f"{study_id}_result.json"
    return json.loads(p.read_text(encoding="utf-8"))


def bh_fdr(pvals: Sequence[Optional[float]]) -> List[Optional[float]]:
    idx_valid = [i for i, p in enumerate(pvals) if p is not None and math.isfinite(float(p))]
    out: List[Optional[float]] = [None] * len(pvals)
    m = len(idx_valid)
    if m == 0:
        return out
    pairs = sorted(((float(pvals[i]), i) for i in idx_valid), key=lambda x: x[0])
    q_running = 1.0
    for rank_rev, (p, orig_i) in enumerate(reversed(pairs)):
        rank = m - rank_rev
        q = min(q_running, p * m / rank)
        q_running = q
        out[orig_i] = min(1.0, max(0.0, q))
    return out


def hedges_g(x: np.ndarray, y: np.ndarray) -> Tuple[Optional[float], Optional[float], Optional[float]]:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    x = x[np.isfinite(x)]
    y = y[np.isfinite(y)]
    n1, n2 = len(x), len(y)
    if n1 < 2 or n2 < 2:
        return None, None, None
    s1 = np.var(x, ddof=1)
    s2 = np.var(y, ddof=1)
    sp = math.sqrt(((n1 - 1) * s1 + (n2 - 1) * s2) / (n1 + n2 - 2))
    if sp == 0.0:
        return 0.0, 0.0, 1.0
    d = (np.mean(x) - np.mean(y)) / sp
    j = 1.0 - 3.0 / (4.0 * (n1 + n2 - 2) - 1.0)
    g = float(d * j)
    t_stat, p_val = stats.ttest_ind(x, y, equal_var=False)
    return g, float(t_stat), float(p_val)


def score_modules_z(expr_df: pd.DataFrame, modules: Dict[str, Dict[str, Any]]) -> Tuple[pd.DataFrame, Dict[str, int]]:
    idx_upper = {str(g).upper(): g for g in expr_df.index}
    scores: Dict[str, pd.Series] = {}
    coverage: Dict[str, int] = {}
    for mid, mdef in modules.items():
        present = [idx_upper[g.upper()] for g in mdef["genes"] if g.upper() in idx_upper]
        coverage[mid] = len(present)
        if not present:
            continue
        sub = expr_df.loc[present].astype(float)
        mu = sub.mean(axis=1)
        sd = sub.std(axis=1, ddof=0).replace(0.0, np.nan)
        z = sub.sub(mu, axis=0).div(sd, axis=0)
        scores[mid] = z.mean(axis=0, skipna=True)
    return pd.DataFrame(scores), coverage


def parse_geo_series_matrix(gz_path: Path) -> pd.DataFrame:
    meta: Dict[str, List[str]] = {}
    char_idx = 0
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                break
            if not line.startswith("!Sample_"):
                continue
            parts = line.rstrip("\n").split("\t")
            key = parts[0].replace("!Sample_", "")
            vals = [v.strip().strip('"') for v in parts[1:]]
            if key == "characteristics_ch1":
                char_idx += 1
                key = f"characteristics_{char_idx}"
            if key in meta:
                key = f"{key}_{len(meta)}"
            meta[key] = vals
    if not meta:
        return pd.DataFrame()
    n = max(len(v) for v in meta.values())
    norm = {k: (v + [""] * (n - len(v)))[:n] for k, v in meta.items()}
    return pd.DataFrame(norm)


def curl_fetch(url: str, dest: Path, timeout: int = 45) -> bool:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return True
    res = subprocess.run(
        ["curl", "-4", "-sS", "-L", "--fail", "--max-time", str(timeout), "-A", USER_AGENT, "-o", str(dest), url],
        capture_output=True,
        text=True,
    )
    if res.returncode == 0 and dest.exists() and dest.stat().st_size > 0:
        return True
    if dest.exists():
        dest.unlink()
    return False


def curl_json(url: str, timeout: int = 25, post_data: Optional[Dict[str, Any]] = None) -> Optional[Any]:
    cmd = ["curl", "-4", "-sS", "-L", "--fail", "--max-time", str(timeout), "-A", USER_AGENT]
    if post_data is not None:
        cmd += ["-H", "Content-Type: application/json", "-d", json.dumps(post_data, allow_nan=False)]
    cmd.append(url)
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not res.stdout.strip():
        return None
    try:
        return json.loads(res.stdout)
    except Exception:
        return None


VERDICT_TAXONOMY: List[str] = [
    "SUPPORTED",
    "PARTIALLY_SUPPORTED",
    "CONTEXT_DEPENDENT",
    "CONTRADICTED",
    "EQUIVALENT_WITHIN_MARGIN",
    "INCONCLUSIVE",
    "NOT_IDENTIFIABLE",
    "MISSING_DATA",
]
