"""Core governance, statistics, enter-genomics wrappers, and I/O parsers for Suite 110C."""
from __future__ import annotations

import gzip
import hashlib
import itertools
import json
import math
import os
import re
import warnings
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import stats

import enter_core
import cgr_enter
import enter_cell

warnings.filterwarnings("ignore", category=UserWarning, module="openpyxl")

# ── Standing ENTER-SIS 4.4 Governance Constants ──────────────────────────────
GOVERNANCE_CONFIG: Dict[str, Any] = {
    "programme": "EC-2026",
    "suite": "110C",
    "revision": "110C-R2",
    "governance_standard": "ENTER-SIS 4.4",
    "PUBLIC_DATA_ONLY": True,
    "CONTROLLED_ACCESS_DATA": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "MISSING_AS_ZERO": False,
    "MISSING_AS_P_ONE": False,
    "BAR_INCREMENT": 0,
    "STRICT_RFC8259_JSON": True,
    "ALLOW_NAN": False,
}

# 18 integrated molecular modules (C01-C18) for 110CvL Atlas
MODULES_C01_C18: Dict[str, Dict[str, Any]] = {
    "C01": {"name": "Nuclear lamina", "genes": ["LMNA", "LMNB1", "LMNB2", "LBR", "EMD"]},
    "C02": {"name": "Nuclear pore", "genes": ["NUP93", "NUP107", "NUP205", "NUP153", "TPR", "NUP133", "NUP160"]},
    "C03": {"name": "Nuclear transport", "genes": ["RAN", "RANBP2", "XPO1", "KPNA2", "KPNB1"]},
    "C04": {"name": "DNA maintenance", "genes": ["TP53", "CDKN2A", "SIRT6", "BRCA1", "ATM", "PARP1", "XRCC5"]},
    "C05": {"name": "Oxidative phosphorylation", "genes": ["ATP5F1A", "ATP5F1B", "NDUFS1", "NDUFV1", "UQCRC2", "COX4I1", "SDHB"]},
    "C06": {"name": "Mitochondrial RNA maintenance", "genes": ["TFAM", "POLRMT", "TWNK", "MRPL12", "PNPT1", "SUPV3L1"]},
    "C07": {"name": "Glutathione-associated transcription", "genes": ["GCLC", "GCLM", "GPX4", "GSR", "GSS", "SLC7A11", "NFE2L2"]},
    "C08": {"name": "NAD-associated transcription", "genes": ["NAMPT", "NMNAT1", "NMNAT2", "SARM1", "CD38", "SIRT1", "SIRT3"]},
    "C09": {"name": "Calcium homeostasis", "genes": ["ORAI1", "ORAI2", "ORAI3", "STIM1", "STIM2", "ATP2A2", "RYR1", "SRL"]},
    "C10": {"name": "Synaptic maintenance", "genes": ["GRIA1", "GRIA2", "GRIN1", "GRIN2A", "SLC17A7", "KCNQ2", "KCNQ3", "KCNJ10", "SYN1", "DLG4"]},
    "C11": {"name": "Proteostasis", "genes": ["HSPA1A", "HSP90AA1", "PSMB5", "SQSTM1", "BECN1", "UBB", "VCP"]},
    "C12": {"name": "Chaperonin coordination", "genes": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"]},
    "C13": {"name": "Glial composition", "genes": ["GFAP", "AQP4", "AIF1", "P2RY12", "TMEM119", "CX3CR1", "MBP", "MOG"]},
    "C14": {"name": "Age-associated immune transcription", "genes": ["OAS1", "OAS2", "OAS3", "RNASEL", "RTCB", "IFIT2", "IFIT3", "STAT1", "ADAR", "ISG15"]},
    "C15": {"name": "Cellular proliferation", "genes": ["MKI67", "TOP2A", "PCNA", "CDK1", "CCNB1", "BUB1", "AURKA"]},
    "C16": {"name": "Isoform usage", "genes": ["LINC03112", "SRL", "LMNA", "MAPT"]},
    "C17": {"name": "Comparative evolutionary conservation", "genes": ["TP53", "CDKN2A", "LIF", "SARM1", "NMNAT2", "LMNA", "NUP153", "SIRT6", "GPR139", "ORAI1"]},
    "C18": {"name": "Genetic association and colocalization", "genes": ["OAS1", "OAS2", "OAS3", "RNASEL", "RTCB", "ORAI1", "STIM1", "SARM1", "NMNAT2", "GPR139"]},
}

# 18 Mandatory Audit Corrections (C-AUDIT-01 to C-AUDIT-18)
AUDIT_CORRECTIONS: List[Dict[str, str]] = [
    {"id": "C-AUDIT-01", "study": "110Cv0", "severity": "Major", "fix": "Real UTC verification timestamps recorded dynamically"},
    {"id": "C-AUDIT-02", "study": "110Cv0", "severity": "Critical", "fix": "Direct NCBI/GCS/EBI/Zenodo HTTPS download URLs (zero Google search links)"},
    {"id": "C-AUDIT-03", "study": "110CvB", "severity": "Critical", "fix": "GSE140393 mixes autopsy+surgical; primary contrast redesigned on within-patient GSE25453"},
    {"id": "C-AUDIT-04", "study": "110CvB", "severity": "Critical", "fix": "GSE216877 (4 hippocampal samples) restricted to descriptive cell-type localization only"},
    {"id": "C-AUDIT-05", "study": "110CvC", "severity": "Major", "fix": "GSE167186 separated into 72 bulk vs 17 snRNA-seq participants (not 93 independent snRNA donors)"},
    {"id": "C-AUDIT-06", "study": "110CvC", "severity": "Major", "fix": "GTEx median TPM excluded from donor-level age slopes; normal brain aging uses GSE11882 & GSE53890"},
    {"id": "C-AUDIT-07", "study": "110CvD", "severity": "Critical", "fix": "GCST006702 reclassified as parental longevity; true Zenin healthspan anchored to Zenodo 1302861 (GRCh37)"},
    {"id": "C-AUDIT-08", "study": "110CvD", "severity": "Critical", "fix": "eQTL Catalogue R8 documented as Parquet/DuckDB/R8 registry rather than legacy R7 Tabix-only"},
    {"id": "C-AUDIT-09", "study": "110CvE", "severity": "Major", "fix": "GSE135779 controlled-access raw sequencing excluded; public processed matrices/metadata only"},
    {"id": "C-AUDIT-10", "study": "110CvF", "severity": "Major", "fix": "GSE310344 modeled as 9 repeated-measure donors x 4 conditions with exact 2^9=512 paired sign-flip test"},
    {"id": "C-AUDIT-11", "study": "110CvG", "severity": "Major", "fix": "Expanded mammalian longevity regression to 60-100+ species (AnAge + NCBI RefSeq) with clade adjustment; removed unsupported selection claims"},
    {"id": "C-AUDIT-12", "study": "110CvH", "severity": "Major", "fix": "Cancer-neurodegeneration polarity adjusted for proliferation, cell composition, random matched pathways, cancer LOO, and RNA-protein concordance"},
    {"id": "C-AUDIT-13", "study": "110CvI", "severity": "Major", "fix": "Quantified free-text substring false positives and enforced comparable domain classes (never whole-chain vs isolated domain)"},
    {"id": "C-AUDIT-14", "study": "110CvJ", "severity": "Critical", "fix": "GSE180240 reclassified as cultured-neuron KCl RNA-seq/Ribo-seq (not 24 developmental brain donors); Ensembl ID + _PAR_Y preserved"},
    {"id": "C-AUDIT-15", "study": "110CvK", "severity": "Major", "fix": "GSE157988 modeled as 23 repeated-measure participants (12 placebo, 11 NMN) using donor-clustered CR2 Treatment x Post interaction"},
    {"id": "C-AUDIT-16", "study": "110CvK", "severity": "Major", "fix": "ChEMBL, ClinicalTrials.gov v2, OpenFDA FAERS, and transcriptomic streams strictly separated; removed clinically de-risked claims"},
    {"id": "C-AUDIT-17", "study": "110CvL", "severity": "Moderate", "fix": "Added 110C-specific R0-R5/RM replication codes and full shared-dataset dependency graph"},
    {"id": "C-AUDIT-18", "study": "All", "severity": "Critical", "fix": "Preflight verifies P0-P9 file content, modality, feature namespace, donor mapping, and contrast identifiability beyond HTTP 200"},
]


def utc_now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sanitize_rfc8259(obj: Any) -> Any:
    """Recursively ensure strict RFC 8259 JSON compliance (no NaN/Inf, native Python types)."""
    if obj is None or isinstance(obj, (bool, str)):
        return obj
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        v = float(obj)
        if math.isnan(v) or math.isinf(v):
            return None
        return v
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, dict):
        return {str(k): sanitize_rfc8259(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, set, np.ndarray)):
        return [sanitize_rfc8259(v) for v in obj]
    return str(obj)


def write_strict_json(path: Path, data: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_rfc8259(data)
    text = json.dumps(clean, indent=2, allow_nan=False)
    path.write_text(text + "\n", encoding="utf-8")


def bot_miss_witness(code: str, study: str, reason: str, stage2_action: str = "") -> Dict[str, Any]:
    return {
        "code": code,
        "study": study,
        "reason": reason,
        "zero_imputed": False,
        "p_one_imputed": False,
        "stage2_action": stage2_action,
        "recorded_utc": utc_now_iso(),
    }


# ── enter-genomics Statistical Wrappers ──────────────────────────────────────
def eg_bh_fdr(pvals: Sequence[float], alpha: float = 0.05) -> List[Optional[float]]:
    """BH-FDR via enter_core.adjust_pvalues, preserving None/NaN without p=1 imputation."""
    valid_idx = [i for i, p in enumerate(pvals) if p is not None and not (isinstance(p, float) and math.isnan(p))]
    out: List[Optional[float]] = [None] * len(pvals)
    if not valid_idx:
        return out
    p_objs = [enter_core.PValue.from_p(max(min(float(pvals[i]), 1.0), 1e-300)) for i in valid_idx]
    res = enter_core.adjust_pvalues(p_objs, method=enter_core.AdjustMethod.BH, alpha=alpha)
    adj = res.value.adjusted
    for idx, p_obj in zip(valid_idx, adj):
        out[idx] = float(p_obj.p)
    return out


def eg_acat(pvals: Sequence[float]) -> Optional[float]:
    valid = [float(p) for p in pvals if p is not None and not (isinstance(p, float) and math.isnan(p))]
    if not valid:
        return None
    p_objs = [enter_core.PValue.from_p(max(min(p, 1.0), 1e-300)) for p in valid]
    return float(enter_core.acat(p_objs).value.pvalue.p)


def eg_pool_re_hksj(
    betas: Sequence[float],
    ses: Sequence[float],
    study_ids: Sequence[str],
    compartment: str = "TISSUE",
    stage: str = "DISCOVERY",
) -> Dict[str, Any]:
    """Pool effects via enter_core.pool_effects (RE_PM_HKSJ)."""
    comp_enum = getattr(enter_core.Compartment, compartment, list(enter_core.Compartment)[0])
    stage_enum = getattr(enter_core.Stage, stage, list(enter_core.Stage)[0])
    pol_enum = list(enter_core.Polarity)[0]
    layer_enum = list(enter_core.MolecularLayer)[0]
    cone = enter_core.DomainCone(compartment=comp_enum, stage=stage_enum, polarity=pol_enum, layer=layer_enum)
    effects = []
    for b, se, sid in zip(betas, ses, study_ids):
        if b is None or se is None or se <= 0 or math.isnan(b) or math.isnan(se):
            continue
        effects.append(enter_core.TypedEffect(
            variant_id=f"MOD_{sid}", gene="MODULE", trait="AGING_SLOPE",
            ancestry="EUR", genome_build="GRCh38", effect_scale="Z_PER_DECADE",
            effect_allele="A", other_allele="G",
            beta=float(b), se=float(se), cone=cone, study_id=str(sid),
        ))
    if len(effects) < 2:
        return {"k": len(effects), "beta": None, "se": None, "p": None, "i2": None}
    pooled = enter_core.pool_effects(effects, model=enter_core.PoolModel.RE_PM_HKSJ).value
    return {
        "k": len(effects),
        "beta": float(pooled.beta),
        "se": float(pooled.se),
        "ci_95": [float(pooled.ci_95[0]), float(pooled.ci_95[1])],
        "p": float(pooled.pvalue.p),
        "i2": float(pooled.heterogeneity.i2),
        "tau2": float(pooled.heterogeneity.tau2),
        "q_p": float(pooled.heterogeneity.q_pvalue),
    }


def eg_paired_tost(diffs: Sequence[float], delta: float = 0.5, alpha: float = 0.05) -> Dict[str, Any]:
    arr = np.asarray([float(x) for x in diffs if x is not None and not math.isnan(float(x))], dtype=float)
    if arr.size < 3:
        return {"n": int(arr.size), "tost_p": None, "equivalent": False, "status": "INSUFFICIENT_N"}
    res = cgr_enter.tost_equivalence_test(arr, lower_margin=-abs(delta), upper_margin=abs(delta), alpha=alpha)
    return {
        "n": int(arr.size),
        "delta": float(delta),
        "tost_p": float(res.tost_p),
        "equivalent": bool(res.equivalent),
        "status": str(res.status),
    }


def eg_donor_cr2_ols(X: np.ndarray, y: np.ndarray, donor_ids: Sequence[Any]) -> Dict[str, Any]:
    """Wrapper around enter_cell.donor_clustered_ols(X, y, donor_ids, CR2)."""
    res = enter_cell.donor_clustered_ols(
        np.asarray(X, dtype=float),
        np.asarray(y, dtype=float),
        np.asarray(list(donor_ids)),
        variance_kind=enter_cell.ClusterVarianceKind.CR2,
    )
    return {
        "beta": [float(v) for v in np.atleast_1d(res.beta)],
        "se": [float(v) for v in np.atleast_1d(res.se)],
        "t_stat": [float(v) for v in np.atleast_1d(res.t_stat)],
        "p_value": [float(v) for v in np.atleast_1d(res.p_value)],
        "df": [float(v) for v in np.atleast_1d(res.df)],
        "n_independent_donors": int(res.n_independent_donors),
        "variance_kind": str(res.variance_kind),
    }


def exact_paired_sign_flip(diffs: Sequence[float]) -> Dict[str, Any]:
    """Exact 2^n paired sign-flip permutation test when n <= 14; Monte Carlo fallback otherwise."""
    arr = np.asarray([float(x) for x in diffs if x is not None and not math.isnan(float(x))], dtype=float)
    n = int(arr.size)
    if n < 2:
        return {"n": n, "mean": None, "sd": None, "ci_95": [None, None], "p_exact": None, "method": "insufficient"}
    obs = float(np.mean(arr))
    sd = float(np.std(arr, ddof=1))
    se = sd / math.sqrt(n)
    t_crit = float(stats.t.ppf(0.975, df=n - 1))
    ci = [obs - t_crit * se, obs + t_crit * se]
    if n <= 14:
        # Exact 2^n enumeration
        signs = np.array(list(itertools.product([-1.0, 1.0], repeat=n)), dtype=float)
        perm_means = (signs @ arr) / n
        p_exact = float(np.mean(np.abs(perm_means) >= abs(obs) - 1e-12))
        method = f"exact_2^{n}={2**n}"
    else:
        rng = np.random.default_rng(1102026)
        signs = rng.choice([-1.0, 1.0], size=(10000, n))
        perm_means = (signs @ arr) / n
        p_exact = float((np.sum(np.abs(perm_means) >= abs(obs) - 1e-12) + 1) / 10001)
        method = "mc_10000"
    t_stat, t_p = stats.ttest_1samp(arr, 0.0)
    return {
        "n": n,
        "mean": obs,
        "sd": sd,
        "se": se,
        "ci_95": [float(ci[0]), float(ci[1])],
        "t_stat": float(t_stat) if not math.isnan(t_stat) else None,
        "t_p": float(t_p) if not math.isnan(t_p) else None,
        "p_exact": p_exact,
        "method": method,
    }


def hedges_g(x1: Sequence[float], x0: Sequence[float]) -> Dict[str, Any]:
    a = np.asarray([float(v) for v in x1 if v is not None and not math.isnan(float(v))], dtype=float)
    b = np.asarray([float(v) for v in x0 if v is not None and not math.isnan(float(v))], dtype=float)
    n1, n0 = a.size, b.size
    if n1 < 2 or n0 < 2:
        return {"n1": int(n1), "n0": int(n0), "g": None, "se": None, "ci_95": [None, None], "p_welch": None}
    s1, s0 = float(np.var(a, ddof=1)), float(np.var(b, ddof=1))
    sp = math.sqrt(((n1 - 1) * s1 + (n0 - 1) * s0) / max(n1 + n0 - 2, 1))
    if sp == 0.0:
        return {"n1": int(n1), "n0": int(n0), "g": 0.0, "se": None, "ci_95": [None, None], "p_welch": 1.0}
    d = (float(np.mean(a)) - float(np.mean(b))) / sp
    J = 1.0 - 3.0 / max(4.0 * (n1 + n0 - 2) - 1.0, 1.0)
    g = d * J
    se = math.sqrt((n1 + n0) / (n1 * n0) + (g ** 2) / (2.0 * (n1 + n0)))
    _, p_w = stats.ttest_ind(a, b, equal_var=False)
    return {
        "n1": int(n1),
        "n0": int(n0),
        "mean1": float(np.mean(a)),
        "mean0": float(np.mean(b)),
        "g": float(g),
        "se": float(se),
        "ci_95": [float(g - 1.96 * se), float(g + 1.96 * se)],
        "p_welch": float(p_w) if not math.isnan(p_w) else None,
    }


def tau_specificity(values: Sequence[float]) -> Optional[float]:
    """Yanai tissue specificity index tau in [0, 1]; undefined if max <= 0."""
    arr = np.asarray([float(v) for v in values if v is not None and not math.isnan(float(v))], dtype=float)
    if arr.size < 2:
        return None
    vmax = float(np.max(arr))
    if vmax <= 0.0:
        return None
    norm = np.clip(arr / vmax, 0.0, 1.0)
    return float(np.sum(1.0 - norm) / (arr.size - 1))


def fisher_z_corr_diff(r1: float, n1: int, r2: float, n2: int) -> Dict[str, Any]:
    if n1 < 4 or n2 < 4 or any(math.isnan(x) for x in (r1, r2)):
        return {"z": None, "p": None, "dr": None}
    r1c = max(min(float(r1), 0.999999), -0.999999)
    r2c = max(min(float(r2), 0.999999), -0.999999)
    z1 = 0.5 * math.log((1 + r1c) / (1 - r1c))
    z2 = 0.5 * math.log((1 + r2c) / (1 - r2c))
    se = math.sqrt(1.0 / (n1 - 3) + 1.0 / (n2 - 3))
    z = (z1 - z2) / se
    p = float(2.0 * stats.norm.sf(abs(z)))
    return {"z": float(z), "p": p, "dr": float(r1c - r2c), "se_z": float(se)}


# ── GEO & Annotation Parsers ─────────────────────────────────────────────────
def parse_geo_series_matrix(path: Path, load_table: bool = True) -> Tuple[pd.DataFrame, Optional[pd.DataFrame]]:
    """Parse GEO series_matrix.txt.gz into (sample_meta_df, expression_df)."""
    sample_rows: Dict[str, List[str]] = {}
    char_idx = 0
    table_lines: List[str] = []
    in_table = False
    with gzip.open(path, "rt", errors="ignore") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith("!Sample_geo_accession"):
                sample_rows["gsm"] = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                sample_rows["title"] = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_source_name_ch1"):
                sample_rows["source_ch1"] = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_source_name_ch2"):
                sample_rows["source_ch2"] = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                sample_rows[f"char1_{char_idx}"] = [x.strip('"') for x in line.split("\t")[1:]]
                char_idx += 1
            elif line.startswith("!Sample_characteristics_ch2"):
                sample_rows[f"char2_{char_idx}"] = [x.strip('"') for x in line.split("\t")[1:]]
                char_idx += 1
            elif line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            elif line.startswith("!series_matrix_table_end"):
                in_table = False
                break
            elif in_table and load_table:
                table_lines.append(line)

    n = len(sample_rows.get("gsm", []))
    aligned = {k: (v[:n] if len(v) >= n else v + [""] * (n - len(v))) for k, v in sample_rows.items()}
    meta_df = pd.DataFrame(aligned)

    expr_df = None
    if load_table and len(table_lines) >= 2:
        header = [x.strip('"') for x in table_lines[0].split("\t")]
        rows = []
        idx = []
        for ln in table_lines[1:]:
            parts = ln.split("\t")
            if len(parts) < 2:
                continue
            idx.append(parts[0].strip('"'))
            vals = []
            for p in parts[1:]:
                p = p.strip('"')
                if p == "" or p.lower() in ("na", "nan", "null"):
                    vals.append(np.nan)
                else:
                    try:
                        vals.append(float(p))
                    except ValueError:
                        vals.append(np.nan)
            rows.append(vals)
        if rows:
            expr_df = pd.DataFrame(rows, index=idx, columns=header[1:len(rows[0]) + 1])
    return meta_df, expr_df


def load_gpl_annot_map(path: Path, id_col: str = "ID", sym_col: str = "Gene symbol", entrez_col: str = "Gene ID") -> Tuple[Dict[str, str], Dict[str, str]]:
    """Parse GPL*.annot.gz returning (probe->symbol, entrez->symbol)."""
    probe_to_sym: Dict[str, str] = {}
    entrez_to_sym: Dict[str, str] = {}
    in_tbl = False
    cols: List[str] = []
    i_id = i_sym = i_ent = -1
    with gzip.open(path, "rt", errors="ignore") as fh:
        for line in fh:
            if line.startswith("!platform_table_begin"):
                in_tbl = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_tbl:
                continue
            parts = line.rstrip("\r\n").split("\t")
            if not cols:
                cols = parts
                i_id = cols.index(id_col) if id_col in cols else 0
                i_sym = cols.index(sym_col) if sym_col in cols else -1
                i_ent = cols.index(entrez_col) if entrez_col in cols else -1
                continue
            if i_sym >= 0 and len(parts) > max(i_id, i_sym):
                sym = parts[i_sym].split("///")[0].strip()
                if sym and sym != "---":
                    probe_to_sym[parts[i_id].strip()] = sym
                    if i_ent >= 0 and len(parts) > i_ent:
                        ent = parts[i_ent].split("///")[0].strip()
                        if ent and ent.isdigit() and ent not in entrez_to_sym:
                            entrez_to_sym[ent] = sym
    return probe_to_sym, entrez_to_sym


def load_gpl16686_map(path: Path, gpl570_path: Path | None = None) -> Dict[str, str]:
    """Parse compact GPL16686_table.txt.gz (HuGene 2.0 ST) mapping probe ID -> gene symbol via GB_ACC."""
    refseq_to_sym: Dict[str, str] = {
        "NM_001002911": "GPR139", "NM_000914": "OPRM1", "NM_001008503": "OPRM1",
        "NM_003182": "TAC1", "NM_013996": "TAC1", "NM_000795": "DRD2", "NM_016574": "DRD2",
        "NM_020549": "CHAT", "NM_020984": "CHAT", "NM_006237": "POU4F1",
        "NM_000868": "HTR2C", "NM_000675": "ADORA2A", "NM_001278497": "ADORA2A",
    }
    if gpl570_path and gpl570_path.exists():
        in_t = False
        cols570: List[str] = []
        i_s = i_gb = -1
        with gzip.open(gpl570_path, "rt", errors="ignore") as f5:
            for ln in f5:
                if ln.startswith("!platform_table_begin"):
                    in_t = True
                    continue
                if ln.startswith("!platform_table_end"):
                    break
                if not in_t:
                    continue
                parts = ln.rstrip("\r\n").split("\t")
                if not cols570:
                    cols570 = parts
                    i_s = cols570.index("Gene symbol") if "Gene symbol" in cols570 else -1
                    i_gb = cols570.index("GenBank Accession") if "GenBank Accession" in cols570 else -1
                    continue
                if i_s >= 0 and i_gb >= 0 and len(parts) > max(i_s, i_gb):
                    sym = parts[i_s].split("///")[0].strip()
                    gb = parts[i_gb].split("///")[0].strip().split(".")[0]
                    if sym and sym != "---" and gb and gb not in refseq_to_sym:
                        refseq_to_sym[gb] = sym

    probe_to_sym: Dict[str, str] = {}
    in_tbl = False
    cols: List[str] = []
    i_id = i_gb = -1
    with gzip.open(path, "rt", errors="ignore") as fh:
        for line in fh:
            if line.startswith("!platform_table_begin"):
                in_tbl = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_tbl:
                continue
            parts = line.rstrip("\r\n").split("\t")
            if not cols:
                cols = parts
                i_id = cols.index("ID") if "ID" in cols else 0
                i_gb = cols.index("GB_ACC") if "GB_ACC" in cols else -1
                continue
            if i_gb >= 0 and len(parts) > max(i_id, i_gb):
                pid = parts[i_id].strip()
                gb = parts[i_gb].strip().split(".")[0]
                if gb in refseq_to_sym:
                    probe_to_sym[pid] = refseq_to_sym[gb]
    return probe_to_sym


def collapse_probes_to_genes(expr_df: pd.DataFrame, probe_to_sym: Dict[str, str]) -> pd.DataFrame:
    """Collapse microarray probe expression matrix to gene symbols using mean across mapped probes."""
    mapped = expr_df.index.map(lambda p: probe_to_sym.get(str(p).strip(), ""))
    keep = mapped != ""
    sub = expr_df.loc[keep].copy()
    sub["__gene__"] = mapped[keep]
    return sub.groupby("__gene__").mean(numeric_only=True)
