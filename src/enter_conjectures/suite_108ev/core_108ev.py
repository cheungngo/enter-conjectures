#!/usr/bin/env python3
"""
Programme EC-2026 — Study Suite 108Ev Core Library (Molecular Resilience Atlas 4.0)
Governance: ENTER-SIS 4.2 | PUBLIC_DATA_ONLY=True | BAR_INCREMENT=0 | MISSING_EQUALS_ZERO=False
DONOR_LEVEL_INFERENCE=True | NONSIGNIFICANCE_EQUALS_FALSIFICATION=False
"""
from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
import re
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import stats

BASE = Path(os.environ.get("EC108EV_BASE", Path(__file__).resolve().parents[3]))
DATA = BASE / "data"
RES = BASE / "results"
FIGS = RES / "figures"
for _d in (DATA, RES, FIGS, RES / "studies"):
    _d.mkdir(parents=True, exist_ok=True)

GOVERNANCE_4_2 = {
    "programme": "EC-2026",
    "suite": "108Ev",
    "version": "4.0.0",
    "governance": "ENTER-SIS-4.2",
    "PUBLIC_DATA_ONLY": True,
    "CONTROLLED_ACCESS_DATA": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "BAR_INCREMENT": 0,
    "BH_FDR_THRESHOLD": 0.05,
    "DONOR_LEVEL_INFERENCE": True,
    "CELL_LEVEL_PSEUDOREPLICATION": False,
    "SPOT_LEVEL_PSEUDOREPLICATION": False,
    "MISSING_EQUALS_ZERO": False,
    "NONSIGNIFICANCE_EQUALS_FALSIFICATION": False,
    "FREEZE_GENE_SETS_BEFORE_VALIDATION": True,
    "NESTED_CROSS_VALIDATION": True,
    "TRAINING_ONLY_PREPROCESSING": True,
}

# Frozen gene sets (matching Suite 108Cv / 108Dv / 108F + 108Ev prespecified panels)
NUCLEAR_LAMINA_GENES = ["LMNA", "LMNB1", "LMNB2", "EMD", "LBR", "SUN1", "SUN2", "SYNE1", "SYNE2", "TMPO", "BANF1"]
NUCLEAR_PORE_GENES = ["NUP93", "NUP107", "NUP153", "NUP205", "TPR", "NUP160", "NUP133", "NUP98", "NUP85", "NUP50", "NUP62", "NUP214"]
NUCLEAR_ENVELOPE_PRIMARY_12 = ["LMNA", "LMNB1", "LMNB2", "EMD", "LBR", "SUN1", "SUN2", "NUP93", "NUP107", "NUP153", "NUP205", "TPR"]

MODULES_CORE = {
    "A08_Nuclear_Lamina": NUCLEAR_LAMINA_GENES,
    "Nuclear_Pore": NUCLEAR_PORE_GENES,
    "Nuclear_Envelope_12": NUCLEAR_ENVELOPE_PRIMARY_12,
    "A16_OXPHOS": ["NDUFS1", "NDUFS2", "NDUFV1", "SDHA", "SDHB", "UQCRC1", "UQCRC2", "COX4I1", "COX5A", "ATP5F1A", "ATP5F1B", "ATP5PO", "CYC1", "NDUFA9"],
    "ATP_Synthase": ["ATP5F1A", "ATP5F1B", "ATP5F1C", "ATP5F1D", "ATP5F1E", "ATP5PB", "ATP5MC1", "ATP5PD", "ATP5PF", "ATP5PO"],
    "A28_Cellular_Senescence": ["CDKN1A", "CDKN2A", "TP53", "GLB1", "IL6", "CXCL8", "CCL2", "MMP1", "MMP3", "SERPINE1", "IGFBP7", "GDF15", "TNFRSF10B", "LMNB1"],
    "A29_Chromatin_Maintenance": ["HMGB1", "HMGB2", "CBX5", "CBX3", "SUZ12", "EZH2", "EED", "DNMT1", "UHRF1", "CHD4", "HDAC1", "HDAC2", "SUV39H1", "KDM4A"],
    "A27_Cellular_Proliferation": ["MKI67", "TOP2A", "PCNA", "CDK1", "CCNB1", "CCNA2", "MCM2", "MCM6", "BUB1", "BIRC5", "AURKA", "RRM2"],
    "A26_Inflammatory_Signaling": ["IL1B", "IL6", "TNF", "NFKB1", "RELA", "STAT1", "STAT3", "CCL2", "CXCL10", "PTGS2", "ICAM1", "TNFAIP3"],
    "SR_Calcium": ["SRL", "ATP2A1", "ATP2A2", "RYR1", "CASQ1", "CASQ2", "TRDN", "ASPH", "JPH1", "JPH2", "STIM1", "ORAI1", "CACNA1S", "PLN", "SLN"],
    "M01_BER_DNA_Repair": ["OGG1", "APEX1", "XRCC1", "POLB", "LIG3", "PARP1", "UNG", "MUTYH", "NEIL1", "NEIL2"],
    "M02_Replication_Fidelity": ["POLE", "POLD1", "PCNA", "RFC1", "RFC2", "MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "MCM7", "FEN1", "LIG1"],
    "M03_Chromosome_Structure": ["SMC1A", "SMC3", "RAD21", "STAG1", "STAG2", "SMC2", "SMC4", "NCAPD2", "NCAPG", "TOP2A", "CTCF"],
    "M04_HR_DSB_Repair": ["BRCA1", "BRCA2", "RAD51", "BARD1", "PALB2", "ATM", "ATR", "CHEK1", "CHEK2", "MRE11", "RAD50", "NBN", "TP53BP1"],
    "cGAS_STING_IFN": ["CGAS", "STING1", "TBK1", "IRF3", "IRF7", "IFNB1", "ISG15", "OAS1", "OAS2", "MX1", "IFIT1", "IFIT3", "STAT1", "DDX58", "IFIH1"],
}

NAD_SUBMODULES = {
    "NAD_Salvage": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3"],
    "NAD_Precursor": ["NMRK1", "NMRK2", "NAPRT", "QPRT"],
    "NAD_Consumption": ["CD38", "PARP1", "PARP2", "BST1", "SARM1"],
    "NAD_Sirtuins": ["SIRT1", "SIRT2", "SIRT3", "SIRT4", "SIRT5", "SIRT6", "SIRT7"],
}

A28_SUBMODULES = {
    "A28a_Cell_Cycle_Arrest": ["CDKN1A", "CDKN2A", "CDKN2B", "TP53", "RB1", "BTG2", "GADD45A", "MDM2"],
    "A28b_Secretory_Phenotype": ["IL6", "CXCL8", "CCL2", "MMP1", "MMP3", "SERPINE1", "IGFBP7", "GDF15", "IL1A", "IL1B", "CXCL1"],
    "A28c_Lysosomal_Remodelling": ["GLB1", "CTSB", "CTSD", "LAMP1", "LAMP2", "TFEB", "ATP6V1A", "SQSTM1"],
    "A28d_Chromatin_Association": ["LMNB1", "HMGB1", "HMGB2", "CBX5", "H2AFX", "EZH2", "SUZ12", "DNMT1"],
    "A28e_Stress_Association": ["HSPA1A", "HSPB1", "HMOX1", "NQO1", "DDIT3", "ATF3", "ATF4", "SOD2"],
}

PROTEOSTASIS_10 = {
    "P01_CCT_TRiC": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"],
    "P02_HSP70": ["HSPA1A", "HSPA1B", "HSPA5", "HSPA8", "HSPA9", "DNAJA1", "DNAJB1", "BAG3"],
    "P03_HSP90": ["HSP90AA1", "HSP90AB1", "HSP90B1", "TRAP1", "STIP1", "CDC37", "AHSA1"],
    "P04_sHSP": ["HSPB1", "HSPB2", "HSPB3", "HSPB6", "HSPB7", "HSPB8", "CRYAB"],
    "P05_Proteasome_Core": ["PSMA1", "PSMA2", "PSMA3", "PSMA4", "PSMA5", "PSMA6", "PSMA7", "PSMB1", "PSMB2", "PSMB5", "PSMB6", "PSMB7"],
    "P06_Proteasome_Reg": ["PSMC1", "PSMC2", "PSMC3", "PSMC4", "PSMC5", "PSMC6", "PSMD1", "PSMD2", "PSMD3", "PSMD4", "PSMD11"],
    "P07_Lysosomal": ["LAMP1", "LAMP2", "CTSB", "CTSD", "CTSL", "ATP6V0D1", "ATP6V1A", "ATP6V1B2", "TFEB", "MCOLN1"],
    "P08_Autophagy": ["BECN1", "ATG5", "ATG7", "ATG12", "MAP1LC3B", "GABARAPL1", "ULK1", "SQSTM1", "BNIP3", "WIPI1"],
    "P09_ER_Folding": ["CANX", "CALR", "P4HB", "PDIA3", "PDIA4", "PDIA6", "ERO1A", "PPIF", "HSPA5", "HSP90B1"],
    "P10_Mito_PQC": ["HSPD1", "HSPE1", "LONP1", "CLPP", "CLPX", "AFG3L2", "SPG7", "YME1L1", "OMA1", "PINK1"],
}

HGNC_ALIASES = {
    "ATP5F1A": ["ATP5A1"], "ATP5F1B": ["ATP5B"], "ATP5F1C": ["ATP5C1"],
    "ATP5F1D": ["ATP5D"], "ATP5F1E": ["ATP5E"], "ATP5PB": ["ATP5F1"],
    "ATP5MC1": ["ATP5G1"], "ATP5PD": ["ATP5H"], "ATP5PF": ["ATP5J"],
    "ATP5PO": ["ATP5O"], "CGAS": ["MB21D1"], "STING1": ["TMEM173"],
    "CXCL8": ["IL8"], "H2AFX": ["H2AX"], "ERO1A": ["ERO1L"], "MRE11": ["MRE11A"],
    "DDX58": ["RIGI"], "NMRK1": ["C9ORF95"], "NMRK2": ["ITGB1BP3"],
}


def resolve_genes(index: pd.Index, genes: Sequence[str]) -> List[str]:
    idx_set = set(map(str, index))
    idx_upper = {str(x).upper(): str(x) for x in index}
    found = []
    for g in genes:
        if g in idx_set:
            found.append(g)
        elif g.upper() in idx_upper:
            found.append(idx_upper[g.upper()])
        else:
            for al in HGNC_ALIASES.get(g, []):
                if al in idx_set:
                    found.append(al)
                    break
                if al.upper() in idx_upper:
                    found.append(idx_upper[al.upper()])
                    break
    return list(dict.fromkeys(found))


def bh_fdr(pvals: Sequence[float]) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    out = np.full(len(p), np.nan)
    ok = np.isfinite(p)
    m = int(ok.sum())
    if m == 0:
        return out
    pv = p[ok]
    order = np.argsort(pv)
    ranked = pv[order]
    adj = np.minimum.accumulate((ranked * m / np.arange(1, m + 1))[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    res = np.empty(m)
    res[order] = adj
    out[ok] = res
    return out


def hedges_g(x1: Sequence[float], x0: Sequence[float]) -> Dict[str, float]:
    a = np.asarray(x1, dtype=float); a = a[np.isfinite(a)]
    b = np.asarray(x0, dtype=float); b = b[np.isfinite(b)]
    n1, n0 = len(a), len(b)
    if n1 < 2 or n0 < 2:
        return {"g": np.nan, "se": np.nan, "ci95_lo": np.nan, "ci95_hi": np.nan, "p": np.nan, "n1": n1, "n0": n0}
    s1, s0 = np.var(a, ddof=1), np.var(b, ddof=1)
    sp = math.sqrt(((n1 - 1) * s1 + (n0 - 1) * s0) / (n1 + n0 - 2))
    if sp == 0:
        return {"g": 0.0, "se": np.nan, "ci95_lo": np.nan, "ci95_hi": np.nan, "p": 1.0, "n1": n1, "n0": n0}
    d = (np.mean(a) - np.mean(b)) / sp
    df = n1 + n0 - 2
    J = 1.0 - 3.0 / (4.0 * df - 1.0)
    g = float(d * J)
    se = math.sqrt((n1 + n0) / (n1 * n0) + (g * g) / (2.0 * (n1 + n0)))
    _, p = stats.ttest_ind(a, b, equal_var=False)
    return {
        "g": g, "se": float(se),
        "ci95_lo": float(g - 1.96 * se), "ci95_hi": float(g + 1.96 * se),
        "p": float(p), "n1": n1, "n0": n0,
    }


def paired_dz(post: Sequence[float], pre: Sequence[float], exact_perm_max_n: int = 12) -> Dict[str, float]:
    a = np.asarray(post, dtype=float)
    b = np.asarray(pre, dtype=float)
    ok = np.isfinite(a) & np.isfinite(b)
    d = a[ok] - b[ok]
    n = len(d)
    if n < 2:
        return {"dz": np.nan, "se": np.nan, "ci95_lo": np.nan, "ci95_hi": np.nan, "p": np.nan, "p_exact_signflip": np.nan, "n": n}
    sd = float(np.std(d, ddof=1))
    dz = float(np.mean(d) / sd) if sd > 0 else 0.0
    se = math.sqrt(1.0 / n + (dz * dz) / (2.0 * n))
    _, p = stats.ttest_1samp(d, 0.0)
    # Exact two-sided sign-flip permutation p-value when n <= exact_perm_max_n
    if n <= exact_perm_max_n:
        obs = abs(float(np.mean(d)))
        signs = np.array(np.meshgrid(*[[-1, 1]] * n)).T.reshape(-1, n)
        perm_means = np.abs((signs * d).mean(axis=1))
        p_ex = float(np.mean(perm_means >= obs - 1e-12))
    else:
        rng = np.random.default_rng(42)
        obs = abs(float(np.mean(d)))
        signs = rng.choice([-1.0, 1.0], size=(10000, n))
        p_ex = float(np.mean(np.abs((signs * d).mean(axis=1)) >= obs - 1e-12))
    return {
        "dz": dz, "se": float(se),
        "ci95_lo": float(dz - 1.96 * se), "ci95_hi": float(dz + 1.96 * se),
        "p": float(p), "p_exact_signflip": p_ex, "n": n,
    }


def tost_equivalence(g: float, se: float, bound: float = 0.5) -> Dict[str, Any]:
    """Two One-Sided Tests (TOST) for equivalence within [-bound, +bound]."""
    if not (np.isfinite(g) and np.isfinite(se) and se > 0):
        return {"tost_p": np.nan, "equivalent": False}
    z_lo = (g - (-bound)) / se
    z_hi = (bound - g) / se
    p_lo = float(1.0 - stats.norm.cdf(z_lo))
    p_hi = float(1.0 - stats.norm.cdf(z_hi))
    tost_p = max(p_lo, p_hi)
    return {"tost_p": float(tost_p), "equivalent": bool(tost_p < 0.05)}


def dersimonian_laird(effects: Sequence[float], ses: Sequence[float]) -> Dict[str, Any]:
    y = np.asarray(effects, dtype=float)
    s = np.asarray(ses, dtype=float)
    ok = np.isfinite(y) & np.isfinite(s) & (s > 0)
    y, s = y[ok], s[ok]
    k = len(y)
    if k == 0:
        return {"k": 0, "re_est": np.nan, "re_se": np.nan, "ci95_lo": np.nan, "ci95_hi": np.nan, "p": np.nan, "I2_pct": np.nan, "Q": np.nan, "tau2": np.nan}
    if k == 1:
        z = y[0] / s[0]
        return {"k": 1, "re_est": float(y[0]), "re_se": float(s[0]), "ci95_lo": float(y[0] - 1.96 * s[0]), "ci95_hi": float(y[0] + 1.96 * s[0]), "p": float(2 * (1 - stats.norm.cdf(abs(z)))), "I2_pct": 0.0, "Q": 0.0, "tau2": 0.0}
    w = 1.0 / (s * s)
    fe = float(np.sum(w * y) / np.sum(w))
    Q = float(np.sum(w * (y - fe) ** 2))
    C = float(np.sum(w) - np.sum(w * w) / np.sum(w))
    tau2 = max(0.0, (Q - (k - 1)) / C) if C > 0 else 0.0
    w_re = 1.0 / (s * s + tau2)
    re_est = float(np.sum(w_re * y) / np.sum(w_re))
    re_se = math.sqrt(1.0 / float(np.sum(w_re)))
    z = re_est / re_se
    p = float(2.0 * (1.0 - stats.norm.cdf(abs(z))))
    i2 = max(0.0, (Q - (k - 1)) / Q * 100.0) if Q > 0 else 0.0
    # Leave-one-out range
    loo = []
    for i in range(k):
        yi = np.delete(y, i); si = np.delete(s, i)
        wi = 1.0 / (si * si)
        loo.append(float(np.sum(wi * yi) / np.sum(wi)))
    return {
        "k": k, "re_est": re_est, "re_se": float(re_se),
        "ci95_lo": float(re_est - 1.96 * re_se), "ci95_hi": float(re_est + 1.96 * re_se),
        "p": p, "I2_pct": float(i2), "Q": Q, "tau2": float(tau2),
        "loo_min": float(min(loo)), "loo_max": float(max(loo)),
    }


def ols_fit(X: np.ndarray, y: np.ndarray, target_col: int = 1) -> Dict[str, float]:
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=float)
    ok = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
    X, y = X[ok], y[ok]
    n, p = X.shape
    if n <= p + 1:
        return {"beta": np.nan, "se": np.nan, "t": np.nan, "p": np.nan, "n": n, "r2": np.nan}
    try:
        beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
        resid = y - X @ beta
        s2 = float(np.sum(resid ** 2) / (n - p))
        cov = s2 * np.linalg.pinv(X.T @ X)
        se = math.sqrt(max(cov[target_col, target_col], 1e-18))
        tval = float(beta[target_col] / se)
        pval = float(2.0 * stats.t.sf(abs(tval), df=n - p))
        ss_tot = float(np.sum((y - np.mean(y)) ** 2))
        r2 = 1.0 - float(np.sum(resid ** 2)) / ss_tot if ss_tot > 0 else np.nan
        return {"beta": float(beta[target_col]), "se": float(se), "t": tval, "p": pval, "n": n, "r2": float(r2)}
    except Exception:
        return {"beta": np.nan, "se": np.nan, "t": np.nan, "p": np.nan, "n": n, "r2": np.nan}


def log2_cpm(counts: pd.DataFrame) -> pd.DataFrame:
    c = counts.apply(pd.to_numeric, errors="coerce").fillna(0.0).clip(lower=0.0)
    lib = c.sum(axis=0).replace(0, np.nan)
    cpm = c.div(lib, axis=1) * 1e6
    return np.log2(cpm + 1.0)


def score_module_z(expr: pd.DataFrame, genes: Sequence[str], ref_cols: Optional[Sequence[str]] = None) -> Tuple[pd.Series, List[str]]:
    found = resolve_genes(expr.index, genes)
    if len(found) == 0:
        return pd.Series(np.nan, index=expr.columns), []
    sub = expr.loc[found]
    ref = sub[list(ref_cols)] if ref_cols is not None and len(ref_cols) >= 2 else sub
    mu = ref.mean(axis=1)
    sd = ref.std(axis=1, ddof=1).replace(0, np.nan)
    z = sub.sub(mu, axis=0).div(sd, axis=0)
    return z.mean(axis=0), found


def roc_auc_np(y_true: np.ndarray, y_score: np.ndarray) -> float:
    y_true = np.asarray(y_true, dtype=int)
    y_score = np.asarray(y_score, dtype=float)
    ok = np.isfinite(y_score)
    y_true, y_score = y_true[ok], y_score[ok]
    pos = y_score[y_true == 1]; neg = y_score[y_true == 0]
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    u, _ = stats.mannwhitneyu(pos, neg, alternative="two-sided")
    return float(u / (len(pos) * len(neg)))


def auprc_np(y_true: np.ndarray, y_score: np.ndarray) -> float:
    y_true = np.asarray(y_true, dtype=int)
    y_score = np.asarray(y_score, dtype=float)
    ok = np.isfinite(y_score)
    y_true, y_score = y_true[ok], y_score[ok]
    if y_true.sum() == 0:
        return np.nan
    order = np.argsort(-y_score)
    yt = y_true[order]
    tp = np.cumsum(yt)
    prec = tp / np.arange(1, len(yt) + 1)
    return float(np.sum(prec * yt) / y_true.sum())


def load_ncbi_gene_maps() -> Tuple[Dict[str, str], Dict[str, str]]:
    """Build Entrez -> HGNC and Ensembl ENSG -> HGNC maps from Homo_sapiens.gene_info.gz."""
    entrez_to_sym: Dict[str, str] = {}
    ensg_to_sym: Dict[str, str] = {}
    fp = DATA / "Homo_sapiens.gene_info.gz"
    if not fp.exists():
        return entrez_to_sym, ensg_to_sym
    with gzip.open(fp, "rt", errors="replace") as f:
        _ = f.readline()
        for ln in f:
            p = ln.rstrip("\n").split("\t")
            if len(p) > 5:
                eid, sym, dbxrefs = p[1], p[2], p[5]
                if eid.isdigit() and sym:
                    entrez_to_sym[eid] = sym
                if "Ensembl:ENSG" in dbxrefs:
                    for tok in dbxrefs.split("|"):
                        if tok.startswith("Ensembl:ENSG"):
                            ensg_to_sym[tok.split(":", 1)[1].split(".")[0]] = sym
    return entrez_to_sym, ensg_to_sym


def parse_series_meta(gz_path: Path) -> pd.DataFrame:
    """Parse GEO series matrix !Sample_ metadata headers into a clean DataFrame indexed by GSM."""
    rows: Dict[str, List[str]] = {}
    char_idx = 0
    opener = gzip.open if str(gz_path).endswith(".gz") else open
    with opener(gz_path, "rt", errors="replace") as f:
        for ln in f:
            if ln.startswith("!series_matrix_table_begin"):
                break
            if ln.startswith("!Sample_"):
                parts = [x.strip().strip('"') for x in ln.rstrip("\r\n").split("\t")]
                key = parts[0].replace("!Sample_", "")
                vals = parts[1:]
                if key == "characteristics_ch1":
                    # Name by prefix if consistent
                    pref = vals[0].split(":")[0].strip() if vals and ":" in vals[0] else f"char_{char_idx}"
                    col = f"char_{pref}"
                    if col in rows:
                        col = f"{col}_{char_idx}"
                    rows[col] = vals
                    char_idx += 1
                elif key not in rows:
                    rows[key] = vals
    if "geo_accession" not in rows:
        return pd.DataFrame()
    n = len(rows["geo_accession"])
    clean = {k: (v[:n] if len(v) >= n else v + [""] * (n - len(v))) for k, v in rows.items()}
    df = pd.DataFrame(clean).set_index("geo_accession")
    return df


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for ch in iter(lambda: f.read(65536), b""):
            h.update(ch)
    return h.hexdigest()


def save_json(obj: Any, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, default=str))
