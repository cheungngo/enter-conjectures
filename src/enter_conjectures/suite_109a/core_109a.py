"""Core ENTER-SIS 4.3 governance, statistical engines (enter-genomics aligned), and public data loaders for Programme 109A."""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import stats

USER_AGENT = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"

GOVERNANCE_109A: Dict[str, Any] = {
    "PROGRAMME_ID": "109A",
    "PROGRAMME_VERSION": "1.0.0",
    "GOVERNANCE_SPEC": "ENTER-SIS 4.3",
    "PUBLIC_DATA_ONLY": True,
    "CONTROLLED_ACCESS_DATA": False,
    "REQUEST_ONLY_DATA": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "MISSING_AS_ZERO": False,
    "BAR_INCREMENT": 0,
    "DONOR_LEVEL_INFERENCE": True,
    "ANIMAL_LEVEL_INFERENCE": True,
    "SPECIES_LEVEL_INFERENCE": True,
    "REQUIRE_SAMPLE_IDENTITY_AUDIT": True,
    "REQUIRE_COHORT_OVERLAP_AUDIT": True,
    "REQUIRE_ASSEMBLY_QUALITY_AUDIT": True,
    "REQUIRE_ORTHOLOGY_AUDIT": True,
    "REQUIRE_ASSAY_COVERAGE_AUDIT": True,
    "REQUIRE_CLINICAL_ENDPOINT_VALIDATION": True,
    "REQUIRE_EFFECT_SIZE_CI": True,
    "REQUIRE_MULTIPLICITY_CORRECTION": True,
    "REQUIRE_EXTERNAL_REPLICATION_LEDGER": True,
    "STRICT_RFC8259_JSON": True,
    "SHA256_PROVENANCE": True,
    "FDR_THRESHOLD": 0.05,
    "MIN_MONTE_CARLO_ITERATIONS": 10000,
}

OUTCOME_VOCABULARY: Tuple[str, ...] = (
    "REPLICATED_DIRECTIONAL_ASSOCIATION",
    "SIGNIFICANT_NONREPLICATED",
    "CONTEXT_DEPENDENT",
    "CONFOUNDED",
    "NULL_EQUIVALENCE",
    "INCONCLUSIVE",
    "UNDERPOWERED",
    "EXPLORATORY_ONLY",
    "NON_IDENTIFIABLE",
    "PROVENANCE_CONFOUNDED",
    "bot_MISS",
)

BOT_MISS_CODES: Tuple[str, ...] = (
    "bot_MISS[MC38_PROVENANCE_UNRESOLVED]",
    "bot_MISS[TUMOR_AND_HOST_GENOTYPE_NOT_SEPARABLE]",
    "bot_MISS[PROVENANCE_CONFOUNDED_WITH_LABORATORY]",
    "bot_MISS[NO_INDEPENDENT_ANIMAL_IDENTIFIERS]",
    "bot_MISS[INCOMPLETE_GENOME_ASSEMBLY]",
    "bot_MISS[ORTHOLOG_STATUS_UNRESOLVED]",
    "bot_MISS[INSUFFICIENT_INDEPENDENT_EVOLUTIONARY_EVENTS]",
    "bot_MISS[BRCA1_FUNCTIONAL_STATUS_UNKNOWN]",
    "bot_MISS[NO_PUBLIC_PARPI_SENSITIVE_COMPARATOR]",
    "bot_MISS[CLINICAL_OUTCOME_NOT_PUBLIC]",
    "bot_MISS[CHECKPOINT_TOXICITY_METADATA_INCOMPLETE]",
    "bot_MISS[CXNOREP39_NOT_RESOLVED_BY_PUBLIC_MATRIX]",
    "bot_MISS[NO_ORF_SPECIFIC_TRANSLATION_EVIDENCE]",
    "bot_MISS[NO_INDEPENDENT_PROTEIN_EVIDENCE]",
    "bot_MISS[IMMUNOPEPTIDE_ASSIGNMENT_AMBIGUOUS]",
)

LEDGERS_L33_L44: List[Tuple[str, str]] = [
    ("L33", "Tumor-cell identity and provenance"),
    ("L34", "Host versus tumor genomic contribution"),
    ("L35", "Gene loss versus incomplete assembly"),
    ("L36", "Evolutionary independence"),
    ("L37", "Cancer lineage and genomic subtype"),
    ("L38", "Treatment-response versus prognostic evidence"),
    ("L39", "Historical HRD versus contemporary RNA"),
    ("L40", "Immune-cell composition and treatment status"),
    ("L41", "Noncanonical ORF annotation specificity"),
    ("L42", "Protein and immunopeptide evidence quality"),
    ("L43", "Clinical outcome availability and cohort overlap"),
    ("L44", "Original conjecture versus genuinely new findings"),
]


@dataclass
class Paths109A:
    work_dir: Path
    cache_dir: Path
    api_cache_dir: Path
    out_dir: Path
    tables_dir: Path
    figures_dir: Path
    enter_genomics_dir: Optional[Path]

    @classmethod
    def discover(cls, create_dirs: bool = True) -> "Paths109A":
        env_root = os.environ.get("ENTER_STUDIES_ROOT")
        here = Path(__file__).resolve()
        repo_root = next(
            (p for p in here.parents if (p / "pyproject.toml").exists() and (p / "results").exists()),
            Path.cwd(),
        )
        if env_root:
            base = Path(env_root)
            work = base if (base / "results" / "109A").exists() else base / "109A_work"
        elif (repo_root / "results" / "109A").exists():
            work = repo_root
        else:
            work = Path.cwd()
        cache = work / "public_cache"
        api_cache = cache / "api_cache"
        out = work / "results" / "109A"
        tables = out / "tables"
        figs = out / "figures"
        if create_dirs:
            for d in (cache, api_cache, out, tables, figs):
                d.mkdir(parents=True, exist_ok=True)
        eg_env = os.environ.get("ENTER_GENOMICS_ROOT", "")
        eg_candidates = [
            *( [Path(eg_env)] if eg_env else [] ),
            work / "enter-genomics",
            work.parent / "repos" / "enter-genomics",
        ]
        eg_dir = next((p for p in eg_candidates if p.exists()), None)
        if eg_dir is not None:
            for sp in sorted(eg_dir.glob("*/src")) + [eg_dir]:
                if str(sp) not in sys.path:
                    sys.path.insert(0, str(sp))
        return cls(work, cache, api_cache, out, tables, figs, eg_dir)


def sanitize_rfc8259(obj: Any) -> Any:
    """Recursively replace NaN/Inf with None so JSON strictly complies with RFC 8259."""
    if isinstance(obj, dict):
        return {str(k): sanitize_rfc8259(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_rfc8259(v) for v in obj]
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        v = float(obj)
        return None if (math.isnan(v) or math.isinf(v)) else round(v, 6)
    return obj


def write_strict_json(path: Path, payload: Dict[str, Any]) -> None:
    clean = sanitize_rfc8259(payload)
    path.write_text(json.dumps(clean, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def make_bot_miss(study_id: str, code: str, reason: str, stage2_source: str = "") -> Dict[str, Any]:
    return {
        "study_id": study_id,
        "status": "bot_MISS",
        "code": code,
        "reason": reason,
        "stage2_source": stage2_source,
        "imputed_as_zero": False,
    }


def bh_fdr(pvals: Iterable[float]) -> np.ndarray:
    arr = np.asarray(list(pvals), dtype=float)
    n = len(arr)
    out = np.full(n, np.nan, dtype=float)
    valid = np.isfinite(arr)
    m = int(valid.sum())
    if m == 0:
        return out
    pv = arr[valid]
    order = np.argsort(pv)
    ranked = pv[order]
    q = ranked * m / np.arange(1, m + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    inv = np.empty_like(q)
    inv[order] = q
    out[valid] = inv
    return out


def hedges_g_ci(x1: np.ndarray, x0: np.ndarray) -> Dict[str, Optional[float]]:
    """Hedges' g standardized mean difference with 95% CI and Welch/Mann-Whitney p-values."""
    a = np.asarray(x1, dtype=float)
    b = np.asarray(x0, dtype=float)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    n1, n0 = len(a), len(b)
    if n1 < 2 or n0 < 2:
        return {"n1": n1, "n0": n0, "g": None, "se": None, "ci_lo": None, "ci_hi": None, "p_welch": None, "p_mwu": None}
    s1, s0 = float(np.var(a, ddof=1)), float(np.var(b, ddof=1))
    sp = math.sqrt(max(((n1 - 1) * s1 + (n0 - 1) * s0) / max(n1 + n0 - 2, 1), 1e-12))
    d = (float(np.mean(a)) - float(np.mean(b))) / sp
    df = n1 + n0 - 2
    j = 1.0 - 3.0 / max(4 * df - 1, 1)
    g = d * j
    se = math.sqrt((n1 + n0) / (n1 * n0) + (g * g) / (2.0 * (n1 + n0)))
    _, pw = stats.ttest_ind(a, b, equal_var=False)
    _, pm = stats.mannwhitneyu(a, b, alternative="two-sided")
    return {
        "n1": n1,
        "n0": n0,
        "mean1": float(np.mean(a)),
        "mean0": float(np.mean(b)),
        "g": g,
        "se": se,
        "ci_lo": g - 1.96 * se,
        "ci_hi": g + 1.96 * se,
        "p_welch": float(pw),
        "p_mwu": float(pm),
    }


def dersimonian_laird(effects: List[float], ses: List[float]) -> Dict[str, Optional[float]]:
    """Random-effects DerSimonian-Laird meta-analysis (enter-genomics meta engine)."""
    pts = [(e, s) for e, s in zip(effects, ses) if e is not None and s is not None and math.isfinite(e) and math.isfinite(s) and s > 0]
    k = len(pts)
    if k == 0:
        return {"k": 0, "theta": None, "se": None, "ci_lo": None, "ci_hi": None, "p": None, "Q": None, "I2": None, "tau2": None}
    y = np.array([p[0] for p in pts], dtype=float)
    v = np.array([p[1] ** 2 for p in pts], dtype=float)
    w = 1.0 / v
    mu_fe = float(np.sum(w * y) / np.sum(w))
    Q = float(np.sum(w * (y - mu_fe) ** 2))
    df = max(k - 1, 1)
    C = float(np.sum(w) - np.sum(w ** 2) / np.sum(w))
    tau2 = max(0.0, (Q - (k - 1)) / C) if (k > 1 and C > 0) else 0.0
    w_re = 1.0 / (v + tau2)
    theta = float(np.sum(w_re * y) / np.sum(w_re))
    se = math.sqrt(1.0 / float(np.sum(w_re)))
    z = theta / se if se > 0 else 0.0
    p = float(2.0 * stats.norm.sf(abs(z)))
    I2 = max(0.0, (Q - (k - 1)) / Q) * 100.0 if (k > 1 and Q > 0) else 0.0
    return {
        "k": k,
        "theta": theta,
        "se": se,
        "ci_lo": theta - 1.96 * se,
        "ci_hi": theta + 1.96 * se,
        "z": z,
        "p": p,
        "Q": Q,
        "I2": I2,
        "tau2": tau2,
    }


def spearman_ci(x: np.ndarray, y: np.ndarray) -> Dict[str, Optional[float]]:
    a = np.asarray(x, dtype=float)
    b = np.asarray(y, dtype=float)
    mask = np.isfinite(a) & np.isfinite(b)
    n = int(mask.sum())
    if n < 4 or np.std(a[mask]) == 0 or np.std(b[mask]) == 0:
        return {"n": n, "rho": None, "ci_lo": None, "ci_hi": None, "p": None}
    rho, p = stats.spearmanr(a[mask], b[mask])
    rho = float(rho)
    r_clip = max(-0.9999, min(0.9999, rho))
    z = 0.5 * math.log((1 + r_clip) / (1 - r_clip))
    se = 1.0 / math.sqrt(max(n - 3, 1))
    lo = math.tanh(z - 1.96 * se)
    hi = math.tanh(z + 1.96 * se)
    return {"n": n, "rho": rho, "ci_lo": lo, "ci_hi": hi, "p": float(p)}


def ols_hc3(y: np.ndarray, X_df: pd.DataFrame) -> Dict[str, Any]:
    """OLS with HC3 heteroskedasticity-consistent standard errors."""
    df = X_df.copy()
    df["__y__"] = np.asarray(y, dtype=float)
    df = df.replace([np.inf, -np.inf], np.nan).dropna()
    n = len(df)
    cols = [c for c in df.columns if c != "__y__"]
    if n <= len(cols) + 3:
        return {"n": n, "r2": None, "coefs": {}}
    yv = df["__y__"].to_numpy(dtype=float)
    X = np.column_stack([np.ones(n), df[cols].to_numpy(dtype=float)])
    names = ["intercept"] + cols
    XtX_inv = np.linalg.pinv(X.T @ X)
    beta = XtX_inv @ (X.T @ yv)
    resid = yv - X @ beta
    h = np.sum((X @ XtX_inv) * X, axis=1)
    scale = (resid / np.maximum(1.0 - h, 1e-4)) ** 2
    cov_hc3 = XtX_inv @ (X.T @ (X * scale[:, None])) @ XtX_inv
    se = np.sqrt(np.maximum(np.diag(cov_hc3), 1e-12))
    tstat = beta / se
    df_res = max(n - X.shape[1], 1)
    pval = 2.0 * stats.t.sf(np.abs(tstat), df=df_res)
    ss_res = float(np.sum(resid ** 2))
    ss_tot = float(np.sum((yv - np.mean(yv)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
    coefs = {}
    for i, nm in enumerate(names):
        coefs[nm] = {
            "beta": float(beta[i]),
            "se_hc3": float(se[i]),
            "ci_lo": float(beta[i] - 1.96 * se[i]),
            "ci_hi": float(beta[i] + 1.96 * se[i]),
            "t": float(tstat[i]),
            "p": float(pval[i]),
        }
    return {"n": n, "r2": r2, "coefs": coefs}


def parse_series_matrix_meta(gz_path: Path) -> pd.DataFrame:
    """Parse sample metadata lines from a GEO series_matrix.txt.gz file."""
    rows: Dict[str, List[str]] = {}
    char_idx = 0
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                break
            if not line.startswith("!Sample_"):
                continue
            parts = [p.strip().strip('"') for p in line.rstrip("\r\n").split("\t")]
            key = parts[0].replace("!Sample_", "")
            vals = parts[1:]
            if key == "characteristics_ch1":
                rows[f"char_{char_idx}"] = vals
                char_idx += 1
            elif key in ("title", "geo_accession", "source_name_ch1", "organism_ch1", "platform_id"):
                rows[key] = vals
    if not rows:
        return pd.DataFrame()
    n = max(len(v) for v in rows.values())
    norm = {k: (v + [""] * (n - len(v)))[:n] for k, v in rows.items()}
    return pd.DataFrame(norm)


def parse_series_matrix_expr(gz_path: Path) -> pd.DataFrame:
    """Parse numeric expression matrix from a GEO series_matrix.txt.gz file."""
    lines = []
    in_tbl = False
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                in_tbl = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_tbl:
                lines.append(line)
    if len(lines) < 2:
        return pd.DataFrame()
    import io
    df = pd.read_csv(io.StringIO("".join(lines)), sep="\t", low_memory=False)
    id_col = df.columns[0]
    df = df.set_index(id_col)
    for c in df.columns:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


_TCGA_CACHE: Optional[Dict[str, Any]] = None


def load_tcga_panel(paths: Paths109A) -> Dict[str, Any]:
    global _TCGA_CACHE
    if _TCGA_CACHE is None:
        _TCGA_CACHE = json.loads((paths.api_cache_dir / "cbioportal_tcga_panel.json").read_text(encoding="utf-8"))
    return _TCGA_CACHE


def build_tcga_study_df(paths: Paths109A, study_id: str) -> pd.DataFrame:
    """Construct a per-sample DataFrame combining clinical, mRNA, mutation, and CNA data for a TCGA study."""
    bundle = load_tcga_panel(paths)
    st = bundle["studies"][study_id]
    s2p = st["sample_to_patient"]
    df = pd.DataFrame({"sampleId": list(s2p.keys()), "patientId": list(s2p.values())}).set_index("sampleId")

    # Sample clinical
    if st["sample_clinical"]:
        sc = pd.DataFrame(st["sample_clinical"]).pivot_table(index="sampleId", columns="attr", values="val", aggfunc="first")
        df = df.join(sc, how="left")
    # Patient clinical
    if st["patient_clinical"]:
        pc = pd.DataFrame(st["patient_clinical"]).pivot_table(index="patientId", columns="attr", values="val", aggfunc="first")
        df = df.join(pc, on="patientId", how="left")
    # mRNA (log2(x+1))
    if st["mrna"]:
        mr = pd.DataFrame(st["mrna"]).pivot_table(index="sampleId", columns="gene", values="val", aggfunc="mean")
        mr = np.log2(np.maximum(mr, 0.0) + 1.0)
        mr.columns = [f"RNA_{c}" for c in mr.columns]
        df = df.join(mr, how="left")
    # CNA
    if st["cna"]:
        cn = pd.DataFrame(st["cna"]).pivot_table(index="sampleId", columns="gene", values="val", aggfunc="first")
        cn.columns = [f"CNA_{c}" for c in cn.columns]
        df = df.join(cn, how="left")
    # Mutations (binary indicator + damaging indicator per key gene)
    mut_df = pd.DataFrame(st["mutations"])
    damaging_types = {"Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site", "Splice_Region", "Translation_Start_Site"}
    for g in ["BRCA1", "BRCA2", "BARD1", "POLE", "POLD1", "MLH1", "MSH2", "MSH6", "PMS2", "B2M"]:
        if len(mut_df) > 0:
            sub = mut_df[mut_df["gene"] == g]
            df[f"MUT_{g}"] = df.index.isin(sub["sampleId"]).astype(int)
            sub_dmg = sub[sub["variantType"].isin(damaging_types)]
            df[f"DMG_{g}"] = df.index.isin(sub_dmg["sampleId"]).astype(int)
        else:
            df[f"MUT_{g}"] = 0
            df[f"DMG_{g}"] = 0
    # Pathogenic POLE exonuclease domain (codons 268-471)
    if len(mut_df) > 0:
        pole_exo = set()
        for _, r in mut_df[mut_df["gene"] == "POLE"].iterrows():
            pc_str = str(r.get("proteinChange", ""))
            m = re.search(r"(\d+)", pc_str)
            if m and 268 <= int(m.group(1)) <= 471:
                pole_exo.add(r["sampleId"])
        df["POLE_EXO"] = df.index.isin(pole_exo).astype(int)
    else:
        df["POLE_EXO"] = 0

    for num_col in ["TMB_NONSYNONYMOUS", "MSI_SCORE_MANTIS", "MSI_SENSOR_SCORE", "ANEUPLOIDY_SCORE", "FRACTION_GENOME_ALTERED", "MUTATION_COUNT", "AGE", "OS_MONTHS", "PFS_MONTHS"]:
        if num_col in df.columns:
            df[num_col] = pd.to_numeric(df[num_col], errors="coerce")
    return df


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


ENSG_TO_SYM: Dict[str, str] = {
    "ENSG00000188389": "PDCD1",
    "ENSG00000163599": "CTLA4",
    "ENSG00000089692": "LAG3",
    "ENSG00000135077": "HAVCR2",
    "ENSG00000181847": "TIGIT",
    "ENSG00000120217": "CD274",
    "ENSG00000187608": "ISG15",
    "ENSG00000185745": "IFIT1",
    "ENSG00000119917": "IFIT3",
    "ENSG00000157601": "MX1",
    "ENSG00000089127": "OAS1",
    "ENSG00000115415": "STAT1",
    "ENSG00000100453": "GZMB",
    "ENSG00000180644": "PRF1",
    "ENSG00000167286": "CD3D",
    "ENSG00000198851": "CD3E",
    "ENSG00000010610": "CD4",
    "ENSG00000153563": "CD8A",
    "ENSG00000168685": "IL7R",
    "ENSG00000230549": "LINC01278",
    "ENSG00000166710": "B2M",
    "ENSG00000111537": "IFNG",
}


def map_ensg_index_to_sym(df: pd.DataFrame) -> pd.DataFrame:
    """Map Ensembl gene IDs (stripping version suffix) to HUGO symbols where known, keeping original IDs otherwise."""
    out = df.copy()
    new_idx = []
    for raw in out.index:
        base = str(raw).split(".")[0].upper().strip()
        new_idx.append(ENSG_TO_SYM.get(base, base))
    out.index = new_idx
    return out.groupby(level=0).sum()
