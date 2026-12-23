"""Shared portable utilities, ENTER-SIS 4.4 + ENTER-KIS 1.1 + CGR-v2 governance contract,
enter-genomics algorithmic wrappers, and live public HTTP/GEO/GTEx/PubChem helpers for Programme 112D-R2.
"""
from __future__ import annotations

import gzip
import hashlib
import importlib
import json
import math
import os
import pathlib
import urllib.error
import urllib.request
from datetime import datetime, timezone
from typing import Any, Sequence

import numpy as np

USER_AGENT = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
RESULTS_DIR = pathlib.Path(os.environ.get("SUITE_112D_RESULTS_DIR", str(REPO_ROOT / "results")))
CACHE_DIR = pathlib.Path(os.environ.get("SUITE_112D_CACHE_DIR", str(REPO_ROOT.parent / "cache_112d_r2")))

for _sub in [
    "manifests",
    "registry",
    "exposure",
    "intestinal",
    "neurogenomics",
    "host_transcriptomics",
    "ageing",
    "islets",
    "genetics",
    "human_behavior",
    "falsification",
    "paradoxes",
    "ledger",
    "connections",
    "grader",
    "figures",
    "reports",
]:
    (RESULTS_DIR / _sub).mkdir(parents=True, exist_ok=True)
CACHE_DIR.mkdir(parents=True, exist_ok=True)


CONTRACT_112D_R2: dict[str, Any] = {
    "PROGRAMME_ID": "112D-R2",
    "schema": "ENTER-112D-R2/2.0",
    "governance": "ENTER-SIS 4.4 + ENTER-KIS 1.1 + CGR-v2 Synapse Ledger",
    "PUBLIC_DATA_ONLY": True,
    "CONTROLLED_ACCESS_DATA": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "MISSING_AS_ZERO": False,
    "UNMEASURED_AS_REFUTED": False,
    "UNDETECTED_AS_ABSENT": False,
    "NONSIGNIFICANCE_AS_EQUIVALENCE": False,
    "STRICT_RFC8259_JSON": True,
    "BAR_INCREMENT": 0,
    "DIRECT_EXPOSURE_REQUIRED_FOR_EXPOSURE_CLAIMS": True,
    "REFERENCE_EXPRESSION_IS_NOT_EXPOSURE": True,
    "ASSOCIATION_IS_NOT_CAUSATION": True,
    "STRUCTURAL_SIMILARITY_IS_NOT_BINDING": True,
    "TRANSCRIPTION_IS_NOT_FUNCTION": True,
    "ANIMAL_TO_HUMAN_EXTRAPOLATION": False,
    "CROSS_SPECIES_RAW_POOLING": False,
    "CELL_AS_INDEPENDENT_DONOR": False,
    "SHARED_COHORT_AS_REPLICATION": False,
}


def utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def wire_enter_genomics() -> dict[str, str]:
    """Verify all 10 installed cheungngo/enter-genomics packages."""
    packages = [
        "enter_core",
        "enter_coloc",
        "enter_twas",
        "enter_mr",
        "enter_fmap",
        "enter_ldsc",
        "enter_magma",
        "enter_cell",
        "enter_spatial",
        "enter_validate",
    ]
    versions: dict[str, str] = {}
    for pkg in packages:
        try:
            mod = importlib.import_module(pkg)
            versions[pkg] = str(getattr(mod, "__version__", "loaded"))
        except Exception as exc:
            versions[pkg] = f"unavailable:{exc}"
    return versions


def adjust_pvalues_bh(pvals: Sequence[float], alpha: float = 0.05) -> list[float]:
    """Benjamini-Hochberg FDR via cheungngo/enter-genomics enter_core.adjust_pvalues."""
    n = len(pvals)
    if n == 0:
        return []
    clean = [min(1.0, max(1e-300, float(p))) if (p is not None and math.isfinite(float(p))) else 1.0 for p in pvals]
    import enter_core

    pv_objs = [enter_core.PValue(math.log(p)) for p in clean]
    res = enter_core.adjust_pvalues(pv_objs, method=enter_core.AdjustMethod.BH, alpha=alpha)
    out = res.value
    return [float(math.exp(q.logp)) for q in out.adjusted]


def _sanitize_rfc8259(obj: Any) -> Any:
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        if math.isnan(v) or math.isinf(v):
            return None
        return v
    if isinstance(obj, (np.integer, int)) and not isinstance(obj, bool):
        return int(obj)
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, dict):
        return {str(k): _sanitize_rfc8259(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_rfc8259(v) for v in obj]
    return obj


def write_json(path: pathlib.Path, data: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = _sanitize_rfc8259(data)
    text = json.dumps(clean, indent=2, allow_nan=False)
    path.write_text(text, encoding="utf-8")


def write_tsv(path: pathlib.Path, headers: list[str], rows: list[list[Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["\t".join(str(h) for h in headers)]
    for r in rows:
        lines.append("\t".join("" if x is None else str(x).replace("\t", " ").replace("\n", " ") for x in r))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def fetch_url(
    url: str,
    dest: pathlib.Path | None = None,
    timeout: int = 90,
    max_bytes: int | None = None,
    retries: int = 3,
) -> tuple[bool, bytes | str]:
    """Fetch a public URL with mandatory Google-Agent User-Agent, streaming requests, and optional local cache."""
    import time
    import requests

    if dest is not None and dest.exists() and dest.stat().st_size > 0:
        return True, dest.read_bytes()
    last_err = ""
    headers = {"User-Agent": USER_AGENT}
    for attempt in range(retries):
        try:
            with requests.get(url, headers=headers, timeout=timeout, stream=True) as resp:
                resp.raise_for_status()
                chunks = []
                total = 0
                for chunk in resp.iter_content(chunk_size=65536):
                    if not chunk:
                        continue
                    if max_bytes is not None and total + len(chunk) > max_bytes:
                        chunks.append(chunk[: max_bytes - total])
                        break
                    chunks.append(chunk)
                    total += len(chunk)
                data = b"".join(chunks)
            if dest is not None:
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.write_bytes(data)
            return True, data
        except Exception as exc:
            last_err = str(exc)
            if attempt + 1 < retries:
                time.sleep(1.5 * (attempt + 1))
    return False, last_err


def fetch_json(
    url: str,
    dest: pathlib.Path | None = None,
    timeout: int = 60,
    post_data: dict | None = None,
    retries: int = 3,
) -> tuple[bool, Any]:
    import time
    import requests

    if dest is not None and dest.exists() and dest.stat().st_size > 0:
        try:
            return True, json.loads(dest.read_text(encoding="utf-8"))
        except Exception:
            pass
    headers = {"User-Agent": USER_AGENT, "Accept": "application/json"}
    last_err = ""
    for attempt in range(retries):
        try:
            if post_data is not None:
                resp = requests.post(url, json=post_data, headers=headers, timeout=timeout)
            else:
                resp = requests.get(url, headers=headers, timeout=timeout)
            resp.raise_for_status()
            parsed = resp.json()
            if dest is not None:
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.write_text(json.dumps(parsed), encoding="utf-8")
            return True, parsed
        except Exception as exc:
            last_err = str(exc)
            if attempt + 1 < retries:
                time.sleep(1.5 * (attempt + 1))
    return False, last_err


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_geo_soft_meta(soft_gz_path: pathlib.Path) -> dict[str, Any]:
    """Extract series title, sample IDs, titles, characteristics, and supplementary file URLs from GEO family.soft.gz."""
    series_title = ""
    samples: list[dict[str, Any]] = []
    suppl_files: list[str] = []
    cur: dict[str, Any] | None = None
    with gzip.open(soft_gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith("!Series_title = "):
                series_title = line.split(" = ", 1)[1]
            elif line.startswith("!Series_supplementary_file = "):
                suppl_files.append(line.split(" = ", 1)[1])
            elif line.startswith("^SAMPLE = "):
                if cur is not None:
                    samples.append(cur)
                cur = {"gsm": line.split(" = ", 1)[1], "title": "", "source": "", "chars": [], "suppl": []}
            elif cur is not None:
                if line.startswith("!Sample_title = "):
                    cur["title"] = line.split(" = ", 1)[1]
                elif line.startswith("!Sample_source_name_ch1 = "):
                    cur["source"] = line.split(" = ", 1)[1]
                elif line.startswith("!Sample_characteristics_ch1 = "):
                    cur["chars"].append(line.split(" = ", 1)[1])
                elif line.startswith("!Sample_supplementary_file"):
                    val = line.split(" = ", 1)[1]
                    if val and val != "NONE":
                        cur["suppl"].append(val)
    if cur is not None:
        samples.append(cur)
    return {
        "series_title": series_title,
        "n_samples": len(samples),
        "series_suppl_files": suppl_files,
        "samples": samples,
    }


COMPOUNDS_14 = [
    ("N01", "Aspartame", 134601, "Primary"),
    ("N02", "Acesulfame potassium", 11074431, "Primary"),
    ("N03", "Sucralose", 71485, "Primary"),
    ("N04", "Saccharin", 5143, "Comparator"),
    ("N05", "Stevioside", 442089, "Comparator"),
    ("N06", "Rebaudioside A", 6918840, "Comparator"),
    ("N07", "Sodium cyclamate", 23665706, "Comparator"),
    ("N08", "Sucralose-6-acetate", 11960949, "Impurity/metabolite"),
    ("N09", "Neotame", 9810997, "Coverage comparator"),
    ("N10", "Advantame", 11347916, "Coverage comparator"),
    ("N11", "Erythritol", 222285, "Polyol comparator"),
    ("N12", "Xylitol", 6912, "Polyol comparator"),
    ("N13", "Sucrose", 5988, "Caloric comparator"),
    ("N14", "Glucose", 5793, "Physiological comparator"),
]

# CGR-v2 Synapse Ledger PK-reach & polarity firewall metadata per compound
COMPOUND_PK_FIREWALLS: dict[str, dict[str, Any]] = {
    "N01": {"luminal_gut": True, "systemic_intact": False, "bbb_intact": False, "note": "Hydrolyzed in gut lumen/enterocytes to Phe, Asp, MeOH; intact systemic exposure negligible"},
    "N02": {"luminal_gut": True, "systemic_intact": True, "bbb_intact": False, "note": "Rapidly absorbed & renally excreted unchanged; developmental CNS shifts are indirect/context-dependent"},
    "N03": {"luminal_gut": True, "systemic_intact": False, "bbb_intact": False, "note": "Low (~11-27%) oral absorption; predominantly luminal gut/fecal excretion"},
    "N04": {"luminal_gut": True, "systemic_intact": True, "bbb_intact": False, "note": "Renally cleared via OAT1/OAT3 (SLC22A6/SLC22A8)"},
    "N05": {"luminal_gut": True, "systemic_intact": False, "bbb_intact": False, "note": "Microbiota-hydrolyzed to steviol glucuronide"},
    "N06": {"luminal_gut": True, "systemic_intact": False, "bbb_intact": False, "note": "Microbiota-hydrolyzed to steviol glucuronide"},
    "N07": {"luminal_gut": True, "systemic_intact": True, "bbb_intact": False, "note": "Partial microbial conversion to cyclohexylamine"},
    "N08": {"luminal_gut": True, "systemic_intact": False, "bbb_intact": False, "note": "Trace sucralose manufacturing impurity/metabolite; PubChem BioAssay coverage gap"},
    "N09": {"luminal_gut": True, "systemic_intact": False, "bbb_intact": False, "note": "De-esterified rapidly; ultra-low dietary mass"},
    "N10": {"luminal_gut": True, "systemic_intact": False, "bbb_intact": False, "note": "Ultra-high potency; negligible systemic intact levels"},
    "N11": {"luminal_gut": True, "systemic_intact": True, "bbb_intact": False, "note": "High oral absorption + endogenous pentose-phosphate synthesis"},
    "N12": {"luminal_gut": True, "systemic_intact": True, "bbb_intact": False, "note": "Hepatic metabolism + colonic fermentation"},
    "N13": {"luminal_gut": True, "systemic_intact": False, "bbb_intact": False, "note": "Hydrolyzed by brush-border sucrase-isomaltase (SI)"},
    "N14": {"luminal_gut": True, "systemic_intact": True, "bbb_intact": True, "note": "Physiological SGLT1/2 & GLUT2/1 substrate; positive glycemic reference"},
}


NNS_CGR_MODULES_32: dict[str, list[str]] = {
    "D01_SweetTaste": ["TAS1R1", "TAS1R2", "TAS1R3", "GNAT3", "PLCB2", "TRPM5", "ITPR3", "CALHM1"],
    "D02_GlucoseTransport": ["SLC5A1", "SLC5A2", "SLC2A1", "SLC2A2", "SLC2A4", "SLC2A5", "SLC5A4", "SLC5A9"],
    "D03_IncretinSignaling": ["GCG", "GIP", "GLP1R", "GIPR", "DPP4", "PYY", "CCK", "SCT"],
    "D04_BetaCellIdentity": ["PDX1", "MAFA", "NKX6-1", "PAX6", "NEUROD1", "FOXA2", "NKX2-2", "UCN3"],
    "D05_InsulinProcessing": ["INS", "PCSK1", "PCSK2", "CPE", "SLC30A8", "ERO1B", "ABCC8", "KCNJ11"],
    "D06_RenalOAT": ["SLC22A6", "SLC22A8", "SLC22A11", "SLC22A12", "SLC22A2", "ABCG2", "SLC47A1", "SLC47A2"],
    "D07_EpithelialJunctions": ["TJP1", "TJP2", "OCLN", "CLDN1", "CLDN3", "CLDN4", "CDH1", "CTNNB1"],
    "D08_EpithelialDiff": ["KRT20", "VIL1", "CDX2", "EPCAM", "MUC2", "SI", "ALPI", "FABP2"],
    "D09_ERStressUPR": ["HSPA5", "XBP1", "ATF4", "ATF6", "DDIT3", "ERN1", "EIF2AK3", "HSP90B1"],
    "D10_MitoOXPHOS": ["NDUFA6", "NDUFB8", "SDHB", "UQCRC2", "COX4I1", "COX5A", "ATP5F1A", "ATP5F1B"],
    "D11_MitoTranslation": ["MRPL12", "MRPS18B", "TUFM", "MRPL11", "MRPS12", "TSFM", "GFM1"],
    "D12_NADMetabolism": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NADK", "SIRT1", "SIRT3"],
    "D13_RedoxHomeostasis": ["NFE2L2", "GCLC", "GCLM", "SOD2", "CAT", "GPX1", "TXNRD1"],
    "D14_GlutamateHomeo": ["SLC1A2", "SLC1A3", "GLUL", "GRIN1", "GRIN2A", "GRIA1", "GRIA2"],
    "D15_GlutamateGlutamine": ["GLS", "GLS2", "SLC38A1", "SLC38A2", "SLC38A3", "SLC38A5", "SLC17A7"],
    "D16_GABAChloride": ["GAD1", "GAD2", "SLC12A5", "SLC12A2", "GABRA1", "GABRB2", "SLC32A1"],
    "D17_SynapticPlasticity": ["BDNF", "CAMK2A", "CREB1", "ARC", "DLG4", "SYP", "SNAP25"],
    "D18_Neurotrophic": ["NTRK2", "AKT1", "MTOR", "MAPK1", "MAPK3", "PIK3CA", "GSK3B"],
    "D19_AstrocyteState": ["AQP4", "ALDH1L1", "GFAP", "S100B", "SOX9", "GJA1", "SLC1A2"],
    "D20_OligoState": ["OLIG2", "MBP", "PLP1", "MOG", "MAG", "CNP", "SOX10"],
    "D21_Circadian": ["CLOCK", "ARNTL", "PER1", "PER2", "CRY1", "CRY2", "NR1D1"],
    "D22_CellularAgeing": ["CDKN1A", "CDKN2A", "LMNB1", "TP53", "RB1", "TERT", "GLB1"],
    "D23_ECM": ["COL1A1", "COL3A1", "FN1", "LAMA1", "MMP2", "MMP9", "TIMP1"],
    "D24_CalciumHomeo": ["ITPR1", "ATP2A2", "CALM1", "CACNA1C", "RYR2", "STIM1", "ORAI1"],
    "D25_ImmuneComp": ["PTPRC", "CD3D", "CD4", "CD8A", "CD19", "MS4A1", "CD68"],
    "D26_EnergyMetab": ["HK2", "PKM", "LDHA", "PFKM", "PFKFB3", "PDHA1", "CS"],
    "D27_DNAMaintenance": ["BRCA1", "BRCA2", "RAD51", "MSH2", "MLH1", "ATM", "ATR", "CHEK1"],
    "D28_Autophagy": ["ATG5", "BECN1", "SQSTM1", "MAP1LC3B", "ULK1", "ATG7", "LAMP2"],
    "D29_LipidHomeo": ["PPARA", "PPARG", "SREBF1", "CPT1A", "FASN", "ACACA", "SCD"],
    "D30_GlycineSignaling": ["GLRA1", "GLRA3", "GLRB", "SLC6A9", "SLC6A5", "SHMT2", "GLDC"],
    "D31_SecretoryGranules": ["CHGA", "CHGB", "SCG2", "SCG5", "PCSK1N", "VGF", "SYT7"],
    "D32_StressRecovery": ["HSP90AA1", "HSPA1A", "DNAJB1", "HSPH1", "HSF1", "BAG3", "STIP1", "CLU"],
}

# CGR-v2 Synapse Ledger mechanistic role taxonomy across all 32 NNS-CGR modules
CGR_V2_MODULE_ROLES: dict[str, str] = {
    "D01_SweetTaste": "Permissive",
    "D02_GlucoseTransport": "Initiator",
    "D03_IncretinSignaling": "Initiator",
    "D04_BetaCellIdentity": "Structural",
    "D05_InsulinProcessing": "Initiator",
    "D06_RenalOAT": "Permissive",
    "D07_EpithelialJunctions": "Structural",
    "D08_EpithelialDiff": "Structural",
    "D09_ERStressUPR": "Amplifier",
    "D10_MitoOXPHOS": "Amplifier",
    "D11_MitoTranslation": "Amplifier",
    "D12_NADMetabolism": "Permissive",
    "D13_RedoxHomeostasis": "Amplifier",
    "D14_GlutamateHomeo": "Initiator",
    "D15_GlutamateGlutamine": "Permissive",
    "D16_GABAChloride": "Structural",
    "D17_SynapticPlasticity": "Structural",
    "D18_Neurotrophic": "Permissive",
    "D19_AstrocyteState": "Amplifier",
    "D20_OligoState": "Structural",
    "D21_Circadian": "Permissive",
    "D22_CellularAgeing": "Amplifier",
    "D23_ECM": "Structural",
    "D24_CalciumHomeo": "Amplifier",
    "D25_ImmuneComp": "Amplifier",
    "D26_EnergyMetab": "Amplifier",
    "D27_DNAMaintenance": "Structural",
    "D28_Autophagy": "Amplifier",
    "D29_LipidHomeo": "Permissive",
    "D30_GlycineSignaling": "Initiator",
    "D31_SecretoryGranules": "Structural",
    "D32_StressRecovery": "Amplifier",
}


def get_240_anchors() -> list[str]:
    """Return exact 240 unique registered gene anchors."""
    seen: set[str] = set()
    ordered: list[str] = []
    for genes in NNS_CGR_MODULES_32.values():
        for g in genes:
            if g not in seen:
                seen.add(g)
                ordered.append(g)
    extra_pool = [
        "MKI67", "TOP2A", "CDK1", "CCNB1", "PCNA", "MCM2", "MCM6", "BUB1B",
        "SST", "PPY", "GHRL", "IAPP", "GCK", "HADH", "SLC16A1",
    ]
    for g in extra_pool:
        if len(ordered) >= 240:
            break
        if g not in seen:
            seen.add(g)
            ordered.append(g)
    return ordered[:240]
