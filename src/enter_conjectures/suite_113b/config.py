import os, tempfile
from pathlib import Path as _Path
#!/usr/bin/env python3
"""
Suite 113B-R1 v2.0.0 — Frozen Governance, CGR-PUBLIC24 Modules, 20 Hypotheses (H81-H100),
24 Falsification Audits (F01-F24), and Strict RFC 8259 Lifted-Aware JSON Serializer.
"""
from __future__ import annotations
import os, json, math, hashlib, subprocess
from datetime import datetime, timezone
from typing import Any
import numpy as np

UA = 'Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)'
BASE_DIR = os.environ.get('EC2026_113B_WORK', str(_Path(tempfile.gettempdir()) / 'ec2026_113b'))
DATA_DIR = f'{BASE_DIR}/data'
RESULTS_DIR = f'{BASE_DIR}/results'
FIGURES_DIR = f'{RESULTS_DIR}/figures'
ENTER_CONJECTURES_REPO = os.environ.get('EC2026_REPO_ROOT', str(_Path(__file__).resolve().parents[3]))
ENTER_GENOMICS_REPO = os.environ.get('ENTER_GENOMICS_ROOT', str(_Path(tempfile.gettempdir()) / 'enter-genomics'))


def git_head_sha(repo_path: str) -> str:
    try:
        return subprocess.check_output(['git', '-C', repo_path, 'rev-parse', 'HEAD'], text=True).strip()
    except Exception:
        return 'UNAVAILABLE'


GOVERNANCE_HEADER = {
    'SUITE_ID': '113B',
    'REVISION': '113B-R1',
    'VERSION': '2.0.0',
    'GOVERNANCE': 'ENTER-SIS 4.4',
    'PUBLIC_DATA_ONLY': True,
    'CONTROLLED_ACCESS_DATA': False,
    'ACCOUNT_REQUIRED_DATA': False,
    'SYNTHETIC_BIOLOGICAL_OBSERVATIONS': False,
    'MISSING_AS_ZERO': False,
    'BAR_INCREMENT': 0,
    'DONOR_LEVEL_INFERENCE': True,
    'SAMPLE_OVERLAP_AUDIT': True,
    'CELL_COMPOSITION_AUDIT': True,
    'DRIVER_REMOVAL_AUDIT': True,
    'MULTIPLE_TESTING_CORRECTION': True,
    'PRESPECIFIED_HYPOTHESES': 20,
    'RANDOM_SEED': 11302,
    'PERMUTATION_NULLS': 1000,
    'MATCHED_NEGATIVE_CONTROL_PANELS': 500,
    'FDR_THRESHOLD': 0.05,
    'STRICT_RFC8259_JSON': True,
    'ZERO_BARE_ASSERT': True,
    'DUAL_MODE_PYTEST': True,
    'ALLOW_CLINICAL_EFFICACY_INFERENCE_FROM_OMICS': False,
    'ALLOW_SYNTHETIC_DRUG_COMBINATIONS': False,
    'ALLOW_FAERS_CAUSAL_INFERENCE': False,
    'ALLOW_UNLINKED_PATIENT_LEVEL_INFERENCE': False,
}

# Load frozen CGR-PUBLIC24 directly from cheungngo/enter-conjectures
def load_cgr_public24() -> tuple[dict[str, list[str]], dict[str, str], dict]:
    p_mod = os.path.join(ENTER_CONJECTURES_REPO, 'configs', '110F', 'CGR_PUBLIC24_frozen.json')
    p_ex = os.path.join(ENTER_CONJECTURES_REPO, 'configs', '110F', 'CGR_EXACT_status.json')
    raw = json.load(open(p_mod, encoding='utf-8'))
    ex = json.load(open(p_ex, encoding='utf-8'))
    mods, names = {}, {}
    for k, v in raw['modules'].items():
        if isinstance(v, dict):
            mods[k] = [g.upper() for g in v.get('genes', [])]
            names[k] = v.get('name', k)
        else:
            mods[k] = [g.upper() for g in v]
            names[k] = k
    return mods, names, ex


CGR_PUBLIC24, CGR_PUBLIC24_NAMES, CGR_EXACT_STATUS = load_cgr_public24()

# Prespecified primary CGR focal anchors (explicitly defined for 113BvA-113BvD)
CGR_PRIMARY_ANCHORS = {
    'CGR01_NMDA_AMPA_LTP': ['GRIN1', 'GRIN2A', 'GRIN2B', 'GRIA1', 'GRIA2', 'GRIA3', 'DLG4', 'SHANK3', 'HOMER1', 'CAMK2A', 'CAMK2B', 'SYNGAP1'],
    'CGR02_DARPP32_STRIATAL': ['PPP1R1B', 'DRD1', 'DRD2', 'ADORA2A', 'PDE10A', 'RGS9', 'GNAL', 'ADCY5', 'PRKACA', 'FOSB', 'MAPK3', 'CREB1'],
    'CGR03_BDNF_TRKB_CREB': ['BDNF', 'NTRK2', 'CREB1', 'ARC', 'EGR1', 'FOS', 'NPAS4', 'NPTX2', 'VGF', 'HOMER1', 'GRIA1', 'CAMK2A'],
    'CGR04_ASTRO_GLUTAMATE': ['SLC1A2', 'SLC1A3', 'GLUL', 'SLC38A3', 'SLC38A5', 'GLS', 'GLUD1', 'SLC7A11', 'SLC3A2', 'GCLC', 'GCLM', 'GSS', 'GSR', 'NFE2L2', 'KEAP1'],
    'CGR09_SIGMA1_ER_MITO': ['SIGMAR1', 'HSPA5', 'ITPR3', 'VDAC1', 'MFN2', 'VAPB', 'RMDN3', 'TMCO1', 'STIM1', 'ORAI1', 'ATP2A2', 'NAMPT', 'SIRT3', 'PPARGC1A'],
}

STUDIES_13 = [
    {'id': '113Bv0', 'track': 'Stage 0', 'title': 'Governance, Pinned Commit Registry, CGR-PUBLIC24 Freeze & Sample-Overlap Audit'},
    {'id': '113BvA', 'track': 'Track I', 'title': 'PD Prefrontal Cortical (BA9) CGR Transcriptome-Proteome Concordance (GSE68719, GSE20168)'},
    {'id': '113BvB', 'track': 'Track I', 'title': 'Nigrostriatal CGR Coupling (GSE20291/20292/20168) & Direct L-DOPA Dyskinesia Audit (GSE55096/GSE88726)'},
    {'id': '113BvC', 'track': 'Track I', 'title': 'Human Dopaminergic Subtype Vulnerability & Resilience Atlas (GSE243639 & GSE178265 Gate)'},
    {'id': '113BvD', 'track': 'Track I', 'title': 'Astrocytic Glutamate Clearance, Redox & Neuron-Glia Resilience in Human SNpc (GSE243639)'},
    {'id': '113BvE', 'track': 'Track II', 'title': 'LINCS L1000 CGR Perturbational Coverage & Reversal Benchmark (GSE92742/GSE70138)'},
    {'id': '113BvF', 'track': 'Track II', 'title': 'ChEMBL v3 & Open Targets v4 CGR-PD Pharmacological Evidence Matrix (P1-P5)'},
    {'id': '113BvG', 'track': 'Track III', 'title': 'FAERS/AEMS True Primary Suspect Inflation & Interaction Audit (10-Drug Panel)'},
    {'id': '113BvH', 'track': 'Track III', 'title': 'Public Pharmacogenetic (CPIC API) & Metabolic Drug-Interaction Evidence Ledger'},
    {'id': '113BvI', 'track': 'Track III', 'title': 'PD Dementia Genetics (D27 Real 2022: APOE/LRP1B/GBA1) & CGR Enrichment vs 500 Nulls'},
    {'id': '113BvJ', 'track': 'Track IV', 'title': 'Whole-Blood 450K EWAS & SLC7A11 (cg06690548) Leukocyte-Confounding Audit (GSE35069 & Stage-2 Gate)'},
    {'id': '113BvK', 'track': 'Track IV', 'title': 'Cross-Disorder Psychiatric (GSE53987 MDD/BD/SCZ) & ClinicalTrials.gov v2 PD Endpoint Bridge'},
    {'id': '113BvL', 'track': 'Track IV', 'title': '24-Audit Falsification, 20-Hypothesis Ledger (H81-H100), 6,912-Slot Atlas & Dual-Schema Manifest'},
]

HYPOTHESES_20 = [
    ('113B-H81', '113BvA', 'CGR01 expression is lower in PD BA9 across eligible cortical cohorts (GSE68719, GSE20168).'),
    ('113B-H82', '113BvA', 'CGR03 changes persist after available PMI/age/RIN and cell-composition adjustment.'),
    ('113B-H83', '113BvA', 'CGR-associated RNA and protein changes show greater concordance than matched controls in GSE68719.'),
    ('113B-H84', '113BvB', 'DARPP-32-associated expression shows a PD-by-region interaction across BA9, putamen, and SNpc.'),
    ('113B-H85', '113BvB', 'LID-associated striatal signatures differ from levodopa exposure alone in animal models.'),
    ('113B-H86', '113BvB', 'Disease/LID-associated changes differ between direct (D1) and indirect (D2) pathway striatal neurons.'),
    ('113B-H87', '113BvC', 'Vulnerable dopaminergic subtypes show distinct CGR-associated expression changes in human SNpc.'),
    ('113B-H88', '113BvC', 'Subtype-associated CGR effects survive removal of subtype-defining marker genes.'),
    ('113B-H89', '113BvD', 'Astrocytic SLC1A2 differs between PD and controls at donor level in human SNpc snRNA-seq.'),
    ('113B-H90', '113BvD', 'Glutamate-homeostasis changes persist after separating astrocyte abundance and within-cell expression.'),
    ('113B-H91', '113BvE', 'At least one measured candidate perturbation shows reproducible negative connectivity with a PD signature beyond matched nulls.'),
    ('113B-H92', '113BvE', 'Observed perturbation concordance is robust to dominant-gene removal and cellular context.'),
    ('113B-H93', '113BvF', 'Direct pharmacological evidence (P1/P2) covers more prespecified CGR targets than matched comparison panels.'),
    ('113B-H94', '113BvG', 'Document-level drug matching and element-wise primary-suspect matching produce materially different FAERS report counts.'),
    ('113B-H95', '113BvG', 'Prespecified drug-event reporting associations remain detectable under alternative defensible case definitions.'),
    ('113B-H96', '113BvH', 'Proposed CGR pharmacogenetic relationships have unequal CPIC guideline and FDA label support.'),
    ('113B-H97', '113BvI', 'PD dementia GWAS signals (D27) show enrichment in prespecified CGR-linked loci beyond 500 matched genomic controls.'),
    ('113B-H98', '113BvJ', 'cg06690548 (SLC7A11) exhibits PD-associated hypermethylation after leukocyte adjustment.'),
    ('113B-H99', '113BvK', 'PD cortical CGR-associated changes show measurable overlap with psychiatric comparator signatures (GSE53987) beyond matched nulls.'),
    ('113B-H100', '113BvL', 'At least one prespecified CGR molecular association survives independent replication, composition adjustment, driver removal, and matched-null testing.'),
]


def utc_now() -> str:
    return datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(65536), b''):
            h.update(chunk)
    return h.hexdigest()


def sanitize_json(obj: Any) -> Any:
    if obj is None:
        return None
    if obj.__class__.__name__ == 'Lifted':
        is_m = obj.is_missing() if callable(getattr(obj, 'is_missing', None)) else bool(getattr(obj, 'is_missing', False))
        return None if is_m else sanitize_json(obj.unwrap())
    if isinstance(obj, (bool, np.bool_)):
        return bool(obj)
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        v = float(obj)
        return None if (math.isnan(v) or math.isinf(v)) else v
    if isinstance(obj, str):
        return obj
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, set)):
        return [sanitize_json(x) for x in obj]
    if isinstance(obj, np.ndarray):
        return sanitize_json(obj.tolist())
    return str(obj)


def save_study_json(study_id: str, payload: dict[str, Any]) -> str:
    out_dir = os.path.join(RESULTS_DIR, study_id)
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, f'{study_id}_results.json')
    full = {'governance': GOVERNANCE_HEADER, **payload}
    with open(out_path, 'w', encoding='utf-8') as f:
        json.dump(sanitize_json(full), f, indent=2, allow_nan=False, ensure_ascii=False)
    return out_path
