#!/usr/bin/env python3
"""
Core Data Loaders, 11-Package cheungngo/enter-genomics Wiring, 30-Hypothesis Preregistration,
and Strict RFC-8259 Serialization for Programme EC-2026 Wave-3 Suite rDrugN_W3 (rDrugN029-rDrugN040).

Invariants enforced:
- PUBLIC_DATA_ONLY = True
- CONTROLLED_ACCESS_DATA = False
- SYNTHETIC_BIOLOGICAL_OBSERVATIONS = False
- MISSING_AS_ZERO = False
- BAR_INCREMENT = 0
- Zero silent missing-to-zero coercions; runtime invariants checked via explicit exceptions (python -O safe).
"""
from __future__ import annotations

import dataclasses
import enum
import gzip
import hashlib
import json
import math
import os
import re
import sys
import tempfile
import zipfile
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple

import numpy as np
import pandas as pd
from scipy import stats
from scipy.io import mmread


def resolve_w3_paths() -> Dict[str, Path]:
    tmp_root = Path(tempfile.gettempdir())
    cwd = Path.cwd()
    pkg_work = Path(__file__).resolve().parents[3]
    for cand in (cwd / "enter-genomics", cwd.parent / "enter-genomics", pkg_work / "enter-genomics"):
        if cand.exists():
            eg_default = cand
            break
    else:
        eg_default = pkg_work / "enter-genomics"

    ec_default = tmp_root / "enter-conjectures"
    w2_cache = tmp_root / "rdrugn2_cache"
    w3_cache = tmp_root / "rdrugn3_cache"
    out_default = cwd if cwd.name == "rDrugN_W3_Results" else (
        cwd / "rDrugN_W3_Results" if (cwd / "rDrugN_W3_Results").exists() else pkg_work / "rDrugN_W3_Results"
    )
    for dl_cand in (pkg_work.parent / "downloads", cwd.parent / "downloads", cwd / "downloads"):
        if dl_cand.exists():
            dl_default = dl_cand
            break
    else:
        dl_default = pkg_work.parent / "downloads"

    r1_default = tmp_root / "rDrugN_R1" / "rDrugN_R1_Results"
    r2_default = pkg_work / "rDrugN_R2_Results"
    return {
        "eg_root": Path(os.environ.get("ENTER_GENOMICS_ROOT", str(eg_default))),
        "ec_root": Path(os.environ.get("ENTER_CONJECTURES_ROOT", str(ec_default))),
        "w2_cache": Path(os.environ.get("RDRUGN2_CACHE_DIR", str(w2_cache))),
        "w3_cache": Path(os.environ.get("RDRUGN3_CACHE_DIR", str(w3_cache))),
        "out_dir": Path(os.environ.get("RDRUGN3_OUT_DIR", str(out_default))),
        "dl_dir": Path(os.environ.get("RDRUGN3_REF_DIR", str(dl_default))),
        "r1_dir": Path(os.environ.get("RDRUGN1_DIR", str(r1_default))),
        "r2_dir": Path(os.environ.get("RDRUGN2_DIR", str(r2_default))),
    }


def wire_all_11_enter_genomics(eg_root: Optional[Path] = None) -> Dict[str, Any]:
    root = eg_root if eg_root is not None else resolve_w3_paths()["eg_root"]
    if not root.exists():
        raise FileNotFoundError(f"enter-genomics root not found at {root}")
    root_src = root / "src"
    if root_src.exists() and str(root_src) not in sys.path:
        sys.path.insert(0, str(root_src))
    pkgs_dir = root / "packages"
    if pkgs_dir.exists():
        for pkg in sorted(pkgs_dir.iterdir()):
            target = (pkg / "src") if (pkg / "src").exists() else pkg
            if str(target) not in sys.path:
                sys.path.insert(0, str(target))

    import enter_core
    import cgr_enter
    import cgr_enter.empirical_geometry
    import cgr_enter.empirical_perturbation
    import cgr_enter.governance
    import enter_cell
    import enter_spatial
    import enter_coloc
    import enter_coloc.api_v3
    import enter_coloc.pipeline
    import enter_mr
    import enter_mr.classical
    import enter_mr.contracts
    import enter_mr.identification
    import enter_mr.instruments
    import enter_twas
    import enter_ldsc
    import enter_magma
    import enter_fmap
    import enter_prs
    import enter_genomics.contracts.shield.prediction

    loaded = {
        "enter_core": enter_core,
        "cgr_enter": cgr_enter,
        "enter_cell": enter_cell,
        "enter_spatial": enter_spatial,
        "enter_coloc": enter_coloc,
        "enter_mr": enter_mr,
        "enter_twas": enter_twas,
        "enter_ldsc": enter_ldsc,
        "enter_magma": enter_magma,
        "enter_fmap": enter_fmap,
        "enter_prs": enter_prs,
    }
    for pname, pmod in loaded.items():
        bi = getattr(pmod, "BAR_INCREMENT", None)
        if bi != 0:
            raise RuntimeError(f"ENTER-SIS BAR_INCREMENT invariant violated in {pname}: {bi}")
    return loaded


def scrub_container_paths(s: str) -> str:
    """Scrub raw container paths per DRIFT-95..103."""
    out = re.sub(r"/" + r"working_dir/[^/\s\"']+/[^\s\"']*", "workspace://rdrugn_w3_artifact", s)
    out = re.sub(r"/" + r"tmp/[^\s\"']+", "cache://rdrugn_w3_staged", out)
    return out


def unwrap_strict(x: Any) -> Any:
    """Unwrap enter-genomics Lifted/PValue/Result/Enum/numpy types without silent missing->zero coercion."""
    if x is None:
        return None
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    if isinstance(x, (int, np.integer)):
        return int(x)
    if isinstance(x, (float, np.floating)):
        fv = float(x)
        if not math.isfinite(fv):
            return None
        return fv
    if isinstance(x, str):
        return scrub_container_paths(x)
    if isinstance(x, enum.Enum):
        return unwrap_strict(x.value)
    tname = type(x).__name__
    if tname == "PValue" and hasattr(x, "p"):
        return unwrap_strict(x.p)
    if hasattr(x, "is_missing") and getattr(x, "is_missing") is True:
        reason = getattr(x, "reason", None)
        if reason is None:
            reason = getattr(x, "reasons", None)
        r_txt = str(unwrap_strict(reason)) if reason is not None else "MISSING"
        return f"bot_MISS[{r_txt}]"
    if hasattr(x, "_value"):
        return unwrap_strict(getattr(x, "_value"))
    if tname in {"Lifted", "ColocLifted", "LiftedValue", "Ok"} and hasattr(x, "value"):
        return unwrap_strict(getattr(x, "value"))
    if tname == "MissingSentinel":
        reason = getattr(x, "reason", None)
        return f"bot_MISS[{unwrap_strict(reason) if reason is not None else 'NOT_EVALUATED'}]"
    if dataclasses.is_dataclass(x) and not isinstance(x, type):
        return {f.name: unwrap_strict(getattr(x, f.name)) for f in dataclasses.fields(x)}
    if isinstance(x, Mapping):
        return {str(k): unwrap_strict(v) for k, v in x.items()}
    if isinstance(x, (list, tuple, set, frozenset)):
        return [unwrap_strict(v) for v in x]
    if isinstance(x, np.ndarray):
        return [unwrap_strict(v) for v in x.tolist()]
    return scrub_container_paths(str(x))


def save_strict_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    cleaned = unwrap_strict(payload)
    serialized = json.dumps(cleaned, indent=2, allow_nan=False)
    path.write_text(serialized + "\n", encoding="utf-8")


def save_clean_csv(path: Path, df: pd.DataFrame) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    out = df.copy()
    for col in out.columns:
        if out[col].dtype == object:
            out[col] = out[col].map(lambda v: unwrap_strict(v) if v is not None else "")
        elif pd.api.types.is_float_dtype(out[col]):
            out[col] = out[col].replace([np.inf, -np.inf], np.nan)
    out.to_csv(path, index=False)


def bh_adjust(pvals: Sequence[float], eg: Dict[str, Any]) -> List[float]:
    ec = eg["enter_core"]
    clean = [min(max(float(p) if (p is not None and math.isfinite(float(p))) else 1.0, 1e-300), 1.0) for p in pvals]
    if not clean:
        return []
    p_objs = [ec.PValue.from_p(p) for p in clean]
    adj = ec.adjust_pvalues(p_objs, method=ec.AdjustMethod.BH, alpha=0.05)
    return [float(pv.p) for pv in adj.value.adjusted]


def acat_combine(pvals: Sequence[float], eg: Dict[str, Any]) -> Tuple[float, str]:
    emagma = eg["enter_magma"]
    clean = [min(max(float(p), 1e-300), 0.9999) for p in pvals if p is not None and math.isfinite(float(p)) and float(p) > 0.0]
    if not clean:
        return 1.0, "EMPTY_PVAL_SET"
    val_lifted, wit = emagma.acat_array_with_witness(clean)
    val = unwrap_strict(val_lifted)
    p_out = float(val) if isinstance(val, (int, float)) else 1.0
    return p_out, str(wit.output_digest)


def partial_pearson(x: np.ndarray, y: np.ndarray, covars: Optional[np.ndarray] = None) -> Tuple[float, float, int]:
    mask = np.isfinite(x) & np.isfinite(y)
    if covars is not None:
        if covars.ndim == 1:
            covars = covars[:, None]
        mask = mask & np.all(np.isfinite(covars), axis=1)
    xv = x[mask].astype(np.float64)
    yv = y[mask].astype(np.float64)
    n = int(len(xv))
    if n < 6 or float(np.std(xv)) < 1e-9 or float(np.std(yv)) < 1e-9:
        return float("nan"), 1.0, n
    k_cov = 0
    if covars is not None and covars.shape[1] > 0:
        C = np.column_stack([np.ones(n), covars[mask].astype(np.float64)])
        bx, _, _, _ = np.linalg.lstsq(C, xv, rcond=None)
        by, _, _, _ = np.linalg.lstsq(C, yv, rcond=None)
        xv = xv - C @ bx
        yv = yv - C @ by
        k_cov = int(covars.shape[1])
    dof = n - 2 - k_cov
    if dof <= 2 or float(np.std(xv)) < 1e-9 or float(np.std(yv)) < 1e-9:
        return float("nan"), 1.0, n
    r = float(np.corrcoef(xv, yv)[0, 1])
    r = max(min(r, 0.999999), -0.999999)
    t_val = r * math.sqrt(dof / max(1.0 - r * r, 1e-12))
    pval = float(2.0 * stats.t.sf(abs(t_val), df=dof))
    return r, pval, n


def module_zscore(expr_df: pd.DataFrame, genes: Iterable[str]) -> Tuple[np.ndarray, List[str]]:
    present = [g for g in genes if g in expr_df.index]
    if not present:
        return np.full(expr_df.shape[1], np.nan, dtype=np.float64), []
    sub = expr_df.loc[present].values.astype(np.float64)
    mu = np.nanmean(sub, axis=1, keepdims=True)
    sd = np.nanstd(sub, axis=1, keepdims=True)
    sd_safe = np.where(sd > 1e-8, sd, np.nan)
    z = (sub - mu) / sd_safe
    return np.nanmean(z, axis=0), present


# ---------------------------------------------------------------------------
# 30 Preregistered Directional Hypotheses (REV001E Calibrated Two-Sided Audit)
# ---------------------------------------------------------------------------
PREREGISTERED_30_HYPOTHESES: List[Dict[str, Any]] = [
    {"hyp_id": "HYP-RDN-W3-01", "study_id": "rDrugN029", "statement": "Bryois 2022 8-cell-type brain cis-eQTLs exhibit destructive cross-lineage sign cancellation (cancellation index >= 0.25) at >= 3 target neuroimmune/purinergic/lysosomal genes."},
    {"hyp_id": "HYP-RDN-W3-02", "study_id": "rDrugN029", "statement": "4p15.32 CD38 x IPDGC Parkinson's Disease colocalization (PP.H4 >= 0.80) localizes specifically to non-neuronal glia (Astrocytes) rather than excitatory neurons, while surviving the HYP-EC-0009 ΔPP.H4 <= 0.35 prior-sensitivity gate."},
    {"hyp_id": "HYP-RDN-W3-03", "study_id": "rDrugN029", "statement": "Cell-type-resolved brain cis-eQTLs rescue constitutive ADORA1 or ADORA2A colocalization with Major Depression to PP.H4 >= 0.80 (expected FALSIFIED if DN-04 adenosine surges are strictly state-evoked)."},
    {"hyp_id": "HYP-RDN-W3-04", "study_id": "rDrugN030", "statement": "Across AMPA flip/flop (GRIA1-4/CACNG2/8), Neurexin SS4 (NRXN1-3), NT5E, and neurodegeneration splice benchmarks (UNC13A/MAPT/BIN1), >= 2 locus-trait pairs achieve STRICT_SQTL_DOMINANCE or strong sQTL instrument dominance (ΔPP.H4 >= +0.25, F > 25)."},
    {"hyp_id": "HYP-RDN-W3-05", "study_id": "rDrugN030", "statement": "Constitutive cortical GRIA1-4 LeafCutter flip/flop cis-sQTLs alone reach PP.H4 >= 0.80 with broad case-control MDD (expected FALSIFIED if AMPA flip/flop PAM gating acts post-transcriptionally or within specific subtypes)."},
    {"hyp_id": "HYP-RDN-W3-06", "study_id": "rDrugN030", "statement": "Human lumbar spinal cord ALS single-nucleus pseudobulk (GSE330130, 121,881 nuclei) confirms motor-neuron/excitatory cryptic-splicing target STMN2/UNC13A perturbation concordant with spinal/cortical splice vulnerability."},
    {"hyp_id": "HYP-RDN-W3-07", "study_id": "rDrugN031", "statement": "CGR-Lite (k=3: DXM + CYP2D6i + Piracetam) retains >= 85% 4-disorder / 93% 24-set Synapse Ledger backbone coverage while intact Citicoline (GSE299277) positively enriches >= 10 glutamatergic/phospholipid modules in human iPSC cortical neurons."},
    {"hyp_id": "HYP-RDN-W3-08", "study_id": "rDrugN031", "statement": "In Kwan Lab time-resolved snRNA-seq (Zenodo 19666128), L5 ET pyramidal neurons exhibit stronger acute (2h-4h) psilocybin-ketamine transcriptional concordance on Synapse Ledger modules than non-neuronal glia."},
    {"hyp_id": "HYP-RDN-W3-09", "study_id": "rDrugN031", "statement": "Non-hallucinogenic oral CGR-Lite / Citicoline signatures strongly co-activate the GSE285605 X02 sensory-light/glucocorticoid IEG artifact axis (|r| >= 0.30; expected FALSIFIED and confirmed equivalent-to-null via TOST |r| < 0.15)."},
    {"hyp_id": "HYP-RDN-W3-10", "study_id": "rDrugN032", "statement": "In SEA-AD multi-region snRNA-seq (102EvA_v3), GABAergic interneurons (Lamp5/Pvalb/Sst) exhibit significant Braak-progressive downregulation across Kennedy phospholipid / synaptogenic / OXPHOS modules."},
    {"hyp_id": "HYP-RDN-W3-11", "study_id": "rDrugN032", "statement": "In live human dlPFC 10x Visium (Br2719, 4,986 spots), GABRA5 and chloride extruder SLC12A5 (KCC2) exhibit positive 1-hop bivariate Moran's I spatial coupling exceeding layer-restricted permutation nulls, defining a low-KCC2 chloride-backfire hazard zone."},
    {"hyp_id": "HYP-RDN-W3-12", "study_id": "rDrugN032", "statement": "Apparent 2D Visium spot-level uncoupling between Astro_Glutamate_Cycle and Microglia/Redox in AD MTG (GSE220442/GSE226663) persists uniformly at p < 0.001 after 50-um SEA-AD MERFISH toroidal-shift covariate adjustment (expected FALSIFIED / attenuated to niche geometry per 102EvB_v9)."},
    {"hyp_id": "HYP-RDN-W3-13", "study_id": "rDrugN033", "statement": "Across postmortem human brain cohorts (GSE68719 PD, GSE80655 Psych, GSE5281 AD), adaptive ERAD anchor TXNDC16 tracks mitochondrial OXPHOS significantly more strongly than paralog FOXRED2 after neuronal/glial adjustment (Steiger p < 0.05)."},
    {"hyp_id": "HYP-RDN-W3-14", "study_id": "rDrugN033", "statement": "In GTEx v10 (54 human tissues), >= 6 of 8 canonical kynurenine pathway enzymes (IDO1, IDO2, TDO2, KMO, KYNU, HAAO, QPRT, KYAT1) exhibit >= 5x peripheral (Liver/Whole Blood/Spleen) over CNS (Frontal Cortex BA9/Substantia Nigra) median TPM dominance (BRIDGE-006 firewall)."},
    {"hyp_id": "HYP-RDN-W3-15", "study_id": "rDrugN033", "statement": "Canonical kynurenine enzymes (IDO1/TDO2/KMO) dominate adaptive ERAD/autophagy (TXNDC16/VCP/TFEB) in predicting human cortical OXPHOS integrity (expected FALSIFIED by Steiger test)."},
    {"hyp_id": "HYP-RDN-W3-16", "study_id": "rDrugN034", "statement": "Human TH+ Substantia Nigra dopaminergic neurons express high levels of GLP1R (> 10% positive nuclei in GSE184950; expected FALSIFIED at < 0.05%, confirming the rDrugN017 nigral paradox)."},
    {"hyp_id": "HYP-RDN-W3-17", "study_id": "rDrugN034", "statement": "In GTEx v10 & neuroimmune snRNA/lesion cohorts (GSE174367, GSE138614), GLP1R is enriched in Brain Hypothalamus relative to Substantia Nigra while neurovascular/myeloid checkpoint triad IL7R-PDCD1-CD40 localizes to endothelial/immune compartments."},
    {"hyp_id": "HYP-RDN-W3-18", "study_id": "rDrugN034", "statement": "Constitutive OneK1K CD4_TEM or GTEx Hypothalamus GLP1R cis-eQTLs colocalize at PP.H4 >= 0.80 with IPDGC Parkinson's Disease (expected FALSIFIED if GLP-1RA neuroprotection operates via systemic cardiometabolic/neurovascular pathways rather than a shared PD cis-eQTL)."},
    {"hyp_id": "HYP-RDN-W3-19", "study_id": "rDrugN035", "statement": "Cross-tissue brain cis-TWAS Z-statistics across the 32 (24 CGR-v2 + 8 rDrugN_R2) modules exhibit inter-tissue correlation inflation (mean off-diagonal r > 0.25) requiring Mahalanobis/correlated-Stouffer covariance correction (Z_c)."},
    {"hyp_id": "HYP-RDN-W3-20", "study_id": "rDrugN035", "statement": "Across 9 psychiatric & pain GWAS traits, the 9 x 32 disorder-by-module Z_c matrix spans >= 2 orthogonal Gavish-Donoho effective dimensions separating rapid-synaptogenic affective/compulsive profiles from chronic pain / neurodegenerative axes."},
    {"hyp_id": "HYP-RDN-W3-21", "study_id": "rDrugN035", "statement": "Broad unstratified case-control MDD shows uniform positive Z_c > +2.0 across every single one of the 24 CGR-v2 Synapse Ledger sets simultaneously (expected FALSIFIED due to antagonistic symptom/biotype cancellation)."},
    {"hyp_id": "HYP-RDN-W3-22", "study_id": "rDrugN036", "statement": "enter_ldsc.classify_chrx_domain identifies HTR2C, NLGN3, NLGN4X, MAOA, MAOB, GPC3, and KDM6A on chrX non-PAR, requiring dosage-aware quarantine from autosomal diploid LDSC."},
    {"hyp_id": "HYP-RDN-W3-23", "study_id": "rDrugN036", "statement": "Female XCI escapee elevation across human PFC lineages drives a large within-female OXPHOS shift (|r| >= 0.25; expected FALSIFIED and confirmed TOST-equivalent to null per rDrugN010 & CONN05BvC)."},
    {"hyp_id": "HYP-RDN-W3-24", "study_id": "rDrugN036", "statement": "In the 1,734-sample 2-cohort FEP blood DNAm meta-analysis (GSE152026 + GSE152027, 102CvG), non-MHC Kennedy phospholipid / glutamate loci (CHKB-CPT1B, SLC44A4, GLUL, PRKAG3) survive BH-FDR < 0.05 with concordant cross-cohort effect signs."},
    {"hyp_id": "HYP-RDN-W3-25", "study_id": "rDrugN037", "statement": "After mandatory Zenin 2019 Cox log-HR polarity inversion (-1.0), human longevity/healthspan/PD genetic signals (mvAge, Zenin Healthspan, Timmers Lifespan, IPDGC PD) significantly enrich the Tri-Axis NAD+ / Polyamine-eIF5A / SOCE pathway (enter_magma ACAT p < 0.01)."},
    {"hyp_id": "HYP-RDN-W3-26", "study_id": "rDrugN037", "statement": "Oral NMN supplementation in the human skeletal muscle RCT (GSE157988) uniformly upregulates every NAD+ salvage enzyme (NAMPT, NMNAT1, NMNAT2, NMNAT3, SIRT1) at FDR < 0.05 in bulk skeletal muscle (expected FALSIFIED under TISSUE_QUARANTINE)."},
    {"hyp_id": "HYP-RDN-W3-27", "study_id": "rDrugN038", "statement": "Intersecting 5-ancestry 1000G Phase 3 LD blocks (EUR, EAS, AFR, AMR, SAS; r^2 >= 0.50) shrinks credible-set proxy counts by >= 40% on average across multi-SNP EUR blocks of the 24 serotonergic & CGR-Lite pharmacogenes."},
    {"hyp_id": "HYP-RDN-W3-28", "study_id": "rDrugN038", "statement": "Across all 9 experimental RCSB PDB cryo-EM/X-ray structures (6WGT, 7WC5, 7WC6, 8UWL, 9AS8, 9LL8, 7EU7, 3LSF, 5HK1), 3D orthosteric/allosteric ligand heavy-atom contacts (< 5.0 A) map to evolutionarily missense-constrained receptors (gnomAD missense o/e < 1.0) while HTR2A position 242 diverges between human Ser242 and rodent Ala242."},
    {"hyp_id": "HYP-RDN-W3-29", "study_id": "rDrugN039", "statement": "Element-wise Python patient.drug[] True-PS filtering in live OpenFDA FAERS exposes >= 3.0x naive document-level bystander inflation for co-medicated supplements/senolytics (Quercetin/Fisetin/Nicotinamide) and separates Auvelity (0 QTc True-PS signal, elevated SSRI serotonin-syndrome DDI) from quinidine/hERG-liable comparators."},
    {"hyp_id": "HYP-RDN-W3-30", "study_id": "rDrugN039", "statement": "Premarket neuroplastogens and analgesics (2-Br-LSD, IHCH-7086, NLX-101, Tabernanthalog, Clausenamide, SRP-001) exhibit >= 100 post-marketing OpenFDA FAERS reports each (expected FALSIFIED and strictly locked as bot_MISS[PREMARKET_NO_FAERS] under INV-001)."},
]


class Wave3DataStore:
    """Unified read-only loader spanning Wave-1, Wave-2, Wave-3 live caches, Google Drive references, and enter-conjectures."""

    def __init__(self, paths: Optional[Dict[str, Path]] = None):
        self.paths = paths if paths is not None else resolve_w3_paths()
        self.w2 = self.paths["w2_cache"]
        self.w3 = self.paths["w3_cache"]
        self.dl = self.paths["dl_dir"]
        self.r1 = self.paths["r1_dir"]
        self.r2 = self.paths["r2_dir"]
        self.ec = self.paths["ec_root"]
        self._coords: Optional[Dict[str, Any]] = None
        self._eqtl_all: Optional[pd.DataFrame] = None
        self._gwas_all: Optional[pd.DataFrame] = None
        self._panukbb: Optional[pd.DataFrame] = None
        self._bryois: Optional[pd.DataFrame] = None
        self._synapse_ledger: Optional[Dict[str, Any]] = None
        self._gtex_v10: Optional[pd.DataFrame] = None
        self._gpl_maps: Dict[str, Dict[str, str]] = {}

    def coords(self) -> Dict[str, Any]:
        if self._coords is None:
            p3 = self.w3 / "meta" / "w3_ensembl_coords.json"
            p2 = self.w2 / "meta" / "ensembl_gene_coords.json"
            self._coords = json.loads((p3 if p3.exists() else p2).read_text(encoding="utf-8"))
            if "panels" not in self._coords and p2.exists():
                self._coords["panels"] = json.loads(p2.read_text(encoding="utf-8")).get("panels", {})
        return self._coords

    def synapse_ledger(self) -> Dict[str, Any]:
        if self._synapse_ledger is None:
            p = self.ec / "configs" / "011E" / "cgr_v2_synapse_ledger.json"
            self._synapse_ledger = json.loads(p.read_text(encoding="utf-8"))
        return self._synapse_ledger

    def backbone_sets_list(self) -> List[Dict[str, Any]]:
        raw = self.synapse_ledger()["backbone_sets"]
        items = list(raw.values()) if isinstance(raw, Mapping) else list(raw)
        normalized = []
        for b in items:
            cat = b.get("category")
            if not cat:
                gmt_nm = str(b.get("gmtName", ""))
                cat = gmt_nm.split("__")[0] if "__" in gmt_nm else str(b.get("module", "synapse"))
            normalized.append({
                "id": str(b["id"]),
                "name": str(b.get("name", b["id"])),
                "category": str(cat),
                "genes": [str(g).upper() for g in b.get("genes", [])],
            })
        return normalized

    def pharma_components_list(self) -> List[Dict[str, Any]]:
        raw = self.synapse_ledger()["pharma_components"]
        if isinstance(raw, Mapping):
            return [{"id": str(k), **dict(v)} for k, v in raw.items()]
        return list(raw)

    def eqtl_df(self) -> pd.DataFrame:
        if self._eqtl_all is None:
            df2 = pd.read_parquet(self.w2 / "eqtl" / "ebi_eqtl_r8_multitissue_cis.parquet")
            p3 = self.w3 / "eqtl" / "w3_eqtl_sqtl_extra.parquet"
            if p3.exists():
                df3 = pd.read_parquet(p3)
                self._eqtl_all = pd.concat([df2, df3], ignore_index=True).drop_duplicates(
                    subset=["track", "gene_symbol", "molecular_trait_id", "pos_b38", "ref", "alt"]
                )
            else:
                self._eqtl_all = df2
        return self._eqtl_all

    def gwas_b38_df(self) -> pd.DataFrame:
        if self._gwas_all is None:
            df2 = pd.read_parquet(self.w2 / "gwas" / "gwas_b38_cis_slices.parquet")
            p3 = self.w3 / "gwas" / "w3_gwas_b38_extra.parquet"
            if p3.exists():
                df3 = pd.read_parquet(p3)
                self._gwas_all = pd.concat([df2, df3], ignore_index=True).drop_duplicates(
                    subset=["trait", "gene_symbol", "chrom", "pos_b38", "ref", "alt"]
                )
            else:
                self._gwas_all = df2
        return self._gwas_all

    def panukbb_df(self) -> pd.DataFrame:
        if self._panukbb is None:
            self._panukbb = pd.read_parquet(self.w2 / "gwas" / "panukbb_multiancestry_cis_slices.parquet")
        return self._panukbb

    def bryois_df(self) -> pd.DataFrame:
        if self._bryois is None:
            self._bryois = pd.read_parquet(self.w3 / "bryois" / "bryois2022_8celltypes_cis.parquet")
        return self._bryois

    def gtex_v10_tpm(self) -> pd.DataFrame:
        if self._gtex_v10 is None:
            p = self.w3 / "geo" / "GTEx_v10_gene_median_tpm.gct.gz"
            df = pd.read_csv(p, sep="\t", skiprows=2, low_memory=False)
            df["SYM"] = df["Description"].astype(str).str.upper().str.strip()
            num_cols = [c for c in df.columns if c not in {"Name", "Description", "SYM"}]
            self._gtex_v10 = df.groupby("SYM")[num_cols].max()
        return self._gtex_v10

    def load_gmt(self, name: str) -> Dict[str, Set[str]]:
        path = self.w2 / "libs" / name
        out: Dict[str, Set[str]] = {}
        with open(path, "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 3:
                    continue
                term = parts[0].strip()
                genes = {g.split(",")[0].strip().upper() for g in parts[2:] if g.strip()}
                if genes:
                    out[term] = genes
        return out

    def load_gpl_map(self, gpl_id: str) -> Dict[str, str]:
        if gpl_id in self._gpl_maps:
            return self._gpl_maps[gpl_id]
        p = self.w2 / "geo" / f"{gpl_id}.annot.gz"
        probe_map: Dict[str, str] = {}
        in_table = False
        hdr: List[str] = []
        id_col, sym_col = 0, 2
        with gzip.open(p, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("!platform_table_begin"):
                    in_table = True
                    continue
                if line.startswith("!platform_table_end"):
                    break
                if not in_table:
                    continue
                toks = line.rstrip("\n").split("\t")
                if not hdr:
                    hdr = toks
                    for i, c in enumerate(hdr):
                        cl = c.lower()
                        if cl == "id":
                            id_col = i
                        elif cl in {"gene symbol", "symbol", "gene_symbol"}:
                            sym_col = i
                    continue
                if len(toks) > max(id_col, sym_col):
                    pid = toks[id_col].strip()
                    raw_sym = toks[sym_col].split("///")[0].strip().upper()
                    if pid and raw_sym and raw_sym not in {"", "---", "NA", "NAN"}:
                        probe_map[pid] = raw_sym
        self._gpl_maps[gpl_id] = probe_map
        return probe_map

    def load_series_matrix(self, filename: str, gpl_id: Optional[str] = None, cache_tier: str = "w2") -> Tuple[pd.DataFrame, pd.DataFrame]:
        base = self.w3 if cache_tier == "w3" else self.w2
        p = base / "geo" / filename
        if not p.exists():
            p = (self.w2 if cache_tier == "w3" else self.w3) / "geo" / filename
        meta_dict: Dict[str, List[str]] = {}
        char_rows: List[List[str]] = []
        table_lines: List[str] = []
        in_table = False
        with gzip.open(p, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("!Sample_title"):
                    meta_dict["Sample_title"] = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                elif line.startswith("!Sample_geo_accession"):
                    meta_dict["gsm"] = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                elif line.startswith("!Sample_source_name_ch1"):
                    meta_dict["source_name"] = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                elif line.startswith("!Sample_description"):
                    vals = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                    if "Sample_description" in meta_dict:
                        meta_dict["Sample_description"] = [f"{a}; {b}" for a, b in zip(meta_dict["Sample_description"], vals)]
                    else:
                        meta_dict["Sample_description"] = vals
                elif line.startswith("!Sample_characteristics_ch1"):
                    char_rows.append([x.strip('"') for x in line.rstrip("\n").split("\t")[1:]])
                elif line.startswith("!series_matrix_table_begin"):
                    in_table = True
                    continue
                elif line.startswith("!series_matrix_table_end"):
                    break
                elif in_table:
                    table_lines.append(line)

        n_s = len(meta_dict.get("gsm", []))
        meta_df = pd.DataFrame(index=range(n_s))
        for k, vals in meta_dict.items():
            if len(vals) == n_s:
                meta_df[k] = vals
        if char_rows:
            joined = []
            for j in range(n_s):
                joined.append(" | ".join(r[j] for r in char_rows if j < len(r) and r[j]))
            meta_df["characteristics"] = joined

        if len(table_lines) <= 2:
            return meta_df, pd.DataFrame()

        from io import StringIO
        raw_df = pd.read_csv(StringIO("".join(table_lines)), sep="\t", low_memory=False)
        id_col = raw_df.columns[0]
        raw_df[id_col] = raw_df[id_col].astype(str).str.strip('"')
        raw_df = raw_df.set_index(id_col)
        num_df = raw_df.apply(pd.to_numeric, errors="coerce")
        if float(np.nanmax(num_df.values)) > 50.0:
            num_df = np.log2(np.maximum(num_df, 0.0) + 1.0)
        if gpl_id is not None:
            pmap = self.load_gpl_map(gpl_id)
            num_df["GENE_SYM"] = [pmap.get(str(idx), "") for idx in num_df.index]
            num_df = num_df[num_df["GENE_SYM"] != ""]
            gene_df = num_df.groupby("GENE_SYM").mean()
            return meta_df, gene_df
        return meta_df, num_df

    def load_gse80655(self) -> Tuple[pd.DataFrame, pd.DataFrame]:
        meta_df, _ = self.load_series_matrix("GSE80655_series_matrix.txt.gz", None, "w2")
        cnt = pd.read_csv(self.w2 / "geo" / "GSE80655_counts.txt.gz", sep="\t", index_col=0)
        ensg_to_sym: Dict[str, str] = {}
        gtex_map_p = self.w3 / "geo" / "GTEx_v10_gene_median_tpm.gct.gz"
        if gtex_map_p.exists():
            gt_ids = pd.read_csv(gtex_map_p, sep="\t", skiprows=2, usecols=["Name", "Description"])
            for eid_raw, sym_raw in zip(gt_ids["Name"], gt_ids["Description"]):
                if pd.notna(eid_raw) and pd.notna(sym_raw):
                    ensg_to_sym[str(eid_raw).split(".")[0]] = str(sym_raw).strip().upper()
        for sym, info in self.coords()["GRCh38"].items():
            ensg_to_sym[info["ensembl_id"]] = sym
        with gzip.open(self.w2 / "geo" / "GPL570.annot.gz", "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                for m in re.finditer(r"ENSG\d{11}", line):
                    toks = line.split("\t")
                    if len(toks) > 2:
                        sym = toks[2].split("///")[0].strip().upper()
                        if sym and sym != "---":
                            ensg_to_sym.setdefault(m.group(0), sym)
        idx_clean = [str(x).split(".")[0] for x in cnt.index]
        cnt.index = idx_clean
        lib_sizes = np.maximum(cnt.sum(axis=0).values.astype(np.float64), 1.0)
        cpm = cnt.values.astype(np.float64) * (1e6 / lib_sizes[None, :])
        log_cpm = pd.DataFrame(np.log2(cpm + 1.0), index=cnt.index, columns=cnt.columns)
        log_cpm["SYM"] = [ensg_to_sym.get(i, "") for i in log_cpm.index]
        gene_expr = log_cpm[log_cpm["SYM"] != ""].groupby("SYM").mean()

        col_meta = []
        for c in gene_expr.columns:
            m_row = meta_df[meta_df["Sample_description"].astype(str).str.contains(re.escape(str(c)), na=False)]
            if len(m_row) == 0:
                m_row = meta_df[meta_df["Sample_title"].astype(str).str.contains(re.escape(str(c)), na=False)]
            ch = str(m_row["characteristics"].iloc[0]) if len(m_row) > 0 else ""
            reg = "nAcc" if "nacc" in ch.lower() or "accumbens" in ch.lower() else (
                "AnCg" if "ancg" in ch.lower() or "cingulate" in ch.lower() else "DLPFC"
            )
            dx = "MDD" if "major depression" in ch.lower() or "mdd" in ch.lower() else (
                "BIP" if "bipolar" in ch.lower() else ("SCZ" if "schizo" in ch.lower() else "Control")
            )
            subj_m = re.search(r"subject id:\s*([^\s|]+)", ch, flags=re.IGNORECASE)
            donor = subj_m.group(1) if subj_m else str(c).split("_")[0]
            col_meta.append({"sample_id": str(c), "donor_id": donor, "region": reg, "diagnosis": dx, "raw_char": ch})
        return pd.DataFrame(col_meta), gene_expr

    def load_visium_br2719(self) -> Tuple[pd.DataFrame, pd.DataFrame]:
        sec = self.w2 / "visium" / "raw_sec1"
        bar_p = next(sec.glob("*barcodes.tsv.gz"))
        feat_p = next(sec.glob("*features.tsv.gz"))
        pos_p = next(sec.glob("*tissue_positions.csv.gz"))
        mtx_p = next(sec.glob("*matrix.mtx.gz"))
        bar = pd.read_csv(bar_p, sep="\t", header=None)[0].tolist()
        feat = pd.read_csv(feat_p, sep="\t", header=None)
        pos = pd.read_csv(
            pos_p,
            header=None,
            names=["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"],
        )
        if str(pos["in_tissue"].iloc[0]) == "in_tissue":
            pos = pos.iloc[1:].copy()
        pos["in_tissue"] = pd.to_numeric(pos["in_tissue"], errors="coerce")
        pos["array_row"] = pd.to_numeric(pos["array_row"], errors="coerce")
        pos["array_col"] = pd.to_numeric(pos["array_col"], errors="coerce")
        with gzip.open(mtx_p, "rb") as fh:
            mat = mmread(fh).tocsr()
        bc_to_col = {b: i for i, b in enumerate(bar)}
        pos_in = pos[(pos["in_tissue"] == 1) & (pos["barcode"].isin(bc_to_col))].copy().reset_index(drop=True)
        col_idx = [bc_to_col[b] for b in pos_in["barcode"]]
        mat_in = mat[:, col_idx]
        spot_tot = np.maximum(np.asarray(mat_in.sum(axis=0)).ravel().astype(np.float64), 1.0)
        syms = feat[1].astype(str).str.upper().tolist()

        wanted = set(self.coords()["GRCh38"].keys()) | {
            "SLC17A7", "CAMK2A", "SATB2", "GAD1", "GAD2", "PVALB", "SST", "LAMP5",
            "AQP4", "GFAP", "SLC1A2", "GLUL", "C1QA", "C3", "TREM2", "CX3CR1",
            "MBP", "MOBP", "PLP1", "CLDN5", "PECAM1", "FLT1", "SLC12A5", "SLC12A2",
            "ATP1A3", "GABRA5", "GABRA1", "GABRB2", "PCYT1A", "CHKB", "CPT1B",
            "CHPT1", "CEPT1", "ABCA7", "SLC44A4", "GLS", "C4A", "CR1", "ATP1B1",
            "ENO2", "NAMPT", "NMNAT2", "SIRT1", "CUX2", "RORB", "PCP4", "FOXP2",
        }
        for bset in self.backbone_sets_list():
            for g in bset["genes"]:
                wanted.add(str(g).upper())
        row_map: Dict[str, List[int]] = {}
        for r_i, s in enumerate(syms):
            if s in wanted:
                row_map.setdefault(s, []).append(r_i)
        expr_rows: Dict[str, np.ndarray] = {}
        for s, idxs in row_map.items():
            raw_v = np.asarray(mat_in[idxs, :].sum(axis=0)).ravel().astype(np.float64)
            expr_rows[s] = np.log1p(raw_v * (1e4 / spot_tot))
        expr_df = pd.DataFrame.from_dict(expr_rows, orient="index", columns=pos_in["barcode"].tolist())
        return pos_in, expr_df
