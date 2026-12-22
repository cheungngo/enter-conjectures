"""102CvE v7.0: Antipsychotic-Induced Dysphoria vs. Adjunctive & CGR Rescue in LINCS L1000."""
from __future__ import annotations

import math
import pathlib
import re
from typing import Any, Dict, List, Optional, Set, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from .governance import GOVERNANCE, bh_fdr, load_gmt

BG_GENES_N = 12328
QC_MIN_INSTANCES = 3
QC_MIN_TOTAL_GENES = 200
HARD_CANCEL_THRESH = -0.25

CNS_CELL_LINES = {
    "NPC", "NEU", "SHSY5Y", "SKNSH", "U251MG", "LN229",
    "GI1", "YH13", "SNB19", "T98G", "A172", "M059K", "SKNBE2",
}

DRUG_PANEL: Dict[str, str] = {
    "haloperidol": "FGA",
    "chlorpromazine": "FGA_Phenothiazine",
    "fluphenazine": "FGA_Phenothiazine",
    "perphenazine": "FGA_Phenothiazine",
    "trifluoperazine": "FGA_Phenothiazine",
    "pimozide": "FGA",
    "risperidone": "SGA",
    "olanzapine": "SGA",
    "quetiapine": "SGA",
    "ziprasidone": "SGA",
    "amisulpride": "SGA_D2D3",
    "lurasidone": "SGA_5HT7",
    "aripiprazole": "SGA_PartialAgonist",
    "clozapine": "SGA_Clozapine",
    "fluoxetine": "Adjunct_SSRI",
    "sertraline": "Adjunct_SSRI",
    "escitalopram": "Adjunct_SSRI",
    "venlafaxine": "Adjunct_SNRI",
    "mirtazapine": "Adjunct_NaSSA",
    "bupropion": "Adjunct_NDRI_CYP2D6i",
    "lithium": "Adjunct_MoodStab",
    "lamotrigine": "Adjunct_MoodStab",
    "valproic_acid": "Adjunct_MoodStab",
    "minocycline": "Adjunct_Microglial",
    "ketamine": "Glutamatergic_Ref",
    "memantine": "Glutamatergic_NMDA",
    "riluzole": "Glutamatergic_EAAT2",
    "dextromethorphan": "CGR_DXM",
    "dextrorphan": "CGR_DXO_Metabolite",
    "piracetam": "CGR_Piracetam",
    "fisetin": "CGR_Fisetin",
    "forskolin": "CGR_Forskolin",
    "quinidine": "CGR_CYP2D6i",
    "glutamine": "CGR_Glutamine",
    "nac": "CGR_Astro_NAC",
    "rapamycin": "Control_mTORi",
    "fenofibrate": "Probe_PPARa",
    "bezafibrate": "Probe_PPARa",
    "gemfibrozil": "Probe_PPARa",
    "clofibrate": "Probe_PPARa",
    "pirinixic_acid": "Probe_PPARa",
    "pioglitazone": "Probe_PPARg",
    "rosiglitazone": "Probe_PPARg",
    "troglitazone": "Probe_PPARg",
    "ciglitazone": "Probe_PPARg",
}

DRUG_ALIASES: Dict[str, List[str]] = {
    "chlorpromazine": ["chlorpromazine", "chlorpromazine hydrochloride", "chlorpromazine-hcl"],
    "perphenazine": ["perphenazine"],
    "pimozide": ["pimozide"],
    "trifluoperazine": ["trifluoperazine", "trifluoperazine dihydrochloride"],
    "quetiapine": ["quetiapine", "quetiapine fumarate", "quetiapine-fumarate"],
    "ziprasidone": ["ziprasidone", "ziprasidone hydrochloride", "ziprasidone mesylate"],
    "amisulpride": ["amisulpride"],
    "lurasidone": ["lurasidone", "lurasidone hydrochloride"],
    "lithium": ["lithium", "lithium chloride", "lithium carbonate", "lithium-chloride", "licl"],
    "valproic_acid": ["valproic acid", "valproic-acid", "sodium valproate", "valproate"],
    "haloperidol": ["haloperidol", "haloperidol hydrochloride"],
    "fluphenazine": ["fluphenazine", "fluphenazine dihydrochloride"],
    "fluoxetine": ["fluoxetine", "fluoxetine hydrochloride"],
    "sertraline": ["sertraline", "sertraline hydrochloride"],
    "escitalopram": ["escitalopram", "escitalopram oxalate", "citalopram"],
    "venlafaxine": ["venlafaxine", "venlafaxine hydrochloride"],
    "mirtazapine": ["mirtazapine"],
    "bupropion": ["bupropion", "bupropion hydrochloride"],
    "minocycline": ["minocycline", "minocycline hydrochloride"],
    "ketamine": ["ketamine", "ketamine hydrochloride"],
    "memantine": ["memantine", "memantine hydrochloride"],
    "riluzole": ["riluzole"],
    "dextromethorphan": ["dextromethorphan", "dextromethorphan hydrobromide"],
    "dextrorphan": ["dextrorphan", "dextrorphan tartrate"],
    "quinidine": ["quinidine", "quinidine sulfate", "quinidine hydrochloride"],
    "glutamine": ["glutamine", "l-glutamine"],
    "nac": ["n-acetyl-l-cysteine", "n-acetylcysteine", "acetylcysteine"],
    "rapamycin": ["sirolimus", "rapamycin"],
    "fenofibrate": ["fenofibrate"],
    "bezafibrate": ["bezafibrate"],
    "gemfibrozil": ["gemfibrozil"],
    "clofibrate": ["clofibrate"],
    "pirinixic_acid": ["pirinixic acid", "wy-14643", "wy 14643"],
    "pioglitazone": ["pioglitazone", "pioglitazone hydrochloride"],
    "rosiglitazone": ["rosiglitazone", "rosiglitazone maleate"],
    "troglitazone": ["troglitazone"],
    "ciglitazone": ["ciglitazone"],
}

CLASS_A_RISK24 = [
    "ANO6", "CACNB2", "GRM3", "PDLIM4", "NKX3-1", "MCOLN3", "MCOLN2",
    "KCND3", "TPT1", "TRPM2", "PSEN2", "EZR", "ATP2B2", "CPEB4", "CCR5",
    "ATP2C1", "P2RY6", "NMUR2", "ISCU", "SLC1A7", "TIPARP", "PLEKHA1",
    "SH2B3", "SYNGR1",
]
CLASS_B_RESIL18 = [
    "CFTR", "DHX8", "ZC3H12A", "DRD5", "HSPA1B", "TRPM6", "ZFP36L1",
    "ARL6IP5", "FGB", "FES", "P2RX4", "NCOA4", "NCOA3", "PSMD9", "TRPC6",
    "SIRT6", "NCDN", "SFRP5",
]

CGR_CIRCUIT_MODULES: Dict[str, List[str]] = {
    "M1_LTP_Initiation": [
        "GRIN1", "GRIN2A", "GRIN2B", "GRIN2C", "GRIA1", "GRIA2", "GRIA3", "GRIA4",
        "CAMK2A", "CAMK2B", "CACNA1C", "CACNA1D", "PRKCA", "PRKCB", "CALM1", "CALM2",
        "CALM3", "CREB1", "GRM3", "GRM5", "CACNB2", "ORAI1",
    ],
    "M2_TrkB_mTOR_eEF2": [
        "BDNF", "NTRK2", "AKT1", "AKT2", "MTOR", "RPTOR", "RICTOR", "RPS6KB1",
        "EIF4EBP1", "EEF2", "EEF2K", "RHEB", "RHEBL1", "TSC1", "TSC2", "MAPK1",
        "MAPK3", "GSK3B", "PIK3CA", "PIK3R1", "ULK1",
    ],
    "M3_Actin_Spine": [
        "ACTB", "ACTG1", "RAC1", "CDC42", "RHOA", "PAK1", "PAK3", "LIMK1",
        "CFL1", "ARPC2", "ARPC3", "WASF1", "CYFIP1", "CYFIP2", "CTTN", "DBN1",
        "KALRN", "TIAM1", "ROCK1", "ROCK2", "EZR",
    ],
    "M4_Adhesion_PSD": [
        "DLG4", "DLG3", "SHANK1", "SHANK2", "SHANK3", "HOMER1", "HOMER2",
        "NLGN1", "NLGN2", "NLGN3", "NRXN1", "NRXN3", "CDH2", "NCAM1",
        "SYNGAP1", "GRIP1", "PICK1", "SLC12A5", "NCDN",
    ],
    "M5_Vesicle_VATPase": [
        "SYN1", "SYN2", "SYT1", "SNAP25", "VAMP2", "STX1A", "STXBP1", "SYNGR1",
        "SV2A", "SV2B", "RAB3A", "ATP6V0D1", "ATP6V1C1", "ATP6V1D", "ATP6V1E2",
        "ATP6V0A1", "ATP6V1A", "SLC17A7", "P2RX4",
    ],
    "M6_Tripartite_Astro_Redox": [
        "SLC1A2", "SLC1A3", "SLC1A7", "GLUL", "GLS", "SLC38A3", "SLC7A11",
        "GCLC", "GCLM", "GSS", "GSR", "GPX1", "GPX4", "NFE2L2", "HMOX1",
        "SOD2", "AQP4", "GJA1", "HSPA1B", "SIRT6",
    ],
    "M7_Bioenergetic_Mito_PPAR_Cu": [
        "PPARA", "PPARG", "PPARD", "PPARGC1A", "CPT1A", "CPT1B", "ACADM",
        "ACADVL", "HADHA", "ACOX1", "MRPL12", "MRPS12", "TUFM", "GFM1",
        "OPA1", "MFN1", "MFN2", "DNM1L", "ATP7A", "ATP7B", "MT1A", "MT1E",
        "MT1F", "MT1G", "MT1X", "MT2A", "SOD1", "ATOX1", "PSMD9", "ISCU",
    ],
}

TRIPLE_STACK_TEMPLATES = [
    ("piracetam", "sertraline", "CGR_Piracetam + SSRI"),
    ("forskolin", "sertraline", "CGR_Forskolin + SSRI"),
    ("piracetam", "forskolin", "CGR_Piracetam + Forskolin"),
    ("piracetam", "riluzole", "CGR_Piracetam + Riluzole"),
    ("piracetam", "lithium", "CGR_Piracetam + Lithium"),
    ("piracetam", "fenofibrate", "CGR_Piracetam + PPARa"),
    ("riluzole", "sertraline", "Riluzole + SSRI"),
    ("dextromethorphan", "quinidine", "DXM + Quinidine (CGR/Auvelity proxy)"),
    ("dextrorphan", "quinidine", "DXO + Quinidine"),
    ("dextrorphan", "piracetam", "DXO + Piracetam (Paradox Check)"),
    ("ketamine", "forskolin", "Ketamine + Forskolin (Paradox Check)"),
    ("lithium", "lamotrigine", "MoodStab_Combo (Li + LTG)"),
]


def _fast_log2_or(ov: int, sig_n: int, path_n: int, n_bg: int = BG_GENES_N) -> float:
    a = ov + 0.5
    b = max(sig_n - ov, 0) + 0.5
    c = max(path_n - ov, 0) + 0.5
    d = max(n_bg - sig_n - path_n + ov, 0) + 0.5
    return math.log2((a * d) / (b * c))


def _fast_fisher_p(ov: int, sig_n: int, path_n: int, n_bg: int = BG_GENES_N) -> float:
    if ov == 0:
        return 1.0
    return float(stats.hypergeom.sf(ov - 1, n_bg, path_n, sig_n))


def _match_drug_consensus(cons_gmt: Dict[str, List[str]]) -> Dict[str, Dict[str, Set[str]]]:
    # Index consensus GMT by normalized drug name + direction
    idx: Dict[str, Dict[str, Set[str]]] = {}
    for term, genes in cons_gmt.items():
        low = term.strip().lower()
        if low.endswith(" up"):
            base, d = low[:-3].strip(), "up"
        elif low.endswith(" down"):
            base, d = low[:-5].strip(), "down"
        else:
            continue
        idx.setdefault(base, {"up": set(), "down": set()})[d].update(genes)

    drug_sigs: Dict[str, Dict[str, Set[str]]] = {}
    for drug in DRUG_PANEL:
        aliases = DRUG_ALIASES.get(drug, [drug, drug.replace("_", " "), drug.replace("_", "-")])
        up_s: Set[str] = set()
        dn_s: Set[str] = set()
        for al in aliases:
            al_l = al.lower().strip()
            if al_l in idx:
                up_s.update(idx[al_l]["up"])
                dn_s.update(idx[al_l]["down"])
        if up_s or dn_s:
            drug_sigs[drug] = {"up": up_s, "down": dn_s}
    return drug_sigs, idx


def _audit_lincs_instances(up_gmt: Dict[str, List[str]], dn_gmt: Dict[str, List[str]]) -> Dict[str, Dict[str, Any]]:
    counts: Dict[str, Dict[str, int]] = {d: {"n_up_inst": 0, "n_dn_inst": 0, "n_cns_inst": 0} for d in DRUG_PANEL}
    alias_pats = {
        d: re.compile(r"(?:^|[\s_-])(" + "|".join(re.escape(a.lower()) for a in DRUG_ALIASES.get(d, [d])) + r")(?:$|[\s_-])")
        for d in DRUG_PANEL
    }
    for term in up_gmt:
        tl = term.lower()
        toks = re.split(r"[\s_-]+", term.upper())
        is_cns = any(t in CNS_CELL_LINES for t in toks)
        for d, pat in alias_pats.items():
            if pat.search(tl):
                counts[d]["n_up_inst"] += 1
                if is_cns:
                    counts[d]["n_cns_inst"] += 1
    for term in dn_gmt:
        tl = term.lower()
        for d, pat in alias_pats.items():
            if pat.search(tl):
                counts[d]["n_dn_inst"] += 1
    return counts


def _anchor_pathways_to_ppd(
    all_sets: Dict[str, Set[str]],
    class_a: Set[str],
    class_b: Set[str],
    max_per_class: int = 20,
    max_jaccard: float = 0.25,
) -> Tuple[List[str], Dict[str, Set[str]], pd.Series]:
    scored = []
    for pname, gset in all_sets.items():
        if not (15 <= len(gset) <= 400):
            continue
        ova = len(gset & class_a)
        ovb = len(gset & class_b)
        if ova == 0 and ovb == 0:
            continue
        pa = _fast_fisher_p(ova, len(class_a), len(gset))
        pb = _fast_fisher_p(ovb, len(class_b), len(gset))
        ora = _fast_log2_or(ova, len(class_a), len(gset))
        orb = _fast_log2_or(ovb, len(class_b), len(gset))
        # Positive PPD axis = Risk24 enriched (ClassA), Negative = Resilience18 enriched (ClassB)
        score = (-math.log10(max(pa, 1e-300)) * np.sign(ora)) - (-math.log10(max(pb, 1e-300)) * np.sign(orb))
        if abs(score) > 0.5:
            scored.append((pname, score, ova, ovb, pa, pb))

    scored.sort(key=lambda x: abs(x[1]), reverse=True)
    # Jaccard deduplication separately for positive (Class A) and negative (Class B)
    sel_names: List[str] = []
    sel_sets: Dict[str, Set[str]] = {}
    sel_scores: Dict[str, float] = {}
    n_pos = n_neg = 0
    for pname, sc, *_ in scored:
        if sc > 0 and n_pos >= max_per_class:
            continue
        if sc < 0 and n_neg >= max_per_class:
            continue
        g = all_sets[pname]
        if any(len(g & sel_sets[k]) / max(len(g | sel_sets[k]), 1) > max_jaccard for k in sel_names):
            continue
        sel_names.append(pname)
        sel_sets[pname] = g
        sel_scores[pname] = sc
        if sc > 0:
            n_pos += 1
        else:
            n_neg += 1
    return sel_names, sel_sets, pd.Series(sel_scores, index=sel_names, dtype=float)


def _signed_pathway_vector(sig: Dict[str, Set[str]], path_names: List[str], path_sets: Dict[str, Set[str]]) -> np.ndarray:
    up_g = sig["up"]
    dn_g = sig["down"]
    v = np.zeros(len(path_names), dtype=float)
    for i, pname in enumerate(path_names):
        gs = path_sets[pname]
        or_u = _fast_log2_or(len(up_g & gs), len(up_g), len(gs)) if up_g else 0.0
        or_d = _fast_log2_or(len(dn_g & gs), len(dn_g), len(gs)) if dn_g else 0.0
        v[i] = or_u - or_d
    return v


def run_102cve(cache_102c: pathlib.Path, cache_102b: pathlib.Path, seed: int = 10206) -> Dict[str, Any]:
    rng = np.random.default_rng(seed)

    # 1. Load live GMTs
    cons_gmt = load_gmt(cache_102b / "LINCS_L1000_Chem_Pert_Consensus_Sigs.gmt")
    up_gmt = load_gmt(cache_102c / "LINCS_L1000_Chem_Pert_up.gmt")
    dn_gmt = load_gmt(cache_102c / "LINCS_L1000_Chem_Pert_down.gmt")
    geo_gmt = load_gmt(cache_102c / "Drug_Perturbations_from_GEO_2014.gmt")
    kegg_gmt = load_gmt(cache_102c / "KEGG_2021_Human.gmt")
    gobp_gmt = load_gmt(cache_102c / "GO_Biological_Process_2023.gmt")
    react_gmt = load_gmt(cache_102c / "Reactome_2022.gmt")

    all_pathways: Dict[str, Set[str]] = {}
    for prefix, lib in [("KEGG", kegg_gmt), ("GOBP", gobp_gmt), ("Reactome", react_gmt)]:
        for k, v in lib.items():
            all_pathways[f"{prefix}:{k}"] = set(v)

    # 2. Match 44-drug panel + instance QC
    drug_sigs, all_lincs_idx = _match_drug_consensus(cons_gmt)
    inst_counts = _audit_lincs_instances(up_gmt, dn_gmt)
    avail_drugs = sorted(drug_sigs.keys())

    # 3. Anchor PPD pathways (Jaccard-deduplicated)
    sel_names, sel_sets, ppd_vec = _anchor_pathways_to_ppd(
        all_pathways, set(CLASS_A_RISK24), set(CLASS_B_RESIL18), max_per_class=20, max_jaccard=0.25
    )
    ppd_arr = ppd_vec.to_numpy(dtype=float)
    ppd_norm = np.linalg.norm(ppd_arr)

    # 4. Signed pathway matrix + cosine similarity + 2000x permutation test + 500x bootstrap CI
    mat = np.vstack([_signed_pathway_vector(drug_sigs[d], sel_names, sel_sets) for d in avail_drugs])
    row_norms = np.maximum(np.linalg.norm(mat, axis=1), 1e-12)
    cos_obs = (mat @ ppd_arr) / (row_norms * max(ppd_norm, 1e-12))

    # Permutation p-values (permute pathway anchor vector 2000x)
    n_perm = 2000
    perm_exceed = np.zeros(len(avail_drugs), dtype=int)
    for _ in range(n_perm):
        p_vec = rng.permutation(ppd_arr)
        c_p = (mat @ p_vec) / (row_norms * max(ppd_norm, 1e-12))
        perm_exceed += (np.abs(c_p) >= np.abs(cos_obs))
    p_perm = (perm_exceed + 1.0) / (n_perm + 1.0)
    q_perm = bh_fdr(p_perm)

    # Bootstrap 95% CI over pathways (500x)
    n_boot = 500
    boot_cos = np.zeros((n_boot, len(avail_drugs)), dtype=float)
    n_p = len(sel_names)
    for b in range(n_boot):
        idx_b = rng.integers(0, n_p, size=n_p)
        mb = mat[:, idx_b]
        pb = ppd_arr[idx_b]
        boot_cos[b] = (mb @ pb) / (np.maximum(np.linalg.norm(mb, axis=1), 1e-12) * max(np.linalg.norm(pb), 1e-12))
    ci_lo = np.percentile(boot_cos, 2.5, axis=0)
    ci_hi = np.percentile(boot_cos, 97.5, axis=0)

    # 5. Competitive Null Calibration across 500 random LINCS compounds
    bg_keys = [k for k, v in all_lincs_idx.items() if len(v["up"]) + len(v["down"]) >= QC_MIN_TOTAL_GENES]
    bg_sample = list(rng.choice(bg_keys, size=min(500, len(bg_keys)), replace=False))
    bg_mat = np.vstack([_signed_pathway_vector(all_lincs_idx[k], sel_names, sel_sets) for k in bg_sample])
    bg_cos = (bg_mat @ ppd_arr) / (np.maximum(np.linalg.norm(bg_mat, axis=1), 1e-12) * max(ppd_norm, 1e-12))

    # 6. Deep Audit across 7 CGR Circuit Modules + 3 Family-Stripped Sensitivity Modules
    ext_modules: Dict[str, Set[str]] = {k: set(v) for k, v in CGR_CIRCUIT_MODULES.items()}
    ext_modules["M5_no_VATPase"] = {g for g in CGR_CIRCUIT_MODULES["M5_Vesicle_VATPase"] if not g.startswith("ATP6V")}
    ext_modules["M7_no_Metallothionein"] = {g for g in CGR_CIRCUIT_MODULES["M7_Bioenergetic_Mito_PPAR_Cu"] if not (g.startswith("MT1") or g == "MT2A")}
    ext_modules["M7_Mito_Only"] = {g for g in CGR_CIRCUIT_MODULES["M7_Bioenergetic_Mito_PPAR_Cu"] if g.startswith(("MRPL", "MRPS", "OPA1", "MFN", "DNM1L", "TUFM", "GFM1", "ISCU", "CPT1", "ACAD", "HADHA", "ACOX1"))}
    mod_names = list(ext_modules.keys())

    # GEO 2014 cross-validation lookup
    geo_low_terms = list(geo_gmt.keys())

    drug_rows = []
    cgr_mod_rows = []
    for i, d in enumerate(avail_drugs):
        n_up = len(drug_sigs[d]["up"])
        n_dn = len(drug_sigs[d]["down"])
        ic = inst_counts[d]
        n_inst = max(ic["n_up_inst"], ic["n_dn_inst"])
        qc_pass = (n_inst >= QC_MIN_INSTANCES) and ((n_up + n_dn) >= QC_MIN_TOTAL_GENES)
        comp_pct = float(np.mean(bg_cos <= cos_obs[i]) * 100.0)

        # CGR 7-module signed net enrichment
        m_scores = {}
        for mname in mod_names:
            ms = ext_modules[mname]
            oru = _fast_log2_or(len(drug_sigs[d]["up"] & ms), n_up, len(ms)) if n_up else 0.0
            ordn = _fast_log2_or(len(drug_sigs[d]["down"] & ms), n_dn, len(ms)) if n_dn else 0.0
            m_scores[mname] = round(oru - ordn, 4)
        cgr_mean_7 = float(np.mean([m_scores[m] for m in CGR_CIRCUIT_MODULES]))

        # GEO 2014 presence check
        aliases = DRUG_ALIASES.get(d, [d])
        n_geo_terms = sum(1 for t in geo_low_terms if any(a.lower() in t.lower() for a in aliases))

        drug_rows.append({
            "drug": d,
            "drug_class": DRUG_PANEL[d],
            "n_up_genes": n_up,
            "n_down_genes": n_dn,
            "n_lincs_instances": int(n_inst),
            "n_cns_instances": int(ic["n_cns_inst"]),
            "n_geo2014_terms": int(n_geo_terms),
            "qc_tier": "TIER1_PASS" if qc_pass else "TIER2_LOW_QC",
            "ppd_cosine": round(float(cos_obs[i]), 4),
            "ppd_ci95_lo": round(float(ci_lo[i]), 4),
            "ppd_ci95_hi": round(float(ci_hi[i]), 4),
            "p_perm": round(float(p_perm[i]), 5),
            "q_bh": round(float(q_perm[i]), 5),
            "comp_null_pct": round(comp_pct, 2),
            "cgr_7mod_net_log2or": round(cgr_mean_7, 4),
            "m5_vatpase_net": m_scores["M5_Vesicle_VATPase"],
            "m5_no_vatpase_net": m_scores["M5_no_VATPase"],
            "m7_bioenerg_net": m_scores["M7_Bioenergetic_Mito_PPAR_Cu"],
            "m7_no_mt_net": m_scores["M7_no_Metallothionein"],
        })
        cgr_mod_rows.append({"drug": d, "drug_class": DRUG_PANEL[d], **m_scores})

    # 7. Class-level summary (Antipsychotics vs Adjuncts/CGR)
    df_drugs = pd.DataFrame(drug_rows)
    ap_mask = df_drugs["drug_class"].str.startswith(("FGA", "SGA"))
    cgr_mask = df_drugs["drug_class"].str.startswith(("CGR_", "Glutamatergic_"))
    adj_mask = df_drugs["drug_class"].str.startswith("Adjunct_")

    ap_vs_cgr_stat, ap_vs_cgr_p = stats.mannwhitneyu(
        df_drugs.loc[ap_mask, "ppd_cosine"],
        df_drugs.loc[cgr_mask, "ppd_cosine"],
        alternative="two-sided",
    ) if (ap_mask.sum() >= 3 and cgr_mask.sum() >= 3) else (np.nan, np.nan)

    # 8. Triple-Stack Rescue Simulations (Antipsychotic baseline + 2-drug CGR/Adjunct stack)
    drug_to_vec = {d: mat[i] for i, d in enumerate(avail_drugs)}
    primary_aps = [d for d in ["haloperidol", "risperidone", "olanzapine", "quetiapine", "chlorpromazine", "fluphenazine"] if d in drug_to_vec]
    ap_centroid = np.mean([drug_to_vec[d] for d in primary_aps], axis=0)
    ap_base_cos = float(np.dot(ap_centroid, ppd_arr) / (max(np.linalg.norm(ap_centroid), 1e-12) * max(ppd_norm, 1e-12)))

    rescue_rows = []
    for d1, d2, label in TRIPLE_STACK_TEMPLATES:
        if d1 not in drug_to_vec or d2 not in drug_to_vec:
            continue
        v1, v2 = drug_to_vec[d1], drug_to_vec[d2]
        pair_cos = float(np.dot(v1, v2) / (max(np.linalg.norm(v1), 1e-12) * max(np.linalg.norm(v2), 1e-12)))
        combo_vec = (ap_centroid + v1 + v2) / 3.0
        combo_cos = float(np.dot(combo_vec, ppd_arr) / (max(np.linalg.norm(combo_vec), 1e-12) * max(ppd_norm, 1e-12)))
        delta_cos = combo_cos - ap_base_cos
        # Empirical permutation p for delta_cos against random 2-compound pairs from 500-bg null
        idx1 = rng.integers(0, len(bg_mat), size=1000)
        idx2 = rng.integers(0, len(bg_mat), size=1000)
        null_vecs = (ap_centroid[None, :] + bg_mat[idx1] + bg_mat[idx2]) / 3.0
        null_cos = (null_vecs @ ppd_arr) / (np.maximum(np.linalg.norm(null_vecs, axis=1), 1e-12) * max(ppd_norm, 1e-12))
        p_rescue = float((np.sum(null_cos <= combo_cos) + 1.0) / 1001.0)
        rescue_rows.append({
            "stack_label": label,
            "drug_a": d1,
            "drug_b": d2,
            "pair_internal_cosine": round(pair_cos, 4),
            "hard_cancel_flag": bool(pair_cos <= HARD_CANCEL_THRESH),
            "ap_baseline_ppd_cos": round(ap_base_cos, 4),
            "triple_stack_ppd_cos": round(combo_cos, 4),
            "delta_ppd_cos": round(delta_cos, 4),
            "p_rescue_vs_null": round(p_rescue, 5),
        })
    rescue_rows.sort(key=lambda r: r["delta_ppd_cos"])

    return {
        "arm": "102CvE",
        "version": "v7.0",
        "governance": GOVERNANCE,
        "panel_coverage": {
            "total_panel_drugs": len(DRUG_PANEL),
            "matched_lincs_consensus": len(avail_drugs),
            "missing_drugs": sorted(set(DRUG_PANEL.keys()) - set(avail_drugs)),
            "tier1_qc_pass": int((df_drugs["qc_tier"] == "TIER1_PASS").sum()),
            "n_ppd_anchored_pathways": len(sel_names),
            "n_bg_competitive_null_compounds": len(bg_sample),
        },
        "class_contrast_ppd_cosine": {
            "antipsychotics_n": int(ap_mask.sum()),
            "antipsychotics_mean_cos": round(float(df_drugs.loc[ap_mask, "ppd_cosine"].mean()), 4),
            "adjuncts_n": int(adj_mask.sum()),
            "adjuncts_mean_cos": round(float(df_drugs.loc[adj_mask, "ppd_cosine"].mean()), 4),
            "cgr_glutamatergic_n": int(cgr_mask.sum()),
            "cgr_glutamatergic_mean_cos": round(float(df_drugs.loc[cgr_mask, "ppd_cosine"].mean()), 4),
            "bg_null_mean_cos": round(float(np.mean(bg_cos)), 4),
            "bg_null_sd_cos": round(float(np.std(bg_cos)), 4),
            "mwu_ap_vs_cgr_p": float(ap_vs_cgr_p) if np.isfinite(ap_vs_cgr_p) else None,
        },
        "drug_audit_table": sorted(drug_rows, key=lambda r: r["ppd_cosine"]),
        "cgr_module_matrix": cgr_mod_rows,
        "triple_stack_rescue": rescue_rows,
        "ppd_anchored_pathways": [
            {"pathway": p, "ppd_anchor_score": round(float(ppd_vec[p]), 4), "n_genes": len(sel_sets[p])}
            for p in sel_names
        ],
    }
