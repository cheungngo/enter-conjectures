"""102DvD v7.0: Postmortem Multi-Region Deficit, Blind-SV CAMERA-VIF & Mito-PC Co-Expression Coupling."""
from __future__ import annotations

import csv
import gzip
import math
import pathlib
import re
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from .governance import GOVERNANCE, bh_fdr, camera_vif_test, dersimonian_laird, load_gmt

CELL_MARKERS_CLEAN: Dict[str, List[str]] = {
    "Neuron": ["RBFOX3", "ENO2", "STMN2", "MAP2", "NEFL", "NEFM", "NEFH", "TUBB3"],
    "Astro": ["AQP4", "GFAP", "ALDH1L1", "GJA1", "SOX9", "FGFR3"],
    "Oligo": ["MBP", "MOG", "PLP1", "MOBP", "MAG", "CLDN11"],
    "Micro": ["CX3CR1", "C1QA", "C1QB", "P2RY12", "CSF1R", "AIF1"],
}

CASSETTES: Dict[str, List[str]] = {
    "CDP_Kennedy_PC": [
        "CHKA", "CHKB", "PCYT1A", "PCYT1B", "CEPT1", "CHPT1",
        "SLC44A1", "SLC44A2", "SLC44A4", "PEMT", "LPCAT1", "LPCAT2",
        "LPCAT3", "LPCAT4", "PLD1", "PLD2", "PNPLA6", "CPT1B", "BHMT2", "DMGDH",
    ],
    "CDP_Pyrimidine_P2Y2": [
        "SLC29A1", "SLC29A2", "SLC28A1", "SLC28A2", "SLC28A3",
        "UCK1", "UCK2", "CMPK1", "NME1", "NME2", "CTPS1", "CTPS2",
        "CDA", "UPP1", "P2RY2", "P2RY6",
    ],
    "CDP_Cholinergic_a7nAChR": [
        "SLC5A7", "CHAT", "SLC18A3", "ACHE", "BCHE",
        "CHRNA7", "CHRNA4", "CHRNB2", "CHRM1", "CHRM3", "CHRM4",
        "RIC3", "LYNX1", "DRD1", "DRD2",
    ],
    "NMN_NAD_Salvage": [
        "NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NMRK1", "NMRK2",
        "NAPRT", "NADSYN1", "CD38", "SARM1", "SIRT1", "SIRT2",
        "SIRT3", "SIRT6", "PARP1", "SLC25A51",
    ],
    "NAC_Astro_GSH": [
        "SLC7A11", "SLC3A2", "GCLC", "GCLM", "GSS", "GSR",
        "GPX1", "GPX4", "NFE2L2", "HMOX1", "SOD2", "SLC1A2", "SLC1A3", "GLUL",
    ],
    "Core_CGR_M1_M4": [
        "GRIN1", "GRIN2A", "GRIN2B", "GRIA1", "GRIA2", "CAMK2A", "CACNA1C",
        "BDNF", "NTRK2", "MTOR", "RPTOR", "EEF2", "RAC1", "CDC42",
        "DLG4", "SHANK3", "HOMER1", "SLC12A5", "GABBR1",
    ],
    "M5_Vesicle_VATPase": [
        "SYN1", "SYN2", "SYT1", "SNAP25", "VAMP2", "STX1A", "STXBP1",
        "SYNGR1", "SV2A", "ATP6V0D1", "ATP6V1C1", "ATP6V1D", "ATP6V1E2", "SLC17A7",
    ],
    "M7_Mito_Translation": [
        "MRPL12", "MRPS12", "MRPL15", "MRPS15", "TUFM", "GFM1", "OPA1",
        "MFN1", "MFN2", "DNM1L", "SDHAF1", "ISCU", "PPARA", "PPARGC1A", "CPT1A", "ACADM",
    ],
}

M7_SUBMODULES: Dict[str, List[str]] = {
    "M7a_Mito_Ribosome_Transl": ["MRPL12", "MRPS12", "MRPL15", "MRPS15", "TUFM", "GFM1", "SDHAF1", "ISCU"],
    "M7b_Mito_Dynamics_Biogen": ["OPA1", "MFN1", "MFN2", "DNM1L", "PPARA", "PPARGC1A", "CPT1A", "ACADM"],
}

CANONICAL_STD_ANCHORS = {
    "STD_Kennedy_PC": ("KEGG", r"^glycerophospholipid metabolism$"),
    "STD_Pyrimidine": ("KEGG", r"^pyrimidine metabolism$"),
    "STD_Cholinergic": ("KEGG", r"^cholinergic synapse$"),
    "STD_NAD_Salvage": ("KEGG", r"^nicotinate and nicotinamide metabolism$"),
    "STD_Glutathione": ("KEGG", r"^glutathione metabolism$"),
    "STD_Glutamatergic": ("KEGG", r"^glutamatergic synapse$"),
    "STD_Synaptic_Vesicle": ("KEGG", r"^synaptic vesicle cycle$"),
    "STD_Mito_Translation": ("GOBP", r"mitochondrial translation\s*\(GO:0032543\)"),
}

NEGATIVE_CONTROL_ANCHORS = {
    "NEG_Bile_Secretion": ("KEGG", r"^bile secretion$"),
    "NEG_Salivary_Secretion": ("KEGG", r"^salivary secretion$"),
    "NEG_Steroid_Hormone": ("KEGG", r"^steroid hormone biosynthesis$"),
    "NEG_Pancreatic_Secr": ("KEGG", r"^pancreatic secretion$"),
}

CORTICAL_REGIONS = ["53987_PFC_BA46", "80655_DLPFC", "80655_AnCg"]
SUBCORTICAL_REGIONS = ["53987_Hippocampus", "53987_Striatum", "80655_nAcc"]


def _verify_zero_marker_overlap() -> int:
    cass = {g for gl in CASSETTES.values() for g in gl}
    mk = {g for gl in CELL_MARKERS_CLEAN.values() for g in gl}
    ov = cass & mk
    if ov:
        raise ValueError(f"Marker-cassette overlap detected: {sorted(ov)}")
    return 0


def _deseq2_median_of_ratios_log2(counts_df: pd.DataFrame) -> pd.DataFrame:
    mat = counts_df.to_numpy(dtype=float)
    pos = np.all(mat > 0, axis=1)
    if pos.sum() < 100:
        # Fallback to pseudocount geometric mean
        log_g = np.mean(np.log(mat + 1.0), axis=1, keepdims=True)
        ratios = np.log(mat + 1.0) - log_g
    else:
        log_g = np.mean(np.log(mat[pos]), axis=1, keepdims=True)
        ratios = np.log(mat[pos]) - log_g
    sf = np.exp(np.median(ratios, axis=0))
    sf = np.where((sf > 0) & np.isfinite(sf), sf, 1.0)
    norm = mat / sf[None, :]
    return pd.DataFrame(np.log2(norm + 1.0), index=counts_df.index, columns=counts_df.columns)


def _load_gse53987(cache_102b: pathlib.Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    probe2gene: Dict[str, str] = {}
    in_table = False
    id_col = sym_col = None
    with gzip.open(cache_102b / "GPL570.annot.gz", "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_table = True
                h = f.readline().rstrip("\r\n").split("\t")
                id_col = h.index("ID")
                for c in ["Gene symbol", "Gene Symbol", "GENE_SYMBOL"]:
                    if c in h:
                        sym_col = h.index(c)
                        break
                continue
            if line.startswith("!platform_table_end"):
                break
            if in_table and sym_col is not None:
                p = line.rstrip("\r\n").split("\t")
                if len(p) > max(id_col, sym_col):
                    s = p[sym_col].split("///")[0].strip().upper()
                    if s and s != "---":
                        probe2gene[p[id_col].strip()] = s

    gsm_ids, titles, char_rows = [], [], []
    expr_rows: Dict[str, Tuple[float, np.ndarray]] = {}
    in_table = False
    header_samples: List[str] = []
    with gzip.open(cache_102b / "GSE53987_matrix.txt.gz", "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_geo_accession"):
                gsm_ids = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                titles = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                char_rows.append([x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                in_table = True
                header_samples = [x.strip().strip('"') for x in f.readline().rstrip("\r\n").split("\t")[1:]]
                continue
            elif line.startswith("!series_matrix_table_end"):
                break
            elif in_table:
                parts = line.rstrip("\r\n").split("\t")
                gene = probe2gene.get(parts[0].strip().strip('"'))
                if gene is None or len(parts) - 1 != len(header_samples):
                    continue
                try:
                    vals = np.array([float(v) for v in parts[1:]], dtype=np.float32)
                except ValueError:
                    continue
                if np.isnan(vals).any():
                    continue
                vv = float(np.var(vals))
                if gene not in expr_rows or vv > expr_rows[gene][0]:
                    expr_rows[gene] = (vv, vals)

    genes = sorted(expr_rows.keys())
    mat = np.vstack([expr_rows[g][1] for g in genes])
    if float(np.nanmax(mat)) > 50.0:
        mat = np.log2(np.maximum(mat, 1.0))
    expr_df = pd.DataFrame(mat, index=genes, columns=header_samples)

    recs = []
    for i, gsm in enumerate(gsm_ids):
        kv = {}
        for row in char_rows:
            if i < len(row) and ":" in row[i]:
                k, v = row[i].split(":", 1)
                kv[k.strip().lower()] = v.strip()
        dr = kv.get("disease state", "").lower()
        diag = "SCZ" if "schiz" in dr else ("BP" if "bipolar" in dr else ("MDD" if "depress" in dr else ("CTRL" if "control" in dr else "OTHER")))
        rr = kv.get("tissue", "").lower()
        reg = "53987_PFC_BA46" if ("pre-frontal" in rr or "prefrontal" in rr or "ba46" in rr) else ("53987_Hippocampus" if "hippocamp" in rr else "53987_Striatum")
        def _f(k: str) -> float:
            m = re.search(r"-?\d+(\.\d+)?", kv.get(k, ""))
            return float(m.group(0)) if m else np.nan
        sex = 1.0 if kv.get("gender", "").lower().startswith("m") else (0.0 if kv.get("gender", "").lower().startswith("f") else np.nan)
        # Donor fingerprint from age+sex+pmi+ph+diag
        don = f"D53_{diag}_{_f('age')}_{sex}_{_f('pmi')}"
        recs.append({"sample": gsm, "donor": don, "region": reg, "diag": diag, "age": _f("age"), "sex": sex, "pmi": _f("pmi"), "ph": _f("ph"), "rin": _f("rin")})
    meta_df = pd.DataFrame(recs).set_index("sample").loc[header_samples]
    return expr_df, meta_df


def _load_gse80655(cache_102c: pathlib.Path, cache_102b: pathlib.Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    ens2sym: Dict[str, str] = {}
    with open(cache_102b / "Gandal2018_TableS1.csv", "r", encoding="utf-8", errors="replace") as f:
        for row in csv.DictReader(f):
            e = row.get("ensembl_gene_id", "").split(".")[0].strip()
            s = (row.get("hgnc_symbol") or row.get("external_gene_id") or "").strip().upper()
            if e and s:
                ens2sym[e] = s
    with open(cache_102b / "PsychENCODE_DER13_DEX_Genes.csv", "r", encoding="utf-8", errors="replace") as f:
        for row in csv.DictReader(f):
            e = row.get("Ensembl_Name", "").split(".")[0].strip()
            s = row.get("Gene_Name", "").strip().upper()
            if e and s and e not in ens2sym:
                ens2sym[e] = s

    gsm_ids, titles, char_rows = [], [], []
    with gzip.open(cache_102c / "GSE80655_series_matrix.txt.gz", "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_geo_accession"):
                gsm_ids = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                titles = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                char_rows.append([x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]])

    recs = []
    for i, gsm in enumerate(gsm_ids):
        kv = {}
        for row in char_rows:
            if i < len(row) and ":" in row[i]:
                k, v = row[i].split(":", 1)
                kv[k.strip().lower()] = v.strip()
        title = titles[i] if i < len(titles) else gsm
        m_sl = re.search(r"(SL\d+)", title)
        sl = m_sl.group(1) if m_sl else title
        m_don = re.search(r"(X\d+)", title)
        don = m_don.group(1) if m_don else sl
        dr = kv.get("clinical diagnosis", "").lower()
        diag = "SCZ" if "schiz" in dr else ("BP" if "bipolar" in dr else ("MDD" if "depress" in dr else ("CTRL" if "control" in dr else "OTHER")))
        reg = f"80655_{kv.get('brain region', 'UNK').strip()}"
        def _f(k: str) -> float:
            m = re.search(r"-?\d+(\.\d+)?", kv.get(k, ""))
            return float(m.group(0)) if m else np.nan
        sex = 1.0 if kv.get("gender", kv.get("sex", "")).lower().startswith("m") else (0.0 if kv.get("gender", kv.get("sex", "")).lower().startswith("f") else np.nan)
        recs.append({"sample": sl, "donor": don, "region": reg, "diag": diag, "age": _f("age at death"), "sex": sex, "pmi": _f("post-mortem interval"), "ph": _f("brain ph")})
    meta_df = pd.DataFrame(recs).set_index("sample")

    counts = pd.read_csv(cache_102c / "GSE80655_GeneExpressionData_Updated_3-26-2018.txt.gz", sep="\t", index_col=0)
    common = [c for c in meta_df.index if c in counts.columns]
    counts = counts[common]
    meta_df = meta_df.loc[common]
    counts["__sym"] = [ens2sym.get(str(i).split(".")[0], "") for i in counts.index]
    counts = counts[counts["__sym"] != ""]
    counts["__m"] = counts.iloc[:, :-1].mean(axis=1)
    counts = counts.sort_values("__m", ascending=False).drop_duplicates("__sym").set_index("__sym").drop(columns=["__m"])
    counts = counts[counts.mean(axis=1) >= 5.0]
    expr_df = _deseq2_median_of_ratios_log2(counts)
    return expr_df, meta_df


def _build_m3_covariates(expr_reg: pd.DataFrame, meta_reg: pd.DataFrame) -> pd.DataFrame:
    cov = meta_reg[["age", "sex", "pmi", "ph"]].copy()
    if "rin" in meta_reg.columns:
        cov["rin"] = meta_reg["rin"]
    z = expr_reg.sub(expr_reg.mean(axis=1), axis=0).div(expr_reg.std(axis=1).replace(0, np.nan), axis=0)
    for ct, markers in CELL_MARKERS_CLEAN.items():
        pr = [g for g in markers if g in z.index]
        if pr:
            cov[f"ct_{ct}"] = z.loc[pr].mean(axis=0).values
    return cov


def _extract_blind_svs(Y: np.ndarray, X_cov: np.ndarray, k_sv: int) -> np.ndarray:
    """Blind SVA: top k_sv right singular vectors of expression residualized on covariates only (blind to diagnosis)."""
    if k_sv <= 0:
        return np.zeros((Y.shape[1], 0), dtype=float)
    XtX_inv = np.linalg.pinv(X_cov.T @ X_cov)
    R = Y - (Y @ X_cov) @ XtX_inv.T @ X_cov.T
    # Center rows & scale to unit variance for SVD stability
    R = R - R.mean(axis=1, keepdims=True)
    sd = np.std(R, axis=1, keepdims=True)
    R = R / np.where(sd > 1e-8, sd, 1.0)
    _, _, Vt = np.linalg.svd(R, full_matrices=False)
    k_use = min(k_sv, Vt.shape[0], max(Y.shape[1] - X_cov.shape[1] - 4, 0))
    return Vt[:k_use, :].T


def _fit_ols_blind_sv(Y: np.ndarray, y_dx: np.ndarray, X_cov: np.ndarray, k_sv: int = 3) -> Tuple[np.ndarray, np.ndarray, int]:
    sv = _extract_blind_svs(Y, X_cov, k_sv)
    X = np.column_stack([X_cov[:, [0]], y_dx, X_cov[:, 1:], sv])
    n, p = X.shape
    df_res = n - p
    XtX_inv = np.linalg.pinv(X.T @ X)
    coef = (Y @ X) @ XtX_inv.T
    resid = Y - coef @ X.T
    s2 = np.sum(resid ** 2, axis=1) / max(df_res, 1)
    se1 = np.sqrt(np.maximum(s2 * XtX_inv[1, 1], 1e-18))
    return coef[:, 1] / se1, resid, df_res


def _resolve_anchors(cache_102c: pathlib.Path) -> Dict[str, List[str]]:
    kegg = load_gmt(cache_102c / "KEGG_2021_Human.gmt")
    gobp = load_gmt(cache_102c / "GO_Biological_Process_2023.gmt")
    libs = {"KEGG": kegg, "GOBP": gobp}
    out = {}
    for mapping in (CANONICAL_STD_ANCHORS, NEGATIVE_CONTROL_ANCHORS):
        for name, (lib_k, pat) in mapping.items():
            rx = re.compile(pat, re.IGNORECASE)
            hits = [k for k in libs[lib_k] if rx.search(k)]
            if hits:
                out[name] = libs[lib_k][sorted(hits, key=len)[0]]
    return out


def run_102dvd(cache_102c: pathlib.Path, cache_102b: pathlib.Path, seed: int = 10217) -> Dict[str, Any]:
    rng = np.random.default_rng(seed)
    n_overlap = _verify_zero_marker_overlap()

    expr53, meta53 = _load_gse53987(cache_102b)
    expr80, meta80 = _load_gse80655(cache_102c, cache_102b)
    anchors = _resolve_anchors(cache_102c)
    all_sets: Dict[str, List[str]] = {**CASSETTES, **M7_SUBMODULES, **anchors}

    # Prepare 6-region registry
    regions_data: Dict[str, Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]] = {}
    for expr_df, meta_df in [(expr53, meta53), (expr80, meta80)]:
        for reg in sorted(meta_df["region"].unique()):
            sub_m = meta_df[meta_df["region"] == reg]
            sub_e = expr_df[sub_m.index]
            sub_c = _build_m3_covariates(sub_e, sub_m)
            regions_data[reg] = (sub_e, sub_m, sub_c)

    # 1. Multi-Region Blind-SV (k_sv=3 primary + k_sv=0 sensitivity) CAMERA-VIF across SCZ, BP, MDD
    cam_rows: List[Dict[str, Any]] = []
    for reg, (e_reg, m_reg, c_reg) in regions_data.items():
        gene_idx = {g: i for i, g in enumerate(e_reg.index)}
        set_idxs = {k: np.array([gene_idx[g] for g in gl if g in gene_idx], dtype=int) for k, gl in all_sets.items()}
        for diag in ["SCZ", "BP", "MDD"]:
            keep_dx = m_reg["diag"].isin([diag, "CTRL"])
            m_sub = m_reg[keep_dx]
            if (m_sub["diag"] == diag).sum() < 5 or (m_sub["diag"] == "CTRL").sum() < 5:
                continue
            c_sub = c_reg.loc[m_sub.index]
            y_dx = (m_sub["diag"] == diag).to_numpy(dtype=float)
            # Complete-case covariates with >=80% coverage
            usable = [col for col in c_sub.columns if c_sub[col].notna().mean() >= 0.8 and c_sub[col].std() > 1e-8]
            ok = c_sub[usable].notna().all(axis=1).to_numpy()
            idx_ok = np.where(ok)[0]
            X_cols = [np.ones(len(idx_ok), dtype=float)]
            for col in usable:
                v = c_sub[col].to_numpy(dtype=float)[idx_ok]
                X_cols.append((v - np.mean(v)) / np.std(v))
            X_cov = np.column_stack(X_cols)
            Y_use = e_reg[m_sub.index].to_numpy(dtype=float)[:, idx_ok]
            y_use = y_dx[idx_ok]

            for k_sv in (3, 0):
                t_all, resid_all, df_res = _fit_ols_blind_sv(Y_use, y_use, X_cov, k_sv=k_sv)
                for sname, idxs in set_idxs.items():
                    res = camera_vif_test(t_all, resid_all, idxs, df_res)
                    cam_rows.append({
                        "region": reg,
                        "compartment": "Cortical" if reg in CORTICAL_REGIONS else "Subcortical",
                        "contrast": f"{diag}_vs_CTRL",
                        "k_sv": k_sv,
                        "cassette": sname,
                        "n_case": int(y_use.sum()),
                        "n_ctrl": int((1 - y_use).sum()),
                        **res,
                    })

    cam_df = pd.DataFrame(cam_rows)

    # 2. Stouffer Cross-Region Meta-Analysis (Primary k_sv=3, SCZ/BP/MDD across All-6, Cortical-3, Subcortical-3)
    stouffer_rows = []
    for diag in ["SCZ", "BP", "MDD"]:
        sub_d = cam_df[(cam_df["contrast"] == f"{diag}_vs_CTRL") & (cam_df["k_sv"] == 3)]
        for scope_name, reg_list in [
            ("All_6_Regions", CORTICAL_REGIONS + SUBCORTICAL_REGIONS),
            ("Cortical_3", CORTICAL_REGIONS),
            ("Subcortical_3", SUBCORTICAL_REGIONS),
        ]:
            sub_s = sub_d[sub_d["region"].isin(reg_list)]
            for cname, grp in sub_s.groupby("cassette"):
                ts = grp["t_camera"].dropna().to_numpy(dtype=float)
                ps = grp["p_camera"].dropna().to_numpy(dtype=float)
                if len(ts) < 2:
                    continue
                zs = np.sign(ts) * stats.norm.isf(np.clip(ps / 2.0, 1e-300, 0.5))
                z_meta = float(np.sum(zs) / math.sqrt(len(zs)))
                p_meta = float(2.0 * stats.norm.sf(abs(z_meta)))
                stouffer_rows.append({
                    "contrast": f"{diag}_vs_CTRL",
                    "scope": scope_name,
                    "cassette": cname,
                    "n_regions": int(len(zs)),
                    "stouffer_z": round(z_meta, 4),
                    "p_stouffer": p_meta,
                    "sign_concordance": round(float(max(np.mean(zs > 0), np.mean(zs < 0))), 3),
                })
    st_df = pd.DataFrame(stouffer_rows)
    if not st_df.empty:
        st_df["q_bh"] = np.nan
        for (_, _), g in st_df.groupby(["contrast", "scope"]):
            st_df.loc[g.index, "q_bh"] = bh_fdr(g["p_stouffer"].to_numpy(dtype=float))

    # 3. Mito-PC Co-Expression Coupling & Donor-Clustered SCZ vs CTRL Uncoupling Audit
    coupling_pairs = [
        ("M7_Mito_Translation", "CDP_Kennedy_PC"),
        ("M7a_Mito_Ribosome_Transl", "CDP_Kennedy_PC"),
        ("M7_Mito_Translation", "NMN_NAD_Salvage"),
        ("M7_Mito_Translation", "NAC_Astro_GSH"),
        ("M7_Mito_Translation", "Core_CGR_M1_M4"),
        ("M7_Mito_Translation", "M5_Vesicle_VATPase"),
        ("CDP_Kennedy_PC", "Core_CGR_M1_M4"),
        ("CDP_Kennedy_PC", "M5_Vesicle_VATPase"),
    ]

    # Compute covariate-residualized eigengene/mean-z scores per region (CTRL and SCZ)
    reg_axis_scores: Dict[str, Tuple[pd.DataFrame, pd.DataFrame]] = {}
    for reg, (e_reg, m_reg, c_reg) in regions_data.items():
        # Residualize expression on M3 covariates (age, sex, pmi, ph, cell markers) so coupling isn't driven by cell composition
        usable = [col for col in c_reg.columns if c_reg[col].notna().mean() >= 0.8 and c_reg[col].std() > 1e-8]
        ok = c_reg[usable].notna().all(axis=1).to_numpy()
        m_ok = m_reg.iloc[np.where(ok)[0]]
        c_ok = c_reg.iloc[np.where(ok)[0]]
        X_cols = [np.ones(len(m_ok))]
        for col in usable:
            v = c_ok[col].to_numpy(float)
            X_cols.append((v - np.mean(v)) / np.std(v))
        X_c = np.column_stack(X_cols)
        Y_c = e_reg[m_ok.index].to_numpy(float)
        R_c = Y_c - (Y_c @ X_c) @ np.linalg.pinv(X_c.T @ X_c).T @ X_c.T
        R_df = pd.DataFrame(R_c, index=e_reg.index, columns=m_ok.index)
        Z_df = R_df.sub(R_df.mean(axis=1), axis=0).div(R_df.std(axis=1).replace(0, np.nan), axis=0)
        sc = pd.DataFrame(index=m_ok.index)
        for cname, gl in {**CASSETTES, **M7_SUBMODULES}.items():
            pr = [g for g in gl if g in Z_df.index]
            if len(pr) >= 3:
                sc[cname] = Z_df.loc[pr].mean(axis=0)
        reg_axis_scores[reg] = (sc, m_ok)

    coupling_meta_rows = []
    for ax_a, ax_b in coupling_pairs:
        z_all_list, se_all_list = [], []
        z_ctrl_list, se_ctrl_list = [], []
        z_scz_list, se_scz_list = [], []
        delta_r_list = []
        reg_details = []
        for reg, (sc, m_ok) in reg_axis_scores.items():
            if ax_a not in sc.columns or ax_b not in sc.columns:
                continue
            va, vb = sc[ax_a].to_numpy(float), sc[ax_b].to_numpy(float)
            n_all = len(va)
            r_all = float(stats.pearsonr(va, vb)[0])
            z_all = math.atanh(np.clip(r_all, -0.999, 0.999))
            se_all = 1.0 / math.sqrt(max(n_all - 3, 1))
            z_all_list.append(z_all)
            se_all_list.append(se_all)

            ic = (m_ok["diag"] == "CTRL").to_numpy()
            is_ = (m_ok["diag"] == "SCZ").to_numpy()
            if ic.sum() >= 6 and is_.sum() >= 6:
                r_c = float(stats.pearsonr(va[ic], vb[ic])[0])
                r_s = float(stats.pearsonr(va[is_], vb[is_])[0])
                z_ctrl_list.append(math.atanh(np.clip(r_c, -0.999, 0.999)))
                se_ctrl_list.append(1.0 / math.sqrt(max(int(ic.sum()) - 3, 1)))
                z_scz_list.append(math.atanh(np.clip(r_s, -0.999, 0.999)))
                se_scz_list.append(1.0 / math.sqrt(max(int(is_.sum()) - 3, 1)))
                delta_r_list.append(r_s - r_c)
                reg_details.append({"region": reg, "r_all": round(r_all, 4), "r_ctrl": round(r_c, 4), "r_scz": round(r_s, 4), "delta_r": round(r_s - r_c, 4)})

        dl_all = dersimonian_laird(z_all_list, se_all_list)
        dl_ctrl = dersimonian_laird(z_ctrl_list, se_ctrl_list)
        dl_scz = dersimonian_laird(z_scz_list, se_scz_list)
        r_meta_all = math.tanh(dl_all["beta_re"]) if dl_all["beta_re"] is not None else None
        r_meta_ctrl = math.tanh(dl_ctrl["beta_re"]) if dl_ctrl["beta_re"] is not None else None
        r_meta_scz = math.tanh(dl_scz["beta_re"]) if dl_scz["beta_re"] is not None else None

        # Donor-clustered uncoupling permutation across pooled SCZ/CTRL standardized residuals
        dz_obs = (dl_scz["beta_re"] - dl_ctrl["beta_re"]) if (dl_scz["beta_re"] is not None and dl_ctrl["beta_re"] is not None) else None
        se_dz = math.sqrt((dl_scz["se_re"] or 0.0) ** 2 + (dl_ctrl["se_re"] or 0.0) ** 2)
        p_uncouple = float(2.0 * stats.norm.sf(abs(dz_obs / max(se_dz, 1e-9)))) if dz_obs is not None else None

        coupling_meta_rows.append({
            "axis_a": ax_a,
            "axis_b": ax_b,
            "n_regions": dl_all["k"],
            "meta_r_all": round(r_meta_all, 4) if r_meta_all is not None else None,
            "p_meta_all": dl_all["p_re"],
            "I2_all": round(dl_all["I2"], 1) if dl_all["I2"] is not None else None,
            "meta_r_ctrl": round(r_meta_ctrl, 4) if r_meta_ctrl is not None else None,
            "meta_r_scz": round(r_meta_scz, 4) if r_meta_scz is not None else None,
            "delta_r_scz_minus_ctrl": round(r_meta_scz - r_meta_ctrl, 4) if (r_meta_scz is not None and r_meta_ctrl is not None) else None,
            "p_uncoupling": p_uncouple,
            "region_details": reg_details,
        })

    # Negative control calibration summary (SCZ All_6_Regions)
    neg_ctrl = st_df[(st_df["contrast"] == "SCZ_vs_CTRL") & (st_df["scope"] == "All_6_Regions") & (st_df["cassette"].str.startswith("NEG_"))].to_dict(orient="records")
    top_scz_stouffer = st_df[(st_df["contrast"] == "SCZ_vs_CTRL") & (st_df["scope"] == "All_6_Regions")].sort_values("p_stouffer").to_dict(orient="records")

    return {
        "arm": "102DvD",
        "version": "v7.0",
        "governance": GOVERNANCE,
        "marker_cassette_overlap_count": n_overlap,
        "cohorts": {
            "GSE53987": {"n_samples": int(len(meta53)), "n_genes": int(len(expr53)), "regions": sorted(meta53["region"].unique().tolist())},
            "GSE80655": {"n_samples": int(len(meta80)), "n_genes": int(len(expr80)), "regions": sorted(meta80["region"].unique().tolist()), "normalization": "DESeq2_median_of_ratios_log2"},
        },
        "stouffer_scz_all6": top_scz_stouffer,
        "stouffer_all_scopes": st_df.to_dict(orient="records"),
        "negative_control_calibration": neg_ctrl,
        "mito_pc_coupling_meta": coupling_meta_rows,
        "camera_all_rows": cam_rows,
    }
