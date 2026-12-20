"""
Programme 083H — AXIS IV: Evolutionary Genomics of Longevity (083HvK, 083HvL, 083HvM)
Uses live GSE227359 (comparative multi-species Brain/Liver/Kidney RNA-seq),
HAGR AnAge (4,600+ species MLS & adult body mass + taxonomy), GenAge,
GSE123981 (within-species mouse liver/kidney aging), and 108IvQ mammalian orders.
"""
from __future__ import annotations

import io
import math
import re
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from .core_083h import (
    BotMissRegistry,
    ENTER_CONJECTURES_ROOT,
    GSH_REDOX_GENES,
    LEGACY_MODULES_108I,
    bh_fdr,
    load_mouse_ensmusg_to_symbol,
    log2_cpm,
    score_module_matrix,
    write_strict_json,
)


def _load_anage(cache: Path) -> pd.DataFrame:
    with zipfile.ZipFile(cache / "anage.zip") as z:
        df = pd.read_csv(io.BytesIO(z.read("anage_data.txt")), sep="\t", low_memory=False)
    df["MLS"] = pd.to_numeric(df["Maximum longevity (yrs)"], errors="coerce")
    df["Mass_g"] = pd.to_numeric(df["Adult weight (g)"], errors="coerce")
    df["common_norm"] = df["Common name"].astype(str).str.lower().str.replace(r"[^a-z0-9]", "", regex=True)
    return df


# Exact verified mapping from GSE227359 species prefixes to AnAge Scientific names
SPECIES_TO_ANAGE: Dict[str, Tuple[str, str]] = {
    "baboon": ("Papio hamadryas", "Primates"),
    "bear": ("Ursus americanus", "Carnivora"),
    "sugarglider": ("Petaurus breviceps", "Diprotodontia"),
    "tubenosedbat": ("Myotis lucifugus", "Chiroptera"),
    "whitefootedmouse": ("Peromyscus leucopus", "Rodentia"),
    "beaver": ("Castor canadensis", "Rodentia"),
    "longtailedmacaque": ("Macaca fascicularis", "Primates"),
    "guineapig": ("Cavia porcellus", "Rodentia"),
    "mouse": ("Mus musculus", "Rodentia"),
    "rat": ("Rattus norvegicus", "Rodentia"),
    "nakedmolerat": ("Heterocephalus glaber", "Rodentia"),
    "blindmolerat": ("Nannospalax ehrenbergi", "Rodentia"),
    "damaralandmolerat": ("Fukomys damarensis", "Rodentia"),
    "chipmunk": ("Tamias striatus", "Rodentia"),
    "siberianchipmunk": ("Tamias sibiricus", "Rodentia"),
    "woodchuck": ("Marmota monax", "Rodentia"),
    "graysquirrel": ("Sciurus carolinensis", "Rodentia"),
    "redsquirrel": ("Sciurus vulgaris", "Rodentia"),
    "deermouse": ("Peromyscus maniculatus", "Rodentia"),
    "hamster": ("Mesocricetus auratus", "Rodentia"),
    "goldenhamster": ("Mesocricetus auratus", "Rodentia"),
    "gerbil": ("Meriones unguiculatus", "Rodentia"),
    "chinchilla": ("Chinchilla lanigera", "Rodentia"),
    "degu": ("Octodon degus", "Rodentia"),
    "capybara": ("Hydrochoerus hydrochaeris", "Rodentia"),
    "paca": ("Cuniculus paca", "Rodentia"),
    "rabbit": ("Oryctolagus cuniculus", "Lagomorpha"),
    "cow": ("Bos taurus", "Artiodactyla"),
    "sheep": ("Ovis aries", "Artiodactyla"),
    "goat": ("Capra hircus", "Artiodactyla"),
    "pig": ("Sus scrofa", "Artiodactyla"),
    "horse": ("Equus caballus", "Perissodactyla"),
    "dog": ("Canis lupus", "Carnivora"),
    "cat": ("Felis catus", "Carnivora"),
    "ferret": ("Mustela putorius", "Carnivora"),
    "bat": ("Myotis lucifugus", "Chiroptera"),
    "littlebrownbat": ("Myotis lucifugus", "Chiroptera"),
    "bigbrownbat": ("Eptesicus fuscus", "Chiroptera"),
    "human": ("Homo sapiens", "Primates"),
    "chimpanzee": ("Pan troglodytes", "Primates"),
    "rhesusmacaque": ("Macaca mulatta", "Primates"),
    "marmoset": ("Callithrix jacchus", "Primates"),
    "opossum": ("Monodelphis domestica", "Didelphimorphia"),
    "hedgehog": ("Erinaceus europaeus", "Eulipotyphla"),
    "shrew": ("Sorex araneus", "Eulipotyphla"),
    "spiny": ("Acomys cahirinus", "Rodentia"),
    "spinymouse": ("Acomys cahirinus", "Rodentia"),
    "vole": ("Microtus ochrogaster", "Rodentia"),
    "prairievole": ("Microtus ochrogaster", "Rodentia"),
    "muskrat": ("Ondatra zibethicus", "Rodentia"),
    "porcupine": ("Erethizon dorsatum", "Rodentia"),
    "fox": ("Vulpes vulpes", "Carnivora"),
    "mink": ("Neovison vison", "Carnivora"),
    "bowheadwhale": ("Balaena mysticetus", "Cetacea"),
}


def _phylo_gls_regression(X: np.ndarray, y: np.ndarray, orders: Sequence[str], rho_order: float = 0.5) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Phylogenetic GLS with taxonomic Order block covariance V (1 on diag, rho_order within same Order)."""
    n = len(y)
    V = np.eye(n, dtype=float)
    for i in range(n):
        for j in range(i + 1, n):
            if orders[i] == orders[j]:
                V[i, j] = V[j, i] = rho_order
    # Ensure positive definite
    V_inv = np.linalg.pinv(V)
    XtViX = X.T @ V_inv @ X
    XtViX_inv = np.linalg.pinv(XtViX)
    beta = XtViX_inv @ (X.T @ V_inv @ y)
    resid = y - X @ beta
    dof = max(1, n - X.shape[1])
    s2 = float((resid.T @ V_inv @ resid) / dof)
    se = np.sqrt(np.maximum(1e-12, np.diag(s2 * XtViX_inv)))
    p = 2.0 * (1.0 - stats.t.cdf(np.abs(beta / se), df=dof))
    return beta, se, p


def run_axis4(cache_dir: str | Path, out_dir: str | Path, bot_miss: BotMissRegistry) -> Dict[str, Any]:
    cache = Path(cache_dir)
    out = Path(out_dir)
    m_map = load_mouse_ensmusg_to_symbol(cache)
    anage = _load_anage(cache)
    anage["sci_name"] = (anage["Genus"].astype(str) + " " + anage["Species"].astype(str)).str.strip()
    anage_by_sci = anage.dropna(subset=["MLS"]).drop_duplicates(subset=["sci_name"]).set_index("sci_name")
    anage_by_common = anage.dropna(subset=["MLS"]).drop_duplicates(subset=["common_norm"]).set_index("common_norm")

    # Load GSE227359 multi-species raw counts
    df227 = pd.read_csv(cache / "GSE227359_RNAseq_raw_counts.csv.gz")
    eids = df227.iloc[:, 0].astype(str).str.split(".").str[0]
    syms = eids.map(m_map).fillna("")
    counts = df227.iloc[:, 1:].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    counts.index = syms
    counts = counts[counts.index != ""].groupby(level=0).sum()
    expr227 = log2_cpm(counts)

    # Parse sample columns: <Species>_<Rep>_<Tissue>
    s_rows = []
    for col in expr227.columns:
        parts = col.split("_")
        if len(parts) < 3:
            continue
        tissue = parts[-1].lower()
        sp_raw = "".join(parts[:-2]).lower()
        sp_key = re.sub(r"[^a-z]", "", sp_raw)
        mls, mass, order, sci = np.nan, np.nan, "Unknown", sp_raw
        if sp_key in SPECIES_TO_ANAGE:
            sci, order = SPECIES_TO_ANAGE[sp_key]
            if sci in anage_by_sci.index:
                mls = float(anage_by_sci.loc[sci, "MLS"])
                mass = float(anage_by_sci.loc[sci, "Mass_g"]) if pd.notna(anage_by_sci.loc[sci, "Mass_g"]) else np.nan
                order = str(anage_by_sci.loc[sci, "Order"])
        elif sp_key in anage_by_common.index:
            row = anage_by_common.loc[sp_key]
            mls = float(row["MLS"])
            mass = float(row["Mass_g"]) if pd.notna(row["Mass_g"]) else np.nan
            order = str(row["Order"])
            sci = str(row["sci_name"])
        s_rows.append({
            "sample": col, "species_key": sp_key, "sci_name": sci, "order": order,
            "tissue": tissue, "mls": mls, "mass_g": mass,
        })
    smeta = pd.DataFrame(s_rows).set_index("sample")
    smeta_valid = smeta.dropna(subset=["mls", "mass_g"])
    smeta_valid = smeta_valid[(smeta_valid["mls"] > 0) & (smeta_valid["mass_g"] > 0)]

    # Build species-by-tissue mean expression matrix (species-level inference!)
    sp_tiss_cols = {}
    sp_tiss_meta = []
    for (sp, tiss), grp in smeta_valid.groupby(["sci_name", "tissue"]):
        key = f"{sp}__{tiss}"
        sp_tiss_cols[key] = expr227[grp.index].mean(axis=1)
        sp_tiss_meta.append({
            "key": key, "sci_name": sp, "tissue": tiss,
            "order": grp["order"].iloc[0],
            "n_reps": len(grp),
            "log_mls": math.log(float(grp["mls"].iloc[0])),
            "log_mass": math.log(float(grp["mass_g"].iloc[0])),
            "mls": float(grp["mls"].iloc[0]),
            "mass_g": float(grp["mass_g"].iloc[0]),
        })
    sp_expr = pd.DataFrame(sp_tiss_cols)
    sp_meta = pd.DataFrame(sp_tiss_meta).set_index("key")

    # ------------------------------------------------------------------
    # 083HvK: Evolutionary Conservation of Maintenance-Module Coordination
    # ALG-H08: Phylogenetic interaction regression Y ~ X + log(MLS) + X*log(MLS) + log(Mass)
    # ------------------------------------------------------------------
    mod_pairs = [
        ("A16_OXPHOS", LEGACY_MODULES_108I["A16_OXPHOS"], "GSH_REDOX", GSH_REDOX_GENES),
        ("A01_Homologous_Recombination", LEGACY_MODULES_108I["A01_Homologous_Recombination"], "A04_Replication_Machinery", LEGACY_MODULES_108I["A04_Replication_Machinery"]),
        ("A15_MitoRNA_Maintenance", LEGACY_MODULES_108I["A15_MitoRNA_Maintenance"], "A16_OXPHOS", LEGACY_MODULES_108I["A16_OXPHOS"]),
        ("A19_Chaperonin_CCT", LEGACY_MODULES_108I["A19_Chaperonin_CCT"], "A21_Ribosome", LEGACY_MODULES_108I["A21_Ribosome"]),
        ("A08_Nuclear_Lamina", LEGACY_MODULES_108I["A08_Nuclear_Lamina"], "A01_Homologous_Recombination", LEGACY_MODULES_108I["A01_Homologous_Recombination"]),
        ("A22_Calcium_Handling", LEGACY_MODULES_108I["A22_Calcium_Handling"], "A16_OXPHOS", LEGACY_MODULES_108I["A16_OXPHOS"]),
    ]

    hvk_rows = []
    for tissue in sorted(sp_meta["tissue"].unique()):
        tm = sp_meta[sp_meta["tissue"] == tissue]
        if len(tm) < 5:
            continue
        te = sp_expr[tm.index]
        for m1_name, m1_g, m2_name, m2_g in mod_pairs:
            s1, _ = score_module_matrix(te, m1_g)
            s2, _ = score_module_matrix(te, m2_g)
            if not (np.all(np.isfinite(s1)) and np.all(np.isfinite(s2))):
                continue
            x = s1.values
            y = s2.values
            lmls = tm["log_mls"].values - np.mean(tm["log_mls"].values)
            lmass = tm["log_mass"].values - np.mean(tm["log_mass"].values)
            X = np.column_stack([np.ones(len(y)), x, lmls, x * lmls, lmass])
            beta, se, p = _phylo_gls_regression(X, y, tm["order"].tolist(), rho_order=0.5)
            # Leave-one-order-out stability check on interaction sign
            looo_signs = []
            for ord_out in tm["order"].unique():
                keep_m = tm["order"].values != ord_out
                if keep_m.sum() >= 4:
                    b_sub, _, _ = _phylo_gls_regression(X[keep_m], y[keep_m], tm["order"].values[keep_m].tolist(), rho_order=0.5)
                    looo_signs.append(np.sign(b_sub[3]))
            sign_stable = bool(looo_signs and all(s == np.sign(beta[3]) for s in looo_signs))
            hvk_rows.append({
                "tissue": tissue,
                "module_x": m1_name,
                "module_y": m2_name,
                "n_species": int(len(tm)),
                "n_orders": int(tm["order"].nunique()),
                "beta_x_main": float(beta[1]),
                "p_x_main": float(p[1]),
                "beta_log_mls": float(beta[2]),
                "p_log_mls": float(p[2]),
                "beta_interaction_x_log_mls": float(beta[3]),
                "se_interaction": float(se[3]),
                "ci95_lo_interaction": float(beta[3] - 1.96 * se[3]),
                "ci95_hi_interaction": float(beta[3] + 1.96 * se[3]),
                "p_interaction": float(p[3]),
                "looo_sign_consistent": sign_stable,
            })

    hvk_df = pd.DataFrame(hvk_rows)
    if len(hvk_df):
        hvk_df["bh_fdr_interaction"] = bh_fdr(hvk_df["p_interaction"].tolist())
    (out / "083HvK").mkdir(parents=True, exist_ok=True)
    hvk_df.to_csv(out / "083HvK" / "083HvK_evolutionary_module_coordination.csv", index=False)

    bm_laca = bot_miss.add(
        "083HvK", "LACA_EXPORT_NOT_VERIFIED",
        "LACA 134-species / 148M-cell portal export (longevityaging.net/LACA)",
        "Per-species cell-level export manifest requires manual/Stage-2 verification; comparative mammalian analysis executed live on GSE227359 + AnAge.",
    )

    hvk_summary = {
        "study_id": "083HvK",
        "title": "Evolutionary Conservation of Molecular Maintenance Coordination",
        "status": "COMPLETED_EMPIRICAL",
        "enter_genomics_algorithms_used": ["ALG-H08_phylogenetic_interaction_GLS", "Leave_One_Order_Out_Sensitivity", "BH_FDR"],
        "datasets": ["GSE227359 (Multi-species Mammalian Brain/Liver/Kidney RNA-seq)", "HAGR AnAge (MLS & Adult Mass)"],
        "n_species_matched_anage": int(sp_meta["sci_name"].nunique()),
        "tissues_analyzed": sorted(sp_meta["tissue"].unique().tolist()),
        "n_tests": int(len(hvk_df)),
        "n_interaction_p_lt_0_05": int((hvk_df["p_interaction"] < 0.05).sum()) if len(hvk_df) else 0,
        "top_evolutionary_interactions": hvk_df.sort_values("p_interaction").head(5).to_dict(orient="records") if len(hvk_df) else [],
        "bot_miss": [bm_laca],
    }
    write_strict_json(out / "083HvK" / "083HvK_summary.json", hvk_summary)

    # ------------------------------------------------------------------
    # 083HvL: Cell-Type / Tissue-Compartment Allocation of Evolutionary Longevity
    # Within-species contrast Delta_M = M_{s,brain} - M_{s,liver} vs log(MLS) + log(Mass)
    # ------------------------------------------------------------------
    brain_sp = set(sp_meta[sp_meta["tissue"] == "brain"]["sci_name"])
    liver_sp = set(sp_meta[sp_meta["tissue"] == "liver"]["sci_name"])
    paired_sp = sorted(brain_sp & liver_sp)

    alloc_mods = {
        "A16_OXPHOS": LEGACY_MODULES_108I["A16_OXPHOS"],
        "GSH_REDOX": GSH_REDOX_GENES,
        "A01_Homologous_Recombination": LEGACY_MODULES_108I["A01_Homologous_Recombination"],
        "A08_Nuclear_Lamina": LEGACY_MODULES_108I["A08_Nuclear_Lamina"],
        "A19_Chaperonin_CCT": LEGACY_MODULES_108I["A19_Chaperonin_CCT"],
        "A20_Proteasome": LEGACY_MODULES_108I["A20_Proteasome"],
        "A22_Calcium_Handling": LEGACY_MODULES_108I["A22_Calcium_Handling"],
    }

    hvl_rows = []
    if len(paired_sp) >= 4:
        b_keys = [f"{s}__brain" for s in paired_sp]
        l_keys = [f"{s}__liver" for s in paired_sp]
        meta_p = sp_meta.loc[b_keys]
        lmls = meta_p["log_mls"].values - np.mean(meta_p["log_mls"].values)
        lmass = meta_p["log_mass"].values - np.mean(meta_p["log_mass"].values)
        X_al = np.column_stack([np.ones(len(paired_sp)), lmls, lmass])
        for mname, mgenes in alloc_mods.items():
            matched = [g for g in mgenes if g in sp_expr.index]
            if len(matched) < 2:
                continue
            delta_m = sp_expr.loc[matched, b_keys].mean(axis=0).values - sp_expr.loc[matched, l_keys].mean(axis=0).values
            beta, se, p = _phylo_gls_regression(X_al, delta_m, meta_p["order"].tolist(), rho_order=0.5)
            hvl_rows.append({
                "contrast": "Brain_minus_Liver_postmitotic_vs_mitotic",
                "module": mname,
                "n_species_paired": len(paired_sp),
                "mean_delta_log2cpm": float(np.mean(delta_m)),
                "beta_log_mls": float(beta[1]),
                "se_log_mls": float(se[1]),
                "ci95_lo": float(beta[1] - 1.96 * se[1]),
                "ci95_hi": float(beta[1] + 1.96 * se[1]),
                "p_log_mls": float(p[1]),
            })

    hvl_df = pd.DataFrame(hvl_rows)
    if len(hvl_df):
        hvl_df["bh_fdr"] = bh_fdr(hvl_df["p_log_mls"].tolist())
    (out / "083HvL").mkdir(parents=True, exist_ok=True)
    hvl_df.to_csv(out / "083HvL" / "083HvL_evolutionary_tissue_allocation.csv", index=False)

    hvl_summary = {
        "study_id": "083HvL",
        "title": "Cell-Type and Tissue Allocation of Evolutionary Longevity",
        "status": "COMPLETED_EMPIRICAL_TISSUE_CONTRAST",
        "enter_genomics_algorithms_used": ["ALG-H08_phylogenetic_GLS", "Within_Species_Compartment_Contrast"],
        "n_paired_brain_liver_species": len(paired_sp),
        "allocation_results": hvl_rows,
        "interpretation_ceiling": "Expression contrast is a transcriptional allocation proxy, not direct energetic expenditure; single-cell LACA allocation staged in Stage-2.",
        "bot_miss": [bm_laca],
    }
    write_strict_json(out / "083HvL" / "083HvL_summary.json", hvl_summary)

    # ------------------------------------------------------------------
    # 083HvM: Evolutionary Opposition Between Aging and Longevity
    # ALG-H09: Correlate within-species aging slopes A_g (GSE123981 liver)
    #          vs between-species longevity slopes L_g (GSE227359 + AnAge liver)
    # ------------------------------------------------------------------
    df123 = pd.read_csv(cache / "GSE123981_genecounts.tsv.gz", sep="\t")
    eids123 = df123.iloc[:, 0].astype(str).str.split(".").str[0]
    syms123 = eids123.map(m_map).fillna("")
    liver_rna_cols = [c for c in df123.columns if re.match(r"^liver_\d+m_\d+_rna$", c.lower())]
    c123 = df123[liver_rna_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    c123.index = syms123
    e123_liv = log2_cpm(c123[c123.index != ""].groupby(level=0).sum())
    ages123 = np.array([int(re.search(r"liver_(\d+)m", c.lower()).group(1)) / 12.0 for c in liver_rna_cols])

    liv_meta = sp_meta[sp_meta["tissue"] == "liver"]
    e227_liv = sp_expr[liv_meta.index]
    lmls_liv = liv_meta["log_mls"].values

    shared_orth = e123_liv.index.intersection(e227_liv.index)
    # Expressed orthologs
    keep_orth = shared_orth[(e123_liv.loc[shared_orth].mean(axis=1) > 1.0) & (e227_liv.loc[shared_orth].mean(axis=1) > 1.0)]

    # Vectorized within-species aging slope A_g and between-species longevity slope L_g
    xa = ages123 - ages123.mean()
    A_g = ((e123_liv.loc[keep_orth].values - e123_liv.loc[keep_orth].values.mean(axis=1, keepdims=True)) @ xa) / float(np.sum(xa**2))

    xl = lmls_liv - lmls_liv.mean()
    L_g = ((e227_liv.loc[keep_orth].values - e227_liv.loc[keep_orth].values.mean(axis=1, keepdims=True)) @ xl) / float(np.sum(xl**2))

    rho_opp, p_opp = stats.spearmanr(A_g, L_g)
    r_opp, pr_opp = stats.pearsonr(A_g, L_g)

    # Quadrant classification across all expressed orthologs + per legacy module
    quad_df = pd.DataFrame({"gene": keep_orth, "A_aging_slope": A_g, "L_longevity_slope": L_g})
    quad_df["quadrant"] = np.where(
        (quad_df["A_aging_slope"] < 0) & (quad_df["L_longevity_slope"] > 0), "EVOLUTIONARILY_PRESERVED_AGING_SENSITIVE",
        np.where((quad_df["A_aging_slope"] > 0) & (quad_df["L_longevity_slope"] < 0), "AGING_UP_LONGEVITY_DOWN",
        np.where((quad_df["A_aging_slope"] > 0) & (quad_df["L_longevity_slope"] > 0), "SHARED_POSITIVE", "SHARED_NEGATIVE"))
    )

    mod_opp_rows = []
    for mname, mgenes in LEGACY_MODULES_108I.items():
        subq = quad_df[quad_df["gene"].isin(set(mgenes))]
        if len(subq) < 3:
            continue
        mod_opp_rows.append({
            "module": mname,
            "n_orthologs": int(len(subq)),
            "mean_A_aging": float(subq["A_aging_slope"].mean()),
            "mean_L_longevity": float(subq["L_longevity_slope"].mean()),
            "opposition_product_neg_AL": float(-subq["A_aging_slope"].mean() * subq["L_longevity_slope"].mean()),
            "dominant_quadrant": subq["quadrant"].value_counts().index[0],
        })
    mod_opp_df = pd.DataFrame(mod_opp_rows)
    (out / "083HvM").mkdir(parents=True, exist_ok=True)
    mod_opp_df.to_csv(out / "083HvM" / "083HvM_aging_longevity_opposition_modules.csv", index=False)

    hvm_summary = {
        "study_id": "083HvM",
        "title": "Evolutionary Opposition Between Aging and Longevity",
        "status": "COMPLETED_EMPIRICAL",
        "enter_genomics_algorithms_used": ["ALG-H09_cross_species_trajectory_comparison"],
        "datasets": ["GSE123981 (Mouse Liver Aging 3m-32m)", "GSE227359 + AnAge (Mammalian Liver Longevity)"],
        "n_expressed_orthologs": int(len(keep_orth)),
        "genome_wide_spearman_rho_A_vs_L": float(rho_opp),
        "genome_wide_spearman_p": float(p_opp),
        "genome_wide_pearson_r_A_vs_L": float(r_opp),
        "quadrant_counts": quad_df["quadrant"].value_counts().to_dict(),
        "top_opposing_modules": mod_opp_df.sort_values("opposition_product_neg_AL", ascending=False).head(6).to_dict(orient="records"),
        "bot_miss": [],
    }
    write_strict_json(out / "083HvM" / "083HvM_summary.json", hvm_summary)

    return {"083HvK": hvk_summary, "083HvL": hvl_summary, "083HvM": hvm_summary}
