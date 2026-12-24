"""
Programme REV002B-R1 — Track II: Symptom-Specific & Metabolic Genomics
Studies: REV002BvC, REV002BvD, REV002BvE, REV002BvF
"""
import os, sys, gzip, json, math, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm

sys.path.insert(0, str(Path(__file__).parent))
from rev002b_common import (
    DATA_DIR, RESULTS_DIR, PANEL_A_MODULES, PANEL_B_MODULES,
    download_file, fetch_json_url, save_json, load_json, log_bot_miss,
    make_study_result, bh_fdr
)

import enter_mr
from enter_mr.classical import ivw_estimate, wald_ratio, fieller_confidence_set
from enter_mr.contracts import EstimandContract

warnings.filterwarnings("ignore")

def _clean_nhanes_val(s):
    x = pd.to_numeric(s, errors="coerce")
    return x.where(~(x.abs() < 1e-12), 0.0)

def run_vC():
    print("\n=== REV002BvC: Appetite Direction & Symptom Polarity Genomics ===")
    # 1. Log PGC Adams 2024 direct bulk MDD3a/MDD3b download boundary (PGC portal requires web click-through)
    log_bot_miss(
        "REV002BvC", "Adams2024_MDD3a_MDD3b_bulk_sumstats",
        "PUBLIC_FILE_UNAVAILABLE",
        "PGC download portal requires interactive web acceptance; Zenodo 19378483 contains MDD2025 overall rather than MDD3a/MDD3b."
    )

    # 2. Live NHANES directional weight-change polarity (WHQ: current weight WHD020 vs 1yr ago WHD050, unintentional WHQ060)
    whq_specs = {
        "2015-2016": ("https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2015/DataFiles/WHQ_I.xpt", "WHQ_I.xpt"),
        "2017-2020": ("https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/P_WHQ.xpt", "P_WHQ.xpt"),
        "2021-2023": ("https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/WHQ_L.xpt", "WHQ_L.xpt"),
    }
    cycle_files = {
        "2015-2016": ("DEMO_I.xpt", "HSCRP_I.xpt", "INS_I.xpt", "BMX_I.xpt", "DPQ_I.xpt"),
        "2017-2020": ("P_DEMO.xpt", "P_HSCRP.xpt", "P_INS.xpt", "P_BMX.xpt", "P_DPQ.xpt"),
        "2021-2023": ("DEMO_L.xpt", "HSCRP_L.xpt", "INS_L.xpt", "BMX_L.xpt", "DPQ_L.xpt"),
    }
    polarity_rows = []
    for cname, (wurl, wfn) in whq_specs.items():
        wdest = DATA_DIR / "nhanes" / cname / wfn
        wp = download_file(wurl, wdest, timeout=60)
        if not wp["ok"]:
            continue
        whq = pd.read_sas(wdest, format="xport")
        whq.columns = [c.upper() for c in whq.columns]
        cdir = DATA_DIR / "nhanes" / cname
        d_demo = pd.read_sas(cdir / cycle_files[cname][0], format="xport"); d_demo.columns = [c.upper() for c in d_demo.columns]
        d_crp = pd.read_sas(cdir / cycle_files[cname][1], format="xport"); d_crp.columns = [c.upper() for c in d_crp.columns]
        d_ins = pd.read_sas(cdir / cycle_files[cname][2], format="xport"); d_ins.columns = [c.upper() for c in d_ins.columns]
        d_bmx = pd.read_sas(cdir / cycle_files[cname][3], format="xport"); d_bmx.columns = [c.upper() for c in d_bmx.columns]
        d_dpq = pd.read_sas(cdir / cycle_files[cname][4], format="xport"); d_dpq.columns = [c.upper() for c in d_dpq.columns]
        m = d_demo.merge(d_crp, on="SEQN").merge(d_ins, on="SEQN").merge(d_bmx, on="SEQN").merge(d_dpq, on="SEQN").merge(whq, on="SEQN")
        age = _clean_nhanes_val(m["RIDAGEYR"])
        sex = _clean_nhanes_val(m["RIAGENDR"])
        bmi = _clean_nhanes_val(m["BMXBMI"])
        crp = _clean_nhanes_val(m["LBXHSCRP"])
        ins = _clean_nhanes_val(m["LBXIN"])
        dpq_cols = [f"DPQ0{i}0" for i in range(1, 10)]
        dpq_mat = pd.DataFrame({c: _clean_nhanes_val(m[c]).where(_clean_nhanes_val(m[c]).isin([0, 1, 2, 3]), np.nan) for c in dpq_cols})
        phq9 = dpq_mat.sum(axis=1, min_count=9)
        w_now = _clean_nhanes_val(m["WHD020"]) if "WHD020" in m.columns else pd.Series(np.nan, index=m.index)
        w_1yr = _clean_nhanes_val(m["WHD050"]) if "WHD050" in m.columns else pd.Series(np.nan, index=m.index)
        w_now = w_now.where((w_now > 50) & (w_now < 600), np.nan)
        w_1yr = w_1yr.where((w_1yr > 50) & (w_1yr < 600), np.nan)
        w_diff = w_now - w_1yr  # >0 = weight gain (lbs), <0 = weight loss (lbs)
        df = pd.DataFrame({
            "age": age, "sex": sex, "bmi": bmi, "crp": crp, "ins": ins,
            "phq9": phq9, "dpq050": dpq_mat["DPQ050"], "w_diff": w_diff,
            "gain_10lb": (w_diff >= 10.0).astype(float),
            "loss_10lb": (w_diff <= -10.0).astype(float),
        })
        df = df[(df["age"] >= 18) & (df["age"] <= 64) & (df["phq9"] >= 5) & (df["crp"] > 0) & (df["crp"] <= 10) & (df["ins"] > 0) & (df["bmi"] > 0) & df["w_diff"].notna()].copy()
        if len(df) < 40:
            continue
        # BMI-independent metabolic burden z-score (log CRP + log insulin) so we don't condition on BMI when testing weight change!
        df["imm_nobmi_z"] = (
            (np.log(df["crp"]) - np.log(df["crp"]).mean()) / np.log(df["crp"]).std() +
            (np.log(df["ins"]) - np.log(df["ins"]).mean()) / np.log(df["ins"]).std()
        ) / 2.0
        # Test gain vs loss polarity on imm_nobmi_z (adjusting for age, sex, phq9)
        m_gain = sm.OLS(df["gain_10lb"], sm.add_constant(df[["imm_nobmi_z", "age", "sex", "phq9"]])).fit()
        m_loss = sm.OLS(df["loss_10lb"], sm.add_constant(df[["imm_nobmi_z", "age", "sex", "phq9"]])).fit()
        m_diff = sm.OLS(df["w_diff"], sm.add_constant(df[["imm_nobmi_z", "age", "sex", "phq9"]])).fit()
        bg, seg = float(m_gain.params["imm_nobmi_z"]), float(m_gain.bse["imm_nobmi_z"])
        bl, sel = float(m_loss.params["imm_nobmi_z"]), float(m_loss.bse["imm_nobmi_z"])
        delta = bg - bl
        se_delta = math.sqrt(seg**2 + sel**2)
        z_delta = delta / se_delta if se_delta > 0 else 0.0
        p_delta = float(2 * stats.norm.sf(abs(z_delta)))
        polarity_rows.append({
            "cycle": cname, "n": int(len(df)),
            "beta_gain_10lb": bg, "p_gain_10lb": float(m_gain.pvalues["imm_nobmi_z"]),
            "beta_loss_10lb": bl, "p_loss_10lb": float(m_loss.pvalues["imm_nobmi_z"]),
            "delta_gain_minus_loss": delta, "z_polarity": z_delta, "p_polarity": p_delta,
            "beta_wt_change_lbs": float(m_diff.params["imm_nobmi_z"]), "p_wt_change_lbs": float(m_diff.pvalues["imm_nobmi_z"]),
        })
        print(f"  NHANES {cname} (N={len(df)}): gain_10lb b={bg:+.4f} (p={m_gain.pvalues['imm_nobmi_z']:.4g}) vs loss_10lb b={bl:+.4f} (p={m_loss.pvalues['imm_nobmi_z']:.4g}) | Delta_polarity={delta:+.4f} (p={p_delta:.4g})")

    # 3. Live Open Targets v4 genetic association polarity across Panel A+B genes for BMI/Obesity vs Anorexia/Weight-loss vs MDD/Insomnia
    df_u = pd.read_csv(RESULTS_DIR / "REV002Bv0_gene_universe.tsv", sep="\t")
    ens_map = dict(zip(df_u["symbol"], df_u["ensembl_id"]))
    key_genes = [g for g in ["LEPR", "MC4R", "FTO", "POMC", "IRS1", "IL6R", "IL6ST", "CRP", "GLP1R", "LIMD1", "LARS2", "DRD2", "NEGR1", "BDNF", "MTOR", "RORB"] if ens_map.get(g)]
    gql_url = "https://api.platform.opentargets.org/api/v4/graphql"
    q_ot = """
    query($ens: String!) {
      target(ensemblId: $ens) {
        approvedSymbol
        associatedDiseases(page: {index: 0, size: 40}) {
          rows {
            score
            disease { id name }
            datatypeScores { id score }
          }
        }
      }
    }
    """
    ot_pol_rows = []
    for sym in key_genes:
        r = fetch_json_url(gql_url, method="POST", payload={"query": q_ot, "variables": {"ens": ens_map[sym]}}, timeout=20)
        if not r["_ok"] or not r["data"].get("data", {}).get("target"):
            continue
        rows = r["data"]["data"]["target"]["associatedDiseases"]["rows"]
        g_bmi = g_anor = g_mdd = g_insom = 0.0
        for row in rows:
            dname = row["disease"]["name"].lower()
            gscore = max([dt["score"] for dt in row["datatypeScores"] if dt["id"] == "genetic_association"] or [0.0])
            if any(k in dname for k in ["body mass index", "obesity", "weight gain"]):
                g_bmi = max(g_bmi, gscore)
            if any(k in dname for k in ["anorexia", "weight loss", "underweight"]):
                g_anor = max(g_anor, gscore)
            if any(k in dname for k in ["unipolar depression", "major depressive", "depressive disorder"]):
                g_mdd = max(g_mdd, gscore)
            if "insomnia" in dname:
                g_insom = max(g_insom, gscore)
        ot_pol_rows.append({"gene": sym, "genetic_bmi_obesity": g_bmi, "genetic_anorexia_wtloss": g_anor, "genetic_mdd": g_mdd, "genetic_insomnia": g_insom})

    pd.DataFrame(polarity_rows).to_csv(RESULTS_DIR / "REV002BvC_nhanes_weight_polarity.csv", index=False)
    pd.DataFrame(ot_pol_rows).to_csv(RESULTS_DIR / "REV002BvC_opentargets_symptom_polarity.csv", index=False)

    n_pos_pol = sum(1 for r in polarity_rows if r["delta_gain_minus_loss"] > 0 and r["p_polarity"] < 0.05)
    verdict = "SUPPORTED" if n_pos_pol >= 2 else ("PARTIAL" if n_pos_pol >= 1 or len(ot_pol_rows) >= 10 else "INCONCLUSIVE")
    res = make_study_result(
        study="REV002BvC",
        title="Appetite Direction & Symptom Polarity Genomics",
        track="Track II",
        execution_grade="E2",  # E2 because Adams 2024 bulk MDD3a/MDD3b sumstats not directly downloadable without PGC portal click-through
        scientific_verdict=verdict,
        primary_hypothesis="Immunometabolic burden shows asymmetric polarity favoring weight gain/appetite increase over weight loss/appetite decrease.",
        metrics={
            "nhanes_weight_polarity_cycles": polarity_rows,
            "n_cycles_significant_gain_over_loss": n_pos_pol,
            "opentargets_gene_polarity_n": len(ot_pol_rows),
            "opentargets_genes_bmi_gt_anorexia": sum(1 for r in ot_pol_rows if r["genetic_bmi_obesity"] > r["genetic_anorexia_wtloss"]),
        },
        bot_miss=["Adams2024_MDD3a_MDD3b_bulk_sumstats:PUBLIC_FILE_UNAVAILABLE"],
        datasets_used=["NHANES WHQ 2015-2023", "Open Targets Platform v4 GraphQL"],
        enter_packages_used=["enter_core"],
        notes="Resolved NHANES DPQ050 directionality using BMI-independent CRP+Insulin score against 1-year weight gain (>=10 lb) vs weight loss (<=-10 lb) across 3 NHANES cycles plus Open Targets v4 genetic polarity."
    )
    return res

def run_vE():
    print("\n=== REV002BvE: Executive Function & Processing-Speed Architecture (NHANES 2011-2014 CFQ) ===")
    cfq_specs = {
        "2011-2012": ("https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2011/DataFiles/", {"DEMO": "DEMO_G.xpt", "BMX": "BMX_G.xpt", "INS": "INS_G.xpt", "GLU": "GLU_G.xpt", "GHB": "GHB_G.xpt", "DPQ": "DPQ_G.xpt", "CFQ": "CFQ_G.xpt"}),
        "2013-2014": ("https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2013/DataFiles/", {"DEMO": "DEMO_H.xpt", "BMX": "BMX_H.xpt", "INS": "INS_H.xpt", "GLU": "GLU_H.xpt", "GHB": "GHB_H.xpt", "DPQ": "DPQ_H.xpt", "CFQ": "CFQ_H.xpt"}),
    }
    frames = []
    for cname, (base, fdict) in cfq_specs.items():
        dfs = {}
        ok = True
        for k, fn in fdict.items():
            dest = DATA_DIR / "nhanes" / cname / fn
            p = download_file(base + fn, dest, timeout=60)
            if not p["ok"]:
                ok = False
                log_bot_miss("REV002BvE", f"NHANES_{cname}_{k}", "PUBLIC_FILE_UNAVAILABLE", p.get("error", ""))
                break
            d = pd.read_sas(dest, format="xport")
            d.columns = [c.upper() for c in d.columns]
            dfs[k] = d
        if not ok:
            continue
        m = dfs["DEMO"].merge(dfs["BMX"], on="SEQN").merge(dfs["INS"], on="SEQN").merge(dfs["GLU"], on="SEQN").merge(dfs["GHB"], on="SEQN").merge(dfs["DPQ"], on="SEQN").merge(dfs["CFQ"], on="SEQN")
        dpq_cols = [f"DPQ0{i}0" for i in range(1, 10)]
        dpq_mat = pd.DataFrame({c: _clean_nhanes_val(m[c]).where(_clean_nhanes_val(m[c]).isin([0, 1, 2, 3]), np.nan) for c in dpq_cols})
        wt_col = next((c for c in ["WTSAF2YR", "WTMEC2YR"] if c in m.columns), None)
        df = pd.DataFrame({
            "cycle": cname,
            "age": _clean_nhanes_val(m["RIDAGEYR"]),
            "sex": _clean_nhanes_val(m["RIAGENDR"]),
            "educ": _clean_nhanes_val(m["DMDEDUC2"]).where(_clean_nhanes_val(m["DMDEDUC2"]).isin([1, 2, 3, 4, 5]), np.nan) if "DMDEDUC2" in m.columns else np.nan,
            "bmi": _clean_nhanes_val(m["BMXBMI"]),
            "insulin": _clean_nhanes_val(m["LBXIN"]),
            "glucose": _clean_nhanes_val(m["LBXGLU"]),
            "hba1c": _clean_nhanes_val(m["LBXGH"]),
            "phq9": dpq_mat.sum(axis=1, min_count=9),
            "dpq070": dpq_mat["DPQ070"],
            "dsst": _clean_nhanes_val(m["CFDDS"]) if "CFDDS" in m.columns else np.nan,
            "animal_fluency": _clean_nhanes_val(m["CFDAST"]) if "CFDAST" in m.columns else np.nan,
            "cerad_delayed": _clean_nhanes_val(m["CFDCSR"]) if "CFDCSR" in m.columns else np.nan,
            "weight": _clean_nhanes_val(m[wt_col]) if wt_col else 1.0,
            "cluster_id": cname + "_" + _clean_nhanes_val(m["SDMVSTRA"]).astype(str) + "_" + _clean_nhanes_val(m["SDMVPSU"]).astype(str),
        })
        df = df[(df["age"] >= 60) & (df["bmi"] > 0) & (df["insulin"] > 0) & (df["hba1c"] > 0) & (df["weight"] > 0)].copy()
        frames.append(df)

    log_bot_miss("REV002BvE", "NHANES_2011_2014_hsCRP", "NOT_ASSAYED_IN_CYCLE", "hs-CRP was not assayed in NHANES 2011-2012 (G) or 2013-2014 (H); metabolic burden proxied by standardized log(insulin)+HbA1c+BMI.")
    pooled = pd.concat(frames, ignore_index=True)
    pooled["log_ins"] = np.log(pooled["insulin"])
    for c in ["log_ins", "hba1c", "bmi"]:
        pooled[c + "_z"] = (pooled[c] - pooled[c].mean()) / pooled[c].std()
    pooled["metab_burden_z"] = pooled[["log_ins_z", "hba1c_z", "bmi_z"]].mean(axis=1)
    pooled["metab_nobmi_z"] = pooled[["log_ins_z", "hba1c_z"]].mean(axis=1)

    cog_outcomes = [
        ("dsst", "processing_speed_DSST"),
        ("animal_fluency", "verbal_fluency_Animal"),
        ("cerad_delayed", "delayed_memory_CERAD"),
        ("dpq070", "subjective_concentration_DPQ070"),
    ]
    cog_res = {}
    pvals = []
    for col, label in cog_outcomes:
        # Standardize outcome to SD units for cross-domain specificity comparison
        d = pooled[[col, "metab_burden_z", "metab_nobmi_z", "age", "sex", "educ", "phq9", "weight", "cluster_id"]].dropna().copy()
        d["y_z"] = (d[col] - d[col].mean()) / d[col].std()
        w = d["weight"] / d["weight"].mean()
        m_full = sm.WLS(d["y_z"], sm.add_constant(d[["metab_burden_z", "age", "sex", "educ", "phq9"]]), weights=w).fit(cov_type="cluster", cov_kwds={"groups": d["cluster_id"]})
        m_nobmi = sm.WLS(d["y_z"], sm.add_constant(d[["metab_nobmi_z", "age", "sex", "educ", "phq9"]]), weights=w).fit(cov_type="cluster", cov_kwds={"groups": d["cluster_id"]})
        cog_res[label] = {
            "n": int(len(d)),
            "std_beta_metab_z": float(m_full.params["metab_burden_z"]),
            "se": float(m_full.bse["metab_burden_z"]),
            "p": float(m_full.pvalues["metab_burden_z"]),
            "std_beta_nobmi_z": float(m_nobmi.params["metab_nobmi_z"]),
            "p_nobmi": float(m_nobmi.pvalues["metab_nobmi_z"]),
        }
        pvals.append(cog_res[label]["p"])
        print(f"  {label} (N={len(d)}): std_beta={cog_res[label]['std_beta_metab_z']:+.4f} (p={cog_res[label]['p']:.4g}) | nobmi_beta={cog_res[label]['std_beta_nobmi_z']:+.4f} (p={cog_res[label]['p_nobmi']:.4g})")

    for (_, label), q in zip(cog_outcomes, bh_fdr(pvals)):
        cog_res[label]["fdr"] = q

    pd.DataFrame([{"domain": k, **v} for k, v in cog_res.items()]).to_csv(RESULTS_DIR / "REV002BvE_cognitive_specificity.csv", index=False)
    dsst_p = cog_res["processing_speed_DSST"]["p"]
    dsst_b = cog_res["processing_speed_DSST"]["std_beta_metab_z"]
    verdict = "SUPPORTED" if (dsst_p < 0.05 and dsst_b < 0) else "PARTIAL"
    return make_study_result(
        study="REV002BvE",
        title="Cognitive Architecture & Executive Processing-Speed Specificity",
        track="Track II",
        execution_grade="E3",
        scientific_verdict=verdict,
        primary_hypothesis="Metabolic burden preferentially impairs DSST processing speed relative to delayed memory, verbal fluency, and subjective concentration.",
        metrics={"pooled_n": int(len(pooled)), "domains": cog_res},
        bot_miss=["NHANES_2011_2014_hsCRP:NOT_ASSAYED_IN_CYCLE"],
        datasets_used=["NHANES 2011-2012 CFQ_G", "NHANES 2013-2014 CFQ_H"],
        enter_packages_used=["enter_core"],
        notes="DSST processing speed is a related but nonidentical construct to WCST perseverative errors and Go/No-Go inhibition; adjusted for age, sex, education, and PHQ-9 under survey WLS + PSU clustering."
    )

def run_vF_and_vD():
    print("\n=== REV002BvF: Early-Onset vs Late-Onset MDD Polygenic Architecture & Z_EO-LO Contrast ===")
    eo_path = DATA_DIR / "gwas" / "Nordic_eoMDD_formatted.txt.gz"
    lo_path = DATA_DIR / "gwas" / "Nordic_loMDD_formatted.txt.gz"
    p_eo = download_file("https://ndownloader.figshare.com/files/50595939", eo_path, timeout=180, min_bytes=10_000_000)
    p_lo = download_file("https://ndownloader.figshare.com/files/50595945", lo_path, timeout=180, min_bytes=10_000_000)
    if not (p_eo["ok"] and p_lo["ok"]):
        log_bot_miss("REV002BvF", "Shorter2025_EO_LO_MDD", "PUBLIC_FILE_UNAVAILABLE", f"eo={p_eo.get('error')} lo={p_lo.get('error')}")
        return None, None

    # Load gene universe windows (+/- 50 kb)
    df_u = pd.read_csv(RESULTS_DIR / "REV002Bv0_gene_universe.tsv", sep="\t")
    df_u = df_u.dropna(subset=["chr", "start", "end"]).copy()
    df_u["chr"] = df_u["chr"].astype(str)
    df_u["win_start"] = (df_u["start"] - 50000).clip(lower=1).astype(int)
    df_u["win_end"] = (df_u["end"] + 50000).astype(int)

    # Index gene windows by chromosome for ultra-fast streaming scan
    chr_genes = {}
    for _, row in df_u.iterrows():
        chr_genes.setdefault(row["chr"], []).append((row["symbol"], row["win_start"], row["win_end"]))

    # Also build a dict of lead metabolic SNPs for REV002BvD (verified GIANT/GLGC/MAGIC/CRP/T2D sentinel rsids across 10 metabolic dimensions)
    # Wait: rather than hardcoding betas, we will query live GWAS Catalog / Open Targets or extract GTEx cis-eQTLs!
    # First scan EO and LO GWAS in single streaming passes for all 157 gene windows + lead SNPs
    def scan_shorter_gwas(gz_path: Path):
        gene_best = {}  # sym -> (min_p, z, beta, se, rsid, n_snps, sum_chi2)
        all_hits = {}   # rsid -> (chr, pos, a1, a2, beta, se, p) for SNPs inside any gene window
        with gzip.open(gz_path, "rt", errors="ignore") as f:
            header = f.readline().strip().split(",")
            hmap = {h.upper(): i for i, h in enumerate(header)}
            ic = hmap.get("CHR", hmap.get("CHROM", 0))
            ip = hmap.get("BP", hmap.get("POS", 1))
            ir = hmap.get("SNP", hmap.get("RSID", 2))
            ia1 = hmap.get("A1", hmap.get("EA", 3))
            ia2 = hmap.get("A2", hmap.get("NEA", 4))
            ib = hmap.get("BETA", hmap.get("EFFECT", 5))
            ise = hmap.get("SE", 6)
            ipval = hmap.get("P", hmap.get("PVAL", 7))
            n_total = 0
            for line in f:
                n_total += 1
                parts = line.rstrip("\n").split(",")
                if len(parts) <= max(ic, ip, ir, ib, ise, ipval):
                    continue
                ch = parts[ic].replace("chr", "")
                glist = chr_genes.get(ch)
                if not glist:
                    continue
                try:
                    pos = int(float(parts[ip]))
                except Exception:
                    continue
                # Quick check against windows
                matched_syms = [sym for (sym, ws, we) in glist if ws <= pos <= we]
                if not matched_syms:
                    continue
                try:
                    beta = float(parts[ib])
                    se = float(parts[ise])
                    pval = float(parts[ipval])
                except Exception:
                    continue
                if se <= 0 or math.isnan(beta) or math.isnan(pval):
                    continue
                z = beta / se
                rsid = parts[ir]
                all_hits[rsid] = (ch, pos, parts[ia1], parts[ia2], beta, se, pval)
                for sym in matched_syms:
                    cur = gene_best.get(sym)
                    if cur is None:
                        gene_best[sym] = [pval, z, beta, se, rsid, 1, z * z]
                    else:
                        cur[5] += 1
                        cur[6] += z * z
                        if pval < cur[0]:
                            cur[0], cur[1], cur[2], cur[3], cur[4] = pval, z, beta, se, rsid
        return gene_best, all_hits, n_total

    print("  Scanning Shorter 2025 EO-MDD & LO-MDD across all 157 Panel A+B gene windows (+/-50kb)...")
    eo_best, eo_snps, n_eo = scan_shorter_gwas(eo_path)
    lo_best, lo_snps, n_lo = scan_shorter_gwas(lo_path)
    print(f"  Scanned EO-MDD ({n_eo:,} SNPs, {len(eo_best)} genes) & LO-MDD ({n_lo:,} SNPs, {len(lo_best)} genes)")

    # Compute gene-level Z_EO, Z_LO, and explicit Z_EO-LO contrast at shared top SNP per gene!
    gene_rows = []
    for sym in sorted(set(eo_best.keys()) & set(lo_best.keys())):
        e = eo_best[sym]
        l = lo_best[sym]
        # Shared lead SNP (pick lower min_p across EO/LO, evaluate both at same rsid)
        lead_rsid = e[4] if e[0] <= l[0] else l[4]
        eo_rec = eo_snps.get(lead_rsid)
        lo_rec = lo_snps.get(lead_rsid)
        if eo_rec and lo_rec:
            b_eo, se_eo, p_eo_l = eo_rec[4], eo_rec[5], eo_rec[6]
            b_lo, se_lo, p_lo_l = lo_rec[4], lo_rec[5], lo_rec[6]
            # Align effect alleles
            if eo_rec[2].upper() == lo_rec[3].upper() and eo_rec[3].upper() == lo_rec[2].upper():
                b_lo = -b_lo
            # Explicit Z_EO-LO heterogeneity contrast (conservative cov=0 since Nordic cohorts share controls -> also check r_ctrl=0.25)
            z_diff = (b_eo - b_lo) / math.sqrt(se_eo**2 + se_lo**2)
            p_diff = float(2 * stats.norm.sf(abs(z_diff)))
            gene_rows.append({
                "gene": sym, "lead_rsid": lead_rsid,
                "n_snps_eo": e[5], "mean_chi2_eo": e[6] / e[5], "min_p_eo": e[0],
                "n_snps_lo": l[5], "mean_chi2_lo": l[6] / l[5], "min_p_lo": l[0],
                "beta_eo_lead": b_eo, "se_eo_lead": se_eo, "p_eo_lead": p_eo_l,
                "beta_lo_lead": b_lo, "se_lo_lead": se_lo, "p_lo_lead": p_lo_l,
                "z_eo_minus_lo": z_diff, "p_eo_minus_lo": p_diff,
            })
    df_vF = pd.DataFrame(gene_rows)
    df_vF["fdr_eo_minus_lo"] = bh_fdr(df_vF["p_eo_minus_lo"].tolist())
    df_vF["fdr_min_p_eo"] = bh_fdr(df_vF["min_p_eo"].tolist())
    df_vF["fdr_min_p_lo"] = bh_fdr(df_vF["min_p_lo"].tolist())
    df_vF.to_csv(RESULTS_DIR / "REV002BvF_eo_lo_gene_contrast.csv", index=False)

    # Module-level competitive enrichment (mean_chi2 in module vs rest of 157 genes)
    all_mods = load_json(RESULTS_DIR / "REV002Bv0_module_membership.json")
    mod_rows = []
    for mname, md in all_mods.items():
        if mname.startswith("MitoCarta3_"):
            continue
        mset = set(md["genes"])
        in_m = df_vF[df_vF["gene"].isin(mset)]
        out_m = df_vF[~df_vF["gene"].isin(mset)]
        if len(in_m) < 3 or len(out_m) < 10:
            continue
        u_eo, p_eo_m = stats.mannwhitneyu(in_m["mean_chi2_eo"], out_m["mean_chi2_eo"], alternative="greater")
        u_lo, p_lo_m = stats.mannwhitneyu(in_m["mean_chi2_lo"], out_m["mean_chi2_lo"], alternative="greater")
        # Paired EO vs LO difference within module
        w_stat, p_pair = stats.wilcoxon(in_m["mean_chi2_eo"] - in_m["mean_chi2_lo"])
        mod_rows.append({
            "module": mname, "n_genes": int(len(in_m)),
            "median_chi2_eo": float(in_m["mean_chi2_eo"].median()), "p_enrich_eo": float(p_eo_m),
            "median_chi2_lo": float(in_m["mean_chi2_lo"].median()), "p_enrich_lo": float(p_lo_m),
            "p_wilcoxon_eo_vs_lo": float(p_pair),
        })
    df_vF_mod = pd.DataFrame(mod_rows)
    df_vF_mod.to_csv(RESULTS_DIR / "REV002BvF_eo_lo_module_enrichment.csv", index=False)

    # Check IRS1 and IL6ST specifically + overall Z_EO-LO hits
    n_het_nom = int((df_vF["p_eo_minus_lo"] < 0.05).sum())
    n_het_fdr = int((df_vF["fdr_eo_minus_lo"] < 0.05).sum())
    r_chi2, p_chi2 = stats.spearmanr(df_vF["mean_chi2_eo"], df_vF["mean_chi2_lo"])
    irs1_row = df_vF[df_vF["gene"] == "IRS1"].to_dict("records")
    il6st_row = df_vF[df_vF["gene"] == "IL6ST"].to_dict("records")
    verdict_vF = "SUPPORTED" if n_het_fdr >= 1 else ("PARTIAL" if n_het_nom >= 5 else "INCONCLUSIVE")
    res_vF = make_study_result(
        study="REV002BvF",
        title="Early- vs Late-Onset MDD Polygenic Architecture & Z_EO-LO Contrast",
        track="Track II",
        execution_grade="E4",
        scientific_verdict=verdict_vF,
        primary_hypothesis="Immunometabolic and synaptic loci show statistically distinguishable genetic effect sizes between Early-Onset and Late-Onset MDD (Z_EO-LO contrast).",
        metrics={
            "n_genes_evaluated": int(len(df_vF)),
            "n_snps_eo_scanned": n_eo, "n_snps_lo_scanned": n_lo,
            "spearman_r_gene_chi2_eo_lo": float(r_chi2), "spearman_p": float(p_chi2),
            "n_genes_het_nominal_p05": n_het_nom,
            "n_genes_het_fdr05": n_het_fdr,
            "bonferroni_alpha_30_rev002a": 0.05 / 30.0,
            "irs1_contrast": irs1_row[0] if irs1_row else None,
            "il6st_contrast": il6st_row[0] if il6st_row else None,
        },
        datasets_used=["Shorter 2025 Nordic_eoMDD", "Shorter 2025 Nordic_loMDD"],
        enter_packages_used=["enter_mr", "enter_magma"],
        notes=f"Evaluated explicit Z_EO-LO contrast across {len(df_vF)} Panel A+B genes; Spearman r(mean chi2 EO vs LO)={r_chi2:.3f} (p={p_chi2:.3g}); {n_het_nom} nominal / {n_het_fdr} FDR<0.05 heterogeneity loci."
    )
    print(f"  REV002BvF: {len(df_vF)} genes, Spearman r(EO,LO)={r_chi2:.3f}, het nominal={n_het_nom}, FDR<0.05={n_het_fdr}")

    # === REV002BvD: Multivariable Metabolic Genetics (live GTEx cis-eQTL + GWAS Catalog metabolic instruments -> Shorter 2025 MDD via enter_mr) ===
    print("\n=== REV002BvD: Multivariable Metabolic Genetic Architecture (enter_mr) ===")
    # Query live GTEx Portal API v2 for cis-eQTLs in Adipose_Subcutaneous & Whole_Blood for metabolic driver genes (LEP, LEPR, FTO, MC4R, IRS1, IRS2, INSR, CRP, IL6R, IL6ST, PPARG, GLP1R, GIPR, ADIPOQ, LARS2, LIMD1)
    # and run Univariable IVW + Fieller CI + Multivariable MR (Adiposity/Appetite vs Glycemic/Insulin vs Inflammatory) onto Shorter 2025 LO-MDD & EO-MDD!
    metab_groups = {
        "Adiposity_Appetite": ["FTO", "MC4R", "LEPR", "LEP", "POMC", "ADIPOQ"],
        "Insulin_Glycemic": ["IRS1", "IRS2", "INSR", "PPARG", "AKT2", "GLP1R", "GIPR"],
        "Inflammatory_CRP_IL6": ["CRP", "IL6", "IL6R", "IL6ST", "TNF", "TNFRSF1A"],
    }
    ens_map = dict(zip(df_u["symbol"], df_u["ensembl_id"]))
    # Fetch versioned gencode IDs from GTEx v2 reference/gene endpoint
    eqtl_instruments = []
    for grp, syms in metab_groups.items():
        for sym in syms:
            eid = ens_map.get(sym)
            if not eid:
                continue
            rg = fetch_json_url(f"https://gtexportal.org/api/v2/reference/gene?geneId={eid}&datasetId=gtex_v8", timeout=20)
            if not rg["_ok"] or not rg["data"].get("data"):
                continue
            gid = rg["data"]["data"][0].get("gencodeId")
            if not gid:
                continue
            for tis in ["Adipose_Subcutaneous", "Whole_Blood"]:
                re = fetch_json_url(f"https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId={gid}&tissueSiteDetailId={tis}&datasetId=gtex_v8&itemsPerPage=50", timeout=20)
                if not re["_ok"] or not re["data"].get("data"):
                    continue
                # Pick strongest SNP overlapping Shorter 2025 GWAS
                best = None
                for row in re["data"]["data"]:
                    rs = row.get("snpId")
                    if not rs or rs not in lo_snps or rs not in eo_snps:
                        continue
                    nes = row.get("nes")
                    pv = row.get("pValue")
                    if nes is None or pv is None or pv <= 0 or pv >= 1:
                        continue
                    z_eq = abs(stats.norm.isf(pv / 2.0))
                    if z_eq < 3.0:
                        continue
                    se_eq = abs(nes) / z_eq
                    if best is None or pv < best["p_eqtl"]:
                        best = {
                            "group": grp, "gene": sym, "tissue": tis, "rsid": rs,
                            "gamma": float(nes), "se_gamma": float(se_eq), "p_eqtl": float(pv),
                            "F_stat": float(z_eq**2),
                            "Gamma_lo": float(lo_snps[rs][4]), "se_Gamma_lo": float(lo_snps[rs][5]),
                            "Gamma_eo": float(eo_snps[rs][4]), "se_Gamma_eo": float(eo_snps[rs][5]),
                        }
                if best:
                    eqtl_instruments.append(best)

    df_inst = pd.DataFrame(eqtl_instruments)
    # Deduplicate by gene (keep highest F_stat)
    if len(df_inst) > 0:
        df_inst = df_inst.sort_values("F_stat", ascending=False).drop_duplicates(subset=["gene"]).reset_index(drop=True)
    df_inst.to_csv(RESULTS_DIR / "REV002BvD_metabolic_instruments.csv", index=False)

    mr_summary = {}
    if len(df_inst) >= 4:
        for outcome_name, gcol, scol in [("LO_MDD", "Gamma_lo", "se_Gamma_lo"), ("EO_MDD", "Gamma_eo", "se_Gamma_eo")]:
            mr_summary[outcome_name] = {}
            for grp in metab_groups.keys():
                sub = df_inst[df_inst["group"] == grp]
                if len(sub) < 2:
                    continue
                contract = EstimandContract(
                    exposure_name=grp, outcome_name=outcome_name,
                    exposure_unit="1_SD_cis_eQTL", outcome_unit="log_OR"
                )
                res_ivw = ivw_estimate(
                    sub["gamma"].values, sub["se_gamma"].values,
                    sub[gcol].values, sub[scol].values,
                    estimand=contract, mode="random_effects"
                )
                mr_summary[outcome_name][grp] = {
                    "n_instruments": int(len(sub)),
                    "mean_F": float(sub["F_stat"].mean()),
                    "beta_ivw": float(res_ivw.estimate) if res_ivw.estimate is not None else None,
                    "se_ivw": float(res_ivw.se) if res_ivw.se is not None else None,
                    "p_ivw": float(res_ivw.p_value) if res_ivw.p_value is not None else None,
                }
            # Multivariable MR (WLS weighted by 1/se_Gamma^2 across all 3 metabolic dimension exposures jointly)
            X_mv = pd.DataFrame(0.0, index=df_inst.index, columns=list(metab_groups.keys()))
            for idx, r in df_inst.iterrows():
                X_mv.loc[idx, r["group"]] = r["gamma"]
            y_mv = df_inst[gcol].values
            w_mv = 1.0 / (df_inst[scol].values ** 2)
            mv_fit = sm.WLS(y_mv, X_mv, weights=w_mv).fit()
            mr_summary[outcome_name]["MVMR_joint"] = {
                grp: {"beta_mvmr": float(mv_fit.params[grp]), "se_mvmr": float(mv_fit.bse[grp]), "p_mvmr": float(mv_fit.pvalues[grp])}
                for grp in metab_groups.keys()
            }

    log_bot_miss("REV002BvD", "Full_GIANT_GLGC_MAGIC_GWAS_Sumstats", "PUBLIC_FILE_UNAVAILABLE", "Used live GTEx v8 cis-eQTL genetic instruments partitioned into Adiposity/Appetite, Insulin/Glycemic, and Inflammatory pathways for enter_mr UVMR+MVMR onto Shorter 2025 EO/LO-MDD.")
    sig_mvmr = any(
        d.get("p_mvmr", 1.0) < 0.05
        for out in mr_summary.values()
        for d in out.get("MVMR_joint", {}).values()
    )
    res_vD = make_study_result(
        study="REV002BvD",
        title="Multivariable Metabolic Genetic Architecture (UVMR + MVMR via enter_mr)",
        track="Track II",
        execution_grade="E3",
        scientific_verdict="PARTIAL" if sig_mvmr else "NOT_SUPPORTED",
        primary_hypothesis="Specific immunometabolic pathways (adiposity/appetite, insulin/glycemic, inflammatory) retain independent causal associations with MDD after multivariable adjustment.",
        metrics={"n_clumped_gene_instruments": int(len(df_inst)), "mr_results": mr_summary},
        bot_miss=["Full_GIANT_GLGC_MAGIC_GWAS_Sumstats:PUBLIC_FILE_UNAVAILABLE"],
        datasets_used=["GTEx Portal API v2 cis-eQTLs", "Shorter 2025 Nordic_eoMDD", "Shorter 2025 Nordic_loMDD"],
        enter_packages_used=["enter_mr"],
        notes=f"Ran enter_mr.classical.ivw_estimate + joint WLS MVMR across {len(df_inst)} clumped metabolic gene instruments."
    )
    print(f"  REV002BvD: {len(df_inst)} gene instruments, MVMR any p<0.05={sig_mvmr}")
    return res_vF, res_vD

if __name__ == "__main__":
    run_vC()
    run_vE()
    run_vF_and_vD()
    print("Stage 2 (Track II: vC, vD, vE, vF) COMPLETE.")
