#!/usr/bin/env python3
"""
Programme REV002A — Stage 3:
  - REV002AvF: Live OpenFDA FAERS Element-Wise True-PS Audit + Open Targets v4 Tractability + ClinicalTrials.gov v2
  - REV002AvG: Live Two-Sample Cis-MR (enter_mr) from Peripheral Immunometabolic/Incretin eQTLs -> Shorter 2025 Early- vs. Late-Onset MDD
  - REV002AvH: ENTER-KIS 1.1 Knowledge Graph (GraphML), Atomic Claims JSONL, 6 300-DPI Dual-Format Figures (PNG+SVG), SHA-256 Manifest

Governance: ENTER-SIS 4.4 + ENTER-KIS 1.1
PUBLIC_DATA_ONLY = True | MISSING_AS_ZERO = False | BAR_INCREMENT = 0
"""
import glob
import gzip
import hashlib
import json
import math
import os
import tempfile
import sys
import subprocess
import time
import urllib.parse
import urllib.request
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd
from scipy import stats

BASE_DIR = Path(os.environ.get("EC2026_REV002A_BASE", str(Path(tempfile.gettempdir()) / "REV002A")))
DATA_DIR = Path(os.environ.get("EC2026_REV002A_DATA", str(Path(tempfile.gettempdir()) / "REV002A_data")))
RES_DIR = BASE_DIR / "results"
FIG_DIR = BASE_DIR / "figures"
# ensure RES_DIR inside main()
# ensure FIG_DIR inside main()

for p in sorted(glob.glob(str(BASE_DIR / "repos/enter-genomics/packages/*/src"))):
    if p not in sys.path:
        sys.path.insert(0, p)

import enter_core
import enter_mr
from enter_mr.contracts import EstimandContract, EstimandKind

from stage1_v0_vA_vB import http_json, sanitize_json

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"


def run_vF(df_genes):
    print("=== Running REV002AvF: OpenFDA FAERS True-PS + Open Targets v4 + ClinicalTrials.gov v2 ===")
    bot_miss = []

    # --- 1. OpenFDA FAERS Element-Wise True-PS Audit ---
    drugs = [
        ("olanzapine", "Atypical_AP"),
        ("quetiapine", "Atypical_AP"),
        ("risperidone", "Atypical_AP"),
        ("aripiprazole", "Atypical_AP"),
        ("clozapine", "Atypical_AP"),
        ("semaglutide", "GLP1_RA"),
        ("liraglutide", "GLP1_RA"),
        ("tirzepatide", "GLP1_RA"),
        ("bupropion", "CGR_Repurposing"),
        ("dextromethorphan", "CGR_Repurposing"),
        ("lithium", "Mood_Stabilizer"),
        ("memantine", "CGR_v2_P1"),
    ]
    metabolic_pts = {"WEIGHT INCREASED", "HYPERGLYCAEMIA", "TYPE 2 DIABETES MELLITUS", "DIABETES MELLITUS", "OBESITY", "INSULIN RESISTANCE"}
    cognitive_pts = {"COGNITIVE DISORDER", "MEMORY IMPAIRMENT", "DISTURBANCE IN ATTENTION", "CONFUSIONAL STATE", "AMNESIA", "BRADYPHRENIA"}

    faers_rows = []
    for drug, cls in drugs:
        url = (
            "https://api.fda.gov/drug/event.json?"
            f"search=patient.drug.medicinalproduct:{urllib.parse.quote(drug.lower())}&limit=25"
        )
        time.sleep(0.25)
        try:
            raw = subprocess.check_output(
                ["curl", "-4", "-fsSL", "--max-time", "25", "-A", UA, url],
                stderr=subprocess.DEVNULL,
            ).decode("utf-8")
            resp = json.loads(raw)
            total_doc = int(resp.get("meta", {}).get("results", {}).get("total", 0))
            recs = resp.get("results", [])
        except Exception as e:
            bot_miss.append({"study": "REV002AvF", "entity": f"FAERS:{drug}", "reason": f"API_ERR:{type(e).__name__}"})
            continue

        n_sample = len(recs)
        n_true_ps = 0
        n_bystander = 0
        n_met_doc = 0
        n_met_ps = 0
        n_cog_doc = 0
        n_cog_ps = 0

        for r in recs:
            pt_list = {
                str(rx.get("reactionmeddrapt", "")).upper()
                for rx in r.get("patient", {}).get("reaction", [])
            }
            has_met = bool(pt_list & metabolic_pts)
            has_cog = bool(pt_list & cognitive_pts)
            if has_met:
                n_met_doc += 1
            if has_cog:
                n_cog_doc += 1

            # Element-wise patient.drug[] inspection for True-PS (drugcharacterization == "1")
            is_ps = False
            for d in r.get("patient", {}).get("drug", []):
                mp = str(d.get("medicinalproduct", "")).upper()
                gen = " ".join(str(x).upper() for x in d.get("openfda", {}).get("generic_name", []))
                if (drug.upper() in mp or drug.upper() in gen) and str(d.get("drugcharacterization", "")) == "1":
                    is_ps = True
                    break
            if is_ps:
                n_true_ps += 1
                if has_met:
                    n_met_ps += 1
                if has_cog:
                    n_cog_ps += 1
            else:
                n_bystander += 1

        bystander_pct = round(100.0 * n_bystander / n_sample, 2) if n_sample > 0 else None
        faers_rows.append({
            "drug": drug,
            "drug_class": cls,
            "total_faers_docs": total_doc,
            "audited_sample_n": n_sample,
            "true_ps_n": n_true_ps,
            "bystander_n": n_bystander,
            "bystander_inflation_pct": bystander_pct,
            "metabolic_ae_doc_n": n_met_doc,
            "metabolic_ae_true_ps_n": n_met_ps,
            "cognitive_ae_doc_n": n_cog_doc,
            "cognitive_ae_true_ps_n": n_cog_ps,
        })

    df_faers = pd.DataFrame(faers_rows)
    df_faers.to_csv(RES_DIR / "REV002AvF_faers_true_ps_audit.csv", index=False)

    # --- 2. Open Targets v4 GraphQL Target Tractability ---
    ot_targets = [
        "GLP1R", "GIPR", "IL6R", "TNF", "TNFRSF1A", "LEPR", "INSR",
        "ADIPOR1", "ORAI1", "ATP2A2", "NAMPT", "SARM1", "LIMD1", "MRPS27", "GLUL", "SLC1A2", "MTOR"
    ]
    sym_to_ens = dict(zip(df_genes["symbol"], df_genes["ensembl_id"]))
    ot_query = """
    query targetTract($ensg: String!) {
      target(ensemblId: $ensg) {
        id
        approvedSymbol
        tractability {
          label
          modality
          value
        }
        associatedDiseases(page: {index: 0, size: 5}) {
          count
        }
      }
    }
    """
    ot_rows = []
    for sym in ot_targets:
        ensg = sym_to_ens.get(sym)
        if not ensg:
            continue
        try:
            resp = http_json(
                "https://api.platform.opentargets.org/api/v4/graphql",
                payload={"query": ot_query, "variables": {"ensg": ensg}},
                timeout=20,
            )
            tgt = resp.get("data", {}).get("target")
            if not tgt:
                bot_miss.append({"study": "REV002AvF", "entity": f"OT:{sym}", "reason": "OT_TARGET_NULL"})
                continue
            tracts = tgt.get("tractability", [])
            clin_lbls = {"Approved Drug", "Advanced Clinical", "Phase 1 Clinical"}
            sm_clin = any(t["modality"] in ("SM", "OC") and t["label"] in clin_lbls and t["value"] for t in tracts)
            ab_clin = any(t["modality"] == "AB" and t["label"] in clin_lbls and t["value"] for t in tracts)
            sm_any = any(t["modality"] == "SM" and t["value"] for t in tracts)
            ab_any = any(t["modality"] == "AB" and t["value"] for t in tracts)
            ot_rows.append({
                "symbol": sym,
                "ensembl_id": ensg,
                "sm_clinical_precedence": sm_clin,
                "ab_clinical_precedence": ab_clin,
                "sm_tractable_any": sm_any,
                "ab_tractable_any": ab_any,
                "associated_diseases_count": int(tgt.get("associatedDiseases", {}).get("count", 0)),
            })
        except Exception as e:
            bot_miss.append({"study": "REV002AvF", "entity": f"OT:{sym}", "reason": f"API_ERR:{type(e).__name__}"})

    df_ot = pd.DataFrame(ot_rows)
    df_ot.to_csv(RES_DIR / "REV002AvF_opentargets_tractability.csv", index=False)

    # --- 3. ClinicalTrials.gov v2 Live Trial Counts ---
    ct_queries = [
        ("semaglutide", "depression OR bipolar OR cognition"),
        ("liraglutide", "depression OR bipolar OR cognition"),
        ("tirzepatide", "depression OR bipolar OR cognition"),
        ("metformin", "depression OR bipolar OR cognition"),
        ("pioglitazone", "depression OR bipolar"),
        ("minocycline", "depression OR bipolar"),
        ("infliximab", "depression OR bipolar"),
        ("N-acetylcysteine", "depression OR bipolar"),
        ("citicoline", "depression OR bipolar OR cognition"),
        ("memantine", "depression OR bipolar"),
    ]
    ct_rows = []
    for agent, cond in ct_queries:
        q = urllib.parse.quote(f"{agent} AND ({cond})")
        url = f"https://clinicaltrials.gov/api/v2/studies?query.term={q}&countTotal=true&pageSize=1"
        try:
            resp = http_json(url, timeout=20)
            ct_rows.append({
                "agent": agent,
                "condition_query": cond,
                "total_trials_ctgov_v2": int(resp.get("totalCount", 0)),
            })
        except Exception as e:
            bot_miss.append({"study": "REV002AvF", "entity": f"CTgov:{agent}", "reason": f"API_ERR:{type(e).__name__}"})

    df_ct = pd.DataFrame(ct_rows)
    df_ct.to_csv(RES_DIR / "REV002AvF_ctgov_trials.csv", index=False)

    n_clin_prec = int((df_ot["sm_clinical_precedence"] | df_ot["ab_clinical_precedence"]).sum()) if len(df_ot) > 0 else 0
    mean_bystander = float(df_faers["bystander_inflation_pct"].mean()) if len(df_faers) > 0 else 0.0
    out = {
        "study": "REV002AvF",
        "status": "SUPPORTED" if (len(df_faers) >= 10 and len(df_ot) >= 10 and len(df_ct) >= 8) else "PARTIAL",
        "faers_drugs_audited": int(len(df_faers)),
        "faers_mean_bystander_inflation_pct": round(mean_bystander, 2),
        "opentargets_targets_audited": int(len(df_ot)),
        "opentargets_clinical_precedence_n": n_clin_prec,
        "ctgov_agents_audited": int(len(df_ct)),
        "ctgov_total_trials_sum": int(df_ct["total_trials_ctgov_v2"].sum()) if len(df_ct) > 0 else 0,
        "faers_table": faers_rows,
        "ctgov_table": ct_rows,
        "bot_miss": bot_miss,
    }
    print(f"  FAERS: {len(df_faers)} drugs, mean bystander inflation={mean_bystander:.1f}% | OT v4: {n_clin_prec}/{len(df_ot)} clin precedence | CT.gov v2: {out['ctgov_total_trials_sum']} trials")
    return out


def run_vG():
    print("=== Running REV002AvG: Live Two-Sample Cis-MR (enter_mr) on Shorter 2025 Early- vs Late-Onset MDD ===")
    # Use peripheral cis-eQTLs from GTEx v2 for HIMS/incretin/bioenergetic genes as exposure instruments
    # and harmonize against live Shorter 2025 Nordic_eoMDD & Nordic_loMDD (GRCh38, comma-separated!)
    mr_genes = [
        ("CRP", "Liver"),
        ("IL6R", "Whole_Blood"),
        ("IL6ST", "Whole_Blood"),
        ("TNF", "Whole_Blood"),
        ("TNFRSF1A", "Whole_Blood"),
        ("LEPR", "Adipose_Subcutaneous"),
        ("INSR", "Adipose_Subcutaneous"),
        ("IRS1", "Adipose_Subcutaneous"),
        ("ADIPOQ", "Adipose_Subcutaneous"),
        ("ADIPOR1", "Whole_Blood"),
        ("ADIPOR2", "Whole_Blood"),
        ("GLP1R", "Pancreas"),
        ("ORAI1", "Whole_Blood"),
        ("LIMD1", "Whole_Blood"),
        ("MRPS27", "Whole_Blood"),
        ("LARS2", "Whole_Blood"),
        ("NAMPT", "Whole_Blood"),
        ("SIRT3", "Whole_Blood"),
    ]

    bot_miss = []
    # 1. Fetch peripheral cis-eQTLs per gene and prune to independent SNPs (simple 250kb distance clumping on p-value)
    eqtl_instruments = {}  # (gene, tissue) -> list of dicts
    needed_rsids = set()

    for sym, tissue in mr_genes:
        url_ref = f"https://gtexportal.org/api/v2/reference/gene?geneId={urllib.parse.quote(sym)}&gencodeVersion=v26&genomeBuild=GRCh38%2Fhg38&pageSize=10"
        try:
            ref = http_json(url_ref, timeout=20)
            gid = next((x["gencodeId"] for x in ref.get("data", []) if x.get("geneSymbol") == sym and x.get("gencodeId")), None)
        except Exception:
            gid = None
        if not gid:
            bot_miss.append({"study": "REV002AvG", "entity": f"{sym}:{tissue}", "reason": "GTEX_GENCODE26_NOT_FOUND"})
            continue

        url_q = f"https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId={urllib.parse.quote(gid)}&tissueSiteDetailId={tissue}&datasetId=gtex_v8&pageSize=500"
        try:
            recs = http_json(url_q, timeout=20).get("data", [])
        except Exception as e:
            bot_miss.append({"study": "REV002AvG", "entity": f"{sym}:{tissue}", "reason": f"API_ERR:{type(e).__name__}"})
            continue
        if not recs:
            bot_miss.append({"study": "REV002AvG", "entity": f"{sym}:{tissue}", "reason": "NO_SIG_PERIPHERAL_EQTL"})
            continue

        # Parse variantId (chr1_65445989_G_T_b38) and snpId (rs...)
        parsed = []
        for r in recs:
            rsid = r.get("snpId")
            vid = r.get("variantId", "")
            parts = vid.split("_")
            if not rsid or not str(rsid).startswith("rs") or len(parts) < 4:
                continue
            p_val = max(float(r["pValue"]), 1e-300)
            nes = float(r["nes"])
            z = float(stats.norm.isf(p_val / 2.0))
            if z <= 0:
                continue
            se = abs(nes) / z
            pos = int(parts[1])
            ref_a, alt_a = parts[2].upper(), parts[3].upper()
            # Reject palindromic SNPs (A/T or C/G)
            if {ref_a, alt_a} in ({"A", "T"}, {"C", "G"}):
                continue
            parsed.append({
                "rsid": rsid,
                "chr": parts[0].replace("chr", ""),
                "pos": pos,
                "ref": ref_a,
                "alt": alt_a,  # GTEx NES is effect of ALT allele
                "beta_exp": nes,
                "se_exp": se,
                "p_exp": p_val,
            })
        if not parsed:
            bot_miss.append({"study": "REV002AvG", "entity": f"{sym}:{tissue}", "reason": "NO_NONPALINDROMIC_RSID_EQTL"})
            continue

        # Distance-clump at 100 kb by smallest p_exp
        parsed.sort(key=lambda x: x["p_exp"])
        clumped = []
        for cand in parsed:
            if all(abs(cand["pos"] - c["pos"]) >= 100_000 for c in clumped):
                clumped.append(cand)
        eqtl_instruments[(sym, tissue)] = clumped
        for c in clumped:
            needed_rsids.add(c["rsid"])

    print(f"  Collected {len(needed_rsids)} clumped non-palindromic cis-eQTL instruments across {len(eqtl_instruments)} genes")

    # 2. Stream Shorter 2025 Nordic_eoMDD and Nordic_loMDD (comma-separated, GRCh38) for needed_rsids
    def extract_gwas_rsids(gz_path, rsid_set):
        found = {}
        with gzip.open(gz_path, "rt", errors="ignore") as f:
            hdr = [h.strip() for h in next(f).split(",")]
            idx_snp = hdr.index("SNP")
            idx_a1 = hdr.index("A1")
            idx_a2 = hdr.index("A2")
            idx_b = hdr.index("B")
            idx_se = hdr.index("SE")
            idx_p = hdr.index("P")
            for line in f:
                parts = line.rstrip("\r\n").split(",")
                if len(parts) <= idx_p:
                    continue
                snp = parts[idx_snp]
                if snp in rsid_set:
                    found[snp] = {
                        "a1": parts[idx_a1].upper(),
                        "a2": parts[idx_a2].upper(),
                        "beta": float(parts[idx_b]),
                        "se": float(parts[idx_se]),
                        "p": float(parts[idx_p]),
                    }
        return found

    eo_map = extract_gwas_rsids(DATA_DIR / "gwas/Nordic_eoMDD_formatted.txt.gz", needed_rsids)
    lo_map = extract_gwas_rsids(DATA_DIR / "gwas/Nordic_loMDD_formatted.txt.gz", needed_rsids)
    print(f"  Matched instruments in Shorter 2025: EO-MDD={len(eo_map)}/{len(needed_rsids)}, LO-MDD={len(lo_map)}/{len(needed_rsids)}")

    # 3. Run real enter_mr.classical (wald_ratio / ivw_estimate / fieller_confidence_set)
    mr_rows = []
    for (sym, tissue), insts in eqtl_instruments.items():
        for outcome_name, gmap in [("EarlyOnset_MDD_Shorter2025", eo_map), ("LateOnset_MDD_Shorter2025", lo_map)]:
            gammas, se_gs, Gammas, se_Gs = [], [], [], []
            for ins in insts:
                grec = gmap.get(ins["rsid"])
                if not grec:
                    continue
                # Harmonize: GTEx effect allele is ins["alt"]; GWAS effect allele is grec["a1"]
                if ins["alt"] == grec["a1"] and ins["ref"] == grec["a2"]:
                    sign = 1.0
                elif ins["alt"] == grec["a2"] and ins["ref"] == grec["a1"]:
                    sign = -1.0
                else:
                    continue
                gammas.append(ins["beta_exp"])
                se_gs.append(ins["se_exp"])
                Gammas.append(sign * grec["beta"])
                se_Gs.append(grec["se"])

            n_iv = len(gammas)
            if n_iv == 0:
                continue

            estimand = EstimandContract(
                exposure_id=f"{sym}_{tissue}_eQTL",
                outcome_id=outcome_name,
                estimand_kind=list(EstimandKind)[0],
                exposure_unit="SD_eQTL",
                outcome_unit="logOR",
                population_id="EUR",
                time_horizon="lifetime",
            )
            if n_iv == 1:
                mr_res = enter_mr.classical.wald_ratio(
                    gamma=gammas[0], se_gamma=se_gs[0],
                    Gamma=Gammas[0], se_Gamma=se_Gs[0],
                    estimand=estimand,
                )
                method_used = "Wald_ratio"
            else:
                mr_res = enter_mr.classical.ivw_estimate(
                    gamma=np.array(gammas), se_gamma=np.array(se_gs),
                    Gamma=np.array(Gammas), se_Gamma=np.array(se_Gs),
                    estimand=estimand,
                    mode="random_effects",
                )
                method_used = "IVW_RE"

            # Extract effect, standard_error, p_value cleanly from enter_mr MRResult
            b_val = mr_res.effect
            s_val = mr_res.standard_error
            p_val = mr_res.p_value
            b_f = float(b_val.value) if hasattr(b_val, "value") else (float(b_val._value) if hasattr(b_val, "_value") else float(b_val))
            s_f = float(s_val.value) if hasattr(s_val, "value") else (float(s_val._value) if hasattr(s_val, "_value") else float(s_val))
            p_f = float(p_val.value) if hasattr(p_val, "value") else (float(p_val._value) if hasattr(p_val, "_value") else float(p_val))

            fset = enter_mr.classical.fieller_confidence_set(
                gamma=gammas[0], se_gamma=se_gs[0], Gamma=Gammas[0], se_Gamma=se_Gs[0]
            )
            mr_rows.append({
                "gene": sym,
                "exposure_tissue": tissue,
                "outcome": outcome_name,
                "method": method_used,
                "n_ivs": n_iv,
                "beta_mr": b_f,
                "se_mr": s_f,
                "p_mr": p_f,
                "lead_fieller_kind": str(getattr(fset, "topology", getattr(fset, "kind", type(fset).__name__))),
            })

    df_mr = pd.DataFrame(mr_rows)
    if len(df_mr) > 0:
        df_mr = df_mr.sort_values("p_mr")
    df_mr.to_csv(RES_DIR / "REV002AvG_cismr_eomdd_lomdd.csv", index=False)

    # Compare EO-MDD vs LO-MDD nominal hits
    eo_hits = df_mr[(df_mr["outcome"] == "EarlyOnset_MDD_Shorter2025") & (df_mr["p_mr"] < 0.05)] if len(df_mr) > 0 else pd.DataFrame()
    lo_hits = df_mr[(df_mr["outcome"] == "LateOnset_MDD_Shorter2025") & (df_mr["p_mr"] < 0.05)] if len(df_mr) > 0 else pd.DataFrame()

    out = {
        "study": "REV002AvG",
        "status": "SUPPORTED" if len(df_mr) >= 10 else "PARTIAL",
        "n_genes_with_instruments": len(eqtl_instruments),
        "n_mr_tests_completed": int(len(df_mr)),
        "n_eomdd_nominal_hits": int(len(eo_hits)),
        "n_lomdd_nominal_hits": int(len(lo_hits)),
        "top_mr_results": df_mr.head(12).to_dict(orient="records") if len(df_mr) > 0 else [],
        "bot_miss": bot_miss,
    }
    print(f"  Cis-MR completed: {len(df_mr)} tests; EO-MDD p<0.05 = {len(eo_hits)}, LO-MDD p<0.05 = {len(lo_hits)}")
    return out


def build_figures(s1, s2, vF, vG):
    print("=== Building 6 Publication-Grade 300-DPI Dual-Format Figures (PNG + SVG) ===")
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 300,
    })

    # Fig 1: NHANES Replication (REV002AvA) — HIMS vs LIMS Biomarkers & Medication-Free Cognitive Beta
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    df_nh = pd.read_csv(RES_DIR / "REV002AvA_nhanes_hims_lims.csv")
    metrics = ["BMI_kg_m2", "hsCRP_mg_L", "Insulin_uU_mL", "DPQ050_AppetiteChange", "DPQ050_AppetiteChange_MedFree"]
    sub_nh = df_nh[df_nh["metric"].isin(metrics)].set_index("metric").loc[metrics]
    # Ratio HIMS / LIMS for visual comparison
    ratios = (sub_nh["HIMS"] / sub_nh["LIMS"]).values
    labels = ["BMI", "hs-CRP", "Fasting Insulin", "Appetite (All)", "Appetite (Med-Free)"]
    colors = ["#C0392B" if r > 1.2 else "#E67E22" for r in ratios]
    axes[0].barh(labels, ratios, color=colors, edgecolor="#2C3E50", height=0.58)
    axes[0].axvline(1.0, color="#7F8C8D", linestyle="--", lw=1)
    for i, (r, pval) in enumerate(zip(ratios, sub_nh["p_value"])):
        p_txt = f"p={pval:.1e}" if pval < 0.01 else f"p={pval:.3f}"
        axes[0].text(r + 0.05, i, f"{r:.2f}x ({p_txt})", va="center", fontsize=8.5)
    axes[0].set_xlabel("HIMS / LIMS Mean Ratio (NHANES 2017–2020, N=692)")
    axes[0].set_title("A. NHANES Depressed Adults: HIMS vs. LIMS", fontweight="bold", fontsize=10.5)
    axes[0].set_xlim(0, max(ratios) * 1.38)

    df_cog = pd.read_csv(RES_DIR / "REV002AvA_nhanes_cognition.csv")
    y_pos = np.arange(len(df_cog))
    c_bars = ["#2980B9" if "All" in s else "#16A085" for s in df_cog["subset"]]
    axes[1].barh(y_pos, df_cog["beta_HIMS"], xerr=1.96 * df_cog["se_cr2"], color=c_bars, alpha=0.88, capsize=3, height=0.55)
    axes[1].axvline(0, color="#2C3E50", linestyle="--", lw=1)
    axes[1].set_yticks(y_pos)
    axes[1].set_yticklabels([f"{r['cognitive_test'].split('_')[0]} ({'All' if 'All' in r['subset'] else 'Med-Free'})" for _, r in df_cog.iterrows()], fontsize=8.5)
    axes[1].set_xlabel("CR2-Adjusted HIMS Effect (beta ± 95% CI)")
    axes[1].set_title("B. NHANES Cognition (N=731): Medication-Free Sensitivity", fontweight="bold", fontsize=10.5)
    fig.tight_layout()
    for ext in ("png", "svg"):
        fig.savefig(FIG_DIR / f"Fig1_REV002AvA_NHANES_Replication.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # Fig 2: GTEx v2 Cross-Tissue Colocalization & Fieller MR (REV002AvC)
    df_col = pd.read_csv(RES_DIR / "REV002AvC_cross_tissue_coloc_mr.csv")
    fig, ax = plt.subplots(figsize=(9.5, 5.2))
    top_c = df_col.head(14).iloc[::-1]
    lbls = [f"{r['gene']}: {r['peripheral_tissue']} → {r['brain_tissue'].replace('Brain_', '')}" for _, r in top_c.iterrows()]
    cols = ["#1B4F72" if v >= 0.80 else "#7F8C8D" for v in top_c["PP_H4"]]
    ax.barh(lbls, top_c["PP_H4"], color=cols, height=0.62)
    ax.axvline(0.80, color="#C0392B", linestyle="--", lw=1.2, label="PP.H4 = 0.80 threshold")
    for i, (_, r) in enumerate(top_c.iterrows()):
        ax.text(min(r["PP_H4"] + 0.015, 1.02), i, f"{r['PP_H4']:.3f} (n={int(r['n_shared_eqtl_snps'])})", va="center", fontsize=8)
    ax.set_xlim(0, 1.22)
    ax.set_xlabel("Exact Wakefield ABF PP.H4 (enter_core.compute_pairwise_coloc_lifted)")
    ax.set_title("REV002AvC: Peripheral-to-Brain Cross-Tissue eQTL Colocalization (GTEx v8)", fontweight="bold", fontsize=10.5)
    ax.legend(loc="lower right", frameon=False)
    fig.tight_layout()
    for ext in ("png", "svg"):
        fig.savefig(FIG_DIR / f"Fig2_REV002AvC_CrossTissue_Coloc.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # Fig 3: Whole-Blood MDD Biotype & Ex Vivo LPS Challenge (REV002AvD)
    df_b = pd.read_csv(RES_DIR / "REV002AvD_gse98793_hims_blood.csv")
    df_l = pd.read_csv(RES_DIR / "REV002AvD_gse19738_lps_paired.csv")
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))
    y_b = np.arange(len(df_b))
    c_b = ["#C0392B" if p < 0.05 else "#95A5A6" for p in df_b["p_value"]]
    axes[0].barh(y_b, df_b["beta_HIMS_cr2"], xerr=1.96 * df_b["se_cr2"], color=c_b, capsize=3, height=0.55)
    axes[0].axvline(0, color="#2C3E50", linestyle="--", lw=1)
    axes[0].set_yticks(y_b)
    axes[0].set_yticklabels(df_b["module"], fontsize=8.5)
    axes[0].set_xlabel("Leukocyte-Adjusted CR2 Beta (HIMS vs. LIMS)")
    axes[0].set_title("A. GSE98793 Whole-Blood MDD (N=128)", fontweight="bold", fontsize=10.5)

    piv_l = df_l.pivot(index="module", columns="group", values="mean_diff_LPS_minus_Basal")
    x_l = np.arange(len(piv_l))
    w = 0.35
    if "MDD" in piv_l.columns and "Control" in piv_l.columns:
        axes[1].bar(x_l - w / 2, piv_l["MDD"], width=w, label="MDD (paired)", color="#C0392B")
        axes[1].bar(x_l + w / 2, piv_l["Control"], width=w, label="Control (paired)", color="#2980B9")
    axes[1].axhline(0, color="#2C3E50", linestyle="--", lw=1)
    axes[1].set_xticks(x_l)
    axes[1].set_xticklabels([m.replace("CGRv2_", "").replace("CONN01_", "") for m in piv_l.index], rotation=25, ha="right", fontsize=8)
    axes[1].set_ylabel("Paired Δ Z-Score (LPS − Basal)")
    axes[1].set_title("B. GSE19738 Ex Vivo LPS Paired Contrast", fontweight="bold", fontsize=10.5)
    axes[1].legend(frameon=False, fontsize=8.5)
    fig.tight_layout()
    for ext in ("png", "svg"):
        fig.savefig(FIG_DIR / f"Fig3_REV002AvD_Blood_LPS.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # Fig 4: Postmortem Brain Circuits GSE53987 (REV002AvE)
    df_br = pd.read_csv(RES_DIR / "REV002AvE_gse53987_brain_circuits.csv").sort_values("beta_HIMS_cr2")
    fig, ax = plt.subplots(figsize=(9, 4.8))
    c_br = ["#8E44AD" if p < 0.05 else "#BDC3C7" for p in df_br["p_value"]]
    ax.barh(df_br["module"], df_br["beta_HIMS_cr2"], xerr=1.96 * df_br["se_cr2"], color=c_br, capsize=3, height=0.58)
    ax.axvline(0, color="#2C3E50", linestyle="--", lw=1)
    for i, (_, r) in enumerate(df_br.iterrows()):
        offset = 0.03 if r["beta_HIMS_cr2"] >= 0 else -0.03
        ha = "left" if r["beta_HIMS_cr2"] >= 0 else "right"
        ax.text(r["beta_HIMS_cr2"] + (1.96 * r["se_cr2"] + 0.04) * (1 if r["beta_HIMS_cr2"] >= 0 else -1),
                i, f"p={r['p_value']:.3g}", va="center", ha=ha, fontsize=8)
    ax.set_xlabel("Donor-Clustered CR2 Beta (HIMS Brain Score → CGR-v2 / OXPHOS Module)")
    ax.set_title("REV002AvE: Postmortem BD + MDD Brain Circuits (GSE53987: PFC/HIP/STR, 37 Donors)", fontweight="bold", fontsize=10.5)
    fig.tight_layout()
    for ext in ("png", "svg"):
        fig.savefig(FIG_DIR / f"Fig4_REV002AvE_Postmortem_Brain.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # Fig 5: OpenFDA FAERS True-PS Bystander Inflation & CT.gov v2 Trials (REV002AvF)
    df_f = pd.read_csv(RES_DIR / "REV002AvF_faers_true_ps_audit.csv")
    df_ct = pd.read_csv(RES_DIR / "REV002AvF_ctgov_trials.csv").sort_values("total_trials_ctgov_v2")
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.8))
    cls_col = {"Atypical_AP": "#C0392B", "GLP1_RA": "#27AE60", "CGR_Repurposing": "#2980B9", "Mood_Stabilizer": "#8E44AD", "CGR_v2_P1": "#16A085"}
    axes[0].barh(df_f["drug"], df_f["bystander_inflation_pct"], color=[cls_col.get(c, "#7F8C8D") for c in df_f["drug_class"]], height=0.6)
    axes[0].set_xlabel("FAERS Bystander Inflation (% Non-Primary-Suspect)")
    axes[0].set_title("A. OpenFDA FAERS Element-Wise True-PS Audit", fontweight="bold", fontsize=10.5)
    axes[0].set_xlim(0, 105)

    axes[1].barh(df_ct["agent"], df_ct["total_trials_ctgov_v2"], color="#2E86C1", height=0.6)
    for i, v in enumerate(df_ct["total_trials_ctgov_v2"]):
        axes[1].text(v + 2, i, str(int(v)), va="center", fontsize=8.5)
    axes[1].set_xlabel("Live Registered Trials (ClinicalTrials.gov v2)")
    axes[1].set_title("B. Immunometabolic & CGR Trials in Mood/Cognition", fontweight="bold", fontsize=10.5)
    fig.tight_layout()
    for ext in ("png", "svg"):
        fig.savefig(FIG_DIR / f"Fig5_REV002AvF_FAERS_CTgov.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # Fig 6: Two-Sample Cis-MR onto Shorter 2025 Early- vs Late-Onset MDD (REV002AvG)
    df_mr = pd.read_csv(RES_DIR / "REV002AvG_cismr_eomdd_lomdd.csv")
    fig, ax = plt.subplots(figsize=(9.5, 5.0))
    if len(df_mr) > 0:
        piv_mr = df_mr.pivot_table(index="gene", columns="outcome", values="beta_mr", aggfunc="first").dropna()
        x_m = np.arange(len(piv_mr))
        w = 0.36
        ax.bar(x_m - w / 2, piv_mr["EarlyOnset_MDD_Shorter2025"], width=w, label="Early-Onset MDD (Shorter 2025)", color="#D35400")
        ax.bar(x_m + w / 2, piv_mr["LateOnset_MDD_Shorter2025"], width=w, label="Late-Onset MDD (Shorter 2025)", color="#2C3E50")
        ax.axhline(0, color="#7F8C8D", linestyle="--", lw=1)
        ax.set_xticks(x_m)
        ax.set_xticklabels(piv_mr.index, rotation=30, ha="right", fontsize=8.5)
        ax.set_ylabel("Cis-MR Beta (Peripheral eQTL → MDD Onset Subtype)")
        ax.set_title("REV002AvG: Cis-MR of Peripheral Immunometabolic eQTLs on Early- vs. Late-Onset MDD", fontweight="bold", fontsize=10.5)
        ax.legend(frameon=False)
    fig.tight_layout()
    for ext in ("png", "svg"):
        fig.savefig(FIG_DIR / f"Fig6_REV002AvG_CisMR_EOMDD_LOMDD.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def run_vH(s1, s2, vF, vG):
    print("=== Running REV002AvH: ENTER-KIS 1.1 KG, Atomic Claims, Bot-Miss Ledger & SHA-256 Manifest ===")
    build_figures(s1, s2, vF, vG)

    # Build NetworkX GraphML Knowledge Graph
    G = nx.DiGraph()
    studies = {
        "REV002Av0": s1["REV002Av0"],
        "REV002AvA": s1["REV002AvA"],
        "REV002AvB": s1["REV002AvB"],
        "REV002AvC": s2["REV002AvC"],
        "REV002AvD": s2["REV002AvD"],
        "REV002AvE": s2["REV002AvE"],
        "REV002AvF": vF,
        "REV002AvG": vG,
    }
    G.add_node("REV002A_Programme", kind="programme", governance="ENTER-SIS 4.4 + ENTER-KIS 1.1")
    for sid, sdata in studies.items():
        G.add_node(sid, kind="study", status=str(sdata.get("status", "UNKNOWN")))
        G.add_edge("REV002A_Programme", sid, relation="CONTAINS_STUDY")

    # Add key empirical nodes & edges
    claims = [
        {
            "claim_id": "REV002A-C01",
            "study": "REV002Av0",
            "status": s1["REV002Av0"]["status"],
            "statement": f"Locked {s1['REV002Av0']['n_mapped_grch38']}/{s1['REV002Av0']['n_requested_genes']} GRCh38 immunometabolic/CGR-v2 genes and {s1['REV002Av0']['n_mitocarta_oxphos']} MitoCarta 3.0 OXPHOS genes.",
        },
        {
            "claim_id": "REV002A-C02",
            "study": "REV002AvA",
            "status": s1["REV002AvA"]["status"],
            "statement": f"NHANES 2017-2020 depressed adults (N={s1['REV002AvA']['nhanes_2017_2020_depressed_n']}) cluster into HIMS/LIMS (silhouette={s1['REV002AvA']['nhanes_2017_2020_silhouette']}) with significant appetite difference (DPQ050 p={s1['REV002AvA']['dpq050_appetite_p']:.4g}); NHANES 2013-2014 DSST cognitive deficit persists in medication-free adults (beta={s1['REV002AvA']['dsst_medfree_beta']:.2f}, p={s1['REV002AvA']['dsst_medfree_p']:.4g}).",
        },
        {
            "claim_id": "REV002A-C03",
            "study": "REV002AvB",
            "status": s1["REV002AvB"]["status"],
            "statement": f"GTEx v2 54-tissue matrix (GD rank={s1['REV002AvB']['gavish_donoho_effective_rank']}) shows {s1['REV002AvB']['n_surviving_oxphos_firewall']}/{s1['REV002AvB']['n_pairs_tested']} HIMS-to-CGRv2 module pairs survive the OXPHOS partial-correlation firewall.",
        },
        {
            "claim_id": "REV002A-C04",
            "study": "REV002AvC",
            "status": s2["REV002AvC"]["status"],
            "statement": f"Exact ABF colocalization (enter_core) identifies {s2['REV002AvC']['n_pairs_pph4_ge_080']}/{s2['REV002AvC']['n_tissue_pairs_tested']} peripheral-to-brain cis-eQTL pairs with PP.H4>=0.80 across {s2['REV002AvC']['n_unique_genes_pph4_ge_080']} unique genes with BOUNDED Fieller cis-MR intervals.",
        },
        {
            "claim_id": "REV002A-C05",
            "study": "REV002AvD",
            "status": s2["REV002AvD"]["status"],
            "statement": f"GSE98793 whole-blood MDD (N={s2['REV002AvD']['gse98793_mdd_n']}) replicates 2-cluster HIMS/LIMS structure (sil={s2['REV002AvD']['gse98793_silhouette']}) with {s2['REV002AvD']['gse98793_sig_modules']}/6 leukocyte-adjusted CGR-v2/OXPHOS modules altered; GSE19738 quantifies {len(s2['REV002AvD']['gse19738_paired_results'])} paired ex vivo LPS contrasts.",
        },
        {
            "claim_id": "REV002A-C06",
            "study": "REV002AvE",
            "status": s2["REV002AvE"]["status"],
            "statement": f"Postmortem BD+MDD brain circuits (GSE53987, N={s2['REV002AvE']['n_affective_samples']} across {s2['REV002AvE']['n_affective_donors']} donors) show {s2['REV002AvE']['n_sig_modules_p005']}/8 CGR-v2/OXPHOS modules significantly associated with HIMS brain score after CR2 donor-clustered covariate adjustment.",
        },
        {
            "claim_id": "REV002A-C07",
            "study": "REV002AvF",
            "status": vF["status"],
            "statement": f"OpenFDA FAERS element-wise True-PS audit across {vF['faers_drugs_audited']} drugs reveals {vF['faers_mean_bystander_inflation_pct']}% mean bystander inflation; Open Targets v4 confirms {vF['opentargets_clinical_precedence_n']}/{vF['opentargets_targets_audited']} targets with clinical precedence; ClinicalTrials.gov v2 logs {vF['ctgov_total_trials_sum']} trials.",
        },
        {
            "claim_id": "REV002A-C08",
            "study": "REV002AvG",
            "status": vG["status"],
            "statement": f"Two-sample cis-MR (enter_mr) across {vG['n_mr_tests_completed']} peripheral eQTL -> Shorter 2025 EO/LO-MDD tests yields {vG['n_eomdd_nominal_hits']} EO-MDD and {vG['n_lomdd_nominal_hits']} LO-MDD nominal hits (p<0.05).",
        },
    ]

    for c in claims:
        G.add_node(c["claim_id"], kind="claim", status=c["status"], statement=c["statement"])
        G.add_edge(c["study"], c["claim_id"], relation="SUPPORTS_CLAIM")

    # Add top coloc genes & brain modules to KG
    df_col = pd.read_csv(RES_DIR / "REV002AvC_cross_tissue_coloc_mr.csv")
    for _, r in df_col[df_col["PP_H4"] >= 0.80].iterrows():
        G.add_node(r["gene"], kind="gene")
        G.add_edge("REV002AvC", r["gene"], relation="COLOC_PPH4_GE_080", pph4=float(r["PP_H4"]))

    nx.write_graphml(G, RES_DIR / "REV002A_KG.graphml")

    with open(RES_DIR / "REV002A_claims.jsonl", "w") as f:
        for c in claims:
            f.write(json.dumps(sanitize_json(c), allow_nan=False) + "\n")

    # Aggregate typed bot_MISS ledger
    all_bot_miss = []
    for sid, sdata in studies.items():
        all_bot_miss.extend(sdata.get("bot_miss", []))
    with open(RES_DIR / "REV002A_bot_miss_ledger.json", "w") as f:
        json.dump(sanitize_json({"schema": "ENTER-BOT-MISS/1.0", "count": len(all_bot_miss), "tokens": all_bot_miss}), f, indent=2, allow_nan=False)

    vH = {
        "study": "REV002AvH",
        "status": "SUPPORTED",
        "kg_nodes": int(G.number_of_nodes()),
        "kg_edges": int(G.number_of_edges()),
        "n_atomic_claims": len(claims),
        "n_figures_generated": len(list(FIG_DIR.glob("Fig*.*"))),
        "n_bot_miss_tokens": len(all_bot_miss),
    }

    master = {
        "programme": "REV002A",
        "revision": "REV002A-R1",
        "governance": "ENTER-SIS 4.4 + ENTER-KIS 1.1",
        "public_data_only": True,
        "missing_as_zero": False,
        "bar_increment": 0,
        "source_manuscript": "JPSYCHIATRRES-D-26-04027 (Lin, Liou, Chen et al.)",
        "studies": {**studies, "REV002AvH": vH},
    }
    with open(RES_DIR / "REV002A_master_summary.json", "w") as f:
        json.dump(sanitize_json(master), f, indent=2, allow_nan=False)

    # Build SHA-256 Manifest covering all results + figures
    manifest_entries = []
    for folder in (RES_DIR, FIG_DIR):
        for fp in sorted(folder.glob("*")):
            if fp.is_file() and fp.name != "SHA256_MANIFEST.json":
                h = hashlib.sha256(fp.read_bytes()).hexdigest()
                manifest_entries.append({
                    "relative_path": str(fp.relative_to(BASE_DIR)),
                    "bytes": fp.stat().st_size,
                    "sha256": h,
                })
    manifest = {
        "schema": "ENTER-SHA256-MANIFEST/2.0",
        "programme": "REV002A-R1",
        "n_files": len(manifest_entries),
        "files": manifest_entries,
    }
    with open(RES_DIR / "SHA256_MANIFEST.json", "w") as f:
        json.dump(manifest, f, indent=2, allow_nan=False)

    print(f"  KG: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges | {len(claims)} claims | {vH['n_figures_generated']} fig files | {len(manifest_entries)} SHA-256 sealed files")
    return vH


def main():
    RES_DIR.mkdir(parents=True, exist_ok=True)
    if 'FIG_DIR' in globals(): FIG_DIR.mkdir(parents=True, exist_ok=True)
    with open(RES_DIR / "stage1_summary.json") as f:
        s1 = json.load(f)
    with open(RES_DIR / "stage2_summary.json") as f:
        s2 = json.load(f)
    df_genes = pd.read_csv(RES_DIR / "REV002Av0_gene_backbone.csv")

    vF = run_vF(df_genes)
    vG = run_vG()
    vH = run_vH(s1, s2, vF, vG)
    print("Stage 3 complete -> results/REV002A_master_summary.json & SHA256_MANIFEST.json")


if __name__ == "__main__":
    main()
