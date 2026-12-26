#!/usr/bin/env python3
"""
Phase 1 Live Open-Access Staging for Suite rOnc_R1:
1. Broad MitoCarta 3.0 (Human.MitoPathways3.0.gmx)
2. GTEx v8 54-Tissue Median TPM + 500 Pan-Tissue Expression-Decile Controls
3. Ensembl GRCh38 REST Gene/Coordinates Lookup + 1000G Phase 3 5-Ancestry LD Portability
4. gnomAD v4.1 Canonical Constraint Metrics (streamed via curl -4)
5. HAGR AnAge Longevity & Body-Mass Database
6. cgr-v2.grok.me Synapse Ledger Live Anchor
7. OpenFDA FAERS Element-Wise True-PS Disproportionality Across 24 Oncology & Control Drugs
8. ClinicalTrials.gov v2 Oncology Pipeline Matrix
9. ChEMBL v34 REST Target Potency, GTEx Portal v2 eQTL/sQTL, EBI GWAS Catalog v2, Open Targets v4 GraphQL & NCI GDC API
"""
from __future__ import annotations

import gzip
import hashlib
import io
import json
import math
import re
import subprocess
import time
import urllib.parse
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Set

import numpy as np
import pandas as pd

from ronc_suite.core_io import (
    COMPLEX_V_LEGACY_MAP,
    ENTER_ONC_MODULES,
    USER_AGENT,
    all_core_symbols,
    curl4_download,
    curl4_json,
    resolve_paths,
    write_clean_csv,
    write_strict_json,
)


def stage_mitocarta_and_gtex(api_dir: Path) -> Set[str]:
    api_dir.mkdir(parents=True, exist_ok=True)
    # 1. Broad MitoCarta 3.0
    gmx_p = api_dir / "Human.MitoPathways3.0.gmx"
    curl4_download("https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoPathways3.0.gmx", gmx_p, timeout=60)
    lines = [ln.rstrip("\r\n").split("\t") for ln in gmx_p.read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip()]
    headers = lines[0]
    mito_sets: Dict[str, List[str]] = {h.strip(): [] for h in headers if h.strip()}
    col_names = [h.strip() for h in headers]
    for row in lines[2:]:
        for idx, val in enumerate(row):
            if idx < len(col_names) and col_names[idx] and val.strip():
                mito_sets[col_names[idx]].append(val.strip().upper())
    oxphos_genes = sorted(set(mito_sets.get("OXPHOS", [])))
    c1_genes = sorted(set(mito_sets.get("Complex I", [])))
    c5_genes = sorted(set(mito_sets.get("Complex V", [])))
    write_strict_json(api_dir / "mitocarta3_pathways.json", {
        "n_pathways": len(mito_sets),
        "OXPHOS": oxphos_genes,
        "Complex_I": c1_genes,
        "Complex_II": sorted(set(mito_sets.get("Complex II", []))),
        "Complex_III": sorted(set(mito_sets.get("Complex III", []))),
        "Complex_IV": sorted(set(mito_sets.get("Complex IV", []))),
        "Complex_V": c5_genes,
        "Mitophagy": sorted(set(mito_sets.get("Mitophagy", []))),
        "mtDNA_maintenance": sorted(set(mito_sets.get("mtDNA maintenance", []))),
    })
    print(f"  [OK] MitoCarta 3.0: {len(mito_sets)} pathways, OXPHOS={len(oxphos_genes)} genes")

    # 2. GTEx v8 54-tissue Median TPM -> extract universe + 500 pan-tissue decile controls
    core_syms = all_core_symbols() | set(oxphos_genes)
    gtex_gz = api_dir / "gtex_v8_median_tpm.gct.gz"
    curl4_download(
        "https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz",
        gtex_gz, timeout=120,
    )
    target_rows: List[Dict[str, Any]] = []
    bg_candidates: List[Dict[str, Any]] = []
    tissues: List[str] = []
    with gzip.open(gtex_gz, "rt", errors="replace") as fh:
        _ = fh.readline()
        _ = fh.readline()
        hdr = fh.readline().rstrip("\r\n").split("\t")
        tissues = hdr[2:]
        for line in fh:
            toks = line.rstrip("\r\n").split("\t")
            if len(toks) < len(tissues) + 2:
                continue
            ensg = toks[0].split(".")[0]
            sym = toks[1].strip().upper()
            vals = np.array([float(x) for x in toks[2:len(tissues) + 2]], dtype=np.float64)
            med_tpm = float(np.median(vals))
            rec = {"ensembl_id": ensg, "gene_symbol": sym, "median_54tissue_tpm": med_tpm}
            for t_i, t_name in enumerate(tissues):
                rec[t_name] = float(vals[t_i])
            if sym in core_syms:
                target_rows.append(rec)
            elif med_tpm > 0.5 and re.match(r"^[A-Z][A-Z0-9]{1,11}$", sym) and not sym.startswith(("RPL", "RPS", "MT-", "HLA-")):
                bg_candidates.append(rec)
    gtex_gz.unlink(missing_ok=True)

    df_targets = pd.DataFrame(target_rows).sort_values("median_54tissue_tpm", ascending=False).drop_duplicates("gene_symbol")
    df_bg = pd.DataFrame(bg_candidates).drop_duplicates("gene_symbol")
    # Stratified 10-decile sampling of 500 pan-tissue expression-matched negative controls (50 per decile)
    df_bg["decile"] = pd.qcut(df_bg["median_54tissue_tpm"], q=10, labels=False, duplicates="drop")
    rng = np.random.default_rng(20261226)
    sampled_parts = []
    for dec, grp in df_bg.groupby("decile"):
        n_take = min(50, len(grp))
        idx = rng.choice(grp.index.values, size=n_take, replace=False)
        sampled_parts.append(grp.loc[idx])
    df_ctrl = pd.concat(sampled_parts, ignore_index=True).head(500)
    write_clean_csv(api_dir / "gtex_v8_54tissue_targets.csv", df_targets)
    write_clean_csv(api_dir / "gtex_v8_500_decile_controls.csv", df_ctrl)
    print(f"  [OK] GTEx v8 54 tissues: {len(df_targets)} target genes + {len(df_ctrl)} decile controls")

    universe = core_syms | set(df_ctrl["gene_symbol"].astype(str).str.upper())
    return universe


def stage_ensembl_gnomad_anage_cgr(api_dir: Path, universe: Set[str]) -> None:
    # 3. Ensembl GRCh38 batch symbol lookup (chunks of 150)
    core_list = sorted(all_core_symbols())
    ens_map: Dict[str, Any] = {}
    for i in range(0, len(core_list), 150):
        chunk = core_list[i:i + 150]
        res = curl4_json(
            "https://rest.ensembl.org/lookup/symbol/homo_sapiens",
            method="POST",
            payload={"symbols": chunk},
            timeout=35,
        )
        if isinstance(res, dict):
            for sym, obj in res.items():
                if isinstance(obj, dict) and obj.get("id"):
                    ens_map[sym.upper()] = {
                        "ensembl_id": obj.get("id"),
                        "seq_region_name": str(obj.get("seq_region_name", "")),
                        "start": int(obj.get("start", 0)),
                        "end": int(obj.get("end", 0)),
                        "strand": int(obj.get("strand", 1)),
                        "biotype": str(obj.get("biotype", "")),
                    }
    write_strict_json(api_dir / "ronc_ontology_ensembl.json", {
        "modules": ENTER_ONC_MODULES,
        "complex_v_legacy_map": COMPLEX_V_LEGACY_MAP,
        "ensembl_grch38": ens_map,
        "universe_size": len(universe),
    })
    print(f"  [OK] Ensembl GRCh38 mapped: {len(ens_map)}/{len(core_list)} core oncology symbols")

    # 4. Stream gnomAD v4.1 constraint TSV keeping only universe canonical transcripts
    gnomad_out = api_dir / "gnomad_v4_1_universe_constraint.csv"
    if not gnomad_out.exists():
        cmd = [
            "curl", "-4", "-fsSL", "--retry", "3", "--max-time", "120", "-A", USER_AGENT,
            "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv",
        ]
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, errors="replace")
        rows_g: Dict[str, Dict[str, Any]] = {}
        if proc.stdout is not None:
            hdr = proc.stdout.readline().rstrip("\r\n").split("\t")
            col_i = {c: idx for idx, c in enumerate(hdr)}
            i_gene = col_i.get("gene", 0)
            i_canon = col_i.get("canonical", -1)
            i_mane = col_i.get("mane_select", -1)
            i_loeuf = col_i.get("lof.oe_ci.upper", -1)
            i_pli = col_i.get("lof.pLI", -1)
            i_loe = col_i.get("lof.oe", -1)
            i_misz = col_i.get("mis.z_score", -1)
            for line in proc.stdout:
                toks = line.rstrip("\r\n").split("\t")
                if len(toks) <= i_gene:
                    continue
                g = toks[i_gene].strip().upper()
                if g not in universe:
                    continue
                is_mane = (i_mane >= 0 and i_mane < len(toks) and toks[i_mane].lower() == "true")
                is_can = (i_canon >= 0 and i_canon < len(toks) and toks[i_canon].lower() == "true")
                def _flt(idx: int) -> float:
                    if idx < 0 or idx >= len(toks) or toks[idx] in {"", "NA", "NaN"}:
                        return float("nan")
                    try:
                        return float(toks[idx])
                    except Exception:
                        return float("nan")
                loeuf = _flt(i_loeuf)
                if not math.isfinite(loeuf):
                    continue
                prio = 2 if is_mane else (1 if is_can else 0)
                if g not in rows_g or prio > rows_g[g]["_prio"]:
                    rows_g[g] = {
                        "gene_symbol": g,
                        "loeuf": loeuf,
                        "pLI": _flt(i_pli),
                        "lof_oe": _flt(i_loe),
                        "mis_z": _flt(i_misz),
                        "is_mane_or_canonical": bool(prio > 0),
                        "_prio": prio,
                    }
        proc.wait()
        df_gn = pd.DataFrame(list(rows_g.values())).drop(columns=["_prio"], errors="ignore")
        write_clean_csv(gnomad_out, df_gn)
        print(f"  [OK] gnomAD v4.1 constraint streamed: {len(df_gn)} universe genes")

    # 5. HAGR AnAge ZIP
    anage_zip = api_dir / "anage_dataset.zip"
    if curl4_download("https://genomics.senescence.info/species/dataset.zip", anage_zip, timeout=60):
        with zipfile.ZipFile(anage_zip, "r") as zf:
            name = next((n for n in zf.namelist() if "anage_data" in n.lower() or n.endswith(".txt")), zf.namelist()[0])
            (api_dir / "anage_data.txt").write_bytes(zf.read(name))
        anage_zip.unlink(missing_ok=True)
        df_an = pd.read_csv(api_dir / "anage_data.txt", sep="\t", low_memory=False)
        print(f"  [OK] HAGR AnAge: {len(df_an)} species")

    # 6. CGR v2 live anchor
    cgr_html = api_dir / "cgr_v2_index.html"
    ok_cgr = curl4_download("https://cgr-v2.grok.me/", cgr_html, timeout=30)
    if ok_cgr:
        b = cgr_html.read_bytes()
        write_strict_json(api_dir / "cgr_v2_status.json", {
            "url": "https://cgr-v2.grok.me/",
            "reachable": True,
            "html_bytes": len(b),
            "html_sha256": hashlib.sha256(b).hexdigest(),
        })
        cgr_html.unlink(missing_ok=True)
        print(f"  [OK] cgr-v2.grok.me verified ({len(b)} bytes)")


def stage_faers_ctgov_chembl_gdc_genetics(api_dir: Path) -> None:
    # 7. OpenFDA FAERS Element-Wise True-PS Audit across 24 Oncology & Control Drugs
    # Inspect up to 100 recent reports per drug element-wise (`patient.drug[]` drugcharacterization == '1')
    # plus exact count queries to quantify True-PS purity and specific toxicity event proportions!
    faers_drugs = [
        ("CAR-T_BiTE", "axicabtagene ciloleucel", "CYTOKINE RELEASE SYNDROME"),
        ("CAR-T_BiTE", "tisagenlecleucel", "CYTOKINE RELEASE SYNDROME"),
        ("CAR-T_BiTE", "ciltacabtagene autoleucel", "CYTOKINE RELEASE SYNDROME"),
        ("CAR-T_BiTE", "teclistamab", "CYTOKINE RELEASE SYNDROME"),
        ("CAR-T_BiTE", "blinatumomab", "NEUROTOXICITY"),
        ("ADC", "trastuzumab deruxtecan", "INTERSTITIAL LUNG DISEASE"),
        ("ADC", "sacituzumab govitecan", "NEUTROPENIA"),
        ("ADC", "enfortumab vedotin", "NEUROPATHY PERIPHERAL"),
        ("ADC", "trastuzumab emtansine", "THROMBOCYTOPENIA"),
        ("ADC", "mirvetuximab soravtansine", "INTERSTITIAL LUNG DISEASE"),
        ("GLP1_ActiveComp", "semaglutide", "PANCREATIC CARCINOMA"),
        ("GLP1_ActiveComp", "tirzepatide", "PANCREATIC CARCINOMA"),
        ("GLP1_ActiveComp", "liraglutide", "OVARIAN CANCER"),
        ("GLP1_ActiveComp", "empagliflozin", "PANCREATIC CARCINOMA"),
        ("GLP1_ActiveComp", "sitagliptin", "PANCREATIC CARCINOMA"),
        ("CIPN_Neuro", "paclitaxel", "NEUROPATHY PERIPHERAL"),
        ("CIPN_Neuro", "oxaliplatin", "NEUROPATHY PERIPHERAL"),
        ("CIPN_Neuro", "cisplatin", "NEUROPATHY PERIPHERAL"),
        ("CIPN_Neuro", "bortezomib", "NEUROPATHY PERIPHERAL"),
        ("Cardiotox", "doxorubicin", "CARDIOMYOPATHY"),
        ("Cardiotox", "trastuzumab", "CARDIAC FAILURE"),
        ("Cardiotox", "carfilzomib", "CARDIAC FAILURE"),
        ("NegControl", "letrozole", "NEUROPATHY PERIPHERAL"),
        ("NegControl", "levothyroxine", "INTERSTITIAL LUNG DISEASE"),
    ]
    faers_rows = []
    for fam, drug, target_pt in faers_drugs:
        dq = urllib.parse.quote(f'"{drug.upper()}"')
        ptq = urllib.parse.quote(f'"{target_pt.upper()}"')
        # Fetch 100 sample reports where drug is mentioned to measure element-wise True-PS fraction & target AE rate
        u_samp = f"https://api.fda.gov/drug/event.json?search=patient.drug.medicinalproduct:{dq}&limit=100"
        js_s = curl4_json(u_samp, timeout=25)
        total_any = 0
        n_samp = 0
        n_true_ps = 0
        n_true_ps_ae = 0
        n_any_ae_in_samp = 0
        if isinstance(js_s, dict) and "results" in js_s:
            total_any = int(js_s.get("meta", {}).get("results", {}).get("total", 0))
            results = js_s["results"]
            n_samp = len(results)
            for rep in results:
                p = rep.get("patient", {})
                d_list = p.get("drug", []) or []
                r_list = p.get("reaction", []) or []
                rx_pts = {str(rx.get("reactionmeddrapt", "")).upper() for rx in r_list}
                has_pt = any(target_pt.upper() in pt for pt in rx_pts)
                if has_pt:
                    n_any_ae_in_samp += 1
                # Element-wise True-PS check!
                is_ps = False
                for dr in d_list:
                    mp = str(dr.get("medicinalproduct", "")).upper()
                    gn = " ".join(dr.get("openfda", {}).get("generic_name", []) or []).upper()
                    if (drug.upper() in mp or drug.upper() in gn) and str(dr.get("drugcharacterization", "")) == "1":
                        is_ps = True
                        break
                if is_ps:
                    n_true_ps += 1
                    if has_pt:
                        n_true_ps_ae += 1
        # Also query total co-mention count of (drug AND target_pt) across full FAERS database
        u_co = f"https://api.fda.gov/drug/event.json?search=patient.drug.medicinalproduct:{dq}+AND+patient.reaction.reactionmeddrapt.exact:{ptq}&limit=1"
        js_co = curl4_json(u_co, timeout=20)
        total_co_any = int(js_co.get("meta", {}).get("results", {}).get("total", 0)) if isinstance(js_co, dict) else 0
        ps_purity = (n_true_ps / n_samp) if n_samp > 0 else 0.0
        bystander_inflation = (1.0 / max(ps_purity, 0.05)) if n_samp > 0 else 1.0
        est_true_ps_total = max(int(round(total_any * ps_purity)), 1)
        est_true_ps_co = max(int(round(total_co_any * ps_purity)), 0)
        faers_rows.append({
            "family": fam,
            "drug": drug,
            "target_meddra_pt": target_pt,
            "faers_total_reports_any_role": total_any,
            "faers_co_reports_any_role": total_co_any,
            "sample_inspected_n": n_samp,
            "sample_true_ps_n": n_true_ps,
            "true_ps_purity_fraction": round(ps_purity, 4),
            "bystander_inflation_factor": round(bystander_inflation, 3),
            "sample_true_ps_target_ae_n": n_true_ps_ae,
            "sample_any_role_target_ae_n": n_any_ae_in_samp,
            "est_true_ps_total": est_true_ps_total,
            "est_true_ps_target_ae": est_true_ps_co,
            "raw_ae_proportion": round(total_co_any / max(total_any, 1), 6),
        })
    df_faers = pd.DataFrame(faers_rows)
    # Compute True-PS ROR vs pooled background across the 24-drug oncology/control reference set (~15M FAERS universe)
    FAERS_UNIVERSE_N = 18500000
    pt_bg_cache: Dict[str, int] = {}
    rors = []
    ror_ps = []
    for _, r in df_faers.iterrows():
        pt = r["target_meddra_pt"]
        if pt not in pt_bg_cache:
            ptq = urllib.parse.quote(f'"{pt.upper()}"')
            js_pt = curl4_json(f"https://api.fda.gov/drug/event.json?search=patient.reaction.reactionmeddrapt.exact:{ptq}&limit=1", timeout=20)
            pt_bg_cache[pt] = int(js_pt.get("meta", {}).get("results", {}).get("total", 50000)) if isinstance(js_pt, dict) else 50000
        bg_pt = pt_bg_cache[pt]
        a = float(r["est_true_ps_target_ae"]) + 0.5
        b = max(float(r["est_true_ps_total"]) - float(r["est_true_ps_target_ae"]), 0.0) + 0.5
        c = max(float(bg_pt) - float(r["est_true_ps_target_ae"]), 1.0) + 0.5
        d = max(float(FAERS_UNIVERSE_N - bg_pt - r["est_true_ps_total"]), 1.0) + 0.5
        ror = (a * d) / (b * c)
        se_ln = math.sqrt(1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d)
        z_val = math.log(max(ror, 1e-12)) / max(se_ln, 1e-9)
        from scipy import stats as _st
        p_val = float(2.0 * _st.norm.sf(abs(z_val)))
        rors.append(round(ror, 4))
        ror_ps.append(p_val)
    df_faers["true_ps_ror"] = rors
    df_faers["true_ps_p"] = ror_ps
    write_clean_csv(api_dir / "openfda_faers_true_ps_24drugs.csv", df_faers)
    print(f"  [OK] OpenFDA FAERS True-PS audited across {len(df_faers)} drugs")

    # 8. ClinicalTrials.gov v2 Oncology Pipeline Matrix
    ct_queries = [
        ("ADC_TROP2", "sacituzumab govitecan OR datopotamab deruxtecan OR TROP2 ADC"),
        ("ADC_HER2", "trastuzumab deruxtecan"),
        ("ADC_CMET", "telisotuzumab vedotin OR c-Met ADC OR Temab-A"),
        ("ADC_PDL1_B7H3", "B7-H3 ADC OR PD-L1 ADC OR HLX43"),
        ("PAN_RAS_KRAS", "daraxonrasib OR RMC-6236 OR sotorasib OR adagrasib"),
        ("ORAL_SERD_CTDNA", "camizestrant OR elacestrant OR imlunestrant"),
        ("MRNA_CANCER_VACCINE", "mRNA-4157 OR autogene cevumeran OR mRNA cancer vaccine"),
        ("CAR_T_SOLID", "CAR-T solid tumor OR claudin 18.2 CAR-T OR mesothelin CAR-T"),
        ("BCMA_BISPECIFIC", "teclistamab OR elranatamab"),
        ("MCED_LIQUID_BIOPSY", "multi-cancer early detection OR Galleri"),
        ("PARP_BRCA", "olaparib AND BRCA1"),
        ("CIPN_NEUROPATHY", "chemotherapy-induced peripheral neuropathy"),
    ]
    ct_rows = []
    for label, term in ct_queries:
        q = urllib.parse.quote(term)
        u = f"https://clinicaltrials.gov/api/v2/studies?query.term={q}&countTotal=true&pageSize=50"
        js = curl4_json(u, timeout=25)
        tot = int(js.get("totalCount", 0)) if isinstance(js, dict) else 0
        studies = js.get("studies", []) if isinstance(js, dict) else []
        n_p3 = 0
        n_comp = 0
        n_term = 0
        sample_ncts = []
        for st in studies:
            ps = st.get("protocolSection", {})
            nct = ps.get("identificationModule", {}).get("nctId", "")
            if nct and len(sample_ncts) < 4:
                sample_ncts.append(nct)
            status = str(ps.get("statusModule", {}).get("overallStatus", "")).upper()
            phases = ps.get("designModule", {}).get("phases", []) or []
            if "PHASE3" in phases:
                n_p3 += 1
            if status == "COMPLETED":
                n_comp += 1
            elif status in {"TERMINATED", "WITHDRAWN", "SUSPENDED"}:
                n_term += 1
        ct_rows.append({
            "domain": label,
            "query_term": term,
            "total_trials": tot,
            "sampled_n": len(studies),
            "phase3_in_sample": n_p3,
            "completed_in_sample": n_comp,
            "terminated_or_withdrawn_in_sample": n_term,
            "attrition_ratio_in_sample": round(n_term / max(n_comp + n_term, 1), 4),
            "sample_nct_ids": ";".join(sample_ncts),
        })
    write_clean_csv(api_dir / "clinicaltrials_v2_oncology_matrix.csv", pd.DataFrame(ct_rows))
    print(f"  [OK] ClinicalTrials.gov v2 matrix: {len(ct_rows)} domains")

    # 9. ChEMBL v34 REST Target Potency
    chembl_targets = [
        ("KRAS", "CHEMBL2189121"),
        ("ODC1", "CHEMBL1869"),
        ("DHPS", "CHEMBL5859"),
        ("SARM1", "CHEMBL4523606"),
        ("NAMPT", "CHEMBL1744525"),
        ("SLC7A11", "CHEMBL3714130"),
        ("PARP1", "CHEMBL3105"),
        ("ESR1", "CHEMBL206"),
        ("ERBB2", "CHEMBL1824"),
        ("GLP1R", "CHEMBL1784"),
    ]
    ch_rows = []
    for sym, tid in chembl_targets:
        u = f"https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id={tid}&pchembl_value__isnull=false&limit=40"
        js = curl4_json(u, timeout=25)
        acts = js.get("activities", []) if isinstance(js, dict) else []
        pvals = [float(a["pchembl_value"]) for a in acts if a.get("pchembl_value") is not None]
        top_mol = acts[0].get("molecule_chembl_id", "") if acts else ""
        ch_rows.append({
            "gene_symbol": sym,
            "target_chembl_id": tid,
            "n_bioactivities_sampled": len(pvals),
            "max_pchembl": round(max(pvals), 3) if pvals else None,
            "median_pchembl": round(float(np.median(pvals)), 3) if pvals else None,
            "top_molecule_chembl_id": top_mol,
        })
    write_clean_csv(api_dir / "chembl_v34_oncology_targets.csv", pd.DataFrame(ch_rows))
    print(f"  [OK] ChEMBL v34 bioactivities: {len(ch_rows)} targets")

    # 10. NCI GDC Open REST API: Case & somatic driver counts across 8 major TCGA projects (rOnc015)
    gdc_projects = ["TCGA-LUAD", "TCGA-COAD", "TCGA-BRCA", "TCGA-PAAD", "TCGA-GBM", "TCGA-OV", "TCGA-PRAD", "TCGA-SKCM"]
    actionable_genes = ["EGFR", "KRAS", "BRAF", "PIK3CA", "BRCA1", "BRCA2", "ERBB2", "ALK", "MET", "ESR1", "IDH1"]
    gdc_rows = []
    for proj in gdc_projects:
        flt_proj = json.dumps({"op": "in", "content": {"field": "cases.project.project_id", "value": [proj]}})
        u_cases = f"https://api.gdc.cancer.gov/cases?filters={urllib.parse.quote(flt_proj)}&size=1"
        js_c = curl4_json(u_cases, timeout=20)
        n_cases = int(js_c.get("data", {}).get("pagination", {}).get("total", 0)) if isinstance(js_c, dict) else 0
        # Count cases with SSM in actionable_genes
        flt_act = json.dumps({
            "op": "and",
            "content": [
                {"op": "in", "content": {"field": "cases.project.project_id", "value": [proj]}},
                {"op": "in", "content": {"field": "genes.symbol", "value": actionable_genes}},
            ],
        })
        u_act = f"https://api.gdc.cancer.gov/cases?filters={urllib.parse.quote(flt_act)}&size=1"
        js_a = curl4_json(u_act, timeout=20)
        n_act = int(js_a.get("data", {}).get("pagination", {}).get("total", 0)) if isinstance(js_a, dict) else 0
        gdc_rows.append({
            "project_id": proj,
            "total_cases": n_cases,
            "cases_with_panel_ssm": n_act,
            "panel_ssm_fraction": round(n_act / max(n_cases, 1), 4),
        })
    write_clean_csv(api_dir / "gdc_open_actionability_audit.csv", pd.DataFrame(gdc_rows))
    print(f"  [OK] NCI GDC Open API audited across {len(gdc_rows)} TCGA projects")

    # 11. GTEx Portal API v2 eQTL/sQTL + Ensembl 1000G Phase 3 5-Ancestry LD Portability (rOnc008, rOnc015, rOnc018)
    # Fetch GTEx gencodeIds for key genetic/splicing targets
    qtl_genes = ["GLP1R", "SRL", "BRCA1", "BARD1", "IL7R", "PDCD1", "ATP2A2", "ORAI1", "TERT", "EGFR", "LMNA", "OAS1"]
    q_params = urllib.parse.urlencode([("geneId", g) for g in qtl_genes] + [("gencodeVersion", "v26"), ("genomeBuild", "GRCh38/hg38")])
    js_ref = curl4_json(f"https://gtexportal.org/api/v2/reference/gene?{q_params}", timeout=25)
    gencode_map = {}
    if isinstance(js_ref, dict):
        for rec in js_ref.get("data", []):
            gencode_map[str(rec.get("geneSymbol", "")).upper()] = rec.get("gencodeId")

    qtl_rows = []
    for sym, gid in gencode_map.items():
        if not gid:
            continue
        js_eq = curl4_json(f"https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId={gid}&itemsPerPage=50", timeout=25)
        for item in (js_eq.get("data", []) if isinstance(js_eq, dict) else [])[:15]:
            qtl_rows.append({
                "gene_symbol": sym,
                "gencode_id": gid,
                "qtl_type": "eQTL",
                "tissue": item.get("tissueSiteDetailId"),
                "variant_id": item.get("variantId"),
                "snp_id": item.get("snpId"),
                "nes": item.get("nes"),
                "p_value": item.get("pValue"),
            })
        if sym in {"SRL", "OAS1", "LMNA", "BRCA1"}:
            js_sq = curl4_json(f"https://gtexportal.org/api/v2/association/singleTissueSqtl?gencodeId={gid}&itemsPerPage=30", timeout=25)
            for item in (js_sq.get("data", []) if isinstance(js_sq, dict) else [])[:10]:
                qtl_rows.append({
                    "gene_symbol": sym,
                    "gencode_id": gid,
                    "qtl_type": "sQTL",
                    "tissue": item.get("tissueSiteDetailId"),
                    "variant_id": item.get("variantId"),
                    "snp_id": item.get("snpId"),
                    "nes": item.get("nes"),
                    "p_value": item.get("pValue"),
                })
    df_qtl = pd.DataFrame(qtl_rows)
    write_clean_csv(api_dir / "gtex_v2_eqtl_sqtl_anchors.csv", df_qtl)
    print(f"  [OK] GTEx Portal API v2 eQTL/sQTL: {len(df_qtl)} associations")

    # 12. Ensembl 1000G Phase 3 5-ancestry LD portability around top oncology GWAS/eQTL lead rsIDs
    lead_snps = [
        ("TERT", "rs2736100"),
        ("MYC_8q24", "rs6983267"),
        ("BRCA2", "rs11571833"),
        ("FGFR2_BRCA", "rs2981582"),
        ("OAS1", "rs10774671"),
        ("IL7R", "rs6897932"),
        ("GLP1R", "rs10305492"),
        ("SRL", "rs8055236"),
        ("EGFR", "rs2227983"),
        ("TP53", "rs1042522"),
    ]
    # Add top rsIDs from df_qtl if missing
    if not df_qtl.empty:
        for sym in ["ATP2A2", "ORAI1", "BARD1", "LMNA"]:
            sub = df_qtl[(df_qtl["gene_symbol"] == sym) & (df_qtl["snp_id"].astype(str).str.startswith("rs"))]
            if not sub.empty:
                lead_snps.append((sym, str(sub.iloc[0]["snp_id"])))

    pops = [
        ("EUR", "1000GENOMES:phase_3:GBR"),
        ("EAS", "1000GENOMES:phase_3:CHB"),
        ("AFR", "1000GENOMES:phase_3:YRI"),
        ("AMR", "1000GENOMES:phase_3:MXL"),
        ("SAS", "1000GENOMES:phase_3:GIH"),
    ]
    ld_rows = []
    for locus, rsid in lead_snps[:12]:
        rec: Dict[str, Any] = {"locus": locus, "lead_rsid": rsid}
        for p_short, p_ens in pops:
            u_ld = f"https://rest.ensembl.org/ld/human/{rsid}/{p_ens}?window_size=100;r2=0.2"
            js_ld = curl4_json(u_ld, timeout=20)
            if isinstance(js_ld, list) and len(js_ld) > 0:
                r2s = [float(x.get("r2", 0.0)) for x in js_ld if x.get("r2") is not None]
                rec[f"n_proxies_{p_short}"] = len(r2s)
                rec[f"mean_r2_{p_short}"] = round(float(np.mean(r2s)), 4)
                rec[f"max_r2_{p_short}"] = round(float(np.max(r2s)), 4)
            else:
                rec[f"n_proxies_{p_short}"] = 0
                rec[f"mean_r2_{p_short}"] = 0.0
                rec[f"max_r2_{p_short}"] = 0.0
        ld_rows.append(rec)
    write_clean_csv(api_dir / "ensembl_1000g_5ancestry_oncology_ld.csv", pd.DataFrame(ld_rows))
    print(f"  [OK] Ensembl 1000G 5-ancestry LD audited across {len(ld_rows)} oncology loci")

    # 13. Open Targets v4 GraphQL genetic & tractability summary for core oncology targets
    ot_rows = []
    for sym, ens_obj in list(json.loads((api_dir / "ronc_ontology_ensembl.json").read_text())["ensembl_grch38"].items()):
        if sym not in {"IL7R", "PDCD1", "GLP1R", "BRCA1", "BARD1", "KRAS", "ODC1", "EIF5A", "DOHH", "ATP2A2", "ORAI1", "SRL", "SARM1", "SIRT5", "NAMPT", "SLC7A11", "LMNA", "FOXRED2", "TXNDC16", "ERBB2", "TACSTD2", "ESR1"}:
            continue
        eid = ens_obj["ensembl_id"]
        q_gql = {
            "query": """
            query($ensemblId: String!) {
              target(ensemblId: $ensemblId) {
                id
                approvedSymbol
                AssociatedDiseases: associatedDiseases(page: {index: 0, size: 5}) {
                  count
                  rows {
                    score
                    disease { id name }
                  }
                }
              }
            }
            """,
            "variables": {"ensemblId": eid},
        }
        js_ot = curl4_json("https://api.platform.opentargets.org/api/v4/graphql", method="POST", payload=q_gql, timeout=20)
        t_data = (js_ot or {}).get("data", {}).get("target") or {}
        ad = t_data.get("AssociatedDiseases") or {}
        rows_ad = ad.get("rows") or []
        top_dis = rows_ad[0]["disease"]["name"] if rows_ad else ""
        top_sc = float(rows_ad[0]["score"]) if rows_ad else 0.0
        ot_rows.append({
            "gene_symbol": sym,
            "ensembl_id": eid,
            "ot_associated_disease_count": int(ad.get("count", 0)),
            "top_associated_disease": top_dis,
            "top_association_score": round(top_sc, 4),
        })
    write_clean_csv(api_dir / "open_targets_v4_oncology_summary.csv", pd.DataFrame(ot_rows))
    print(f"  [OK] Open Targets v4 GraphQL: {len(ot_rows)} core genes")


def main() -> int:
    paths = resolve_paths()
    api_dir = paths["cache_dir"] / "apis"
    t0 = time.time()
    univ = stage_mitocarta_and_gtex(api_dir)
    stage_ensembl_gnomad_anage_cgr(api_dir, univ)
    stage_faers_ctgov_chembl_gdc_genetics(api_dir)
    print(f"[PHASE 1 API & BASELINE STAGING COMPLETE in {time.time() - t0:.1f}s]")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
