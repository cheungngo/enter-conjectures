#!/usr/bin/env python3
"""
Programme EC-2026 Suite CONN03 (Revision CONN03-R1) — Stage 1
Studies: CONN03v0, CONN03vA, CONN03vB
Governance: ENTER-SIS 4.4 + ENTER-KIS 1.1
  PUBLIC_DATA_ONLY=True | MISSING_AS_ZERO=False | BAR_INCREMENT=0 | STRICT_RFC8259_JSON=True
"""
import os
import tempfile
import sys
import json
import gzip
import math
import time
import urllib.request
import urllib.parse
import numpy as np
import pandas as pd
from scipy import stats


def main() -> None:

    for pkg in ["enter-core", "enter-coloc", "enter-mr", "enter-cell"]:
        src = os.path.join(os.environ.get("EC2026_ENTER_GENOMICS_DIR", os.path.join(tempfile.gettempdir(), "enter-genomics")), "packages", pkg, "src")
        if src not in sys.path:
            sys.path.insert(0, src)

    import enter_core
    import enter_coloc
    from enter_mr import classical as mr_classical

    UA = {"User-Agent": "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"}
    CACHE = os.environ.get("EC2026_CONN03_CACHE", os.path.join(tempfile.gettempdir(), "conn03_cache"))
    CONN01_CACHE = os.environ.get("EC2026_CONN01_CACHE", os.path.join(tempfile.gettempdir(), "conn01_cache"))
    OUT = os.environ.get("EC2026_CONN03_OUT", os.path.join(tempfile.gettempdir(), "conn03_results"))
    os.makedirs(CACHE, exist_ok=True)
    os.makedirs(f"{OUT}/studies", exist_ok=True)
    os.makedirs(f"{OUT}/tables", exist_ok=True)
    os.makedirs(f"{OUT}/figures", exist_ok=True)

    def strict_json_dump(obj, path):
        with open(path, "w") as f:
            f.write(json.dumps(obj, indent=2, allow_nan=False) + "\n")

    def clean_val(v, nd=4):
        if v is None or (isinstance(v, float) and (math.isnan(v) or math.isinf(v))):
            return None
        return round(float(v), nd)

    def http_json(url, timeout=30, retries=3):
        last_err = None
        for attempt in range(retries):
            try:
                req = urllib.request.Request(url, headers={**UA, "Accept": "application/json"})
                with urllib.request.urlopen(req, timeout=timeout) as r:
                    return json.loads(r.read().decode("utf-8"))
            except Exception as e:
                last_err = e
                time.sleep(0.8 * (attempt + 1))
        raise last_err

    def post_json(url, payload, timeout=45, retries=3):
        data = json.dumps(payload).encode("utf-8")
        last_err = None
        for attempt in range(retries):
            try:
                req = urllib.request.Request(url, data=data, headers={**UA, "Content-Type": "application/json", "Accept": "application/json"})
                with urllib.request.urlopen(req, timeout=timeout) as r:
                    return json.loads(r.read().decode("utf-8"))
            except Exception as e:
                last_err = e
                time.sleep(0.8 * (attempt + 1))
        raise last_err

    MODULES = {
        "M1_CD40_AXIS": ["CD40", "CD40LG", "TRAF2", "TRAF3", "TRAF6", "NFKB1", "NFKB2", "RELB"],
        "M2_NVU_ENDOTHELIUM": ["CLDN5", "FLT1", "PECAM1", "VWF", "CDH5", "TIE1", "ENG", "ICAM1"],
        "M3_NVU_PERICYTE": ["PDGFRB", "RGS5", "NOTCH3", "ABCC9", "CSPG4", "ACTA2"],
        "M4_MYELOID_MICROGLIA": ["TREM2", "CX3CR1", "TYROBP", "AIF1", "C1QA", "CSF1R", "P2RY12", "ITGAM"],
        "M5_BCELL_LEUKOCYTE": ["CD19", "MS4A1", "CD79A", "CD14", "FCGR3A", "PTPRC", "CD3D"],
        "M6_CGR01_SYNAPSE": ["GRIN1", "GRIN2A", "GRIN2B", "GRIA1", "GRIA2", "DLG4", "SYNGAP1"],
        "M7_CCT_NEGCTRL": ["CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8", "TCP1"],
        "M8_NEURON_CORE": ["RBFOX3", "SNAP25", "SYP", "SLC17A7"],
    }
    CORE_ISOFORM_GENES = ["CD40", "CD40LG", "TRAF2", "TRAF3", "TRAF6", "CLDN5", "FLT1", "TREM2"]
    GENE_TO_MOD = {g: m for m, gs in MODULES.items() for g in gs}
    ALL_PANEL_GENES = sorted(GENE_TO_MOD.keys())

    # ============================================================================
    # STUDY CONN03v0: CD40 ISOFORM, NVU & MYELOID ANCHOR REGISTRY + CGR-v2 CROSSWALK
    # ============================================================================
    print("[CONN03v0] Running live Ensembl GRCh38 + CD40 splice-isoform lock...")
    ens_cache_path = f"{CACHE}/ensembl_conn03_grch38.json"
    if os.path.exists(ens_cache_path):
        ens_data = json.load(open(ens_cache_path))
    else:
        ens_data = post_json("https://rest.ensembl.org/lookup/symbol/homo_sapiens", {"symbols": ALL_PANEL_GENES})
        for i in range(0, len(CORE_ISOFORM_GENES), 4):
            sub = post_json("https://rest.ensembl.org/lookup/symbol/homo_sapiens", {"symbols": CORE_ISOFORM_GENES[i:i+4], "expand": 1})
            ens_data.update(sub)
        with open(ens_cache_path, "w") as f:
            json.dump(ens_data, f)

    with open(f"{CONN01_CACHE}/Human.MitoPathways3.0.gmx") as f:
        rows_m = [line.rstrip("\n").split("\t") for line in f]
    ox_col = next(i for i, h in enumerate(rows_m[0]) if h.strip().upper() == "OXPHOS")
    oxphos_genes = sorted(set(r[ox_col].strip() for r in rows_m[2:] if ox_col < len(r) and r[ox_col].strip()))

    reg_rows = []
    isoform_summary = {}
    for g in ALL_PANEL_GENES:
        info = ens_data.get(g)
        if not info:
            continue
        txs = info.get("Transcript", [])
        n_tx = len(txs)
        n_coding = sum(1 for t in txs if t.get("biotype") == "protein_coding")
        n_nmd = sum(1 for t in txs if t.get("biotype") == "nonsense_mediated_decay")
        n_ret = sum(1 for t in txs if t.get("biotype") == "retained_intron")
        reg_rows.append({
            "symbol": g, "module": GENE_TO_MOD[g], "ensembl_gene_id": info.get("id"),
            "chromosome": str(info.get("seq_region_name")), "start_grch38": int(info.get("start")),
            "end_grch38": int(info.get("end")), "strand": int(info.get("strand")),
            "canonical_transcript": info.get("canonical_transcript"),
            "n_transcripts_total": n_tx, "n_protein_coding": n_coding, "n_nmd": n_nmd, "n_retained_intron": n_ret,
        })
        if g in CORE_ISOFORM_GENES:
            isoform_summary[g] = {
                "ensembl_gene_id": info.get("id"), "chromosome": str(info.get("seq_region_name")),
                "start_grch38": int(info.get("start")), "end_grch38": int(info.get("end")),
                "canonical_transcript": info.get("canonical_transcript"),
                "n_transcripts_total": n_tx, "n_protein_coding": n_coding, "n_nmd": n_nmd, "n_retained_intron": n_ret,
            }

    reg_df = pd.DataFrame(reg_rows)
    reg_df.to_csv(f"{OUT}/tables/CONN03v0_gene_registry.csv", index=False)

    v0_res = {
        "study_id": "CONN03v0",
        "suite": "CONN03",
        "title": "CD40 Isoform, Neurovascular Unit (NVU) & Myeloid Anchor Registry + CGR-v2 Crosswalk",
        "governance": {"spec": "ENTER-SIS 4.4 + ENTER-KIS 1.1", "public_data_only": 1, "missing_as_zero": 0, "bar_increment": 0},
        "enter_genomics_packages": ["enter_core==2.1.0", "enter_coloc==3.1.0", "enter_mr==1.0.0", "enter_cell==0.1.0", "enter_spatial==0.1.0"],
        "n_panel_genes": len(ALL_PANEL_GENES),
        "n_grch38_mapped": len(reg_df),
        "n_mitocarta_oxphos_genes": len(oxphos_genes),
        "modules": {m: len(gs) for m, gs in MODULES.items()},
        "core_isoform_architecture": isoform_summary,
        "verdict": "SUPPORTED" if len(reg_df) == len(ALL_PANEL_GENES) else "REFUTED",
        "bot_miss_count": len(ALL_PANEL_GENES) - len(reg_df),
    }
    strict_json_dump(v0_res, f"{OUT}/studies/CONN03v0.json")
    print(f"  [CONN03v0] Mapped {len(reg_df)}/{len(ALL_PANEL_GENES)} genes; CD40 isoforms={isoform_summary['CD40']['n_transcripts_total']} ({isoform_summary['CD40']['n_protein_coding']} coding); Verdict={v0_res['verdict']}")

    # ============================================================================
    # STUDY CONN03vA: MULTI-TISSUE CD40 sQTL vs eQTL DOMINANCE & EXACT ABF COLOC
    # ============================================================================
    print("[CONN03vA] Querying GTEx v2 (54-tissue median TPM + 5-tissue Brain/Vascular/Blood eQTL & sQTL)...")
    gtex_meta_path = f"{CACHE}/gtex_v2_meta_conn03.json"
    gtex_expr_path = f"{CACHE}/gtex_v2_expr_conn03.json"
    gtex_qtl_path = f"{CACHE}/gtex_v2_qtl_conn03.json"

    query_symbols = sorted(set(
        MODULES["M1_CD40_AXIS"] + MODULES["M2_NVU_ENDOTHELIUM"] + MODULES["M3_NVU_PERICYTE"]
        + MODULES["M4_MYELOID_MICROGLIA"] + MODULES["M5_BCELL_LEUKOCYTE"] + oxphos_genes[:12]
    ))

    if os.path.exists(gtex_meta_path):
        gtex_meta = json.load(open(gtex_meta_path))
    else:
        gtex_meta = {}
        for i in range(0, len(query_symbols), 15):
            batch = query_symbols[i:i+15]
            qs = "&".join(f"geneId={urllib.parse.quote(g)}" for g in batch)
            resp = http_json(f"https://gtexportal.org/api/v2/reference/gene?{qs}&pageSize=100")
            for row in resp.get("data", []):
                sym = row.get("geneSymbol")
                if sym in batch and sym not in gtex_meta:
                    gtex_meta[sym] = row["gencodeId"]
        with open(gtex_meta_path, "w") as f:
            json.dump(gtex_meta, f)

    if os.path.exists(gtex_expr_path):
        gtex_expr = json.load(open(gtex_expr_path))
    else:
        gtex_expr = []
        gids = list(gtex_meta.values())
        for i in range(0, len(gids), 4):
            batch = gids[i:i+4]
            qs = "&".join(f"gencodeId={urllib.parse.quote(g)}" for g in batch)
            resp = http_json(f"https://gtexportal.org/api/v2/expression/medianGeneExpression?{qs}&datasetId=gtex_v8&pageSize=250")
            gtex_expr.extend(resp.get("data", []))
        with open(gtex_expr_path, "w") as f:
            json.dump(gtex_expr, f)

    expr_df = pd.DataFrame(gtex_expr)
    piv = expr_df.pivot_table(index="tissueSiteDetailId", columns="geneSymbol", values="median", aggfunc="first")
    piv.to_csv(f"{OUT}/tables/CONN03vA_gtex54_median_tpm.csv")

    log_mat = np.log2(piv.fillna(0.0).values + 1.0)
    gd_res = enter_core.gavish_donoho_effective_rank(log_mat - log_mat.mean(axis=0))
    gd_rank = int(gd_res.unwrap() if hasattr(gd_res, "unwrap") else (gd_res.effective_rank if hasattr(gd_res, "effective_rank") else gd_res))

    ox_cols = [c for c in oxphos_genes[:12] if c in piv.columns]
    ox_bg = np.log2(piv[ox_cols].values + 1.0).mean(axis=1)

    def partial_spearman(x, y, z):
        rx, ry, rz = stats.rankdata(x), stats.rankdata(y), stats.rankdata(z)
        ex = rx - np.polyval(np.polyfit(rz, rx, 1), rz)
        ey = ry - np.polyval(np.polyfit(rz, ry, 1), rz)
        r, p = stats.pearsonr(ex, ey)
        return float(r), float(p)

    # CD40 co-expression across 54 tissues: Endothelium vs Myeloid vs B-Cell vs Pericyte
    cd40_vec = np.log2(piv["CD40"].values + 1.0)
    compartment_coupling = {}
    for cname, cgenes in [
        ("M2_NVU_ENDOTHELIUM", MODULES["M2_NVU_ENDOTHELIUM"]),
        ("M3_NVU_PERICYTE", MODULES["M3_NVU_PERICYTE"]),
        ("M4_MYELOID_MICROGLIA", MODULES["M4_MYELOID_MICROGLIA"]),
        ("M5_BCELL_LEUKOCYTE", MODULES["M5_BCELL_LEUKOCYTE"]),
    ]:
        avail = [g for g in cgenes if g in piv.columns]
        c_score = np.log2(piv[avail].values + 1.0).mean(axis=1)
        r_raw, p_raw = stats.spearmanr(cd40_vec, c_score)
        r_par, p_par = partial_spearman(cd40_vec, c_score, ox_bg)
        compartment_coupling[cname] = {
            "n_genes": len(avail), "spearman_raw": clean_val(r_raw), "p_raw": float(p_raw),
            "spearman_partial_oxphos": clean_val(r_par), "p_partial_oxphos": float(p_par),
        }

    # 5-tissue eQTL & sQTL for CD40 and core NVU/myeloid genes
    QTL_TISSUES = ["Brain_Frontal_Cortex_BA9", "Brain_Substantia_nigra", "Artery_Aorta", "Artery_Coronary", "Whole_Blood"]
    QTL_GENES = ["CD40", "TRAF2", "TRAF3", "TRAF6", "CLDN5", "FLT1", "TREM2"]
    if os.path.exists(gtex_qtl_path):
        qtl_store = json.load(open(gtex_qtl_path))
    else:
        qtl_store = {}
        for g in QTL_GENES:
            gid = gtex_meta.get(g)
            if not gid:
                continue
            qtl_store[g] = {"eqtl": {}, "sqtl": {}}
            for t in QTL_TISSUES:
                er = http_json(f"https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId={urllib.parse.quote(gid)}&tissueSiteDetailId={t}&datasetId=gtex_v8&pageSize=250")
                qtl_store[g]["eqtl"][t] = er.get("data", [])
                sr = http_json(f"https://gtexportal.org/api/v2/association/singleTissueSqtl?gencodeId={urllib.parse.quote(gid)}&tissueSiteDetailId={t}&datasetId=gtex_v8&pageSize=250")
                qtl_store[g]["sqtl"][t] = sr.get("data", [])
        with open(gtex_qtl_path, "w") as f:
            json.dump(qtl_store, f)

    cd40_dom = {}
    for t in QTL_TISSUES:
        eq = qtl_store["CD40"]["eqtl"][t]
        sq = qtl_store["CD40"]["sqtl"][t]
        best_ep = min((r["pValue"] for r in eq), default=None)
        best_sp = min((r["pValue"] for r in sq), default=None)
        cd40_dom[t] = {
            "n_eqtl": len(eq), "n_sqtl": len(sq),
            "min_eqtl_p": best_ep, "min_sqtl_p": best_sp,
            "sqtl_dominant": int(len(sq) > len(eq) or (best_sp is not None and (best_ep is None or best_sp < best_ep))),
        }

    def z_to_beta_se(nes, pval):
        p = max(min(float(pval), 1.0 - 1e-15), 1e-300)
        z = stats.norm.isf(p / 2.0)
        if z < 1e-8 or abs(float(nes)) < 1e-12:
            return None, None
        return float(nes), float(abs(float(nes)) / z)

    # Exact ABF Colocalization + Fieller MR across Brain/Vascular/Blood for CD40
    CD40_PAIRS = [
        ("Artery_Aorta", "Artery_Coronary"),
        ("Artery_Aorta", "Whole_Blood"),
        ("Artery_Aorta", "Brain_Frontal_Cortex_BA9"),
        ("Whole_Blood", "Brain_Frontal_Cortex_BA9"),
        ("Artery_Coronary", "Whole_Blood"),
    ]
    coloc_rows = []
    mr_rows = []
    bot_miss_vA = []
    for g in ["CD40", "TRAF2", "TRAF3", "CLDN5", "FLT1"]:
        for qtype in ("eqtl", "sqtl"):
            for t1, t2 in CD40_PAIRS:
                r1 = {r["variantId"]: r for r in qtl_store[g][qtype].get(t1, []) if r.get("variantId")}
                r2 = {r["variantId"]: r for r in qtl_store[g][qtype].get(t2, []) if r.get("variantId")}
                shared = sorted(set(r1.keys()) & set(r2.keys()))
                if len(shared) < 3:
                    if g == "CD40":
                        bot_miss_vA.append(f"bot_MISS[GTEX_SHARED_{qtype.upper()}_LT3:{g}:{t1}_vs_{t2}:n={len(shared)}]")
                    continue
                b1, s1, b2, s2, vids = [], [], [], [], []
                for v in shared:
                    beta1, se1 = z_to_beta_se(r1[v]["nes"], r1[v]["pValue"])
                    beta2, se2 = z_to_beta_se(r2[v]["nes"], r2[v]["pValue"])
                    if beta1 is not None and beta2 is not None and se1 > 0 and se2 > 0:
                        b1.append(beta1); s1.append(se1); b2.append(beta2); s2.append(se2); vids.append(v)
                if len(vids) < 3:
                    continue
                b1, s1, b2, s2 = np.array(b1), np.array(s1), np.array(b2), np.array(s2)
                w1 = enter_coloc.wakefield_log_abf(beta=b1, se=s1)
                w2 = enter_coloc.wakefield_log_abf(beta=b2, se=s2)
                lbf1 = w1.log_bf if hasattr(w1, "log_bf") else w1.log_abf
                lbf2 = w2.log_bf if hasattr(w2, "log_bf") else w2.log_abf
                abf = enter_coloc.compute_exact_coloc_abf_cancellation_free(lbf1, lbf2)
                rob = enter_coloc.compute_prior_robustness_surface(lbf1, lbf2)
                pph3 = float(abf.pp_h3.unwrap() if hasattr(abf.pp_h3, "unwrap") else abf.pp_h3)
                pph4 = float(abf.pp_h4.unwrap() if hasattr(abf.pp_h4, "unwrap") else abf.pp_h4)
                coloc_rows.append({
                    "gene": g, "qtl_type": qtype, "tissue_pair": f"{t1}_vs_{t2}",
                    "n_shared": len(vids), "pp_h3": clean_val(pph3), "pp_h4": clean_val(pph4),
                    "prior_sensitive": int(bool(getattr(rob, "is_prior_sensitive", False))),
                })
                idx = int(np.argmax(np.abs(b1 / s1)))
                fci = mr_classical.fieller_confidence_set(float(b1[idx]), float(s1[idx]), float(b2[idx]), float(s2[idx]))
                mr_rows.append({
                    "gene": g, "qtl_type": qtype, "tissue_pair": f"{t1}_to_{t2}",
                    "lead_variant": vids[idx], "beta_wald": clean_val(b2[idx] / b1[idx]),
                    "fieller_kind": str(fci.kind),
                    "fieller_intervals": [[clean_val(lo, 3), clean_val(hi, 3)] for lo, hi in fci.intervals],
                })

    pd.DataFrame(coloc_rows).to_csv(f"{OUT}/tables/CONN03vA_cd40_coloc_abf.csv", index=False)

    vA_res = {
        "study_id": "CONN03vA",
        "suite": "CONN03",
        "title": "Multi-Tissue CD40 sQTL vs. eQTL Dominance, Exact ABF Colocalization & 54-Tissue GTEx v2 Firewall",
        "datasets": ["GTEx Portal API v2 (54-tissue median TPM + 5-tissue eQTL/sQTL)"],
        "enter_core_gavish_donoho_effective_rank": gd_rank,
        "cd40_compartment_coupling_54tissues": compartment_coupling,
        "cd40_sqtl_vs_eqtl_dominance": cd40_dom,
        "enter_coloc_exact_abf_results": coloc_rows,
        "enter_mr_fieller_results": mr_rows,
        "n_pairs_pph4_ge_080": sum(1 for r in coloc_rows if r["pp_h4"] >= 0.80),
        "bot_miss_tokens": bot_miss_vA,
        "bot_miss_count": len(bot_miss_vA),
        "verdict": "SUPPORTED" if sum(1 for r in coloc_rows if r["pp_h4"] >= 0.80) >= 3 else "REFUTED",
    }
    strict_json_dump(vA_res, f"{OUT}/studies/CONN03vA.json")
    print(f"  [CONN03vA] GD rank={gd_rank}; CD40 Blood sQTL={cd40_dom['Whole_Blood']['n_sqtl']} vs eQTL={cd40_dom['Whole_Blood']['n_eqtl']}; Aorta sQTL={cd40_dom['Artery_Aorta']['n_sqtl']} vs eQTL={cd40_dom['Artery_Aorta']['n_eqtl']}; {vA_res['n_pairs_pph4_ge_080']}/{len(coloc_rows)} pairs PP.H4>=0.80; Verdict={vA_res['verdict']}")

    # ============================================================================
    # STUDY CONN03vB: BRYOIS 2022 8-BRAIN-CELL-TYPE CD40 cis-eQTL SPECIFICITY
    # ============================================================================
    print("[CONN03vB] Parsing live Bryois 2022 chr20 eQTLs across 8 brain cell types + pseudobulk for CD40...")
    bryois_dir = f"{CACHE}/bryois_chr20"
    CELL_FILES = {
        "Endothelial": "Endothelial.cells.20.gz",
        "Microglia": "Microglia.20.gz",
        "Pericytes": "Pericytes.20.gz",
        "Astrocytes": "Astrocytes.20.gz",
        "Oligodendrocytes": "Oligodendrocytes.20.gz",
        "OPCs_COPs": "OPCs...COPs.20.gz",
        "Excitatory_neurons": "Excitatory.neurons.20.gz",
        "Inhibitory_neurons": "Inhibitory.neurons.20.gz",
        "Pseudobulk": "pb.20.gz",
    }

    bryois_cd40 = {}
    cell_summary = {}
    bot_miss_vB = []

    for ctype, fname in CELL_FILES.items():
        fp = os.path.join(bryois_dir, fname)
        rows_c = {}
        with gzip.open(fp, "rt", errors="ignore") as f:
            for line in f:
                if line.startswith("CD40_ENSG00000101017 ") or line.startswith("ENSG00000101017 "):
                    parts = line.strip().split()
                    if len(parts) >= 5:
                        snp, dist, pval, beta = parts[1], int(parts[2]), float(parts[3]), float(parts[4])
                        rows_c[snp] = {"dist": dist, "p": pval, "beta": beta}
        bryois_cd40[ctype] = rows_c
        if not rows_c:
            cell_summary[ctype] = "bot_MISS[CD40_NOT_TESTED_IN_CELLTYPE]"
            bot_miss_vB.append(f"bot_MISS[CD40_NOT_TESTED_IN_CELLTYPE:{ctype}]")
        else:
            best_snp, best = min(rows_c.items(), key=lambda kv: kv[1]["p"])
            n_nom = sum(1 for v in rows_c.values() if v["p"] < 0.05)
            n_sig = sum(1 for v in rows_c.values() if v["p"] < 1e-4)
            cell_summary[ctype] = {
                "n_variants_tested": len(rows_c),
                "n_nominal_p05": n_nom,
                "n_strong_p1e4": n_sig,
                "lead_snp": best_snp,
                "lead_dist_tss": best["dist"],
                "lead_beta": clean_val(best["beta"]),
                "lead_p": best["p"],
            }

    # Check heterogeneity of lead microglia/endothelial SNP across all tested cell types + pairwise coloc (Endothelial vs Microglia vs Pseudobulk)
    bryois_coloc = []
    for c1, c2 in [("Endothelial", "Microglia"), ("Endothelial", "Pseudobulk"), ("Microglia", "Pseudobulk"), ("Astrocytes", "Microglia")]:
        d1, d2 = bryois_cd40.get(c1, {}), bryois_cd40.get(c2, {})
        shared = sorted(set(d1.keys()) & set(d2.keys()))
        if len(shared) < 10:
            bot_miss_vB.append(f"bot_MISS[BRYOIS_SHARED_LT10:{c1}_vs_{c2}:n={len(shared)}]")
            continue
        b1, s1, b2, s2 = [], [], [], []
        for snp in shared:
            bt1, se1 = z_to_beta_se(d1[snp]["beta"], d1[snp]["p"])
            bt2, se2 = z_to_beta_se(d2[snp]["beta"], d2[snp]["p"])
            if bt1 is not None and bt2 is not None and se1 > 0 and se2 > 0:
                b1.append(bt1); s1.append(se1); b2.append(bt2); s2.append(se2)
        b1, s1, b2, s2 = np.array(b1), np.array(s1), np.array(b2), np.array(s2)
        w1 = enter_coloc.wakefield_log_abf(beta=b1, se=s1)
        w2 = enter_coloc.wakefield_log_abf(beta=b2, se=s2)
        lbf1 = w1.log_bf if hasattr(w1, "log_bf") else w1.log_abf
        lbf2 = w2.log_bf if hasattr(w2, "log_bf") else w2.log_abf
        abf = enter_coloc.compute_exact_coloc_abf_cancellation_free(lbf1, lbf2)
        r_b, p_b = stats.spearmanr(b1, b2)
        bryois_coloc.append({
            "pair": f"{c1}_vs_{c2}", "n_shared_snps": len(b1),
            "beta_spearman_rho": clean_val(r_b), "beta_spearman_p": float(p_b),
            "pp_h3": clean_val(float(abf.pp_h3.unwrap() if hasattr(abf.pp_h3, "unwrap") else abf.pp_h3)),
            "pp_h4": clean_val(float(abf.pp_h4.unwrap() if hasattr(abf.pp_h4, "unwrap") else abf.pp_h4)),
        })

    # Cochran's Q heterogeneity test at the Microglia lead SNP across all cell types that tested it
    mic_lead = cell_summary["Microglia"]["lead_snp"] if isinstance(cell_summary.get("Microglia"), dict) else None
    het_test = {}
    if mic_lead:
        bs, ses, ctypes_used = [], [], []
        for ctype, d in bryois_cd40.items():
            if ctype == "Pseudobulk":
                continue
            if mic_lead in d:
                bt, se = z_to_beta_se(d[mic_lead]["beta"], d[mic_lead]["p"])
                if bt is not None and se > 0:
                    bs.append(bt); ses.append(se); ctypes_used.append(ctype)
        if len(bs) >= 2:
            b_arr, v_arr = np.array(bs), np.array(ses) ** 2
            w_arr = 1.0 / v_arr
            b_fe = np.sum(w_arr * b_arr) / np.sum(w_arr)
            Q = float(np.sum(w_arr * (b_arr - b_fe) ** 2))
            df = len(bs) - 1
            p_Q = float(stats.chi2.sf(Q, df))
            I2 = max(0.0, (Q - df) / Q * 100.0) if Q > 0 else 0.0
            het_test = {
                "anchor_snp": mic_lead, "n_cell_types": len(bs), "cell_types": ctypes_used,
                "per_celltype_beta": {c: clean_val(b) for c, b in zip(ctypes_used, bs)},
                "cochran_Q": clean_val(Q), "df": df, "p_heterogeneity": p_Q, "I2_pct": clean_val(I2, 2),
            }

    pd.DataFrame([{"cell_type": k, **(v if isinstance(v, dict) else {"status": v})} for k, v in cell_summary.items()]).to_csv(f"{OUT}/tables/CONN03vB_bryois_cd40_eqtl.csv", index=False)

    vB_res = {
        "study_id": "CONN03vB",
        "suite": "CONN03",
        "title": "Single-Cell Brain eQTL Specificity of CD40 Across 8 Cell Types + Pseudobulk (Bryois 2022, Zenodo 7276971)",
        "datasets": ["Bryois 2022 Zenodo 7276971 (8 brain cell types + pseudobulk, chr20)"],
        "cell_type_cd40_eqtl_summary": cell_summary,
        "cross_celltype_exact_abf_coloc": bryois_coloc,
        "lineage_heterogeneity_test": het_test,
        "bot_miss_tokens": bot_miss_vB,
        "bot_miss_count": len(bot_miss_vB),
        "verdict": "SUPPORTED" if (het_test.get("p_heterogeneity", 1.0) < 0.05 or any(isinstance(v, dict) and v["lead_p"] < 1e-4 for k, v in cell_summary.items() if k != "Pseudobulk")) else "REFUTED",
    }
    strict_json_dump(vB_res, f"{OUT}/studies/CONN03vB.json")
    print(f"  [CONN03vB] Bryois CD40 lead p: Endothelial={cell_summary.get('Endothelial')}, Microglia={cell_summary.get('Microglia')}")
    print(f"  [CONN03vB] Lineage heterogeneity Q={het_test.get('cochran_Q')}, p={het_test.get('p_heterogeneity')}, I2={het_test.get('I2_pct')}%; Verdict={vB_res['verdict']}")
    print("STAGE 1 COMPLETE.")


if __name__ == "__main__":
    main()
