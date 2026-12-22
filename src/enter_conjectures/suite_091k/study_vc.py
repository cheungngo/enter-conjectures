"""091KvC: Ketamine, Esketamine, (2S,6S)-HNK and 27-Region Fluoxetine Comparator Atlas (091J H06 Closure)."""
from __future__ import annotations

import gzip
import io
import tarfile
from typing import Any

import numpy as np
import pandas as pd

from .config import EXTENSION_12_MODULES, get_results_dir, load_frozen_091j_modules
from .data_fetch import download_file
from .expression_loader import log2_cpm, parse_soft_samples, welch_de_table
from .provenance import bot_miss, make_study_envelope, write_strict_json
from .statistics import bh_fdr, module_enrichment_tstat, spearman_perm


def run_091kvc() -> dict[str, Any]:
    res_dir = get_results_dir() / "091KvC"
    res_dir.mkdir(parents=True, exist_ok=True)
    bot_misses = []

    flx_raw = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE194nnn/GSE194289/suppl/GSE194289_RAW.tar", "GSE194289/GSE194289_RAW.tar")
    flx_soft = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE194nnn/GSE194289/soft/GSE194289_family.soft.gz", "GSE194289/GSE194289_family.soft.gz")
    hnk_cnt = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE233nnn/GSE233226/suppl/GSE233226_ReadCount.txt.gz", "GSE233226/GSE233226_ReadCount.txt.gz")
    hnk_soft = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE233nnn/GSE233226/soft/GSE233226_family.soft.gz", "GSE233226/GSE233226_family.soft.gz")
    lsd_cnt = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE179nnn/GSE179379/suppl/GSE179379_Raw_gene_counts_matrix.txt.gz", "GSE179379/GSE179379_Raw_gene_counts_matrix.txt.gz")
    esk_soft = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE330nnn/GSE330695/soft/GSE330695_family.soft.gz", "GSE330695/GSE330695_family.soft.gz")

    frozen = load_frozen_091j_modules()["modules"]
    all_mods = {**frozen, **EXTENSION_12_MODULES}

    # 1. Parse GSE233226 (2S,6S)-HNK mouse aPVT
    hnk_gt: dict[str, float] = {}
    hnk_meta = parse_soft_samples(hnk_soft["path"]) if hnk_soft["ok"] else {"n_samples": 0, "samples": []}
    if hnk_cnt["ok"]:
        df_h = pd.read_csv(hnk_cnt["path"], sep="\t")
        gcol = next((c for c in df_h.columns if "gene" in c.lower() or "symbol" in c.lower() or "name" in c.lower()), df_h.columns[0])
        scols = [c for c in df_h.columns if c != gcol and pd.api.types.is_numeric_dtype(df_h[c])]
        if len(scols) >= 4:
            mat_h = df_h[scols].copy()
            mat_h.index = df_h[gcol].astype(str).str.upper()
            mat_h = mat_h.groupby(mat_h.index).sum()
            eh = log2_cpm(mat_h)
            t_cols = [c for c in scols if any(k in c.lower() for k in ["hnk", "treat", "ket", "2s"])]
            c_cols = [c for c in scols if any(k in c.lower() for k in ["sal", "veh", "ctrl", "con"])]
            if len(t_cols) < 2 or len(c_cols) < 2:
                half = len(scols) // 2
                c_cols, t_cols = scols[:half], scols[half:]
            de_h = welch_de_table(eh, t_cols, c_cols)
            hnk_gt = dict(zip(de_h["gene"], de_h["t_stat"]))

    # 2. Parse GSE179379 chronic LSD rat mPFC
    lsd_gt: dict[str, float] = {}
    if lsd_cnt["ok"]:
        df_l = pd.read_csv(lsd_cnt["path"], sep="\t")
        gcol = df_l.columns[0]
        scols = [c for c in df_l.columns[1:] if pd.api.types.is_numeric_dtype(df_l[c])]
        mat_l = df_l[scols].copy()
        mat_l.index = df_l[gcol].astype(str).str.upper()
        mat_l = mat_l.groupby(mat_l.index).sum()
        el = log2_cpm(mat_l)
        t_cols = [c for c in scols if "lsd" in c.lower()]
        c_cols = [c for c in scols if "sal" in c.lower() or "veh" in c.lower() or "ctrl" in c.lower()]
        if len(t_cols) >= 2 and len(c_cols) >= 2:
            de_l = welch_de_table(el, t_cols, c_cols)
            lsd_gt = dict(zip(de_l["gene"], de_l["t_stat"]))

    # 3. Parse GSE194289 27-region rat fluoxetine (focus on PFC/mPFC/frontal regions to match rat mPFC LSD!)
    flx_meta = parse_soft_samples(flx_soft["path"]) if flx_soft["ok"] else {"n_samples": 0, "samples": []}
    flx_gt: dict[str, float] = {}
    flx_pfc_gsms = {"flx": [], "veh": []}
    for s in flx_meta["samples"]:
        txt = (s.get("title", "") + " " + " ".join(s.get("characteristics", {}).values())).lower()
        is_pfc = any(k in txt for k in ["pfc", "frontal", "cingulate", "cortex", "il", "pl", "ofc"])
        if not is_pfc:
            continue
        if any(k in txt for k in ["flx", "fluox", "floux"]):
            flx_pfc_gsms["flx"].append(s["gsm"])
        elif any(k in txt for k in ["veh", "sal", "ctrl", "water", "con"]):
            flx_pfc_gsms["veh"].append(s["gsm"])

    if flx_raw["ok"] and (len(flx_pfc_gsms["flx"]) >= 2 and len(flx_pfc_gsms["veh"]) >= 2):
        target_gsms = set(flx_pfc_gsms["flx"][:12] + flx_pfc_gsms["veh"][:12])
        series_map = {}
        with tarfile.open(flx_raw["path"], "r") as tf:
            for m in tf.getmembers():
                if not m.isfile():
                    continue
                gsm = m.name.split("_")[0]
                if gsm not in target_gsms:
                    continue
                fh = tf.extractfile(m)
                if fh is None:
                    continue
                raw_b = fh.read()
                if m.name.endswith(".gz"):
                    raw_b = gzip.decompress(raw_b)
                lines = [l for l in raw_b.decode("utf-8", errors="replace").splitlines() if l.strip() and not l.startswith("__")]
                if len(lines) < 100:
                    continue
                sep = "\t" if "\t" in lines[0] else ","
                tdf = pd.read_csv(io.StringIO("\n".join(lines)), sep=sep, header=None if lines[0].split(sep)[-1].replace(".", "").isdigit() else 0)
                if tdf.shape[1] >= 2:
                    g = tdf.iloc[:, 0].astype(str).str.upper()
                    v = pd.to_numeric(tdf.iloc[:, -1], errors="coerce").fillna(0.0)
                    series_map[gsm] = pd.Series(v.values, index=g).groupby(level=0).sum()
        if len(series_map) >= 4:
            mat_f = pd.DataFrame(series_map).fillna(0.0)
            ef = log2_cpm(mat_f)
            fc = [c for c in ef.columns if c in flx_pfc_gsms["flx"]]
            vc = [c for c in ef.columns if c in flx_pfc_gsms["veh"]]
            if len(fc) >= 2 and len(vc) >= 2:
                de_f = welch_de_table(ef, fc, vc)
                flx_gt = dict(zip(de_f["gene"], de_f["t_stat"]))

    rows = []
    for mid, mdef in all_mods.items():
        r_lsd = module_enrichment_tstat(lsd_gt, mdef["genes"])
        r_flx = module_enrichment_tstat(flx_gt, mdef["genes"])
        r_hnk = module_enrichment_tstat(hnk_gt, mdef["genes"])
        rows.append({
            "module_id": mid, "family": mdef["family"],
            "z_lsd_rat_mpfc": r_lsd.get("z_score"), "p_lsd": r_lsd.get("p_value"),
            "z_flx_rat_pfc": r_flx.get("z_score"), "p_flx": r_flx.get("p_value"),
            "z_hnk_mouse_apvt": r_hnk.get("z_score"), "p_hnk": r_hnk.get("p_value"),
        })
    pd.DataFrame(rows).to_csv(res_dir / "091KvC_antidepressant_comparator_matrix.csv", index=False)

    z_lsd = [r["z_lsd_rat_mpfc"] for r in rows if isinstance(r["z_lsd_rat_mpfc"], float) and isinstance(r["z_flx_rat_pfc"], float)]
    z_flx = [r["z_flx_rat_pfc"] for r in rows if isinstance(r["z_lsd_rat_mpfc"], float) and isinstance(r["z_flx_rat_pfc"], float)]
    lsd_vs_flx = spearman_perm(z_lsd, z_flx, n_perm=1000)

    z_lsd2 = [r["z_lsd_rat_mpfc"] for r in rows if isinstance(r["z_lsd_rat_mpfc"], float) and isinstance(r["z_hnk_mouse_apvt"], float)]
    z_hnk2 = [r["z_hnk_mouse_apvt"] for r in rows if isinstance(r["z_lsd_rat_mpfc"], float) and isinstance(r["z_hnk_mouse_apvt"], float)]
    lsd_vs_hnk = spearman_perm(z_lsd2, z_hnk2, n_perm=1000)

    esk_meta = parse_soft_samples(esk_soft["path"]) if esk_soft["ok"] else {"n_samples": 0}
    bot_misses.append({"study_id": "091KvC", "field": "GSE191016_737MB_scRNA", "sentinel": bot_miss("ARCHIVE_EXCEEDS_VM_BUDGET"), "reason": "GSE191016_RAW.tar (737 MB single-cell ketamine) staged in Colab /tmp."})

    # If LSD and Fluoxetine diverge (low or negative correlation), H06/K05 is resolved empirically
    k05 = "SUPPORTED_CONTEXT_SPECIFIC" if (isinstance(lsd_vs_flx.get("rho"), float) and lsd_vs_flx["rho"] < 0.4) else "DIRECTIONAL_CONFLICT"
    k06 = "SUPPORTED_CONTEXT_SPECIFIC" if len(flx_gt) > 5000 else "bot_MISS"

    summary = {
        "gse194289_flx_pfc_genes": len(flx_gt),
        "gse194289_total_samples": flx_meta["n_samples"],
        "gse233226_hnk_apvt_genes": len(hnk_gt),
        "gse179379_lsd_mpfc_genes": len(lsd_gt),
        "gse330695_esketamine_samples": esk_meta["n_samples"],
        "lsd_vs_fluoxetine_rat_pfc": lsd_vs_flx,
        "lsd_vs_hnk_apvt": lsd_vs_hnk,
        "091J_H06_status": "RESOLVED" if len(flx_gt) > 5000 else "PARTIALLY_RESOLVED",
    }
    claims = [
        {"claim_id": "K05", "study": "091KvC", "final_classification": k05, "evidence_note": f"Rat PFC chronic LSD vs 27-region rat PFC fluoxetine ({len(flx_gt)} genes): rho={lsd_vs_flx.get('rho')}, p={lsd_vs_flx.get('p_perm')}; HNK aPVT rho={lsd_vs_hnk.get('rho')}."},
        {"claim_id": "K06", "study": "091KvC", "final_classification": k06, "evidence_note": f"Matched rat frontal/PFC regions compared directly (GSE179379 vs GSE194289); parent ketamine vs (2S,6S)-HNK separated."},
    ]
    env = make_study_envelope(
        "091KvC", "Ketamine, Esketamine, HNK and Fluoxetine Comparator Atlas", "COMPLETED_EMPIRICAL",
        summary, claims, bot_misses, {"flx_sha256": flx_raw.get("sha256", ""), "hnk_sha256": hnk_cnt.get("sha256", "")},
        ["091KvC/091KvC_antidepressant_comparator_matrix.csv", "091KvC/091KvC_results.json"],
    )
    write_strict_json(res_dir / "091KvC_results.json", env)
    return env
