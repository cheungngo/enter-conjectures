import os
#!/usr/bin/env python3
"""
Suite jBJCancer_ALL_R8:
1. Copy 20 live GEO cohorts + API snapshots from R7.
2. Download & SHA-256-seal 2 additional paired GPL570 GEO cohorts:
   - CRC2_GSE8671 (64 samples: 32 paired colorectal adenoma / 32 matched normal mucosa)
   - LUAD2_GSE27262 (50 samples: 25 paired stage-I LUAD / 25 adjacent normal lung)
   -> Total: 22 Live RMA-Normalized GEO Cohorts (2,210 patient samples: 1,508T / 702N, incl. 6 paired cohorts = 281 matched pairs).
3. Download & SHA-256-seal live enter-conjectures v141.0.0 (Molecular Resilience Atlas 83.0)
   knowledge JSONL tables (all 20 Bridges, all 160 Contradictions, all 53 Hypotheses, programme_context_bundle.json).
"""
import gzip
import hashlib
import json
import pathlib
import shutil
import subprocess
import numpy as np

R7_BASE = pathlib.Path(os.environ.get("JBJCANCER_R7_BASE", str(pathlib.Path(__file__).resolve().parents[2] / "results" / "jBJCancer")))
BASE = pathlib.Path(os.environ.get("JBJCANCER_BASE", str(pathlib.Path(__file__).resolve().parents[2] / "results" / "jBJCancer")))
DATA = BASE / "data"
COHORT_DIR = DATA / "cohorts"
DATA.mkdir(parents=True, exist_ok=True)
COHORT_DIR.mkdir(parents=True, exist_ok=True)

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"


def sha256_file(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(65536), b""):
            h.update(c)
    return h.hexdigest()


# 1. Copy R7 data & 20 cohorts
for fp in sorted((R7_BASE / "data").iterdir()):
    if fp.is_file():
        new_name = fp.name.replace("r7_", "r8_").replace("R7_", "R8_")
        shutil.copy2(fp, DATA / new_name)
for npz_f in sorted((R7_BASE / "data" / "cohorts").glob("*.npz")):
    shutil.copy2(npz_f, COHORT_DIR / npz_f.name)
shutil.copy2(R7_BASE / "data" / "cohorts" / "cohort_summary.json", COHORT_DIR / "cohort_summary.json")

manifest = json.loads((DATA / "R8_DATA_SHA256.json").read_text())
for k in list(manifest.keys()):
    if k.startswith("r7_"):
        manifest[k.replace("r7_", "r8_")] = manifest.pop(k)
# Remove old v140 README entry if replaced by v141
manifest.pop("r8_enter_conjectures_v140_README.md", None)
(DATA / "r8_enter_conjectures_v140_README.md").unlink(missing_ok=True)

cohort_summary = json.loads((COHORT_DIR / "cohort_summary.json").read_text())
probe_map = json.loads((DATA / "r8_probe_map.json").read_text())
probe_to_genes = {}
for g, plist in probe_map.items():
    for pr in plist:
        probe_to_genes.setdefault(pr, []).append(g)

# 2. Fetch live enter-conjectures v141.0.0 & enter-connections v2.0.0 full JSONL knowledge tables
EC_FILES = [
    ("r8_enter_conjectures_v141_README.md", "https://raw.githubusercontent.com/cheungngo/enter-conjectures/main/README.md"),
    ("r8_programme_context_bundle_v141.json", "https://raw.githubusercontent.com/cheungngo/enter-conjectures/main/connections/llm_exports/json/programme_context_bundle.json"),
    ("r8_ec_insights_20_bridges.jsonl", "https://raw.githubusercontent.com/cheungngo/enter-conjectures/main/connections/knowledge/insights.jsonl"),
    ("r8_ec_contradictions_160.jsonl", "https://raw.githubusercontent.com/cheungngo/enter-conjectures/main/connections/knowledge/contradictions.jsonl"),
    ("r8_ec_hypotheses_53.jsonl", "https://raw.githubusercontent.com/cheungngo/enter-conjectures/main/connections/knowledge/hypotheses.jsonl"),
]
for fn, url in EC_FILES:
    dest = DATA / fn
    r = subprocess.run(["curl", "-sSL", "--retry", "3", "--http1.1", "-A", UA, "-o", str(dest), url], capture_output=True)
    if r.returncode == 0 and dest.exists() and dest.stat().st_size > 100:
        manifest[fn] = {"bytes": dest.stat().st_size, "sha256": sha256_file(dest), "url": url}
        print(f"[OK] {fn:40s}: {dest.stat().st_size:,} B")

# 3. Download & normalize 2 additional paired GPL570 cohorts -> 22 live GEO cohorts (2,210 samples)
NEW_PAIRED_GEO = [
    ("CRC2_GSE8671",  "GSE8671_series_matrix.txt.gz",  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE8nnn/GSE8671/matrix/GSE8671_series_matrix.txt.gz",
     lambda s: "normal" not in s.lower()),
    ("LUAD2_GSE27262","GSE27262_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE27nnn/GSE27262/matrix/GSE27262_series_matrix.txt.gz",
     lambda s: "normal" not in s.lower() and "adjacent" not in s.lower() and not s.split("||")[0].strip().endswith("N")),
]

for cname, fn, url, label_fn in NEW_PAIRED_GEO:
    tmp_gz = DATA / fn
    r = subprocess.run(["curl", "-sSL", "--retry", "4", "--http1.1", "-A", UA, "-o", str(tmp_gz), url], capture_output=True)
    if r.returncode != 0 or not tmp_gz.exists() or tmp_gz.stat().st_size < 10000:
        print(f"[WARN] {cname} failed")
        tmp_gz.unlink(missing_ok=True)
        continue
    raw_sha = sha256_file(tmp_gz)
    raw_bytes = tmp_gz.stat().st_size
    sample_titles, sample_chars = [], []
    in_table, gene_vals, n_samples = False, {}, 0
    with gzip.open(tmp_gz, "rt", encoding="utf-8", errors="ignore") as gz:
        for line in gz:
            if line.startswith("!Sample_title"):
                sample_titles = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1") or line.startswith("!Sample_source_name_ch1"):
                parts = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                sample_chars = parts if not sample_chars else [f"{a} | {b}" for a, b in zip(sample_chars, parts)]
            elif line.startswith("!series_matrix_table_begin"):
                in_table = True
                header = gz.readline().rstrip("\n").split("\t")
                n_samples = len(header) - 1
            elif line.startswith("!series_matrix_table_end"):
                break
            elif in_table:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < n_samples + 1:
                    continue
                pid = parts[0].strip('"')
                if pid in probe_to_genes:
                    try:
                        arr = np.array([float(x) if x not in ("", "null", "NA", "NaN") else np.nan for x in parts[1:n_samples + 1]], dtype=np.float64)
                    except ValueError:
                        continue
                    for g in probe_to_genes[pid]:
                        gene_vals.setdefault(g, []).append(arr)
    tmp_gz.unlink(missing_ok=True)
    meta_strs = [f"{t} || {c}" for t, c in zip(sample_titles, sample_chars)]
    y = np.array([1 if label_fn(m) else 0 for m in meta_strs], dtype=np.int32)
    n_t, n_n = int(y.sum()), int((y == 0).sum())
    genes = sorted(gene_vals.keys())
    mat = np.vstack([np.nanmean(np.vstack(gene_vals[g]), axis=0) for g in genes])
    fv = mat[np.isfinite(mat)]
    if fv.size > 0 and np.nanpercentile(fv, 95) > 50:
        mat = np.log2(np.clip(mat, 1.0, None))
    med = np.nanmedian(mat, axis=0, keepdims=True)
    mat = mat - med + float(np.nanmedian(med))
    np.savez_compressed(COHORT_DIR / f"{cname}.npz", mat=mat.astype(np.float32), y=y, genes=np.array(genes))
    manifest[fn] = {"bytes": raw_bytes, "sha256": raw_sha, "cohort": cname, "url": url}
    cohort_summary[cname] = {"n_samples": int(n_samples), "n_tumor": n_t, "n_normal": n_n, "n_genes": len(genes), "raw_bytes": raw_bytes, "sha256": raw_sha}
    print(f"[OK] {cname:16s}: {len(genes):3d} genes x {n_samples:3d} samples ({n_t:3d}T / {n_n:2d}N)")

(DATA / "R8_DATA_SHA256.json").write_text(json.dumps(manifest, indent=2))
(COHORT_DIR / "cohort_summary.json").write_text(json.dumps(cohort_summary, indent=2))
tot_s = sum(v["n_samples"] for v in cohort_summary.values())
tot_t = sum(v["n_tumor"] for v in cohort_summary.values())
tot_n = sum(v["n_normal"] for v in cohort_summary.values())
print(f"\n=== R8 UNIFIED CORPUS: {len(cohort_summary)} LIVE GEO COHORTS ({tot_s} SAMPLES: {tot_t}T / {tot_n}N), {len(manifest)} SHA-256 SOURCES ===")
