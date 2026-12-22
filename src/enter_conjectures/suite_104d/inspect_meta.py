import re
import urllib.request
import pandas as pd
from suite_104d_common import DATA_DIR, DL_TMP_DIR, UA, download_file, parse_geo_series_matrix

# Merge multi-platform GSE251872 & GSE214283 series matrices if multiple exist
for gse in ("GSE251872", "GSE214283"):
    base = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:6]}nnn/{gse}/matrix/"
    req = urllib.request.Request(base, headers={"User-Agent": UA})
    html = urllib.request.urlopen(req, timeout=15).read().decode("utf-8", errors="ignore")
    mfiles = re.findall(r'href="([^"]*series_matrix\.txt\.gz)"', html)
    if len(mfiles) > 1:
        metas = []
        for mf in mfiles:
            tmp = DL_TMP_DIR / mf
            download_file(base + mf, tmp, timeout=60)
            _, md, _ = parse_geo_series_matrix(tmp)
            tmp.unlink(missing_ok=True)
            metas.append(md)
        full_m = pd.concat(metas, axis=0)
        full_m.to_csv(DATA_DIR / f"{gse}_meta.csv")
        print(f"Merged {gse}_meta.csv: {len(full_m)} samples from {len(mfiles)} platforms")

for gse in ("GSE14786", "GSE135524", "GSE128078", "GSE245661", "GSE251872", "GSE242202", "GSE157988", "GSE201332", "GSE30174", "GSE268211", "GSE220928", "GSE336230", "GSE214283"):
    p = DATA_DIR / f"{gse}_meta.csv"
    if not p.exists():
        continue
    df = pd.read_csv(p, index_col=0)
    cols = [c for c in df.columns if not c.startswith("char_") and not c.startswith("desc_")]
    print(f"\n=== {gse} (n={len(df)}) cols={cols} ===")
    print(df[cols[:6]].head(3).to_string())
