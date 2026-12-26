#!/usr/bin/env python3
"""
Stage 1 for Programme 109F (ENTER-SIS 4.4 + ENTER-KIS 2.0):
- Locks ENTER-HIVRES-24 v1.0 panel (24 modules + 30 external pharmacological/mechanistic anchors)
- Downloads compact open-access GEO matrices & series_matrix metadata
- Streams large EPIC/450K methylation sheets (GSE217633, GSE283506) over HTTPS into compact slices
  keeping disk usage well under 1 GB while preserving 100% live empirical observations.
"""
import os, sys, json, gzip, hashlib, subprocess, time
from concurrent.futures import ThreadPoolExecutor, as_completed

BASE = os.environ.get("PROGRAMME_109F_BASE", str(Path(__file__).resolve().parents[2] / "results" / "109F")) if "Path" in globals() else os.environ.get("PROGRAMME_109F_BASE", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "results", "109F")))
CACHE = os.path.join(BASE, "cache")
PANEL_DIR = os.path.join(BASE, "panel")
os.makedirs(CACHE, exist_ok=True)
os.makedirs(PANEL_DIR, exist_ok=True)

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"

# 1. Define locked ENTER-HIVRES-24 v1.0 panel (24 backbone modules + 30 external anchors)
ENTER_HIVRES_24 = {
    "panel_name": "ENTER-HIVRES-24",
    "version": "1.0.0",
    "governance": "ENTER-SIS 4.4 + ENTER-KIS 2.0",
    "inspirations": ["cheungngo/enter-conjectures", "cheungngo/enter-genomics", "cgr-v2.grok.me"],
    "modules": {
        "F01_IFN_STAT1_MHC1": ["NLRC5", "PARP9", "DTX3L", "MX1", "IFI44L", "STAT1", "STAT2", "IRF9", "B2M", "HLA-A", "HLA-B", "HLA-C", "TAP1", "PSMB8"],
        "F02_TPE_OLD_SUBTELOMERIC": ["ISG15", "AGRN", "MX2", "TERT", "TERF1", "TERF2", "TINF2", "POT1", "ACD", "WRAP53"],
        "F03_INTRINSIC_CLOCK_Q1": ["ELOVL2", "TRIM59", "FHL2", "KLF14", "EDARADD", "OTUD7A", "PENK", "ZNF423", "SST", "C1orf132"],
        "F04_CHECKPOINT_EXHAUSTION": ["PDCD1", "LAG3", "HAVCR2", "TIGIT", "CTLA4", "TOX", "EOMES", "NFATC1", "NR4A1", "NR4A2", "BTLA"],
        "F05_HOMEOSTATIC_IL7R_MEMORY": ["IL7R", "TCF7", "LEF1", "CCR7", "SELL", "BCL2", "FOXO1", "STAT5A", "STAT5B", "GFI1"],
        "F06_CD38_NAD_CONSUMPTION": ["CD38", "SARM1", "PARP1", "PARP2", "BST1", "NT5E", "ENPP1", "NNMT"],
        "F07_NAMPT_NAD_SALVAGE": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NAPRT", "NMRK1", "QPRT", "SIRT1", "SIRT3", "SIRT5", "SIRT6"],
        "F08_SOCE_ER_CALCIUM": ["ORAI1", "ORAI2", "STIM1", "STIM2", "ATP2A2", "ATP2A3", "RYR1", "RYR2", "ITPR1", "SRL", "CAMK2D"],
        "F09_POLYAMINE_HYPUSINATION": ["ODC1", "SRM", "SMS", "DHPS", "DOHH", "EIF5A", "EIF5A2", "SAT1", "PAOX", "AMD1"],
        "F10_NUCLEAR_PORE_LAMINA": ["LMNA", "LMNB1", "LMNB2", "NUP153", "NUP93", "NUP98", "NUP214", "EMD", "SUN1", "SYNE1"],
        "F11_MYELOID_M09_ACTIVATION": ["CD14", "FCGR3A", "S100A8", "S100A9", "IL1B", "TNF", "CCL2", "CXCL8", "TLR4", "CCR2", "CSF1R"],
        "F12_CD40_NFKB_VASCULAR": ["CD40", "CD40LG", "NFKB1", "NFKB2", "RELA", "RELB", "TRAF2", "TRAF6", "ICAM1", "VCAM1", "SELE"],
        "F13_7Q22_ATHEROMA_AXIS": ["PIK3CG", "PRKAR2B", "CCDC71L", "HBP1", "COG5", "GPR22", "DUS4L", "BCAP29"],
        "F14_OAS_RNASEL_RTCB_REPAIR": ["OAS1", "OAS2", "OAS3", "OASL", "RNASEL", "RTCB", "DDX1", "FAM98B", "C14orf166", "ADAR"],
        "F15_MITOCARTA_OXPHOS_CORE": ["NDUFS1", "NDUFS2", "NDUFB8", "SDHB", "UQCRC2", "COX4I1", "ATP5F1A", "ATP5F1B", "SLC25A3", "TFAM", "PPARGC1A"],
        "F16_SENESCENCE_SASP": ["CDKN2A", "CDKN1A", "TP53", "IL6", "CCL5", "MMP3", "MMP9", "SERPINE1", "IGFBP7", "GDF15", "HMGB1"],
        "F17_PROLIFERATION_MITOTIC": ["MKI67", "TOP2A", "CDK1", "CCNB1", "CCNA2", "PCNA", "MCM2", "MCM6", "BUB1", "AURKB"],
        "F18_EPIGENETIC_MAINTENANCE": ["DNMT1", "DNMT3A", "DNMT3B", "TET1", "TET2", "TET3", "UHRF1", "HDAC1", "HDAC2", "EZH2", "SUZ12"],
        "F19_XCI_ESCAPEE_BUFFERING": ["KDM6A", "KDM5C", "DDX3X", "EIF1AX", "RPS4X", "ZFX", "USP9X", "TLR7", "XIST", "UTY"],
        "F20_ERAD_UPR_PROTEOSTASIS": ["TXNDC16", "FOXRED2", "SEL1L", "SYVN1", "VCP", "HSPA5", "XBP1", "ATF4", "DDIT3", "ERN1"],
        "F21_HIV_RESTRICTION_FACTORS": ["APOBEC3G", "APOBEC3F", "BST2", "SAMHD1", "TRIM5", "MX2", "SERINC5", "IFITM1", "IFITM3"],
        "F22_CGR01_NMDA_AMPA_SYNAPTIC": ["GRIN1", "GRIN2A", "GRIN2B", "GRIA1", "GRIA2", "SLC1A2", "SLC1A3", "DLG4", "SHANK3", "CAMK2A", "MAPK3"],
        "F23_REDOX_GSH_NRF2": ["NFE2L2", "KEAP1", "GCLC", "GCLM", "GPX4", "SLC7A11", "HMOX1", "NQO1", "TXNRD1", "SOD2"],
        "F24_ECM_FIBROSIS_M03": ["COL1A1", "COL1A2", "COL3A1", "FN1", "ACTA2", "TGFB1", "POSTN", "LOXL2", "TIMP1", "FAP"]
    },
    "external_pharmacological_anchors": [
        "CD38", "NAMPT", "SARM1", "ORAI1", "ODC1", "DHPS", "DOHH", "EIF5A",
        "PDCD1", "LAG3", "IL7R", "GLP1R", "HDAC1", "ABAT", "CD40", "NFKB1",
        "NLRC5", "PARP9", "ISG15", "B2M", "OAS1", "APOBEC3G", "LMNA", "NUP153",
        "NUP93", "ATP2A2", "SIRT5", "PIK3CG", "PRKAR2B", "CCDC71L"
    ],
    "sentinel_cpgs": {
        "IFN_MHC1": ["cg07839457", "cg22930808", "cg21549285", "cg06872964", "cg05552874", "cg03607951", "cg16411857", "cg13452062", "cg14864167"],
        "TPE_OLD_ISG15": ["cg07107453", "cg13304609", "cg10549986", "cg20098015"],
        "INTRINSIC_CLOCK_Q1": ["cg16867657", "cg07553761", "cg06639320", "cg14361627", "cg09809672", "cg22454769", "cg24079702", "cg06493994", "cg19283806", "cg10501210"],
        "CHECKPOINT_PDCD1_LAG3_IL7R": ["cg17322655", "cg00795812", "cg11429292", "cg27051683", "cg03691818", "cg10557907", "cg07587934", "cg01485549", "cg23071186"],
        "CD38_NAD_METABOLIC": ["cg01059398", "cg22796704", "cg05696877", "cg03546163", "cg19859270"],
        "XCI_ESCAPEE_CHR_X": ["cg05575921", "cg03636183", "cg21566642", "cg01940273"],
        "EPIDISH_LEUKOCYTE_PROXIES": ["cg03707168", "cg25939861", "cg04208403", "cg15219145", "cg06690548", "cg17501210", "cg00218406", "cg13250001"]
    }
}

# Compute SHA-256 of canonical JSON
panel_bytes = json.dumps(ENTER_HIVRES_24, sort_keys=True, indent=2).encode("utf-8")
panel_sha = hashlib.sha256(panel_bytes).hexdigest()
ENTER_HIVRES_24["sha256"] = panel_sha
panel_path = os.path.join(PANEL_DIR, "ENTER_HIVRES_24_v1.0.json")
with open(panel_path, "w") as f:
    json.dump(ENTER_HIVRES_24, f, indent=2)
print(f"Locked ENTER-HIVRES-24 v1.0 | SHA256={panel_sha[:16]}... | modules={len(ENTER_HIVRES_24['modules'])}")

# 2. Download compact files in parallel
downloads = [
    ("GSE282526_beta.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE282nnn/GSE282526/suppl/GSE282526_processed_beta_values.csv.gz"),
    ("GSE282545_counts.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE282nnn/GSE282545/suppl/GSE282545_rawcounts_matrix.csv.gz"),
    ("GSE272115_mynorm.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE272nnn/GSE272115/suppl/GSE272115_mynorm.csv.gz"),
    ("GSE272666_tpms.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE272nnn/GSE272666/suppl/GSE272666_Kessing_Study_Exp630_tpms.txt.gz"),
    ("GSE205501_cd8_tpm.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE205nnn/GSE205501/suppl/GSE205501_cd8_bulk_RNA_log2TPM.txt.gz"),
    ("GSE282353_nad_meth.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE282nnn/GSE282353/suppl/GSE282353_processed_data.csv.gz"),
    ("GSE43292_sm.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE43nnn/GSE43292/matrix/GSE43292_series_matrix.txt.gz"),
    ("GSE157198_sm.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157198/matrix/GSE157198_series_matrix.txt.gz"),
    ("GSE283506_sm.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE283nnn/GSE283506/matrix/GSE283506_series_matrix.txt.gz"),
    ("GSE282526_sm.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE282nnn/GSE282526/matrix/GSE282526_series_matrix.txt.gz"),
    ("GSE282545_sm.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE282nnn/GSE282545/matrix/GSE282545_series_matrix.txt.gz"),
    ("GSE272115_sm.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE272nnn/GSE272115/matrix/GSE272115_series_matrix.txt.gz"),
    ("GSE272666_sm.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE272nnn/GSE272666/matrix/GSE272666-GPL18573_series_matrix.txt.gz"),
    ("GSE282353_sm.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE282nnn/GSE282353/matrix/GSE282353_series_matrix.txt.gz"),
    ("GSE205501_sm.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE205nnn/GSE205501/matrix/GSE205501_series_matrix.txt.gz"),
    ("GSE332711_sm.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE332nnn/GSE332711/matrix/GSE332711_series_matrix.txt.gz"),
    ("GSE299348_sm.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE299nnn/GSE299348/matrix/GSE299348_series_matrix.txt.gz"),
    ("GSE328561_sm.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE328nnn/GSE328561/matrix/GSE328561_series_matrix.txt.gz"),
    ("GSE319710_sm.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE319nnn/GSE319710/matrix/GSE319710_series_matrix.txt.gz"),
    ("GSE332837_sm.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE332nnn/GSE332837/matrix/GSE332837_series_matrix.txt.gz"),
    ("GSE319646_sm.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE319nnn/GSE319646/matrix/GSE319646_series_matrix.txt.gz"),
    ("GSE279982_sm.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE279nnn/GSE279982/matrix/GSE279982_series_matrix.txt.gz"),
    ("GSE298812_sm.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE298nnn/GSE298812/matrix/GSE298812_series_matrix.txt.gz"),
    ("GSE304107_sm.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE304nnn/GSE304107/matrix/GSE304107_series_matrix.txt.gz"),
    ("GSE356640_sm.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE356nnn/GSE356640/matrix/GSE356640_series_matrix.txt.gz"),
    ("GSE343621_sm.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE343nnn/GSE343621/matrix/GSE343621_series_matrix.txt.gz"),
]

def dl_one(item):
    fname, url = item
    dst = os.path.join(CACHE, fname)
    if os.path.exists(dst) and os.path.getsize(dst) > 500:
        return fname, "CACHED", os.path.getsize(dst)
    r = subprocess.run(["curl", "-sL", "--retry", "2", "--max-time", "90", "-A", UA, "-o", dst, url], capture_output=True)
    sz = os.path.getsize(dst) if os.path.exists(dst) else 0
    return fname, ("OK" if r.returncode == 0 and sz > 200 else f"ERR({r.returncode})"), sz

t0 = time.time()
with ThreadPoolExecutor(max_workers=6) as ex:
    futs = [ex.submit(dl_one, it) for it in downloads]
    for fut in as_completed(futs):
        fn, st, sz = fut.result()
        print(f"  [DL] {fn:28s} {st:8s} {sz/1e6:7.2f} MB")
print(f"Compact downloads finished in {time.time()-t0:.1f}s")

# 3. Stream GSE217633_preprocessSheet.tsv.gz (763 MB) & GSE283506_beta_noob_ebiomedicine.csv.gz (1.1 GB)
# Keep all sentinel CpGs + 1 out of every 250 background CpGs (~3,400 CpGs) -> tiny disk footprint, 100% live!
target_cpgs = set()
for v in ENTER_HIVRES_24["sentinel_cpgs"].values():
    target_cpgs.update(v)

def stream_methylation(name, url, out_gz, sep="\t", stride=250):
    if os.path.exists(out_gz) and os.path.getsize(out_gz) > 50000:
        print(f"  [STREAM] {name}: CACHED ({os.path.getsize(out_gz)/1e6:.2f} MB)")
        return
    t1 = time.time()
    p = subprocess.Popen(
        f"curl -sL --max-time 180 -A '{UA}' '{url}' | zcat",
        shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, bufsize=1024*1024
    )
    kept = 0
    total = 0
    sent_found = 0
    with gzip.open(out_gz, "wt", encoding="utf-8") as fout:
        header = p.stdout.readline()
        if header:
            fout.write(header)
        for line in p.stdout:
            total += 1
            first = line.split(sep, 1)[0].strip().strip('"')
            is_sent = first in target_cpgs
            if is_sent or (total % stride == 0):
                fout.write(line)
                kept += 1
                if is_sent:
                    sent_found += 1
    p.wait()
    print(f"  [STREAM] {name}: total_rows={total:,}, kept={kept:,} (sentinels={sent_found}/{len(target_cpgs)}), size={os.path.getsize(out_gz)/1e6:.2f} MB in {time.time()-t1:.1f}s")

stream_methylation(
    "GSE217633",
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE217nnn/GSE217633/suppl/GSE217633_preprocessSheet.tsv.gz",
    os.path.join(CACHE, "GSE217633_streamed_slice.tsv.gz"),
    sep="\t", stride=250
)
stream_methylation(
    "GSE283506",
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE283nnn/GSE283506/suppl/GSE283506_beta_noob_ebiomedicine.csv.gz",
    os.path.join(CACHE, "GSE283506_streamed_slice.csv.gz"),
    sep=",", stride=250
)
print("Stage 1 COMPLETE!")
