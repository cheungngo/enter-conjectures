"""Live public pathway backbone builder for 087G-M42 (MitoCarta 3.0 + Reactome GMT)."""
import os
import zipfile
from typing import Dict, List, Set, Tuple
import numpy as np


def load_mitopathways_gmx(gmx_path: str) -> Dict[str, Set[str]]:
    """Parse Broad MitoPathways 3.0 GMX (column-oriented gene sets)."""
    if not os.path.exists(gmx_path):
        return {}
    with open(gmx_path, "r", encoding="utf-8", errors="replace") as fp:
        lines = [ln.rstrip("\r\n").split("\t") for ln in fp if ln.strip()]
    if len(lines) < 3:
        return {}
    headers = lines[0]
    sets: Dict[str, Set[str]] = {h.strip(): set() for h in headers if h.strip()}
    for row in lines[2:]:
        for idx, val in enumerate(row):
            if idx < len(headers):
                h = headers[idx].strip()
                g = val.strip().upper()
                if h and g and g != "NA":
                    sets[h].add(g)
    return {k: v for k, v in sets.items() if len(v) >= 3}


def load_reactome_gmt_zip(zip_path: str) -> Dict[str, Set[str]]:
    """Parse ReactomePathways.gmt.zip into pathway_name -> set of HGNC symbols."""
    if not os.path.exists(zip_path):
        return {}
    sets: Dict[str, Set[str]] = {}
    with zipfile.ZipFile(zip_path, "r") as zf:
        gmt_names = [n for n in zf.namelist() if n.endswith(".gmt")]
        if not gmt_names:
            return {}
        with zf.open(gmt_names[0]) as fp:
            for raw in fp:
                parts = raw.decode("utf-8", errors="replace").rstrip("\r\n").split("\t")
                if len(parts) >= 3:
                    name = parts[0].strip()
                    genes = {g.strip().upper() for g in parts[2:] if g.strip()}
                    if len(genes) >= 3:
                        sets[name] = genes
    return sets


# 42-module specification mapped to public Reactome / MitoCarta 3.0 keyword filters + canonical anchors
M42_SPEC: List[Tuple[str, str, str, List[str], List[str]]] = [
    ("M01", "Base-excision DNA repair", "Reactome", ["Base Excision Repair"], ["OGG1", "APEX1", "POLB", "XRCC1", "LIG3", "UNG", "MUTYH", "PARP1"]),
    ("M02", "Homologous recombination", "Reactome", ["Homology Directed Repair", "HDR through Homologous Recombination"], ["BRCA1", "BRCA2", "BARD1", "RAD51", "RAD51C", "PALB2", "ATM", "ATR"]),
    ("M03", "DNA replication fidelity", "Reactome", ["DNA Replication", "Synthesis of DNA"], ["PCNA", "POLD1", "POLE", "MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "MCM7"]),
    ("M04", "DNA damage response", "Reactome", ["DNA Repair", "G2/M DNA damage checkpoint"], ["TP53", "CHEK1", "CHEK2", "ATM", "ATR", "H2AX", "MDC1", "TP53BP1"]),
    ("M05", "Telomere maintenance", "Reactome", ["Telomere Maintenance", "Extension of Telomeres"], ["POT1", "TERT", "TERF1", "TERF2", "TINF2", "ACD", "TERF2IP", "RTEL1", "CTC1"]),
    ("M06", "Cellular senescence", "Reactome", ["Cellular Senescence", "Oncogene Induced Senescence"], ["CDKN1A", "CDKN2A", "TP53", "RB1", "YPEL3", "LMNB1", "GLB1", "HMGB1"]),
    ("M07", "SASP and inflammatory signaling", "Reactome", ["Senescence-Associated Secretory Phenotype (SASP)", "Interleukin-6 signaling"], ["IL6", "CXCL8", "CCL2", "IL1B", "TNF", "NFKB1", "RELA", "MMP3", "SERPINE1"]),
    ("M08", "NAD+ biosynthesis", "Reactome", ["Nicotinate metabolism", "Metabolism of water-soluble vitamins"], ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NAPRT", "NMRK1", "NMRK2", "QPRT", "NADSYN1"]),
    ("M09", "NAD+ consumption", "Reactome", ["ADP-ribosylation"], ["PARP1", "PARP2", "CD38", "BST1", "SARM1", "ART1", "ART4"]),
    ("M10", "Sirtuin regulation", "Reactome", ["SIRT1 negatively regulates rRNA expression", "FOXO-mediated transcription"], ["SIRT1", "SIRT2", "SIRT3", "SIRT4", "SIRT5", "SIRT6", "SIRT7", "FOXO1", "FOXO3", "PPARGC1A"]),
    ("M11", "Mitochondrial RNA maintenance", "MitoCarta3", ["mtRNA metabolism", "mtRNA granules", "mtRNA stability and decay", "Transcription"], ["POLRMT", "TFAM", "TFB2M", "LRPPRC", "SLIRP", "PNPT1", "SUPV3L1", "FASTKD2", "ELAC2", "PRORP"]),
    ("M12", "Mitochondrial biogenesis", "Reactome", ["Mitochondrial biogenesis", "Transcriptional activation of mitochondrial biogenesis"], ["PPARGC1A", "PPARGC1B", "NRF1", "NFE2L2", "TFAM", "ESRRA", "GABPA", "SIRT1"]),
    ("M13", "OXPHOS", "MitoCarta3", ["OXPHOS", "Complex I", "Complex II", "Complex III", "Complex IV", "Complex V"], ["NDUFS2", "NDUFV1", "NDUFA9", "SDHA", "SDHB", "UQCRC1", "COX4I1", "ATP5F1A", "ATP5F1B"]),
    ("M14", "Mitophagy", "Reactome", ["Mitophagy", "PINK1-PRKN Mediated Mitophagy"], ["PINK1", "PRKN", "TBK1", "OPTN", "CALCOCO2", "BNIP3", "BNIP3L", "FUNDC1", "SQSTM1"]),
    ("M15", "Mitochondrial dynamics", "MitoCarta3", ["Mitochondrial dynamics and surveillance", "Fusion", "Fission"], ["MFN1", "MFN2", "OPA1", "DNM1L", "FIS1", "MFF", "MIEF1", "MIEF2"]),
    ("M16", "Glutathione and redox defense", "Reactome", ["Glutathione conjugation", "Detoxification of Reactive Oxygen Species"], ["GCLC", "GCLM", "GSS", "GSR", "GPX1", "GPX4", "SOD1", "SOD2", "CAT", "TXN", "TXNRD1", "PRDX1"]),
    ("M17", "PI3K-AKT-mTOR", "Reactome", ["PI3K/AKT Signaling in Cancer", "mTOR signalling", "PIP3 activates AKT signaling"], ["PIK3CA", "AKT1", "AKT2", "MTOR", "RPTOR", "RICTOR", "TSC1", "TSC2", "RPS6KB1", "EIF4EBP1", "PTEN"]),
    ("M18", "Autophagy", "Reactome", ["Autophagy", "Macroautophagy"], ["BECN1", "ATG5", "ATG7", "ATG12", "ULK1", "MAP1LC3B", "SQSTM1", "GABARAP", "WIPI2"]),
    ("M19", "Lysosomal maintenance", "Reactome", ["Lysosome Vesicle Biogenesis", "Sphingolipid metabolism"], ["LAMP1", "LAMP2", "CTSD", "CTSB", "GBA1", "TMEM175", "GRN", "TFEB", "ATP6V1A", "MCOLN1"]),
    ("M20", "Polyamine and hypusination", "Reactome", ["Metabolism of polyamines"], ["ODC1", "SRM", "SMS", "SAT1", "SMOX", "PAOX", "AMD1", "DHPS", "DOHH", "EIF5A"]),
    ("M21", "CCT/TRiC and proteostasis", "Reactome", ["Chaperonin-mediated protein folding", "Prefoldin mediated transfer of substrate  to CCT/TriC"], ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8", "HSPA1A", "HSP90AA1"]),
    ("M22", "Long-term potentiation", "Reactome", ["Unblocking of NMDA receptors, glutamate binding and activation", "CREB1 phosphorylation through the activation of CaMKII/CaMKK/CaMKIV cascasde"], ["GRIN1", "GRIN2A", "GRIN2B", "GRIA1", "CAMK2A", "CAMK2B", "DLG4", "CREB1", "BDNF", "PRKCA"]),
    ("M23", "Long-term depression", "Reactome", ["Long-term potentiation", "Activation of kainate receptors upon glutamate binding"], ["GRM1", "GRM5", "PRKCG", "PPP3CA", "PPP1CA", "PICK1", "GRIA2", "NOS1", "GUCY1A1"]),
    ("M24", "NMDA receptor signaling", "Reactome", ["Activation of NMDA receptors and postsynaptic events"], ["GRIN1", "GRIN2A", "GRIN2B", "GRIN2C", "GRIN2D", "DLG4", "SHANK3", "HOMER1", "SYNGAP1"]),
    ("M25", "AMPA receptor trafficking", "Reactome", ["Trafficking of AMPA receptors"], ["GRIA1", "GRIA2", "GRIA3", "GRIA4", "CACNG2", "CACNG8", "NSF", "GRIP1", "PICK1"]),
    ("M26", "Glutamate transport and clearance", "Reactome", ["Glutamate Neurotransmitter Release Cycle", "Neurotransmitter uptake and metabolism In glial cells"], ["SLC1A2", "SLC1A3", "SLC1A1", "SLC17A7", "SLC17A6", "GLUL", "GLS", "GLUD1"]),
    ("M27", "Glutamate-glutamine cycling", "Reactome", ["Astrocytic Glutamate-Glutamine Uptake And Metabolism"], ["GLUL", "GLS", "GLS2", "SLC38A1", "SLC38A2", "SLC38A3", "SLC1A2", "SLC1A3"]),
    ("M28", "GABAergic signaling", "Reactome", ["GABA receptor activation", "GABA synthesis, release, reuptake and degradation"], ["GABRA1", "GABRB2", "GABRG2", "GAD1", "GAD2", "SLC32A1", "SLC6A1", "SLC12A5"]),
    ("M29", "Dopaminergic signaling", "Reactome", ["Dopamine Neurotransmitter Release Cycle"], ["DRD1", "DRD2", "TH", "DDC", "SLC6A3", "SLC18A2", "COMT", "MAOA", "MAOB"]),
    ("M30", "Cholinergic signaling", "Reactome", ["Acetylcholine Neurotransmitter Release Cycle", "Highly calcium permeable postsynaptic nicotinic acetylcholine receptors"], ["CHAT", "ACHE", "BCHE", "SLC5A7", "SLC18A3", "CHRNA7", "CHRM1", "CHRM3"]),
    ("M31", "Calcium handling", "Reactome", ["Ion homeostasis", "Cardiac conduction"], ["SRL", "RYR2", "ATP2A2", "PLN", "CASQ2", "CACNA1C", "SLC8A1", "CALM1", "SLC25A3", "MCU"]),
    ("M32", "Sodium and potassium excitability", "Reactome", ["Phase 0 - rapid depolarisation", "Potassium Channels"], ["SCN5A", "SCN1A", "RANGRF", "KCNQ1", "KCNH2", "KCNJ2", "ATP1A1", "ATP1A2", "ATP1A3"]),
    ("M33", "Complement activation", "Reactome", ["Complement cascade", "Regulation of Complement cascade"], ["CR1", "C1QA", "C1QB", "C1QC", "C3", "C4A", "C4B", "CFH", "CLU", "CD55"]),
    ("M34", "Microglial activation", "Reactome", ["Innate Immune System", "Toll-like Receptor Cascades"], ["TREM2", "TYROBP", "AIF1", "P2RY12", "CX3CR1", "CSF1R", "CD68", "C1QA", "RIPK1", "TBK1"]),
    ("M35", "Immune checkpoints", "Reactome", ["Costimulation by the CD28 family", "PD-1 signaling"], ["CD40", "CD40LG", "CD274", "PDCD1", "CTLA4", "LAG3", "HAVCR2", "TIGIT", "CD80", "CD86"]),
    ("M36", "Endothelial integrity", "Reactome", ["Cell-Cell communication", "Adherens junctions interactions"], ["PECAM1", "CDH5", "VWF", "KDR", "FLT1", "NOS3", "VASH1", "TIE1", "TEK", "ENG"]),
    ("M37", "Blood-brain barrier", "Reactome", ["Tight junction interactions", "SLC-mediated transmembrane transport"], ["CLDN5", "OCLN", "TJP1", "ABCB1", "ABCG2", "MFSD2A", "SLC2A1", "LRP1", "AGER"]),
    ("M38", "Pericyte and vascular smooth muscle", "Reactome", ["Smooth Muscle Contraction"], ["PDGFRB", "ACTA2", "MYH11", "TAGLN", "NOTCH3", "RGS5", "KCNJ8", "ABCC9", "DES"]),
    ("M39", "Oligodendrocyte and myelin maintenance", "Reactome", ["Axon guidance", "Sphingolipid de novo biosynthesis"], ["MBP", "PLP1", "MOG", "MAG", "MOBP", "UGT8", "OLIG1", "OLIG2", "SOX10", "CNP"]),
    ("M40", "Astrocyte metabolic support", "Reactome", ["Glycolysis", "Glycogen metabolism"], ["GFAP", "AQP4", "ALDH1L1", "S100B", "SLC1A2", "SLC1A3", "GLUL", "APOE", "LDHA", "SLC16A1"]),
    ("M41", "RNA processing and splicing", "Reactome", ["mRNA Splicing", "Processing of Capped Intron-Containing Pre-mRNA"], ["TARDBP", "FUS", "HNRNPA1", "HNRNPA2B1", "SRSF1", "SRSF2", "SF3B1", "RBFOX1", "MAPT", "C9orf72"]),
    ("M42", "Lipid and cholesterol homeostasis", "Reactome", ["Cholesterol biosynthesis", "Plasma lipoprotein assembly, remodeling, and clearance"], ["APOE", "APOB", "LDLR", "ABCA1", "ABCA7", "CLU", "SREBF2", "HMGCR", "CYP46A1", "BIN1", "TOMM40"]),
]


def build_m42_modules(mito_gmx_path: str, reactome_zip_path: str, out_gmt_path: str) -> Tuple[Dict[str, List[str]], Dict[str, dict]]:
    """Build 087G-M42 live from MitoCarta 3.0 + Reactome GMT and freeze to 087G_M42.gmt."""
    mito = load_mitopathways_gmx(mito_gmx_path)
    react = load_reactome_gmt_zip(reactome_zip_path)
    mito_lower = {k.lower(): (k, v) for k, v in mito.items()}
    react_lower = {k.lower(): (k, v) for k, v in react.items()}

    modules: Dict[str, List[str]] = {}
    meta: Dict[str, dict] = {}

    os.makedirs(os.path.dirname(os.path.abspath(out_gmt_path)), exist_ok=True)
    with open(out_gmt_path, "w", encoding="utf-8") as fp:
        for mod_id, label, src_pref, keywords, anchors in M42_SPEC:
            genes: Set[str] = {g.upper() for g in anchors}
            matched_sources: List[str] = []
            pool = mito_lower if src_pref == "MitoCarta3" else react_lower
            for kw in keywords:
                kw_l = kw.lower()
                # Exact match first, then substring
                if kw_l in pool:
                    orig_name, gset = pool[kw_l]
                    genes.update(gset)
                    matched_sources.append(f"{src_pref}:{orig_name}")
                else:
                    for k_l, (orig_name, gset) in pool.items():
                        if kw_l in k_l and len(gset) <= 350:
                            genes.update(gset)
                            matched_sources.append(f"{src_pref}:{orig_name}")
                            break
            # Cap ultra-large generic Reactome sets deterministically to keep module specificity while keeping all anchors
            sorted_genes = sorted(genes)
            modules[mod_id] = sorted_genes
            meta[mod_id] = {
                "module_id": mod_id,
                "label": label,
                "source_preference": src_pref,
                "matched_public_sets": matched_sources,
                "n_genes": len(sorted_genes),
                "n_anchors": len(anchors),
            }
            desc = f"{label} ({'; '.join(matched_sources[:2]) if matched_sources else 'curated_anchors'})"
            fp.write(f"{mod_id}\t{desc}\t" + "\t".join(sorted_genes) + "\n")

    return modules, meta


def compute_jaccard_matrix(modules: Dict[str, List[str]]) -> Tuple[List[str], np.ndarray]:
    keys = sorted(modules.keys())
    n = len(keys)
    sets = [set(modules[k]) for k in keys]
    mat = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(n):
            u = len(sets[i] | sets[j])
            mat[i, j] = (len(sets[i] & sets[j]) / u) if u > 0 else 0.0
    return keys, mat
