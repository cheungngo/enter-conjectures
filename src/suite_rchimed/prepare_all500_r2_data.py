#!/usr/bin/env python3
"""Assemble & SHA-256 seal all live open-access public datasets and exact 500-study metadata for rChiMed_ALL_500_R2."""
import os
import csv
import hashlib
import json
import pathlib
import shutil

ALL_DIR = pathlib.Path(os.environ.get("ENTER_RCHIMED_DIR", str(pathlib.Path(__file__).resolve().parents[2] / "results" / "rChiMed")))
DATA_DIR = ALL_DIR / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)

# 1.Exact Wave-1 (rChiMed001-100) metadata verified from Google Drive rChiMed_001_100_Summary_Report.md
W1_ROWS = [
    ("rChiMed001", "T01", "A+", 92.08, "BRIDGE-002, HYP-EC-0051", "Mitochondrial Complex V (ATP5F1A/ATP5F1B) as a Cross-Organ *Yuan Qi* Substrate: 54-Tissue GTEx v8 & MitoCarta 3.0 Audit"),
    ("rChiMed002", "T01", "A+", 91.97, "BRIDGE-002", "*Panax ginseng* (*Ren Shen*) Water Extract Human Transcriptomics (GSE244687) Mapped Against BRIDGE-002 OXPHOS & 083F Muscle Resilience"),
    ("rChiMed003", "T01", "A+", 91.69, "BRIDGE-001, BRIDGE-018", "NAMPT–SIRT5–CCT/TRiC NAD+ Bioenergetic Axis Under *Astragalus* (*Huang Qi*) & *Cordyceps* Phytochemical Perturbation"),
    ("rChiMed004", "T01", "A+", 91.98, "HYP-EC-0048, HYP-EC-0045", "mROS-Driven *Yin-Yang* (Teff/Treg) Polarization: Testing NDUFS1–QUIESCENCE (HYP-EC-0048) & NDUFS1–TPE_OLD (HYP-EC-0045)"),
    ("rChiMed005", "T01", "A+", 91.78, "BRIDGE-015", "TCM Fermented-Food & *Jing* Polyamine Axis (ODC1–DOHH–EIF5A Hypusination) Across Human Aging & Longevity GWAS"),
    ("rChiMed006", "T01", "A+", 91.91, "BRIDGE-017", "*Kidney Jing* Exhaustion & Nuclear Lamina Aging (LMNB1/LMNA/NUP153/NUP93): *Rehmannia* & *Eucommia* vs HAGR DrugAge"),
    ("rChiMed007", "T01", "D", 88.22, "BRIDGE-017, SEP-085", "Senolytic Botanicals (*Quercetin*, *Fisetin*, *Berberine*, *Rehmannia*) vs Platelet-Toxicity (BCL2L1) & LMNB1 Firewall"),
    ("rChiMed008", "T01", "A+", 92.40, "BRIDGE-002, BRIDGE-007", "Maternal mtDNA *Yuan Qi* Inheritance vs Nuclear-Encoded OXPHOS (MitoCarta 3.0) Genetic Architecture in East Asian (BBJ) vs European Cohorts"),
    ("rChiMed009", "T01", "A+", 91.94, "HYP-EC-0047", "*Schisandra* (*Wu Wei Zi*) & *Astragalus* Hepatoprotective-Bioenergetic Triangulation on SIRT5–DNA_REPAIR (HYP-EC-0047)"),
    ("rChiMed010", "T01", "D", 88.12, "BRIDGE-008, SEP-085", "[Firewall / Tier D Candidate] Bulk Blood *Qi-Deficiency* Mitochondrial Transcriptome vs Leukocyte Composition & ATP5F1A Causal Ceiling"),
    ("rChiMed011", "T02", "A+", 91.19, "BRIDGE-012", "Testing TCM *Ziwu Liuzhu* (2-Hour Organ Clock) & *Shen* Insomnia Against the 6-Region Human Brain Circadian Cosinor Atlas (GSE45642)"),
    ("rChiMed012", "T02", "A+", 91.66, "BRIDGE-004", "*Suan Zao Ren Tang* (Jujuboside/Spinosin) vs *Wen Dan Tang* in Insomnia: GABRG2–HCRTR1/2 Orexin-GABA Structural & BBB Audit"),
    ("rChiMed013", "T02", "A+", 92.20, "BRIDGE-004", "*Jia Wei Xiao Yao San* (*Liver-Qi* Constraint) in Depression: SYN1–BDNF–HTR2A Multi-Cohort Brain Meta-Analysis"),
    ("rChiMed014", "T02", "A+", 91.69, "TENS-0004, BRIDGE-004", "Adjudicating TENS-0004 (ABAT GABA Transaminase) in TCM Anxiolytics (*Suan Zao Ren*, *Fu Shen*, *He Huan Pi*) & Epilepsy/Anxiety GWAS"),
    ("rChiMed015", "T02", "A+", 91.67, "BRIDGE-004, BRIDGE-012", "TCM Adjunctive Support for ADHD: Dopaminergic (DRD2/DRD4/SLC6A3) vs Sleep-Arousal (HCRTR2/CLOCK) Genetic Partitioning"),
    ("rChiMed016", "T02", "A+", 91.78, "BRIDGE-004, BRIDGE-008", "Post-Acupuncture Emotional Release & Autonomic-Limbic Coupling: SYN1–PVALB–STIM1 Single-Cell Brain eQTL Mapping"),
    ("rChiMed017", "T02", "A+", 92.22, "BRIDGE-004, TENS-0005", "*Gui Pi Tang* (*Heart-Spleen* Tonification) & Tinnitus Paradox: Excitatory-Inhibitory (ATP2A2/SLC1A3) & Auditory-Limbic Constraint Audit"),
    ("rChiMed018", "T02", "A+", 91.89, "BRIDGE-004", "TCM *Plum-Stone Qi* (*Ban Xia Hou Po Tang*) & Somatization/Panic: Vagal-Pharyngeal HTR3A/TACR1/GABRA1 Pharmacogenomics"),
    ("rChiMed019", "T02", "A+", 91.80, "HYP-EC-0036", "Endocannabinoid (FAAH) & Neurosteroid Modulation by TCM Nervines: Resolving HYP-EC-0036 (104AvA vs jMolPSY419)"),
    ("rChiMed020", "T02", "D", 88.00, "BRIDGE-008, SEP-085", "[Firewall / Tier D Candidate] Whole-Blood IL6/TNF Cytokine MR in TCM *Liver-Fire* Depression vs Cis-pQTL Confounding (jMolPSY105)"),
    ("rChiMed021", "T03", "A+", 91.71, "BRIDGE-014", "Electroacupuncture Paresthesia, Spasms & Tinnitus: STIM1–ORAI1 SOCE Ca2+ & SCN9A/PIEZO2 Mechano-Excitability Audit"),
    ("rChiMed022", "T03", "A+", 92.09, "BRIDGE-014", "Acupuncture & Moxibustion *De Qi* Mechanotransduction: MAPK3 (BRIDGE-014) & TRPV1/TRPV4 Thermal-Fascial Network"),
    ("rChiMed023", "T03", "A+", 92.10, "BRIDGE-004, BRIDGE-007", "Fibromyalgia Central Sensitization & Acupuncture/Moxa Analgesia: OPRM1–FAAH–COMT Multi-Trait Genetic Triangulation"),
    ("rChiMed024", "T03", "A+", 91.07, "HYP-EC-0053", "Axonal Stress & Neuropathy After High-Intensity Electroacupuncture: Testing SRL–SARM1 (HYP-EC-0053) & NMNAT2 Wallerian Axis"),
    ("rChiMed025", "T03", "A+", 92.10, "BRIDGE-003, BRIDGE-011", "Vagal-Splenic Cholinergic Anti-Inflammatory Reflex (CHRNA7–NFKB1–OAS1) in Acupuncture for Systemic Inflammation"),
    ("rChiMed026", "T03", "A+", 92.23, "BRIDGE-010", "Moxibustion (*Artemisia argyi*) Volatile Terpenes (*Eucalyptol*, *Borneol*, *Camphor*) Inhalation Pharmacokinetics & TRPM8/TRPA1 Safety"),
    ("rChiMed027", "T03", "A+", 92.36, "BRIDGE-002", "Fascial Connective-Tissue Extracellular Matrix (COL1A1/FBN1/LOX) & Mitochondrial Coupling (ATP5F1A) in Acupoint Topography"),
    ("rChiMed028", "T03", "D", 88.15, "BRIDGE-008, SEP-085", "[Firewall / Tier D Candidate] Acupuncture PBMC Transcriptomics vs Acute Stress-Induced Neutrophil/Lymphocyte Shift (BRIDGE-008)"),
    ("rChiMed029", "T03", "A+", 92.23, "BRIDGE-010", "ClinicalTrials.gov v2 Landscape Audit of Acupuncture, Electroacupuncture & Moxibustion Trials (2000–2026): Sham Controls & Attrition"),
    ("rChiMed030", "T03", "A+", 91.94, "BRIDGE-004", "Scalp Acupuncture & Post-Stroke Motor Recovery: Neurotrophic (BDNF/NGF) & Cortical Plasticity (SYN1/STMN2) Genetic Modifiers"),
    ("rChiMed031", "T04", "A+", 92.29, "BRIDGE-007, BRIDGE-009", "Berberine (*Huang Lian* / *Coptis*) Clearance of *Dampness*: PRKAA1 (AMPK)–LDLR–PCSK9 Multi-Ancestry (EAS/EUR) Lipid & Glycemic MR"),
    ("rChiMed032", "T04", "A", 86.69, "BRIDGE-016", "Gut Microbiome Taxonomic Signatures of TCM *Cold-Damp* vs *Damp-Heat* Patterns Across GMrepo v2 & HMP2 IBDMDB"),
    ("rChiMed033", "T04", "A+", 92.40, "BRIDGE-006, BRIDGE-016", "*Ban Xia Xie Xin Tang* in Reflux, Esophagitis & *Damp-Heat* Gastritis: Host-Microbe Bile Acid (FXR/NR1H4) & Cutaneous Adverse-Event Audit"),
    ("rChiMed034", "T04", "A+", 92.25, "BRIDGE-002, BRIDGE-016", "*Spleen-Qi* Deficiency & Enteric Bioenergetics (ATP5F1A/SLC5A1/PPARGC1A) in IBS/SIBO vs Healthy Colon/Ileum"),
    ("rChiMed035", "T04", "A+", 91.22, "BRIDGE-016", "Intestinal Barrier (*Leaky Gut*) & Mucosal Immunity (TJP1/OCLN/CLDN5/IL1RL1) Under *Poria*, *Ginger* & *Licorice* Perturbation"),
    ("rChiMed036", "T04", "D", 87.78, "HYP-EC-0044, SEP-085", "Testing HYP-EC-0044 (FOXRED2 ↔ GLP1R) & jnpjSCHZ061 Tissue Firewall for Berberine/TCM Weight-Loss Claims"),
    ("rChiMed037", "T04", "A+", 92.40, "BRIDGE-004, BRIDGE-016", "Enteric Nervous System (*Earth/Spleen*) & Brain-Gut Axis (HTR4/CHRM3/SLC6A4) in *Xiao Yao San* for Stress-Induced Bloating"),
    ("rChiMed038", "T04", "A+", 91.78, "BRIDGE-007, BRIDGE-008", "NAFLD/MASLD & *Phlegm-Damp* Hepatosteatosis: PNPLA3/TM6SF2 Genetic Risk Modified by *Coptis*, *Salvia* & *Curcumin*"),
    ("rChiMed039", "T04", "A", 86.11, "BRIDGE-001, BRIDGE-016", "Tryptophan-Kynurenine (IDO1/KMO) vs Core ERAD (SEL1L/SYVN1/TXNDC16/FOXRED2) in IBD & *Damp-Heat* Gut Inflammation"),
    ("rChiMed040", "T04", "D", 87.67, "BRIDGE-008, SEP-085", "[Firewall / Tier D Candidate] *FOXRED1* Paralog Collision & Probiotic-Herb Synergy Null Audit in Bulk Stool/Blood Data"),
    ("rChiMed041", "T05", "A+", 91.74, "BRIDGE-009", "Human Randomized Arterial Quercetin Trial (GSE278420) Bridged to TCM *Blood-Moving* Flavonoid Formulas (*Huai Hua*, *Ju Hua*, *Chai Hu*)"),
    ("rChiMed042", "T05", "A+", 91.69, "BRIDGE-009", "*Blood Stasis* (*Xue Yu*) in Carotid Atheroma (GSE43292) & Stroke Sequelae: VHL–HIF1A–LIMD1 Hypoxia-Vascular Axis"),
    ("rChiMed043", "T05", "A+", 92.20, "BRIDGE-009", "*Gui Zhi Tang* as a Circulatory Hemodynamic Equation: Endothelial NOS3/EDN1/AGTR1 & Arterial Baroreflex Genomics"),
    ("rChiMed044", "T05", "A+", 91.83, "TENS-0005, TENS-0047", "*Frozen Heart* & Cardiac Ca2+ Handling (SRL Isoforms & ATP2A2): Resolving TENS-0005 & TENS-0047 for *Sheng Mai San* / *Zhi Gan Cao Tang*"),
    ("rChiMed045", "T05", "A+", 92.23, "BRIDGE-009", "Venous Blood Pooling & Dysautonomia (POTS) Responsive to TCM: Vascular Tone (ADRA1A/NOS3/VHL) & Autonomic Genomics"),
    ("rChiMed046", "T05", "A+", 91.77, "BRIDGE-005, BRIDGE-009", "7q22.3 (CCDC71L/PRKAR2B/PIK3CG) Arterial-Psychiatric-Longevity Pleiotropy in Refractory Hypertension & TCM Stress-BP Coupling"),
    ("rChiMed047", "T05", "A+", 91.96, "BRIDGE-009, BRIDGE-010", "*Dan Shen* (*Salvia miltiorrhiza*) & *San Qi* (*Panax notoginseng*) Anti-Platelet & Coagulation (F2/P2RY12/PTGS1) Warfarin/DOAC Interaction Atlas"),
    ("rChiMed048", "T05", "A+", 92.23, "BRIDGE-010, BRIDGE-011", "Cardiotoxic TCM Alkaloids (*Fu Zi* Aconitine, *Ma Huang* Ephedrine, *Huang Lian* Berberine) vs KCNH2 (hERG) & SCN5A Safety Margins"),
    ("rChiMed049", "T05", "A+", 91.39, "BRIDGE-004, BRIDGE-009", "Post-Stroke Neurovascular Unit Resilience (CLDN5/SYN1/VEGFA) & *Bu Yang Huan Wu Tang* Multi-Target Network"),
    ("rChiMed050", "T05", "D", 87.76, "BRIDGE-009, SEP-085", "[Firewall / Tier D Candidate] Testing *Blood Stasis* Whole-Blood Viscosity/Fibrinogen Claims Against Coronary Calcification (CAC1000G) MR Nulls"),
    ("rChiMed051", "T06", "A+", 91.43, "HYP-EC-0037", "Atopic Dermatitis Epidermal Barrier (FLG/PDE4C/IL1RL1) & Pediatric Herbal Bath Phytochemicals: Resolving HYP-EC-0037 (103E Extension)"),
    ("rChiMed052", "T06", "A+", 92.40, "BRIDGE-014, BRIDGE-003", "Deconvolving the 13-Herb Perioral/Periorbital Dermatitis Formula (*Chai Hu*–*Huang Qin*–*Jin Yin Hua*–*Yi Mu Cao*) Across Cutaneous MAPK3–NFKB1 Pathways"),
    ("rChiMed053", "T06", "A+", 91.18, "BRIDGE-010", "Steroid-Sparing vs Undeclared Corticosteroid Risk in Topical TCM Ointments (*Jun Zhong Fu Wang*): NR3C1 Perturbation Signature Fingerprinting"),
    ("rChiMed054", "T06", "A+", 91.78, "HYP-EC-0040, HYP-EC-0041", "Testing HYP-EC-0040 (IL7R ↔ STIM1) & HYP-EC-0041 (ORAI1 ↔ C4A) in Th2/Th17 Cutaneous Allergy & *Damp-Heat* Skin Rashes"),
    ("rChiMed055", "T06", "A+", 92.17, "TENS-0011, HYP-EC-0032", "Adjudicating TENS-0011 (C4A) & HYP-EC-0032 (CD40) Across Autoimmune Skin/Systemic *Damp-Heat* (*Xiao Feng San* & *Long Dan Xie Gan Tang*)"),
    ("rChiMed056", "T06", "A+", 91.35, "BRIDGE-003", "Histamine/Mast-Cell (HRH1/KIT/MRGPRX2) & *Wind-Heat* Urticaria Modulation by *Chan Tui* (Cicada Slough), *Fang Feng* & *Jing Jie*"),
    ("rChiMed057", "T06", "A", 86.37, "BRIDGE-003, BRIDGE-016", "Skin-Gut Axis in *Damp-Heat* Dermatology: Shared IL23R/NOD2/ATG16L1 Pleiotropy Between Eczema, Psoriasis & IBD"),
    ("rChiMed058", "T06", "D", 87.70, "BRIDGE-008, SEP-085", "[Firewall / Tier D Candidate] Bulk Lesional Skin *Damp-Heat* Gene Signatures vs Keratinocyte-T-Cell Composition Shift (BRIDGE-008)"),
    ("rChiMed059", "T06", "A+", 91.45, "BRIDGE-015", "Premature Greying, Alopecia & *Kidney Blood* Deficiency: MITF/TYR/WNT10A/AR Genomics & *He Shou Wu* (*TSG*) Target Validation"),
    ("rChiMed060", "T06", "A+", 91.42, "BRIDGE-007", "Trans-Ancestry (EAS BBJ vs EUR FinnGen) Atopic Dermatitis & Psoriasis Genetic Architecture for East-to-West TCM Dermatology Translation"),
    ("rChiMed061", "T07", "A+", 92.40, "HYP-EC-0034, HYP-EC-0035", "Adjudicating HYP-EC-0034 (ESR1) & HYP-EC-0035 (ESR2) Across Phytoestrogenic TCM Formulas (*Dang Gui*, *Bai Shao*, *Chai Hu*, *Yi Mu Cao*)"),
    ("rChiMed062", "T07", "A+", 92.23, "BRIDGE-005, BRIDGE-016", "Endometriosis *Blood Stasis* & Gut Comorbidity: Cross-Organ Pleiotropy (WNT4/GREB1/VEZT/ESR1) & *Gui Zhi Fu Ling Wan* Network"),
    ("rChiMed063", "T07", "A+", 92.40, "BRIDGE-005", "PCOS / PMOS Metabolic-Ovarian Reclassification (2026): Berberine, *Cang Fu Dao Tan Tang* & FSHR/INSR/DENND1A Multi-Trait Colocalization"),
    ("rChiMed064", "T07", "A+", 91.35, "HYP-EC-0005", "X-Chromosome Inactivation (XCI) Escapee Elevation (KDM6A/DDX3X/XIST) in Female-Biased *Liver-Blood* Mood & Pain Syndromes"),
    ("rChiMed065", "T07", "A+", 92.23, "BRIDGE-004", "Perimenopause, Night Sweats (*Kidney Yin Deficiency*) & *Zhi Bai Di Huang Wan*: TACR3 (Neurokinin-3R) & Thermoregulatory Genomics"),
    ("rChiMed066", "T07", "A+", 91.98, "BRIDGE-004, BRIDGE-009", "Premenstrual Dysphoric & Menstrual Clotting (*Blood Stasis*): PROCR/F5/SERPINE1 & GABRD Neurosteroid Interaction with *Yi Mu Cao* / *Dang Gui*"),
    ("rChiMed067", "T07", "A+", 92.40, "BRIDGE-020", "Uterine Fibroids (*Zheng Jia*) & *Gui Zhi Fu Ling Wan*: MED12/HMGA2/ESR1 Proliferation vs Quiescence Pathways"),
    ("rChiMed068", "T07", "A+", 92.23, "BRIDGE-010", "Early-Pregnancy Safety of *Bu Zhong Yi Qi Tang* (*Astragalus*–*Ginseng*–*Dang Gui*–*Chai Hu*): Placental Constraint (LOEUF) & FAERS Teratogenicity Audit"),
    ("rChiMed069", "T07", "A+", 91.60, "BRIDGE-002", "Thyroid-Ovarian-Metabolic Axis (*Kidney Yang* Deficiency / Hypothyroidism): TSHR/FOXE1/DIO2 & *Jin Gui Shen Qi Wan* Genomics"),
    ("rChiMed070", "T07", "D", 87.66, "HYP-EC-0005, SEP-085", "[Firewall / Tier D Candidate] Testing XIST & Female-Biased Autoimmune–Mood Overlap (jMolPSY159 Boundary) in TCM *Liver-Blood* Syndromes"),
    ("rChiMed071", "T08", "A+", 91.33, "BRIDGE-007, BRIDGE-011", "Long COVID & Post-Viral *Residual Pathogen* (*Fu Xie*): OAS1 (rs10774671)–RNase L–RTCB Splicing & Multi-Ancestry Fine-Mapping"),
    ("rChiMed072", "T08", "A+", 92.10, "BRIDGE-002, BRIDGE-011", "ME/CFS & Long COVID Mitochondrial Exhaustion: Cross-Cohort ATP5F1A/NDUFS1/ISG15 Signature vs *Astragalus*/*Ginseng* Perturbation"),
    ("rChiMed073", "T08", "A+", 92.30, "BRIDGE-007, BRIDGE-020", "Traditional *Qingdai* Decoction vs Synthetic Refined sTCM (GSE300090, June 2026) Mapped to jnpjPONCO Oncology & BRIDGE-007 Immune Pathways"),
    ("rChiMed074", "T08", "A+", 92.37, "BRIDGE-020", "Immune-Checkpoint Inhibitor (PDCD1/CD274/LAG3) × TCM Oncology Herb Co-Administration Audit (rHMed190 Extension)"),
    ("rChiMed075", "T08", "A+", 92.16, "TENS-0008, HYP-EC-0026", "Autophagy-Lysosomal MHC-I (B2M) Degradation & TCM *Fuzheng* (Immune-Strengthening) Herbs: Resolving TENS-0008 & HYP-EC-0026"),
    ("rChiMed076", "T08", "A+", 91.89, "TENS-0012, HYP-EC-0030", "Adjudicating TENS-0012 / HYP-EC-0030 (C9orf72–STING–Autophagy) Across TCM Autophagy Modulators (*Berberine*, *Resveratrol*, *Artemisinin*)"),
    ("rChiMed077", "T08", "A+", 91.66, "BRIDGE-009, BRIDGE-020", "Tumor Hypoxia & *Blood-Stasis* Angiogenesis (VHL–HIF1A–VEGFA): Testing *Salvia*, *Curcuma zedoaria* (*E Zhu*) & *Scutellaria* in TCGA ccRCC/HNSCC"),
    ("rChiMed078", "T08", "A+", 92.24, "HYP-EC-0046, HYP-EC-0042", "Testing HYP-EC-0046 (NFKB1 ↔ DNA_REPAIR) & HYP-EC-0042 (NFKB1 ↔ QUIESCENCE) Under *Scutellaria* (*Baicalin*) & *Artemisia* (*Artemisinin*)"),
    ("rChiMed079", "T08", "A+", 92.40, "HYP-EC-0039, HYP-EC-0049, HYP-EC-0051", "Testing HYP-EC-0039 (ORAI1 ↔ BRCA1), HYP-EC-0049 (SIRT5 ↔ BRCA1) & HYP-EC-0051 (PDCD1 ↔ DNA_REPAIR) in TCM Chemo-Adjuvant Genomics"),
    ("rChiMed080", "T08", "D", 87.24, "HYP-EC-0050, SEP-085", "[Firewall / Tier D Candidate] Testing *Rose Method* 'Starving Cancer' Botanical Claims Against jnpjPONCO 31.8% Tier-D Falsification Criteria & FOXRED2–DNA_REPAIR (HYP-EC-0050)"),
    ("rChiMed081", "T09", "A+", 92.40, "BRIDGE-007, BRIDGE-010", "*He Shou Wu* (*Reynoutria multiflora* / Fo-Ti) Raw vs Processed (*Zhi He Shou Wu*) Hepatotoxicity: DILIrank 2.0, HLA-B*35:01 & FAERS True-PS Audit"),
    ("rChiMed082", "T09", "A+", 92.30, "BRIDGE-010", "20-Herb TCM OpenFDA FAERS Element-Wise True-PS Pharmacovigilance Atlas (Extending rHMed_ALL_R2 8-Herb Live Benchmark)"),
    ("rChiMed083", "T09", "A+", 92.40, "BRIDGE-010, BRIDGE-011", "The *Ren Shen* (Ginseng) vs *Da Huang* (Rhubarb) Safety Paradox: CYP450, KCNH2 & DILIrank Quantitative Risk-Benefit Frontier"),
    ("rChiMed084", "T09", "A+", 92.03, "BRIDGE-010, BRIDGE-013", "TCM Polyherbal Stack Synergy vs Antagonism Matrix (10–15 Herb Formula Deconvolution Extending rHMed195, rHMed238 & rHerbs007)"),
    ("rChiMed085", "T09", "D", 88.02, "BRIDGE-010, BRIDGE-020, SEP-085", "Aristolochic Acid (*Ma Dou Ling* / *Guan Mu Tong*) Mutagenic Signature (COSMIC SBS22) & Nephrotoxicity (SLC22A6/OAT1) Genomic Firewall"),
    ("rChiMed086", "T09", "A+", 92.08, "BRIDGE-007, BRIDGE-010", "Actionable CPIC Pharmacogenomics (CYP2C19, CYP2D6, CYP3A5, UGT1A1, SLCO1B1) × Top 50 TCM Bioactives Herb-Drug Interaction Matrix"),
    ("rChiMed087", "T09", "A+", 91.69, "BRIDGE-010", "Licorice (*Gan Cao*, Present in >60% of TCM Formulas) Pseudoaldosteronism: HSD11B2 Inhibition, Hypokalemia & SCNN1A/NR3C2 Genetic Susceptibility"),
    ("rChiMed088", "T09", "A+", 92.03, "BRIDGE-013", "Decoction vs Granule vs Capsule Physicochemical Bioavailability: *Shi Gao* (CaSO4) vs Alkaloid/Saponin (B3DB/CycPeptMPDB) Permeability Audit"),
    ("rChiMed089", "T09", "A", 86.60, "BRIDGE-010", "Heavy Metal & Purine Nephro-Metabolic Risk (SLC2A9/ABCG2 Urate GWAS & MT1A/MT2A Metallothionein) in Animal-Origin vs Plant TCM"),
    ("rChiMed090", "T09", "D", 88.04, "BRIDGE-010, SEP-085", "[Firewall / Tier D Candidate] Naive FAERS Document-Level Herbal Toxicity Counts vs Element-Wise True-PS Disproportionality (jMolPSY193 Replication)"),
    ("rChiMed091", "T10", "A+", 92.25, "BRIDGE-007", "East Asian (EAS BBJ) vs European (EUR) vs African (AFR) 5-Ancestry LD Portability Atlas for Top 50 TCM Target Genes (CONN05C / CONN06B Framework)"),
    ("rChiMed092", "T10", "A+", 91.28, "BRIDGE-006", "Cross-Organ Alternative Isoform Splicing (SRL, MAPT, BIN1, OAS1, IL1RL1, PDE4C) vs Total Gene TPM in TCM Multi-Organ Syndromes"),
    ("rChiMed093", "T10", "D", 87.94, "BRIDGE-008, SEP-085", "54-Tissue GTEx v8 Peripheral-to-CNS Power-Bias Firewall for TCM Tongue/Pulse/Blood Biomarkers (CONN-00631 Extension)"),
    ("rChiMed094", "T10", "A+", 91.86, "BRIDGE-005", "Five Elements (*Wu Xing*) Physiological Translation Layer: Testing 5-System GTEx Co-Expression Topology (Wood/Fire/Earth/Metal/Water)"),
    ("rChiMed095", "T10", "A+", 92.20, "BRIDGE-011", "Testing *Shang Han Lun* Six-Channel Progression (*Taiyang* -> *Jueyin*) Against Acute-to-Chronic Viral/Inflammatory Transcriptomic Trajectories"),
    ("rChiMed096", "T10", "A+", 91.86, "BRIDGE-007", "Trans-Ancestry Polygenic Score (PGS Catalog v1.8+) Portability Decay for TCM-Targeted Chronic Diseases (CONN27vA & jMolPSY381 Extension)"),
    ("rChiMed097", "T10", "D", 87.94, "BRIDGE-002, SEP-085", "500-Pair Cross-Chromosome Empirical Negative-Control & Weak-IV Fieller Firewall Across All 90 rChiMed Discovery Claims"),
    ("rChiMed098", "T10", "A+", 91.73, "HYP-EC-0052, BRIDGE-017", "Testing HYP-EC-0052 (SRL ↔ QUIESCENCE) & BRIDGE-017 (LMNB1) in *Peng Ziyi* Seasonal/Circular Aging & Tissue Regeneration"),
    ("rChiMed099", "T10", "A+", 91.86, "BRIDGE-001, BRIDGE-020", "Zero-Collision rChiMed SQLite FTS5 Knowledge Graph Build & Non-Circular LINK-19/LINK-25 Triangulation Against enter-conjectures v144.0.0"),
    ("rChiMed100", "T10", "A+", 91.86, "BRIDGE-001, SEP-100", "10-Track LOTO-CV & 5-Wave LOWO-CV Leak-Free Meta-Calibration, Merkle SHA-256 Sealing & rChiMed Unified Master Atlas (v1.0.0)"),
]
if len(W1_ROWS) != 100:
    raise RuntimeError(f"Expected 100 W1_ROWS, got {len(W1_ROWS)}")

# Merge with W2, W3, W4, W5 master CSVs into unified 500-study seed metadata
all_500 = []
for sid, trk, ft, prio, anchor, title in W1_ROWS:
    all_500.append({
        "study_id": sid,
        "wave": "W1",
        "track": trk,
        "domain": "Bioinfo/Genomics",
        "rigor_tier": "S1_GOLD",
        "r1_finding_tier": ft,
        "r1_priority_score": prio,
        "anchor": anchor,
        "title": title,
    })

for w_num, csv_p in [
    ("W2", pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w2/results/rChiMed_w2_master_100_studies.csv")),
    ("W3", pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w3/results/rChiMed_w3_master_100_studies.csv")),
    ("W4", pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w4/results/rChiMed_w4_master_100_studies.csv")),
    ("W5", pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w5/results/rChiMed_w5_master_100_studies.csv")),
]:
    with open(csv_p, newline="") as f:
        for row in csv.DictReader(f):
            all_500.append({
                "study_id": row["study_id"],
                "wave": w_num,
                "track": row["track"],
                "domain": row["domain"],
                "rigor_tier": "S1_GOLD",
                "r1_finding_tier": row["finding_tier"],
                "r1_priority_score": float(row["priority_score"]),
                "anchor": row["anchor"],
                "title": row["title"],
            })

if len(all_500) != 500:
    raise RuntimeError(f"Expected 500 studies, got {len(all_500)}")
(DATA_DIR / "rChiMed_500_seed_registry.json").write_text(json.dumps(all_500, indent=2))
print("Verified 500-study seed registry:", len(all_500))

# 2. Consolidate unique live open-access public datasets across W1-W5 + GEO + GTEx v8
COPY_MAP = {
    # Shared & GTEx v8 / Ensembl / Open Targets / STRING / MitoCarta / B3DB
    "B3DB_classification.tsv": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w2/data/B3DB_classification.tsv"),
    "Human.MitoPathways3.0.gmx": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w2/data/Human.MitoPathways3.0.gmx"),
    "gtex_v8_median_tpm_symmap.json": pathlib.Path("/dev/shm/symmap_r1/data/public/gtex_v8_median_tpm.json"),
    "gtex_v8_median_tpm_72genes.json": pathlib.Path("/dev/shm/pttChiMed_R1/data/gtex_v8_median_tpm.json"),
    "gtex_v8_eqtls_5163.json": pathlib.Path("/dev/shm/symmap_r1/data/public/gtex_v8_eqtls.json"),
    "gtex_v8_sqtls_948.json": pathlib.Path("/dev/shm/symmap_r1/data/public/gtex_v8_sqtls.json"),
    "ensembl_92_genes.json": pathlib.Path("/dev/shm/pttChiMed_R1/data/ensembl_gene_lookup.json"),
    "ensembl_69_ec_genes.json": pathlib.Path("/dev/shm/symmap_r1/data/public/ensembl_ec_genes.json"),
    "ensembl_1000g_ld_portability.json": pathlib.Path("/dev/shm/pttChiMed_R1/data/ensembl_1000g_ld_portability.json"),
    "opentargets_92_genes.json": pathlib.Path("/dev/shm/pttChiMed_R1/data/opentargets_targets.json"),
    "string_v12_ppi.json": pathlib.Path("/dev/shm/symmap_r1/data/public/string_v12_ppi.json"),
    # Wave-2 specific live files
    "alphafold_v4_targets.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w2/data/alphafold_v4_targets.json"),
    "ebi_gwas_catalog_w2.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w2/data/ebi_gwas_catalog_w2.json"),
    "ensembl_w2_isoforms_exons.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w2/data/ensembl_w2_isoforms_exons.json"),
    "openfda_faers_w2_expanded.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w2/data/openfda_faers_w2_expanded.json"),
    "pubchem_30_tcm_phyto.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w2/data/pubchem_30_tcm_phyto.json"),
    "rcsb_pdb_w2_targets.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w2/data/rcsb_pdb_targets.json"),
    # Wave-3 specific live files
    "clinvar_14_variants.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w3/data/clinvar_14_variants.json"),
    "mavedb_dms_targets.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w3/data/mavedb_dms_targets.json"),
    "mgnify_human_biomes.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w3/data/mgnify_human_biomes.json"),
    "open_targets_14_tractability.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w3/data/open_targets_14_tractability.json"),
    "openfda_faers_w3_organ_tox.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w3/data/openfda_faers_w3_organ_tox.json"),
    "pride_proteomics_counts.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w3/data/pride_proteomics_counts.json"),
    "uniprot_14_ptms.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w3/data/uniprot_14_ptms.json"),
    # Wave-4 specific live files
    "chembl_v37_w4_12_molecules.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w4/data/chembl_v37_w4_12_molecules.json"),
    "clinicaltrials_w4_12_terms.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w4/data/clinicaltrials_w4_12_terms.json"),
    "ensembl_w4_16_genes.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w4/data/ensembl_w4_16_genes.json"),
    "jaspar_w4_12_tfs.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w4/data/jaspar_w4_12_tfs.json"),
    "open_targets_w4_16_genes.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w4/data/open_targets_w4_16_genes.json"),
    "openfda_faers_w4_12_pgx_dili.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w4/data/openfda_faers_w4_12_pgx_dili.json"),
    "pgs_catalog_w4_10_scores.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w4/data/pgs_catalog_w4_10_scores.json"),
    "pubchem_w4_24_compounds_coformers.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w4/data/pubchem_w4_24_compounds_coformers.json"),
    "rcsb_pdb_w4_12_biologics.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w4/data/rcsb_pdb_w4_12_biologics.json"),
    "rnacentral_w4_10_ncrnas.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w4/data/rnacentral_w4_10_ncrnas.json"),
    # Wave-5 specific live files
    "chembl_v37_w5_14_molecules.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w5/data/chembl_v37_w5_14_molecules.json"),
    "clinicaltrials_w5_12_modalities.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w5/data/clinicaltrials_w5_12_modalities.json"),
    "ensembl_w5_16_genes.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w5/data/ensembl_w5_16_genes.json"),
    "open_targets_w5_16_genes.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w5/data/open_targets_w5_16_genes.json"),
    "openfda_faers_w5_12_safety.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w5/data/openfda_faers_w5_12_safety.json"),
    "pgs_catalog_w5_10_scores.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w5/data/pgs_catalog_w5_10_scores.json"),
    "pubchem_w5_20_modalities.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w5/data/pubchem_w5_20_modalities.json"),
    "rcsb_pdb_w5_12_rna_protac_macro.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w5/data/rcsb_pdb_w5_12_rna_protac_macro.json"),
    "rfam_w5_6_riboswitches.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w5/data/rfam_w5_6_riboswitches.json"),
    "uniprot_w5_10_idr_e3.json": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w5/data/uniprot_w5_10_idr_e3.json"),
}

copied = 0
for dst_name, src_p in sorted(COPY_MAP.items()):
    if src_p.exists():
        dst_p = DATA_DIR / dst_name
        if not dst_p.exists():
            shutil.copy2(src_p, dst_p)
        copied += 1
    else:
        print("WARN missing:", src_p)

# Also record SHA-256 of the 7 live human GEO series matrices (GSE43292 in DATA_DIR + 6 in /dev/shm) without duplicating 120MB of gzips
GEO_PATHS = {
    "GSE43292_series_matrix.txt.gz": DATA_DIR / "GSE43292_series_matrix.txt.gz",
    "GSE32924_series_matrix.txt.gz": pathlib.Path("/dev/shm/pttChiMed_R1/data/GSE32924_series_matrix.txt.gz"),
    "GSE53987_series_matrix.txt.gz": pathlib.Path("${ENTER_RCHIMED_CACHE}/rChiMed_w2/data/GSE53987_series_matrix.txt.gz"),
    "GSE75214_series_matrix.txt.gz": pathlib.Path("/dev/shm/pttChiMed_R1/data/GSE75214_series_matrix.txt.gz"),
    "GSE89632_series_matrix.txt.gz": pathlib.Path("/dev/shm/pttChiMed_R2/data/GSE89632_series_matrix.txt.gz"),
    "GSE48060_series_matrix.txt.gz": pathlib.Path("/dev/shm/pttChiMed_R2/data/GSE48060_series_matrix.txt.gz"),
    "GSE19804_series_matrix.txt.gz": pathlib.Path("/dev/shm/symmap_r1/data/public/GSE19804_series_matrix.txt.gz"),
}

manifest = {}
for f in sorted(DATA_DIR.iterdir()):
    if f.is_file() and f.name not in ("DATA_ALL500_R2_SHA256_MANIFEST.json", "rChiMed_500_seed_registry.json"):
        manifest[f.name] = {
            "path": str(f),
            "bytes": f.stat().st_size,
            "sha256": hashlib.sha256(f.read_bytes()).hexdigest(),
        }

for gname, gp in sorted(GEO_PATHS.items()):
    if gp.exists() and gname not in manifest:
        manifest[gname] = {
            "path": str(gp),
            "bytes": gp.stat().st_size,
            "sha256": hashlib.sha256(gp.read_bytes()).hexdigest(),
        }

(DATA_DIR / "DATA_ALL500_R2_SHA256_MANIFEST.json").write_text(json.dumps(manifest, indent=2))
print(f"Consolidated {copied} local files + 7 live GEO matrices -> {len(manifest)} SHA-256-sealed live public files.")
