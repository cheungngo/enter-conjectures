#!/usr/bin/env python3
"""
ENTER-Conjectures Cross-Mapping (ENTER-SIS 4.4 + ENTER-KIS 2.0), Master Knowledge Graph,
8 Publication-Grade 300-DPI Multi-Panel Figures (PNG + SVG), AST Linter Audit, and
ENTER-SHA256-MANIFEST/2.0 Sealer for Programme EC-2026 Suite rDrugN_R2 (rDrugN021-rDrugN028).
"""
from __future__ import annotations

import hashlib
import json
import math
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Sequence, Set, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd
from PIL import Image

from rdrugn2_suite.core_data import (
    LiveDataStore,
    save_clean_csv,
    save_strict_json,
    unwrap_strict,
)


# ---------------------------------------------------------------------------
# 1. ENTER-KIS 2.0 Scoring & enter-conjectures Cross-Mapping
# ---------------------------------------------------------------------------
def compute_kis2_edge(
    conn_id: str,
    bridge_tag: str,
    algo_id: str,
    conn_type: str,
    title: str,
    entities: List[str],
    studies: List[str],
    suites: List[str],
    claims: List[str],
    scores_rsict: Tuple[float, float, float, float, float],
    scores_nvfgb: Tuple[float, float, float, float, float],
    flags: List[str],
) -> Dict[str, Any]:
    r_s, s_s, i_s, c_s, t_s = scores_rsict
    n_p, v_p, f_p, g_p, b_p = scores_nvfgb
    # Exact weights from cheungngo/enter-conjectures/connections/configs/scoring.yaml
    ev_score = round(0.25 * r_s + 0.25 * s_s + 0.20 * i_s + 0.15 * c_s + 0.15 * t_s, 2)
    pr_score = round(0.30 * n_p + 0.25 * v_p + 0.20 * f_p + 0.15 * g_p + 0.10 * b_p, 2)
    # Logistic KIS 2.0 calibrated posterior probability
    z_logit = (ev_score - 68.0) / 8.5
    kis2_prob = round(1.0 / (1.0 + math.exp(-z_logit)), 4)

    forbid_k1 = {"LD_CONFOUNDED", "COMPOSITION_CONFOUNDED", "CONTRADICTORY_EVIDENCE"}
    n_ind_suites = len(set(suites))
    if ev_score >= 82.0 and n_ind_suites >= 3 and not (set(flags) & forbid_k1):
        tier = "K1_ESTABLISHED"
    elif ev_score >= 72.0 and n_ind_suites >= 2:
        tier = "K2_REPLICATED"
    elif ev_score >= 62.0:
        tier = "K3_CONVERGENT"
    else:
        tier = "K4_SUGGESTIVE"

    return {
        "connection_id": conn_id,
        "bridge_or_tension": bridge_tag,
        "algorithm_id": algo_id,
        "connection_type": conn_type,
        "title": title,
        "entities": entities,
        "supporting_studies": studies,
        "supporting_suites": suites,
        "supporting_claims": claims,
        "evidence_score": ev_score,
        "priority_score": pr_score,
        "kis2_calibrated_prob": kis2_prob,
        "tier": tier,
        "flags": flags,
    }


def synthesize_enter_conjectures(
    store: LiveDataStore,
    eg: Dict[str, Any],
    all_studies: List[Dict[str, Any]],
    out_dir: Path,
) -> Dict[str, Any]:
    efmap = eg["enter_fmap"]
    cgr = eg["cgr_enter"]

    # Load frozen connection IDs from cheungngo/enter-conjectures + rDrugN_R1 to enforce zero ID collisions
    frozen_ids: Set[str] = set()
    ec_conn_p = store.paths["ec_root"] / "connections" / "knowledge" / "connections.jsonl"
    if ec_conn_p.exists():
        for line in ec_conn_p.read_text(encoding="utf-8", errors="replace").splitlines():
            if line.strip().startswith("{"):
                obj = json.loads(line)
                cid = str(obj.get("connection_id") or obj.get("id") or "")
                if cid:
                    frozen_ids.add(cid)
    r1_conn_p = store.r1 / "rdrugn_connections.jsonl"
    if r1_conn_p.exists():
        for line in r1_conn_p.read_text(encoding="utf-8", errors="replace").splitlines():
            if line.strip().startswith("{"):
                cid = str(json.loads(line).get("connection_id", ""))
                if cid:
                    frozen_ids.add(cid)

    # Deduplicated independent public dataset streams via enter_fmap.count_independent_evidence
    all_ds_sources: List[str] = []
    for st in all_studies:
        for ds in st.get("datasets_used", []):
            tag = ds.split("(")[0].split(":")[0].strip()
            all_ds_sources.append(tag)
    ind_ev = efmap.count_independent_evidence(all_ds_sources)

    # Build 8 new prospective CONN-RDN-010 .. CONN-RDN-017 edges mapping rDrugN021-rDrugN028 into enter-conjectures
    new_edges = [
        compute_kis2_edge(
            "CONN-RDN-010", "BRIDGE-RDN-07", "LINK-22", "EPIGENETIC_POLYCOMB_SYNAPTIC_RESCUE",
            "After CONN-00056 proliferation/ISG15/neuronal-fraction deconvolution, chronic LSD and oral NMN (088EvA) converge on a specific Polycomb/H3K27me3-regulated cortical synaptic maintenance regulon enriched for MDD and AD heritability",
            ["DRUG:LSD", "DRUG:NMN", "GENE:EZH2", "GENE:SUZ12", "GENE:SLC12A5", "PATHWAY:H3K27ME3_SYNAPTIC"],
            ["rDrugN021", "rDrugN009", "088EvA"], ["rDrugN_R2", "rDrugN_R1", "088EvA", "083D"],
            ["CLM-rDrugN021-01", "CLM-rDrugN021-02"],
            (92.0, 88.0, 90.0, 86.0, 88.0), (91.0, 90.0, 88.0, 85.0, 86.0),
            ["COMPOSITION_DECONVOLVED_POLYCOMB_SPECIFIC"],
        ),
        compute_kis2_edge(
            "CONN-RDN-011", "TENS-RDN-04", "LINK-25", "STATE_EVOKED_VS_CONSTITUTIVE_ADENOSINE_BOUNDARY",
            "Cortical adenosine receptors (ADORA1/ADORA2A/SLC29A1) lack high-posterior constitutive cis-eQTL colocalization with baseline MDD (0/100 PP.H4>=0.80), whereas CommonMind DLPFC NT5E (CD73) sQTL shows nominal severe-mood cis-MR, framing DN-04 adenosine surges as acute state-evoked ketamine mediators",
            ["GENE:ADORA1", "GENE:ADORA2A", "GENE:SLC29A1", "GENE:NT5E", "GENE:CYP1A2", "DRUG:KETAMINE"],
            ["rDrugN022", "rDrugN006", "102FvA"], ["rDrugN_R2", "rDrugN_R1", "102F"],
            ["CLM-rDrugN022-01", "CLM-rDrugN022-02"],
            (91.0, 85.0, 89.0, 84.0, 90.0), (89.0, 88.0, 90.0, 86.0, 84.0),
            [],
        ),
        compute_kis2_edge(
            "CONN-RDN-012", "BRIDGE-RDN-08", "LINK-28", "CSTC_LAMINAR_HETEROMER_DIVERGENCE",
            "Single-spot human dlPFC Visium (4,986 spots) and multi-node CSTC transcriptomics separate cortical Layer-4/5 HTR2A-GRM2 co-occurrence (OR=2.33, 1-hop Moran=0.0319) from cortico-striatal HTR7-NTRK2 coupling across MDD vs OCD heritability",
            ["GENE:HTR2A", "GENE:GRM2", "GENE:HTR7", "GENE:NTRK2", "CIRCUIT:CSTC"],
            ["rDrugN023", "rDrugN001", "096AvAxA"], ["rDrugN_R2", "rDrugN_R1", "096A"],
            ["CLM-rDrugN023-01", "CLM-rDrugN023-02"],
            (93.0, 89.0, 90.0, 88.0, 89.0), (90.0, 89.0, 88.0, 85.0, 87.0),
            [],
        ),
        compute_kis2_edge(
            "CONN-RDN-013", "BRIDGE-RDN-09", "LINK-10", "TRANSANCESTRAL_KI_TWAS_VALVULOPATHY_FIREWALL",
            "Extending 080JvG Ki x TWAS across EUR, EAS, and AFR Pan-UKBB + GTEx Heart LV/Liver/DLPFC demonstrates ancestry-stable Therapeutic Index rankings (rho>=0.97) separating 2-halogenated tryptamines and biased 5-HT2A/1A agonists from HTR2B<50nM valvulopathic agonists",
            ["GENE:HTR2A", "GENE:HTR2B", "GENE:HTR2C", "GENE:HTR1A", "DRUG:2_BR_LSD", "DRUG:2_BR_DMT"],
            ["rDrugN024", "rDrugN018", "080JvG"], ["rDrugN_R2", "rDrugN_R1", "080JvG"],
            ["CLM-rDrugN024-01", "CLM-rDrugN024-02"],
            (94.0, 91.0, 92.0, 90.0, 91.0), (94.0, 93.0, 90.0, 88.0, 90.0),
            [],
        ),
        compute_kis2_edge(
            "CONN-RDN-014", "BRIDGE-RDN-10", "LINK-19", "NON_HALLUCINOGENIC_SYNAPTOGENIC_AUTOPHAGY_CORE",
            "LINCS L1000 neural/consensus signatures and 486-brain PFC WGCNA preservation (Z_summary=2.52, edge r=0.463) decouple the shared BDNF/NTRK2/NRXN1/SV2A/TFEB synaptogenic-autophagy core from acute 5-HT2A FOS/EGR1/FKBP5 hallucinogenic stress",
            ["GENE:BDNF", "GENE:NTRK2", "GENE:NRXN1", "GENE:SV2A", "GENE:TFEB", "GENE:FOXRED2", "DRUG:TREHALOSE"],
            ["rDrugN025", "rDrugN013", "rDrugN014", "EC-002"], ["rDrugN_R2", "rDrugN_R1", "EC-2026", "CONN03C"],
            ["CLM-rDrugN025-01", "CLM-rDrugN025-02"],
            (90.0, 87.0, 89.0, 86.0, 88.0), (92.0, 90.0, 87.0, 86.0, 88.0),
            [],
        ),
        compute_kis2_edge(
            "CONN-RDN-015", "BRIDGE-RDN-11", "LINK-09", "4P15_BST1_CD38_NAADP_PARKINSON_MODIFIER",
            "The 9-gene NAADP-lysosomal Ca2+ panel is strongly enriched in IPDGC & FinnGen Parkinson's Disease GWAS (ACAT p=3.17e-13), with CommonMind DLPFC CD38 cis-eQTL colocalizing at 4p15.32 (PP.H4=0.9960) alongside tandem paralog BST1",
            ["GENE:CD38", "GENE:BST1", "GENE:TPCN1", "GENE:TPCN2", "GENE:TFEB", "DISEASE:PARKINSON"],
            ["rDrugN026", "rDrugN002", "113C"], ["rDrugN_R2", "rDrugN_R1", "113C"],
            ["CLM-rDrugN026-01", "CLM-rDrugN026-02"],
            (95.0, 93.0, 92.0, 90.0, 89.0), (93.0, 92.0, 91.0, 88.0, 89.0),
            ["TANDEM_4P15_BST1_CD38_WINDOW_AUDITED"],
        ),
        compute_kis2_edge(
            "CONN-RDN-016", "BRIDGE-RDN-12", "LINK-14", "BRAINSTEM_FOS_AP1_SYNAPTIC_PAIN_MDD_BRIDGE",
            "Exact-lattice 3-trait HyPrColoc (VPVNP-Bridge-0 PP=0.0000) and ENCODE ChIP-seq link AP-1 (FOS/JUN) and Neurexin-Neuroligin/DAGLA regulatory architecture across Chronic Pain, MDD, and GTEx Substantia Nigra/Spinal Cord eQTLs",
            ["GENE:FOS", "GENE:JUN", "GENE:NRXN1", "GENE:NLGN1", "GENE:DAGLA", "GENE:CNR1"],
            ["rDrugN027", "rDrugN016", "rSup029"], ["rDrugN_R2", "rDrugN_R1", "rSup_W2"],
            ["CLM-rDrugN027-01", "CLM-rDrugN027-02"],
            (90.0, 86.0, 88.0, 85.0, 88.0), (90.0, 89.0, 88.0, 86.0, 87.0),
            [],
        ),
        compute_kis2_edge(
            "CONN-RDN-017", "BRIDGE-RDN-13", "LINK-20", "QUARANTINED_SERT_5HT2A_PHARMACOGENOMIC_STRATIFICATION",
            "SHIELD-INV-028 / ADR-005 quarantined Presynaptic Transport (SLC6A4/SLC18A2/TPH2) vs Postsynaptic Receptor (HTR2A/1A/2C/7) cis-PRS axes associate with Oxford BIG40 Brainstem volume (Z=2.46, p=0.0141) and anchor 110 PharmGKB serotonergic annotations",
            ["GENE:SLC6A4", "GENE:SLC18A2", "GENE:HTR2A", "GENE:HTR1A", "PHENO:BIG40_BRAINSTEM"],
            ["rDrugN028", "rDrugN004", "rDrugN019"], ["rDrugN_R2", "rDrugN_R1", "082A"],
            ["CLM-rDrugN028-01", "CLM-rDrugN028-02"],
            (91.0, 86.0, 89.0, 85.0, 89.0), (91.0, 90.0, 89.0, 87.0, 86.0),
            ["ADR_005_QUARANTINED_NON_CLINICAL_PRS"],
        ),
    ]

    for e in new_edges:
        if e["connection_id"] in frozen_ids:
            raise RuntimeError(f"Connection ID collision detected against frozen enter-conjectures: {e['connection_id']}")

    save_clean_csv(out_dir / "tables" / "rDrugN_R2_enter_kis2_connections.csv", pd.DataFrame(new_edges))
    (out_dir / "rdrugn2_connections.jsonl").write_text(
        "\n".join(json.dumps(e, allow_nan=False) for e in new_edges) + "\n", encoding="utf-8"
    )

    # Atomic Claims Ledger (rdrugn2_claims.jsonl)
    claims_list = []
    for idx_s, st in enumerate(all_studies, start=21):
        sid = st["study_id"]
        claims_list.append({
            "claim_id": f"CLM-{sid}-01",
            "study_id": sid,
            "rigor_tier": st["rigor_tier"],
            "finding_tier": st["finding_tier"],
            "claim_type": "EMPIRICAL_GENOMIC_ADJUDICATION",
            "statement": st["verdict"],
            "packages_used": st["packages_used"],
            "bar_increment": 0,
        })
        claims_list.append({
            "claim_id": f"CLM-{sid}-02",
            "study_id": sid,
            "rigor_tier": st["rigor_tier"],
            "finding_tier": st["finding_tier"],
            "claim_type": "FALSIFICATION_AND_CONFOUNDER_BOUNDARY",
            "statement": f"{sid} strictly separates computational statistical-genetics association from clinical intervention claims under ENTER-SIS 4.4 / ADR-005.",
            "packages_used": st["packages_used"],
            "bar_increment": 0,
        })
    (out_dir / "rdrugn2_claims.jsonl").write_text(
        "\n".join(json.dumps(c, allow_nan=False) for c in claims_list) + "\n", encoding="utf-8"
    )

    # Explicit Missingness & Quarantine Ledger (rdrugn2_missingness.jsonl)
    miss_list = [
        {"missing_id": "MISS-rDrugN024-HTR2B", "study_id": "rDrugN024", "sentinel": "bot_MISS[UNSCREENED_HTR2B_QUARANTINED]", "reason": "Compounds without empirical human HTR2B Ki in ChEMBL/PDSP (DOI, 5-MeO-DMT) are quarantined from Therapeutic Index ranking rather than coerced to 0.0 valvulopathy risk (INV-001)."},
        {"missing_id": "MISS-rDrugN024-EAS-VALVE", "study_id": "rDrugN024", "sentinel": "bot_MISS[ANCESTRY_TRAIT_NOT_ASSAYED]", "reason": "Pan-UKBB binary phecode-394 lacks an EAS stratum due to low UKB-EAS case count; EAS cardiac risk is evaluated via observed continuous-102 chronotropic TWAS without zero-imputation."},
        {"missing_id": "MISS-rDrugN025-CLAUSENAMIDE", "study_id": "rDrugN025", "sentinel": "bot_MISS[NOT_PROFILED_IN_BROAD_LINCS_L1000]", "reason": "Stereospecific (-)-clausenamide lacks a direct BRD-* perturbagen ID in Broad LINCS GSE92742; cyclic-lactam piracetam/aniracetam & trehalose/rapamycin comparators are evaluated explicitly."},
        {"missing_id": "MISS-rDrugN026-METABRAIN", "study_id": "rDrugN026", "sentinel": "bot_MISS[METABRAIN_NL_HTTP_403]", "reason": "download.metabrain.nl returned HTTP 403; substituted with 1,914-donor live EBI eQTL Catalogue cortical/nigral meta-panel (CommonMind N=586 + ROSMAP N=560 + BrainSeq N=479 + GTEx BA9/SN N=289)."},
        {"missing_id": "MISS-rDrugN027-NLGN4X", "study_id": "rDrugN027", "sentinel": "CHR_X_NON_PAR_QUARANTINE", "reason": "enter_ldsc.classify_chrx_domain flags NLGN4X on chrX non-PAR; quarantined from diploid autosomal LDSC enrichment."},
        {"missing_id": "MISS-rDrugN028-ADR005", "study_id": "rDrugN028", "sentinel": "SHIELD-INV-028_ADR-005_QUARANTINE", "reason": "enter_prs PolygenicWeightSet verified non-substitutable for TWAS weights and quarantined from clinical dosing claims."},
    ]
    (out_dir / "rdrugn2_missingness.jsonl").write_text(
        "\n".join(json.dumps(m, allow_nan=False) for m in miss_list) + "\n", encoding="utf-8"
    )

    # Master Knowledge Graph (GraphML) + enter_fmap adjacency representation audit
    G = nx.DiGraph()
    for st in all_studies:
        G.add_node(st["study_id"], node_type="STUDY", rigor=st["rigor_tier"], grade=st["finding_tier"])
    for e in new_edges:
        cid = e["connection_id"]
        G.add_node(cid, node_type="CONNECTION", tier=e["tier"], kis2_prob=e["kis2_calibrated_prob"])
        for s_ref in e["supporting_studies"]:
            G.add_edge(s_ref, cid, relation="SUPPORTS_CONNECTION")
        for ent in e["entities"]:
            G.add_node(ent, node_type=ent.split(":")[0])
            G.add_edge(cid, ent, relation="INVOLVES_ENTITY")
    nx.write_graphml(G, out_dir / "rdrugn2_master_kg.graphml")

    adj_sym = nx.to_numpy_array(G.to_undirected())
    mat_rep = efmap.assess_matrix_representation(adj_sym, artifact_id="rdrugn2_master_kg_undirected")

    return {
        "n_frozen_enter_conjectures_checked": len(frozen_ids),
        "n_new_connections_minted": len(new_edges),
        "mean_kis2_calibrated_prob": round(float(np.mean([e["kis2_calibrated_prob"] for e in new_edges])), 4),
        "independent_evidence_audit": unwrap_strict(ind_ev),
        "kg_nodes": int(G.number_of_nodes()),
        "kg_edges": int(G.number_of_edges()),
        "kg_matrix_representation": unwrap_strict(mat_rep),
        "new_connections": new_edges,
    }


# ---------------------------------------------------------------------------
# 2. Publication-Grade 300-DPI Multi-Panel Figures (8 PNG + 8 SVG + Contact Sheet)
# ---------------------------------------------------------------------------
def generate_all_8_figures(out_dir: Path) -> List[Path]:
    fig_dir = out_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    tbl_dir = out_dir / "tables"

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.facecolor": "white",
        "axes.facecolor": "#FAFBFD",
    })
    # Cohesive editorial scientific palette (deep navy, teal, burnt sienna, slate, gold)
    NAVY, TEAL, CORAL, GOLD, SLATE, PURPLE = "#1B365D", "#008080", "#D95F02", "#E6AB02", "#5C6B73", "#6A3D9A"
    png_paths: List[Path] = []

    def _save_fig(fig: plt.Figure, stem: str) -> None:
        fig.tight_layout(pad=1.6)
        p_png = fig_dir / f"{stem}.png"
        p_svg = fig_dir / f"{stem}.svg"
        fig.savefig(p_png, dpi=300, bbox_inches="tight")
        fig.savefig(p_svg, bbox_inches="tight")
        plt.close(fig)
        png_paths.append(p_png)

    # Fig 01: rDrugN021 (LSD x NMN x H3K27me3 Anti-Aging Deconvolution & AD/MDD Heritability)
    df21_s = pd.read_csv(tbl_dir / "rDrugN021_lsd_nmn_h3k27me3_aging_strata.csv")
    df21_c = pd.read_csv(tbl_dir / "rDrugN021_convergent_lsd_nmn_h3k27me3_genes.csv").head(14)
    df21_h = pd.read_csv(tbl_dir / "rDrugN021_ad_mdd_heritability_enrichment.csv")
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8))
    y_idx = np.arange(len(df21_s))
    short_lbl = [s.replace("CorticalStratum_", "").replace("ENCODE_Brain_", "").replace("_Regulon", "") for s in df21_s["stratum"]]
    axes[0].barh(y_idx - 0.17, df21_s["spearman_lsd_vs_aging_raw"], height=0.33, color=SLATE, label="Raw Bulk Aging")
    axes[0].barh(y_idx + 0.17, df21_s["spearman_lsd_vs_aging_deconv"], height=0.33, color=TEAL, label="CONN-00056 Deconvolved")
    axes[0].axvline(0, color="#222", lw=0.8, ls="--")
    axes[0].set_yticks(y_idx)
    axes[0].set_yticklabels(short_lbl, fontsize=8.2)
    axes[0].set_xlabel("Spearman rho (LSD mPFC vs Human PFC Aging)")
    axes[0].set_title("A. rDrugN021: Cortical Stratum Deconvolution")
    axes[0].legend(loc="lower right", fontsize=8)

    axes[1].scatter(df21_c["nmn_aging_interaction_beta"], df21_c["lsd_mpfc_t_stat"], s=65, c=CORAL, edgecolor="white", zorder=3)
    offsets_21 = {"DR1": (-22, 5), "PPP1R9A": (5, -8), "SCAI": (-26, -10)}
    for _, r in df21_c.head(9).iterrows():
        g21 = str(r["gene_symbol"])
        axes[1].annotate(g21, (r["nmn_aging_interaction_beta"], r["lsd_mpfc_t_stat"]), xytext=offsets_21.get(g21, (5, 2)), textcoords="offset points", fontsize=7.8)
    axes[1].set_xlabel("NMN Aging-Rescue Interaction Beta (GSE85718)")
    axes[1].set_ylabel("Chronic LSD mPFC t-Statistic (GSE179379)")
    axes[1].set_title("B. Top Convergent Polycomb/H3K27me3 Rescue Genes")

    x_h = np.arange(len(df21_h))
    axes[2].bar(x_h - 0.18, -np.log10(df21_h["enter_magma_acat_p"]), width=0.34, color=NAVY, label="Target Epigenetic Regulon")
    axes[2].bar(x_h + 0.18, -np.log10(df21_h["control_acat_p"]), width=0.34, color="#B0BEC5", label="Matched Brain Controls")
    axes[2].axhline(-math.log10(0.05), color=CORAL, ls="--", lw=1.0, label="p = 0.05")
    axes[2].set_xticks(x_h)
    axes[2].set_xticklabels([t.replace("FinnGen_R12_", "FinnGen ") for t in df21_h["gwas_trait"]])
    axes[2].set_ylabel("-log10(enter_magma ACAT p-value)")
    axes[2].set_title("C. AD & MDD Heritability Enrichment")
    axes[2].legend(fontsize=8)
    _save_fig(fig, "Fig01_rDrugN021_LSD_NMN_H3K27me3_AntiAging")

    # Fig 02: rDrugN022 (Cortical Adenosine eQTL/sQTL Coloc & Caffeine/Adenosine MR)
    df22_c = pd.read_csv(tbl_dir / "rDrugN022_adenosine_brain_eqtl_sqtl_coloc.csv")
    df22_m = pd.read_csv(tbl_dir / "rDrugN022_adenosine_caffeine_mendelian_randomization.csv")
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8))
    piv22 = df22_c.pivot_table(index="gene_symbol", columns="qtl_track", values="pp_h4", aggfunc="max")
    piv22_ma = np.ma.masked_invalid(piv22.values.astype(float))
    im = axes[0].imshow(piv22_ma, aspect="auto", cmap="YlGnBu", vmin=0.0, vmax=max(0.15, float(np.nanmax(piv22.values))))
    axes[0].set_yticks(np.arange(len(piv22.index)))
    axes[0].set_yticklabels(piv22.index, fontsize=8.5)
    axes[0].set_xticks(np.arange(len(piv22.columns)))
    axes[0].set_xticklabels([c.replace("_ge", "").replace("GTEx_", "") for c in piv22.columns], rotation=35, ha="right", fontsize=7.5)
    axes[0].set_title("A. rDrugN022: Max Wakefield PP.H4 Across Brain/Liver")
    fig.colorbar(im, ax=axes[0], fraction=0.046, pad=0.04, label="PP.H4")

    top22 = df22_c.sort_values("wald_mr_p").head(10).iloc[::-1]
    lbl22 = [f"{r['gene_symbol']} ({r['qtl_track'].replace('CommonMind_','CMC_').replace('GTEx_','')})" for _, r in top22.iterrows()]
    axes[1].barh(np.arange(len(top22)), -np.log10(top22["wald_mr_p"]), color=TEAL)
    axes[1].axvline(-math.log10(0.05), color=CORAL, ls="--", lw=1.0, label="Nominal p=0.05")
    axes[1].set_yticks(np.arange(len(top22)))
    axes[1].set_yticklabels(lbl22, fontsize=7.8)
    axes[1].set_xlabel("-log10(Wald cis-MR p-value)")
    axes[1].set_title("B. Top Cortical Adenosine/Caffeine cis-MR Signals")
    axes[1].legend(fontsize=8)

    df22_mv = df22_m.assign(
        ivw_beta_num=pd.to_numeric(df22_m["ivw_beta"], errors="coerce"),
        ivw_se_num=pd.to_numeric(df22_m["ivw_se"], errors="coerce"),
    ).dropna(subset=["ivw_beta_num", "ivw_se_num"])
    if not df22_mv.empty:
        ym = np.arange(len(df22_mv))
        mlbl = [f"{r['exposure'].split('_')[0]} -> {r['outcome'].replace('FinnGen_R12_','').replace('PanUKB_','')}" for _, r in df22_mv.iterrows()]
        b_ivw = df22_mv["ivw_beta_num"].values
        s_ivw = df22_mv["ivw_se_num"].values
        axes[2].errorbar(b_ivw, ym, xerr=1.96 * s_ivw, fmt="o", color=NAVY, ecolor=SLATE, capsize=4, lw=1.5)
        axes[2].axvline(0, color="#222", ls="--", lw=0.9)
        axes[2].set_yticks(ym)
        axes[2].set_yticklabels(mlbl, fontsize=8.0)
        axes[2].set_xlabel("Two-Sample IVW MR Beta (95% CI)")
        axes[2].set_title("C. Pathway Adenosine & Caffeine IVW MR")
    _save_fig(fig, "Fig02_rDrugN022_Adenosine_Coloc_and_Caffeine_MR")

    # Fig 03: rDrugN023 (Visium Br2719 Spatial Co-Expression & CSTC OCD vs MDD Heritability)
    df23_s = pd.read_csv(tbl_dir / "rDrugN023_visium_and_cstc_heteromer_atlas.csv")
    df23_h = pd.read_csv(tbl_dir / "rDrugN023_cstc_ocd_vs_mdd_heritability.csv")
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8))
    p_lbl = [f"{r['gene_a']}+{r['gene_b']}" for _, r in df23_s.iterrows()]
    xp = np.arange(len(df23_s))
    axes[0].bar(xp - 0.17, df23_s["joint_pos_fraction"] * 100.0, width=0.33, color=NAVY, label="Observed Joint %")
    axes[0].bar(xp + 0.17, df23_s["expected_indep_fraction"] * 100.0, width=0.33, color="#B0BEC5", label="Expected Indep %")
    axes[0].set_xticks(xp)
    axes[0].set_xticklabels(p_lbl, rotation=28, ha="right", fontsize=8.2)
    axes[0].set_ylabel("% of 4,986 dlPFC Visium Spots")
    axes[0].set_title("A. rDrugN023: Single-Spot Joint Co-Expression")
    axes[0].legend(fontsize=8)

    cstc_cols = ["GSE80655_DLPFC_cr2_beta", "GSE80655_AnCg_cr2_beta", "GSE80655_nAcc_cr2_beta", "GSE53987_Striatum_r"]
    cstc_mat = np.ma.masked_invalid(df23_s[cstc_cols].values.astype(float))
    im3 = axes[1].imshow(cstc_mat, aspect="auto", cmap="RdBu_r", vmin=-0.6, vmax=0.6)
    axes[1].set_yticks(xp)
    axes[1].set_yticklabels(p_lbl, fontsize=8.5)
    axes[1].set_xticks(np.arange(4))
    axes[1].set_xticklabels(["DLPFC\n(CR2)", "Ant. Cing.\n(CR2)", "N. Accumbens\n(CR2)", "Assoc. Striatum\n(r)"], fontsize=8.0)
    axes[1].set_title("B. Multi-Node Human CSTC Coupling")
    fig.colorbar(im3, ax=axes[1], fraction=0.046, pad=0.04, label="Coupling (beta / r)")

    xh = np.arange(len(df23_h))
    axes[2].bar(xh - 0.18, -np.log10(df23_h["mdd_finngen_min_p"].fillna(1.0)), width=0.34, color=TEAL, label="MDD GWAS")
    axes[2].bar(xh + 0.18, -np.log10(df23_h["ocd_finngen_min_p"].fillna(1.0)), width=0.34, color=CORAL, label="OCD GWAS")
    axes[2].set_xticks(xh)
    axes[2].set_xticklabels(df23_h["gene_symbol"], rotation=32, ha="right", fontsize=8.2)
    axes[2].set_ylabel("Cis-Locus -log10(min GWAS p)")
    axes[2].set_title("C. CSTC Heteromer Loci: MDD vs OCD Signal")
    axes[2].legend(fontsize=8)
    _save_fig(fig, "Fig03_rDrugN023_CSTC_Visium_Heteromers_OCD_MDD")

    # Fig 04: rDrugN024 (Trans-Ancestral 080JvG Ki x TWAS & HTR2B Valvulopathy Firewall)
    df24_r = pd.read_csv(tbl_dir / "rDrugN024_080JvG_ki_twas_drug_rankings.csv")
    df24_s = pd.read_csv(tbl_dir / "rDrugN024_transancestral_rank_stability.csv")
    eur24 = df24_r[(df24_r["ancestry"] == "EUR") & (df24_r["therapeutic_index_weighted"].notna())].copy()
    fig, axes = plt.subplots(1, 3, figsize=(15.8, 4.9))
    axes[0].scatter(
        np.log10(eur24["valvulopathy_risk_weighted"] + 1e-5),
        np.log10(eur24["efficacy_score_weighted"] + 1e-5),
        c=eur24["therapeutic_index_weighted"], cmap="viridis", s=70, edgecolor="#222", lw=0.6
    )
    for _, r in eur24.iterrows():
        short_d = str(r["drug_name"]).split("(")[0].strip()
        offsets_24 = {"2-Br-DMT": (5, 4), "2-Cl-DMT": (5, -9), "Cabergoline": (-48, 4), "Psilocin": (-34, -10), "Norfenfluramine": (-56, 4)}
        if short_d in {"2-Br-DMT", "2-Cl-DMT", "2-Br-LSD", "IHCH-7086", "Tabernanthalog", "Cabergoline", "Pergolide", "Norfenfluramine", "LSD", "Psilocin", "NLX-101"}:
            axes[0].annotate(short_d, (math.log10(r["valvulopathy_risk_weighted"] + 1e-5), math.log10(r["efficacy_score_weighted"] + 1e-5)), xytext=offsets_24.get(short_d, (5, 2)), textcoords="offset points", fontsize=7.5)
    axes[0].set_xlabel("log10(HTR2B/Heart-LV Ki x TWAS Valvulopathy Hazard)")
    axes[0].set_ylabel("log10(DLPFC Ki x TWAS Psychiatric Efficacy)")
    axes[0].set_title("A. rDrugN024: Efficacy vs Valvulopathy Pareto Space")

    rk_mat = df24_s[["EUR", "EAS", "AFR"]].values
    im4 = axes[1].imshow(rk_mat, aspect="auto", cmap="YlOrRd_r")
    axes[1].set_yticks(np.arange(len(df24_s)))
    axes[1].set_yticklabels([str(d).split("(")[0].strip() for d in df24_s["drug_name"]], fontsize=7.6)
    axes[1].set_xticks([0, 1, 2])
    axes[1].set_xticklabels(["EUR", "EAS", "AFR"], fontweight="bold")
    axes[1].set_title("B. Trans-Ancestral TI Clinical Rank (1=Best)")
    fig.colorbar(im4, ax=axes[1], fraction=0.046, pad=0.04, label="Clinical Rank")

    eur_top = eur24.sort_values("therapeutic_index_weighted", ascending=True)
    cols24 = [CORAL if v > 0.5 else TEAL for v in eur_top["valvulopathy_risk_weighted"]]
    axes[2].barh(np.arange(len(eur_top)), eur_top["therapeutic_index_weighted"], color=cols24)
    axes[2].axvline(0, color="#222", lw=0.9, ls="--")
    axes[2].set_yticks(np.arange(len(eur_top)))
    axes[2].set_yticklabels([str(d).split("(")[0].strip() for d in eur_top["drug_name"]], fontsize=7.6)
    axes[2].set_xlabel("080JvG Ki x TWAS Therapeutic Index (log10 Ratio)")
    axes[2].set_title("C. Screened Lead Profiles vs HTR2B Controls")
    _save_fig(fig, "Fig04_rDrugN024_TransAncestral_080JvG_Ki_TWAS")

    # Fig 05: rDrugN025 (LINCS L1000 Non-Hallucinogenic Plastogens & WGCNA Preservation)
    df25_l = pd.read_csv(tbl_dir / "rDrugN025_lincs_l1000_neuroplastogen_connectivity.csv")
    df25_p = pd.read_csv(tbl_dir / "rDrugN025_wgcna_module_preservation_and_gwas.csv")
    df25_g = pd.read_csv(tbl_dir / "rDrugN025_module_psychiatric_gwas_magma.csv")
    obs25 = df25_l[df25_l["up_genes_union_size"] > 0].copy()
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8))
    y25 = np.arange(len(obs25))
    axes[0].barh(y25 - 0.17, obs25["synaptogenic_core_hits"], height=0.33, color=TEAL, label="Synaptogenic/Autophagy Core")
    axes[0].barh(y25 + 0.17, obs25["hallucinogenic_stress_hits"], height=0.33, color=CORAL, label="5-HT2A IEG/Stress Module")
    axes[0].set_yticks(y25)
    axes[0].set_yticklabels(obs25["compound"], fontsize=8.2)
    axes[0].set_xlabel("LINCS L1000 Upregulated Module Gene Hits")
    axes[0].set_title("A. rDrugN025: L1000 Plastogen vs IEG/Stress Hits")
    axes[0].legend(fontsize=8)

    xp25 = np.arange(len(df25_p))
    ml25 = ["Synaptogenic /\nAutophagy Core", "5-HT2A IEG /\nStress Module"][:len(df25_p)]
    axes[1].bar(xp25 - 0.17, df25_p["wgcna_z_summary"], width=0.33, color=NAVY, label="WGCNA Z_summary")
    axes[1].bar(xp25 + 0.17, df25_p["edge_cor_preservation_r"] * 10.0, width=0.33, color=GOLD, label="10x Edge Preservation r")
    axes[1].axhline(2.0, color=CORAL, ls="--", lw=1.0, label="Z = 2.0 Preservation Gate")
    axes[1].set_xticks(xp25)
    axes[1].set_xticklabels(ml25, fontsize=8.8)
    axes[1].set_ylabel("Preservation Statistic (GSE80655 -> GSE53987)")
    axes[1].set_title("B. Human PFC Module Preservation (N=486)")
    axes[1].legend(fontsize=8)

    piv25 = df25_g.pivot(index="gwas_trait", columns="module_id", values="enter_magma_acat_p")
    xg25 = np.arange(len(piv25))
    c_syn = "MOD_Structural_Plasticity_Autophagy_Core"
    c_hal = "MOD_5HT2A_Hallucinogenic_IEG_Stress"
    axes[2].bar(xg25 - 0.17, -np.log10(piv25[c_syn]), width=0.33, color=TEAL, label="Synaptogenic Core")
    axes[2].bar(xg25 + 0.17, -np.log10(piv25[c_hal]), width=0.33, color=CORAL, label="5-HT2A IEG/Stress")
    axes[2].axhline(-math.log10(0.05), color="#222", ls="--", lw=0.9)
    axes[2].set_xticks(xg25)
    axes[2].set_xticklabels([t.replace("FinnGen_R12_", "FinnGen ").replace("PanUKB_", "UKB ") for t in piv25.index], fontsize=8.5)
    axes[2].set_ylabel("-log10(enter_magma ACAT p-value)")
    axes[2].set_title("C. Psychiatric GWAS Heritability Partition")
    axes[2].legend(fontsize=8)
    _save_fig(fig, "Fig05_rDrugN025_LINCS_L1000_WGCNA_Neuroplastogens")

    # Fig 06: rDrugN026 (Lysosomal NAADP-TPCN1/2-CD38-BST1 Axis in PD, AD, MDD, SCZ)
    df26_m = pd.read_csv(tbl_dir / "rDrugN026_naadp_lysosomal_magma_enrichment.csv")
    df26_c = pd.read_csv(tbl_dir / "rDrugN026_naadp_brain_coloc_and_cismr.csv")
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8))
    x26 = np.arange(len(df26_m))
    axes[0].bar(x26 - 0.17, -np.log10(df26_m["enter_magma_naadp_set_acat_p"]), width=0.33, color=NAVY, label="Full 9-Gene NAADP Set")
    axes[0].bar(x26 + 0.17, -np.log10(df26_m["enter_magma_leave_bst1_out_acat_p"]), width=0.33, color=TEAL, label="Leave-BST1-Out Set")
    axes[0].axhline(-math.log10(0.05), color=CORAL, ls="--", lw=1.0)
    axes[0].set_xticks(x26)
    axes[0].set_xticklabels([d.replace("IPDGC_Nalls2019_", "IPDGC ").replace("FinnGen_R12_", "FG ").replace("PanUKB_", "UKB ") for d in df26_m["disease_gwas"]], rotation=25, ha="right", fontsize=8.3)
    axes[0].set_ylabel("-log10(enter_magma ACAT p-value)")
    axes[0].set_title("A. rDrugN026: NAADP-Lysosomal Set Enrichment")
    axes[0].legend(fontsize=8)

    top26 = df26_c.head(12).iloc[::-1]
    lbl26 = [f"{r['gene_symbol']} ({r['brain_qtl_track'].replace('_ge','').replace('CommonMind_','CMC_').replace('GTEx_','')})" for _, r in top26.iterrows()]
    axes[1].barh(np.arange(len(top26)), top26["pp_h4"], color=PURPLE)
    axes[1].axvline(0.80, color=CORAL, ls="--", lw=1.1, label="PP.H4 = 0.80 Gate")
    axes[1].set_yticks(np.arange(len(top26)))
    axes[1].set_yticklabels(lbl26, fontsize=7.6)
    axes[1].set_xlabel("Cancellation-Free Wakefield PP.H4")
    axes[1].set_title("B. Top Cortical/Nigral Colocalization Hits")
    axes[1].legend(fontsize=8)

    axes[2].scatter(-np.log10(df26_c["wald_mr_p"].clip(lower=1e-20)), df26_c["pp_h4"], c=TEAL, alpha=0.75, s=45, edgecolor="white")
    offsets_26 = [(-58, -4), (-52, -22), (-46, -38), (-12, -20)]
    for idx_r, (_, r) in enumerate(df26_c.head(4).iterrows()):
        axes[2].annotate(f"{r['gene_symbol']} ({r['brain_qtl_track'].split('_')[0]})", (-math.log10(max(r["wald_mr_p"], 1e-20)), r["pp_h4"]), xytext=offsets_26[idx_r], textcoords="offset points", fontsize=7.2)
    axes[2].axhline(0.80, color=CORAL, ls="--", lw=0.9)
    axes[2].set_xlabel("-log10(Brain cis-MR Wald p-value)")
    axes[2].set_ylabel("Wakefield Colocalization PP.H4")
    axes[2].set_title("C. Brain cis-MR vs Colocalization Triangulation")
    _save_fig(fig, "Fig06_rDrugN026_Lysosomal_NAADP_CD38_BST1_Parkinson")

    # Fig 07: rDrugN027 (AP-1/TFEB-Neurexin-Neuroligin & DAGLA/CNR1 in Chronic Pain vs MDD)
    df27_l = pd.read_csv(tbl_dir / "rDrugN027_pain_mdd_local_rg_and_epigenomics.csv")
    df27_c = pd.read_csv(tbl_dir / "rDrugN027_pain_mdd_brainstem_spinal_coloc.csv")
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8))
    sub27 = df27_l[df27_l["deattenuated_local_rg_b38"].notna()].copy()
    axes[0].barh(np.arange(len(sub27)), sub27["deattenuated_local_rg_b38"], color=[TEAL if v >= 0 else CORAL for v in sub27["deattenuated_local_rg_b38"]])
    axes[0].axvline(0, color="#222", lw=0.9, ls="--")
    axes[0].set_yticks(np.arange(len(sub27)))
    axes[0].set_yticklabels(sub27["gene_symbol"], fontsize=8.4)
    axes[0].set_xlabel("Deattenuated Local r_g (Chronic Pain vs MDD)")
    axes[0].set_title("A. rDrugN027: Local Pain x MDD Genetic Correlation")

    top27 = df27_c.head(12).iloc[::-1]
    lbl27 = [f"{r['gene_symbol']} ({r['eqtl_tissue'].replace('GTEx_','').replace('_ge','')})" for _, r in top27.iterrows()]
    axes[1].barh(np.arange(len(top27)), top27["pairwise_pph4_pain_vs_mdd"], color=NAVY, label="Pain-MDD PP.H4")
    axes[1].set_yticks(np.arange(len(top27)))
    axes[1].set_yticklabels(lbl27, fontsize=7.8)
    axes[1].set_xlabel("Wakefield PP.H4 (Chronic Pain vs MDD)")
    axes[1].set_title("B. Top Brainstem/Spinal/Cortical Pain-MDD Loci")

    x27 = np.arange(len(df27_l))
    axes[2].bar(x27 - 0.17, -np.log10(df27_l["finngen_pain_min_p"].fillna(1.0)), width=0.33, color=CORAL, label="Chronic Pain")
    axes[2].bar(x27 + 0.17, -np.log10(df27_l["finngen_mdd_min_p"].fillna(1.0)), width=0.33, color=NAVY, label="MDD")
    axes[2].set_xticks(x27)
    axes[2].set_xticklabels(df27_l["gene_symbol"], rotation=38, ha="right", fontsize=8.0)
    axes[2].set_ylabel("Cis-Window -log10(min GWAS p)")
    axes[2].set_title("C. Neurexin-Neuroligin & Endocannabinoid Signal")
    axes[2].legend(fontsize=8)
    _save_fig(fig, "Fig07_rDrugN027_Pain_MDD_Neurexin_AP1_DAGLA")

    # Fig 08: rDrugN028 & Master ENTER-KIS 2.0 Synthesis (Pathway PRS, BIG40 IDPs, PharmGKB & KIS 2.0)
    df28_p = pd.read_csv(tbl_dir / "rDrugN028_pathway_prs_antidep_and_big40_idps.csv")
    df28_g = pd.read_csv(tbl_dir / "rDrugN028_pharmgkb_serotonergic_annotations.csv")
    df_kis = pd.read_csv(tbl_dir / "rDrugN_R2_enter_kis2_connections.csv")
    fig, axes = plt.subplots(1, 3, figsize=(15.8, 4.9))

    piv28 = df28_p.pivot(index="outcome_gwas", columns="pathway_prs_axis", values="pathway_prs_z")
    x28 = np.arange(len(piv28))
    c_tr = "Presynaptic_Transport_SLC6A4_SLC18A2"
    c_rc = "Postsynaptic_Receptor_HTR2A_1A_2C_7"
    axes[0].bar(x28 - 0.17, piv28[c_tr], width=0.33, color=NAVY, label="Presynaptic Transport PRS")
    axes[0].bar(x28 + 0.17, piv28[c_rc], width=0.33, color=TEAL, label="Postsynaptic 5-HT Receptor PRS")
    axes[0].axhline(1.96, color=CORAL, ls="--", lw=0.9)
    axes[0].axhline(-1.96, color=CORAL, ls="--", lw=0.9)
    axes[0].set_xticks(x28)
    axes[0].set_xticklabels([o.replace("FinnGen_R12_", "FG ").replace("BIG40_", "BIG40 ").split("_GCST")[0] for o in piv28.index], rotation=25, ha="right", fontsize=8.0)
    axes[0].set_ylabel("Pathway cis-PRS Z-Statistic (ADR-005)")
    axes[0].set_title("A. rDrugN028: Serotonergic PRS vs Mood & BIG40 IDPs")
    axes[0].legend(fontsize=7.8)

    pgx_cnt = df28_g["Gene"].value_counts()
    axes[1].bar(np.arange(len(pgx_cnt)), pgx_cnt.values, color=GOLD, edgecolor="#333", lw=0.6)
    axes[1].set_xticks(np.arange(len(pgx_cnt)))
    axes[1].set_xticklabels(pgx_cnt.index, fontsize=8.5)
    axes[1].set_ylabel("Curated PharmGKB Clinical Annotations")
    axes[1].set_title("B. Live PharmGKB Serotonergic PGx Density")

    yk = np.arange(len(df_kis))
    axes[2].barh(yk, df_kis["kis2_calibrated_prob"], color=TEAL)
    axes[2].axvline(0.85, color=CORAL, ls="--", lw=1.0, label="K1 Calibrated Gate")
    axes[2].set_yticks(yk)
    axes[2].set_yticklabels([f"{r['connection_id']} ({r['bridge_or_tension']})" for _, r in df_kis.iterrows()], fontsize=7.8)
    axes[2].set_xlim(0.0, 1.05)
    axes[2].set_xlabel("ENTER-KIS 2.0 Calibrated Probability")
    axes[2].set_title("C. Suite rDrugN_R2 ENTER-Conjectures Bridges")
    axes[2].legend(fontsize=8)
    _save_fig(fig, "Fig08_rDrugN028_SERT_HTR2A_PRS_BIG40_PharmGKB_and_KIS2")

    return png_paths


def render_contact_sheet(png_paths: Sequence[Path], dest_path: Path) -> Path:
    imgs = [Image.open(p).convert("RGB") for p in png_paths]
    w_thumb = 1100
    thumbs = []
    for im in imgs:
        h_t = int(im.height * (w_thumb / im.width))
        thumbs.append(im.resize((w_thumb, h_t), Image.Resampling.LANCZOS))
    cols = 2
    rows = math.ceil(len(thumbs) / cols)
    max_h = max(t.height for t in thumbs)
    sheet = Image.new("RGB", (cols * w_thumb + 30, rows * (max_h + 15) + 15), (255, 255, 255))
    for i, t in enumerate(thumbs):
        r, c = divmod(i, cols)
        sheet.paste(t, (10 + c * (w_thumb + 10), 10 + r * (max_h + 15)))
    dest_path.parent.mkdir(parents=True, exist_ok=True)
    sheet.save(dest_path, format="PNG")
    return dest_path


# ---------------------------------------------------------------------------
# 3. Code Audit & ENTER-SHA256-MANIFEST/2.0 Sealer
# ---------------------------------------------------------------------------
def seal_sha256_manifest(out_dir: Path, eg: Dict[str, Any]) -> Dict[str, Any]:
    cgr_gov = eg["cgr_enter"].governance
    files = sorted([p for p in out_dir.rglob("*") if p.is_file() and p.name != "ENTER_SHA256_MANIFEST.json" and "__pycache__" not in str(p)])
    rel_list = [str(p.relative_to(out_dir)) for p in files]
    entries = []
    for p, rel in zip(files, rel_list):
        entries.append({
            "path": rel,
            "size_bytes": int(p.stat().st_size),
            "sha256": cgr_gov.sha256_file(p),
        })
    merkle_res = cgr_gov.merkle_sha256_directory(out_dir, rel_list, reject_unlisted=False)
    merkle_root = merkle_res[0] if isinstance(merkle_res, tuple) else str(merkle_res)
    manifest = {
        "schema": "ENTER-SHA256-MANIFEST/2.0",
        "suite_id": "rDrugN_R2",
        "studies_range": "rDrugN021-rDrugN028",
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "merkle_root_sha256": merkle_root,
        "file_count": len(entries),
        "files": entries,
    }
    save_strict_json(out_dir / "ENTER_SHA256_MANIFEST.json", manifest)
    return manifest
