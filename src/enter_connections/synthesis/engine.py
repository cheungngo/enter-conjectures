"""ENTER-SYNTH: Cross-domain scientific bridges (BRIDGE-001..010+) & insight synthesis."""

from __future__ import annotations

import datetime as dt
from collections import Counter
from pathlib import Path
from typing import Any

from ..config import get_repo_root
from ..provenance.io import dump_json_strict, read_jsonl, write_jsonl

SEED_BRIDGES: list[dict[str, Any]] = [
    {
        "bridge_id": "BRIDGE-001",
        "title": "Splicing & Isoform Architecture as a Cross-Organ Genetic Mechanism (SRL, MAPT, BIN1, OAS1)",
        "keywords": ["SRL", "MAPT", "BIN1", "OAS1", "SPLIC", "ISOFORM", "SQTL"],
        "category": "MECHANISTIC_SYNTHESIS",
        "causal_ceiling": "L3_GENETIC_CAUSAL",
        "summary": (
            "Connects cardiac sarcalumenin (SRL) isoform switching with neurodegenerative (MAPT/BIN1) and "
            "innate-immune (OAS1) splicing mechanisms, establishing RNA splicing as a cross-organ causal axis."
        ),
        "alternative_explanations": [
            "Tissue-specific LD proxies mimicking shared splicing QTLs",
            "Differential exon annotation completeness across GTEx v8/v10 and eQTL Catalogue R8",
        ],
    },
    {
        "bridge_id": "BRIDGE-002",
        "title": "Bioenergetic & Mitochondrial Translation Resilience Across Brain, Heart, and Aging",
        "keywords": ["MITO", "OXPHOS", "BIOENERGET", "ATP", "MRPL", "MRPS", "MACA", "AGING"],
        "category": "MECHANISTIC_SYNTHESIS",
        "causal_ceiling": "L2_OBSERVATIONAL_ASSOCIATION",
        "summary": (
            "Synthesizes mitochondrial translation, OXPHOS reserve, and bioenergetic resilience findings spanning "
            "neuropsychiatric, cardiac, and longevity suites."
        ),
        "alternative_explanations": [
            "Shared cell-type proportion shifts (neuronal vs glial ratio) in bulk brain transcriptomics",
            "Post-mortem interval (PMI) and agonal-state confounding in human brain tissue",
        ],
    },
    {
        "bridge_id": "BRIDGE-003",
        "title": "Innate Immunity, OAS-RNase L-RTCB RNA Repair, and Neuro-Systemic Inflammation",
        "keywords": ["OAS", "RNASE", "RTCB", "INTERFERON", "MICROGLIA", "AUTOIMMUN", "INFLAMM"],
        "category": "CROSS_DISEASE_BRIDGE",
        "causal_ceiling": "L3_GENETIC_CAUSAL",
        "summary": (
            "Bridges the OAS-RNase L-RTCB antiviral RNA-cleavage/ligation axis in systemic autoimmunity with "
            "microglial activation and neuroinflammatory cascades in neurodegenerative suites."
        ),
        "alternative_explanations": [
            "MHC/HLA locus LD complexity confounding nearby immune gene signals",
            "Shared viral exposure or medication status across autoimmune and CNS cohorts",
        ],
    },
    {
        "bridge_id": "BRIDGE-004",
        "title": "Glutamatergic Excitotoxicity, ER Ca2+ Homeostasis, and Synaptic Resilience",
        "keywords": ["GLUTAMAT", "CA2+", "CALCIUM", "ER ", "SYNAP", "EXCITOTOX", "SCHIZOPHRENIA"],
        "category": "MECHANISTIC_SYNTHESIS",
        "causal_ceiling": "L2_OBSERVATIONAL_ASSOCIATION",
        "summary": (
            "Links ER calcium buffering and glutamatergic signaling across schizophrenia, spatial neurogenomics, "
            "and ALS/FTLD vulnerability models."
        ),
        "alternative_explanations": [
            "Antipsychotic or neuroactive medication effects on synaptic gene expression",
            "Neuronal loss confounding bulk-tissue synaptic transcripts",
        ],
    },
    {
        "bridge_id": "BRIDGE-005",
        "title": "Sex-Dependent Bioenergetics, X-Chromosome Inactivation (XCI), and Estrogen Signaling",
        "keywords": ["XCI", "ESTROGEN", "SEX", "CHRX", "X-CHROM", "ESR1", "ESR2"],
        "category": "CONTEXT_DEPENDENT_MECHANISM",
        "causal_ceiling": "L2_OBSERVATIONAL_ASSOCIATION",
        "summary": (
            "Integrates sex-stratified bioenergetic divergence, XCI escape genes, and estrogen receptor signaling "
            "across psychiatric and neuroimmune suites."
        ),
        "alternative_explanations": [
            "Unequal male/female case-control ratios across public GEO and PGC3 cohorts",
            "Hormonal replacement or age-at-menopause confounders not captured in metadata",
        ],
    },
    {
        "bridge_id": "BRIDGE-006",
        "title": "ER Protein Quality Control, FOXRED2/TXNDC16, and 6-BrTrp Metabolic Stress",
        "keywords": ["FOXRED2", "TXNDC16", "6-BRTRP", "ERAD", "UPR", "FOLDING"],
        "category": "MECHANISTIC_SYNTHESIS",
        "causal_ceiling": "L3_GENETIC_CAUSAL",
        "summary": (
            "Connects ER-associated degradation (FOXRED2/TXNDC16) and tryptophan/6-BrTrp metabolomics with "
            "proteostasis stress across neurodegenerative and metabolic studies."
        ),
        "alternative_explanations": [
            "Pleiotropic metabolite QTLs driven by dietary or microbiome variation",
            "Cross-reactivity in untargeted metabolomics annotation",
        ],
    },
    {
        "bridge_id": "BRIDGE-007",
        "title": "Host Immunogenomics, Viral Restriction, and Cancer-HIV Molecular Compensation",
        "keywords": ["HIV", "CANCER", "TCGA", "DEPMAP", "IMMUNO", "COMPENSAT", "APOBEC"],
        "category": "CROSS_DISEASE_BRIDGE",
        "causal_ceiling": "L2_OBSERVATIONAL_ASSOCIATION",
        "summary": (
            "Links somatic cancer dependency and immune-evasion signatures with HIV host restriction and "
            "compensatory transcriptional resilience."
        ),
        "alternative_explanations": [
            "Tumor purity and immune-infiltrate fraction confounding TCGA bulk profiles",
            "Cell-line culture artifacts in DepMap/CCLE compared to primary tissue",
        ],
    },
    {
        "bridge_id": "BRIDGE-008",
        "title": "Cell-Type Composition Confounding as a Programme-Wide Epistemic Trap",
        "keywords": ["COMPOSITION", "DECONVOLUT", "BULK", "SINGLE-CELL", "SNRNA", "PROPORTION"],
        "category": "METHODOLOGICAL_PATTERN",
        "causal_ceiling": "L1_EXPLORATORY",
        "summary": (
            "Documents recurring bulk-tissue differential-expression signals that attenuate or invert upon "
            "single-nucleus deconvolution across neurodegenerative and psychiatric suites."
        ),
        "alternative_explanations": [
            "Reference-panel mismatch between single-nucleus and bulk RNA-seq platforms",
            "True cell-intrinsic changes co-occurring with cell-type loss",
        ],
    },
    {
        "bridge_id": "BRIDGE-009",
        "title": "LD Proxy & Horizontal Pleiotropy Boundaries in MR/Colocalization Triangulation",
        "keywords": ["COLOC", "LD ", "PLEIOTROP", "MR ", "MENDELIAN", "PP.H3", "PP.H4"],
        "category": "METHODOLOGICAL_PATTERN",
        "causal_ceiling": "L3_GENETIC_CAUSAL",
        "summary": (
            "Synthesizes cases where MR significance diverges from colocalization (PP.H3 vs PP.H4), establishing "
            "strict triangulation guardrails against LD-driven false causal claims."
        ),
        "alternative_explanations": [
            "Multiple independent causal variants in a locus violating single-causal-variant coloc assumptions",
            "Ancestry LD mismatch between GWAS and eQTL reference panels",
        ],
    },
    {
        "bridge_id": "BRIDGE-010",
        "title": "Pharmacovigilance (FAERS) & ClinicalTrials.gov Translational Triangulation",
        "keywords": ["FAERS", "CLINICALTRIAL", "CHEMBL", "DRUG", "REPURPOS", "TARGET", "ATLAS"],
        "category": "TRANSLATIONAL_BRIDGE",
        "causal_ceiling": "L2_OBSERVATIONAL_ASSOCIATION",
        "summary": (
            "Connects genetically prioritized Atlas v9 targets with openFDA FAERS disproportionality signals "
            "and ClinicalTrials.gov v2 pipeline evidence."
        ),
        "alternative_explanations": [
            "FAERS reporting bias, stimulated reporting, and indication confounding",
            "Trial failure due to pharmacokinetics/BBB penetrance rather than invalid target biology",
        ],
    },
]


def synthesize_bridges_and_insights(repo_root: Path | None = None) -> dict[str, Any]:
    root = get_repo_root(repo_root)
    kdir = root / "knowledge"
    bdir = kdir / "scientific_bridges"
    bdir.mkdir(parents=True, exist_ok=True)

    studies = read_jsonl(kdir / "studies.jsonl")
    claims = read_jsonl(kdir / "claims.jsonl")
    connections = read_jsonl(kdir / "connections.jsonl")
    contradictions = read_jsonl(kdir / "contradictions.jsonl")
    missingness = read_jsonl(kdir / "missingness.jsonl")

    study_map = {s["study_id"]: s for s in studies}
    miss_by_study = {m["study_id"]: m["bot_miss_count"] for m in missingness}
    now_utc = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    insights: list[dict[str, Any]] = []
    bridge_files: list[str] = []

    # 1. Verify and render SEED_BRIDGES (BRIDGE-001..BRIDGE-010) against live studies/claims
    for sb in SEED_BRIDGES:
        kws = [k.upper() for k in sb["keywords"]]
        matched_studies: list[dict[str, Any]] = []
        for s in studies:
            blob = f"{s.get('study_id','')} {s.get('suite','')} {s.get('title','')}".upper()
            if any(k in blob for k in kws):
                matched_studies.append(s)
        matched_studies.sort(key=lambda s: (-(s.get("rigor_score") or 0.0), s["study_id"]))
        st_ids = [s["study_id"] for s in matched_studies[:30]]
        suites = sorted({s["suite"] for s in matched_studies})

        matched_claims = [c["claim_id"] for c in claims if c["source_study"] in set(st_ids)][:30]
        matched_tensions = [
            t["tension_id"]
            for t in contradictions
            if any(k in (t.get("description", "") + " " + t.get("entity", "")).upper() for k in kws)
        ][:10]
        miss_studies = [sid for sid in st_ids if miss_by_study.get(sid, 0) > 0]

        tier = (
            "K1_CANONICAL_CONVERGENT"
            if len(suites) >= 4
            else ("K2_STRONG_CROSS_SUITE" if len(suites) >= 2 else "K4_SPECULATIVE_EXPLORATORY")
        )
        p_score = round(min(98.0, 62.0 + 4.0 * len(suites) + (6.0 if matched_tensions else 0.0)), 2)

        insight = {
            "insight_id": sb["bridge_id"],
            "title": sb["title"],
            "category": sb["category"],
            "summary": sb["summary"],
            "supporting_claims": matched_claims,
            "supporting_studies": st_ids,
            "contradictory_findings": matched_tensions,
            "alternative_explanations": sb["alternative_explanations"],
            "missing_evidence": [
                f"{len(miss_studies)} matched studies carry bot_MISS tokens requiring primary artifact resolution"
                if miss_studies
                else "Independent multi-ancestry replication cohort not yet verified across all matched suites"
            ],
            "evidence_tier": tier,
            "priority_score": p_score,
            "causal_ceiling": sb["causal_ceiling"],
            "review_status": "AUTO_SYNTHESIZED_NEEDS_REVIEW",
            "revisions": [
                {
                    "version": "1.0.0",
                    "timestamp_utc": now_utc,
                    "note": f"Grounded against {len(matched_studies)} live studies across {len(suites)} suites",
                }
            ],
        }
        insights.append(insight)

        # Write Markdown dossier in knowledge/scientific_bridges/
        md_lines = [
            f"# {sb['bridge_id']}: {sb['title']}",
            "",
            f"- **Category:** `{sb['category']}`",
            f"- **Evidence Tier:** `{tier}`",
            f"- **Causal Ceiling:** `{sb['causal_ceiling']}`",
            f"- **Priority Score:** `{p_score}`",
            f"- **Matched Live Studies:** {len(matched_studies)} across {len(suites)} suites ({', '.join(suites[:12])})",
            "",
            "## Summary",
            sb["summary"],
            "",
            "## Supporting Studies (Top Matched)",
        ]
        for s in matched_studies[:12]:
            md_lines.append(
                f"- `{s['study_id']}` ({s['suite']}, rigor={s['rigor_tier']}/{s['rigor_score']}, finding={s['finding_tier']}): {s['title']}"
            )
        md_lines += [
            "",
            "## Contradictory / Opposing Evidence",
            *(
                [f"- `{tid}`" for tid in matched_tensions]
                if matched_tensions
                else ["- No direct contradiction IDs linked; verify context-dependence manually."]
            ),
            "",
            "## Missing Evidence & Bottlenecks",
            *(f"- {m}" for m in insight["missing_evidence"]),
            "",
            "## Alternative Explanations",
            *(f"- {a}" for a in sb["alternative_explanations"]),
            "",
        ]
        bpath = bdir / f"{sb['bridge_id']}.md"
        bpath.write_text("\n".join(md_lines), encoding="utf-8")
        bridge_files.append(bpath.name)

    # 2. Discover novel data-driven bridges (BRIDGE-011..BRIDGE-020) from top K1/K2/LINK-19 connections
    novel_candidates = [
        c
        for c in connections
        if c["algorithm_id"] in {"LINK-01", "LINK-09", "LINK-15", "LINK-19", "LINK-20", "LINK-25"}
        and len(c.get("supporting_suites", [])) >= 2
    ][:10]

    for idx, conn in enumerate(novel_candidates, start=11):
        bid = f"BRIDGE-{idx:03d}"
        insight = {
            "insight_id": bid,
            "title": f"Data-Driven Bridge ({conn['algorithm_id']}): {conn['title']}",
            "category": "NOVEL_DISCOVERED_BRIDGE",
            "summary": (
                f"Automatically discovered via {conn['algorithm_id']} ({conn['connection_type']}) connecting "
                f"{', '.join(conn['entities'][:4])} across {len(conn['supporting_suites'])} suites."
            ),
            "supporting_claims": conn.get("supporting_claims", [])[:20],
            "supporting_studies": conn.get("supporting_studies", [])[:20],
            "contradictory_findings": [],
            "alternative_explanations": [
                "Shared public cohort or reference panel reuse (check flags)",
                "Entity-level co-occurrence without verified shared causal variant",
            ],
            "missing_evidence": [
                f"Flags requiring verification: {', '.join(conn['flags']) if conn['flags'] else 'None flagged; confirm raw cohort independence'}"
            ],
            "evidence_tier": conn["tier"],
            "priority_score": conn["priority_score"],
            "causal_ceiling": "L1_EXPLORATORY" if "HYPOTHESIS_ONLY_LINK_PREDICTION" in conn["flags"] else "L2_OBSERVATIONAL_ASSOCIATION",
            "review_status": "AUTO_DISCOVERED_UNREVIEWED",
            "revisions": [
                {
                    "version": "1.0.0",
                    "timestamp_utc": now_utc,
                    "note": f"Promoted from {conn['connection_id']} ({conn['algorithm_id']})",
                }
            ],
        }
        insights.append(insight)
        bpath = bdir / f"{bid}.md"
        bpath.write_text(
            f"# {bid}: {insight['title']}\n\n"
            f"- **Source Connection:** `{conn['connection_id']}` (`{conn['algorithm_id']}`)\n"
            f"- **Evidence Tier:** `{conn['tier']}` | **Evidence Score:** `{conn['evidence_score']}` | **Priority Score:** `{conn['priority_score']}`\n"
            f"- **Flags:** `{', '.join(conn['flags']) or 'NONE'}`\n\n"
            f"## Summary\n{insight['summary']}\n\n"
            f"## Supporting Studies\n"
            + "\n".join(f"- `{s}` ({study_map.get(s, {}).get('suite', 'UNKNOWN')})" for s in conn["supporting_studies"][:12])
            + "\n\n## Alternative Explanations\n"
            + "\n".join(f"- {a}" for a in insight["alternative_explanations"])
            + "\n",
            encoding="utf-8",
        )
        bridge_files.append(bpath.name)

    write_jsonl(kdir / "insights.jsonl", insights)
    summary = {
        "total_insights": len(insights),
        "seed_bridges": len(SEED_BRIDGES),
        "novel_bridges": len(novel_candidates),
        "bridge_files": bridge_files,
        "by_tier": dict(sorted(Counter(i["evidence_tier"] for i in insights).items())),
    }
    dump_json_strict(kdir / "insights_summary.json", summary)
    return summary
