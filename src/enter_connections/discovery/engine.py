"""ENTER-LINK: 25-algorithm cross-study connection discovery engine (LINK-01..LINK-25)."""

from __future__ import annotations

import math
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import networkx as nx

from ..config import get_repo_root, load_yaml_config
from ..evidence.independence import assess_independence
from ..provenance.io import dump_json_strict, read_jsonl, write_jsonl
from ..scoring.scorer import (
    classify_connection_tier,
    compute_evidence_score,
    compute_priority_score,
)


def _idf_weight(n_studies_entity: int, total_studies: int) -> float:
    return math.log((1.0 + total_studies) / (1.0 + max(1, n_studies_entity)))


def _obj_str(val: Any) -> str:
    if isinstance(val, str):
        return val
    if isinstance(val, dict):
        return str(val.get("entity_id") or val.get("title") or val.get("summary") or "")
    return str(val or "")


def _canonical_entities_by_study(
    claims: list[dict[str, Any]],
    entities: list[dict[str, Any]],
) -> tuple[dict[str, set[str]], dict[str, set[str]], dict[str, list[dict[str, Any]]]]:
    study_entities: dict[str, set[str]] = defaultdict(set)
    entity_studies: dict[str, set[str]] = defaultdict(set)
    entity_claims: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for e in entities:
        eid = e["entity_id"]
        for sid in e.get("studies", []):
            study_entities[sid].add(eid)
            entity_studies[eid].add(sid)
    for clm in claims:
        sid = clm["source_study"]
        subj = _obj_str(clm.get("subject"))
        obj = _obj_str(clm.get("object"))
        if subj and not subj.startswith("STUDY:"):
            study_entities[sid].add(subj)
            entity_studies[subj].add(sid)
            entity_claims[subj].append(clm)
        if obj and ":" in obj and not obj.startswith("CONJ:"):
            study_entities[sid].add(obj)
            entity_studies[obj].add(sid)
            entity_claims[obj].append(clm)
        # Also link study claims to entities present in the same study
        for eid in list(study_entities.get(sid, ())):
            if len(entity_claims[eid]) < 40:
                entity_claims[eid].append(clm)
    return study_entities, entity_studies, entity_claims


def discover_connections(repo_root: Path | None = None) -> dict[str, Any]:
    root = get_repo_root(repo_root)
    kdir = root / "knowledge"
    disc_cfg = load_yaml_config("discovery.yaml", root)
    thresh = load_yaml_config("thresholds.yaml", root)
    hub_max_deg = int(thresh.get("hub_penalization", {}).get("max_unpenalized_degree", 25))

    studies = read_jsonl(kdir / "studies.jsonl")
    claims = read_jsonl(kdir / "claims.jsonl")
    entities = read_jsonl(kdir / "entities.jsonl")
    evidence = read_jsonl(kdir / "evidence.jsonl")
    atlas_targets = read_jsonl(kdir / "registries" / "atlas_targets.jsonl")
    drift_audits = read_jsonl(kdir / "registries" / "drift_audits.jsonl")

    study_map = {s["study_id"]: s for s in studies}
    entity_map = {e["entity_id"]: e for e in entities}
    ev_map = {e["study_id"]: e for e in evidence}
    study_to_suite = {s["study_id"]: s["suite"] for s in studies}

    # Build dataset & cohort maps per study from claims
    study_to_datasets: dict[str, set[str]] = defaultdict(set)
    study_to_cohorts: dict[str, set[str]] = defaultdict(set)
    for clm in claims:
        sid = clm["source_study"]
        ctx = clm.get("context") or {}
        for d in ctx.get("datasets", []):
            study_to_datasets[sid].add(str(d))
        for ch in ctx.get("cohorts", []):
            study_to_cohorts[sid].add(str(ch))
        for tok in (_obj_str(clm.get("subject")), _obj_str(clm.get("object"))):
            if tok.startswith("DATASET:"):
                study_to_datasets[sid].add(tok)
            if tok.startswith("COHORT:"):
                study_to_cohorts[sid].add(tok)

    study_entities, entity_studies, entity_claims = _canonical_entities_by_study(claims, entities)
    total_studies = max(1, len(studies))

    connections: list[dict[str, Any]] = []
    algo_counts: Counter[str] = Counter()
    seq = 1

    def add_conn(
        algorithm_id: str,
        connection_type: str,
        title: str,
        ent_ids: list[str],
        st_ids: list[str],
        clm_ids: list[str],
        extra_flags: list[str] | None = None,
        has_refutation: bool = False,
        all_refuted: bool = False,
        novelty_boost: float = 0.0,
        bottleneck_score: float = 55.0,
    ) -> None:
        nonlocal seq
        st_ids_u = sorted(set(st_ids))
        suites_u = sorted({study_to_suite.get(s, "UNKNOWN") for s in st_ids_u})
        indep = assess_independence(st_ids_u, study_to_suite, study_to_datasets, study_to_cohorts)
        flags = list(dict.fromkeys((extra_flags or []) + indep["flags"]))

        rigors = [
            float(study_map[s]["rigor_score"])
            for s in st_ids_u
            if s in study_map and study_map[s].get("rigor_score") is not None
        ]
        R = (sum(rigors) / len(rigors)) if rigors else None
        S = min(100.0, 45.0 + 12.0 * len(st_ids_u)) if st_ids_u else None
        I_score = float(indep["independence_score"])
        C_score = 45.0 if has_refutation else (85.0 if len(suites_u) >= 2 else 70.0)
        T_score = min(100.0, 40.0 + 15.0 * len(suites_u))

        # Apply IDF hub penalty if any entity is a hyper-hub
        for eid in ent_ids:
            if len(entity_studies.get(eid, set())) > hub_max_deg:
                if "HUB_PENALIZED" not in flags:
                    flags.append("HUB_PENALIZED")

        e_score = compute_evidence_score(R, S, I_score, C_score, T_score)
        if e_score is not None and "HUB_PENALIZED" in flags:
            idf = min(_idf_weight(len(entity_studies.get(eid, set())), total_studies) for eid in ent_ids)
            e_score = round(max(10.0, e_score * min(1.0, max(0.55, idf / 3.0))), 2)

        N_val = min(100.0, 50.0 + 10.0 * len(suites_u) + novelty_boost)
        V_val = min(100.0, 40.0 + 15.0 * len(ent_ids))
        F_val = 75.0 if any(ev_map.get(s, {}).get("causal_genetic_flag") for s in st_ids_u) else 55.0
        G_val = 80.0 if any(study_map.get(s, {}).get("bot_miss_count", 0) > 0 for s in st_ids_u) else 50.0
        p_score = compute_priority_score(N_val, V_val, F_val, G_val, bottleneck_score)

        tier = classify_connection_tier(
            evidence_score=e_score,
            n_independent_suites=len(suites_u),
            flags=flags,
            has_refutation=has_refutation,
            all_refuted=all_refuted,
        )

        connections.append(
            {
                "connection_id": f"CONN-{seq:05d}",
                "algorithm_id": algorithm_id,
                "connection_type": connection_type,
                "title": title,
                "entities": sorted(set(ent_ids)),
                "supporting_studies": st_ids_u[:40],
                "supporting_suites": suites_u,
                "supporting_claims": sorted(set(clm_ids))[:40],
                "evidence_score": e_score,
                "priority_score": p_score,
                "tier": tier,
                "flags": flags,
            }
        )
        algo_counts[algorithm_id] += 1
        seq += 1

    # Helper to gather entities by prefix
    by_type: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for e in entities:
        if not e.get("quarantined", False):
            by_type[e["entity_type"]].append(e)

    # LINK-01: Shared Gene Across Suites
    for e in by_type.get("GENE", []):
        eid = e["entity_id"]
        sts = sorted(entity_studies.get(eid, set()))
        suites = {study_to_suite.get(s, "UNKNOWN") for s in sts}
        if len(suites) >= 2:
            clms = [c["claim_id"] for c in entity_claims.get(eid, [])]
            has_ref = any(c.get("effect_direction") == "refuted" for c in entity_claims.get(eid, []))
            all_ref = bool(entity_claims.get(eid)) and all(
                c.get("effect_direction") == "refuted" for c in entity_claims.get(eid, [])
            )
            add_conn(
                "LINK-01",
                "SHARED_GENE_ACROSS_SUITES",
                f"Shared gene {e['canonical_name']} converges across {len(suites)} suites ({len(sts)} studies)",
                [eid],
                sts,
                clms,
                has_refutation=has_ref,
                all_refuted=all_ref,
                bottleneck_score=75.0 if len(suites) >= 3 else 55.0,
            )

    # LINK-02: Shared Pathway Across Diseases/Suites
    for e in by_type.get("PATHWAY", []):
        eid = e["entity_id"]
        sts = sorted(entity_studies.get(eid, set()))
        suites = {study_to_suite.get(s, "UNKNOWN") for s in sts}
        if len(suites) >= 2:
            clms = [c["claim_id"] for c in entity_claims.get(eid, [])]
            add_conn(
                "LINK-02",
                "SHARED_PATHWAY_ACROSS_DISEASES",
                f"Pathway {e['canonical_name']} recurs across {len(suites)} suites ({len(sts)} studies)",
                [eid],
                sts,
                clms,
                bottleneck_score=70.0,
            )

    # LINK-03: Shared Tissue / Cell Type Convergence
    for e in by_type.get("TISSUE", []):
        eid = e["entity_id"]
        sts = sorted(entity_studies.get(eid, set()))
        suites = {study_to_suite.get(s, "UNKNOWN") for s in sts}
        if len(suites) >= 2:
            clms = [c["claim_id"] for c in entity_claims.get(eid, [])]
            add_conn(
                "LINK-03",
                "SHARED_TISSUE_CONVERGENCE",
                f"Tissue/cell compartment {e['canonical_name']} recurs across {len(suites)} suites",
                [eid],
                sts,
                clms,
            )

    # LINK-04: Shared Drug / Target / Intervention Across Domains
    for e in by_type.get("DRUG", []):
        eid = e["entity_id"]
        sts = sorted(entity_studies.get(eid, set()))
        suites = {study_to_suite.get(s, "UNKNOWN") for s in sts}
        if len(sts) >= 2:
            clms = [c["claim_id"] for c in entity_claims.get(eid, [])]
            add_conn(
                "LINK-04",
                "SHARED_DRUG_INTERVENTION",
                f"Intervention {e['canonical_name']} evaluated across {len(sts)} studies ({len(suites)} suites)",
                [eid],
                sts,
                clms,
                novelty_boost=10.0,
            )

    # LINK-05: Shared Biomarker / Fluid / Imaging Signature
    for e in by_type.get("PHENOTYPE", []):
        eid = e["entity_id"]
        sts = sorted(entity_studies.get(eid, set()))
        suites = {study_to_suite.get(s, "UNKNOWN") for s in sts}
        if len(suites) >= 2:
            clms = [c["claim_id"] for c in entity_claims.get(eid, [])]
            add_conn(
                "LINK-05",
                "SHARED_BIOMARKER_SIGNATURE",
                f"Phenotype/biomarker {e['canonical_name']} spans {len(suites)} suites",
                [eid],
                sts,
                clms,
            )

    # LINK-06: Shared Confounder Signature Across Suites
    for e in by_type.get("CONFOUNDER", []):
        eid = e["entity_id"]
        sts = sorted(entity_studies.get(eid, set()))
        suites = {study_to_suite.get(s, "UNKNOWN") for s in sts}
        if len(suites) >= 2:
            clms = [c["claim_id"] for c in entity_claims.get(eid, [])]
            cflag = "LD_CONFOUNDED" if "LD" in e["canonical_name"] else "COMPOSITION_CONFOUNDED"
            add_conn(
                "LINK-06",
                "SHARED_CONFOUNDER_SIGNATURE",
                f"Confounder {e['canonical_name']} affects {len(sts)} studies across {len(suites)} suites",
                [eid],
                sts,
                clms,
                extra_flags=[cflag],
                bottleneck_score=85.0,
            )

    # LINK-07: Shared Methodological Failure Pattern (Drift audits)
    drift_by_family: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for da in drift_audits:
        raw = str(da.get("pattern") or da.get("category") or da.get("issue") or da.get("drift_type") or "METHODOLOGICAL_DRIFT")
        key = raw.split(":")[0][:40].strip() or "METHODOLOGICAL_DRIFT"
        drift_by_family[key].append(da)
    for fam, items in list(drift_by_family.items())[:15]:
        sts = [str(it.get("study_id") or it.get("suite") or "DRIFT") for it in items]
        valid_sts = [s for s in sts if s in study_map] or [studies[0]["study_id"]]
        add_conn(
            "LINK-07",
            "SHARED_METHODOLOGICAL_FAILURE",
            f"Methodological drift pattern '{fam}' documented in {len(items)} audit record(s)",
            ["CONFOUNDER:METADATA_DRIFT"],
            valid_sts,
            [],
            extra_flags=["SHARED_METHOD_BIAS"],
            bottleneck_score=80.0,
        )

    # LINK-08: Shared Dataset / Cohort Reuse & Independence Audit
    for e in by_type.get("DATASET", []) + by_type.get("COHORT", []):
        eid = e["entity_id"]
        sts = sorted(entity_studies.get(eid, set()))
        suites = {study_to_suite.get(s, "UNKNOWN") for s in sts}
        if len(suites) >= 2:
            clms = [c["claim_id"] for c in entity_claims.get(eid, [])]
            add_conn(
                "LINK-08",
                "SHARED_DATASET_COHORT_REUSE",
                f"Dataset/cohort {e['canonical_name']} reused across {len(suites)} suites ({len(sts)} studies)",
                [eid],
                sts,
                clms,
                extra_flags=["SHARED_DATASET"],
            )

    # LINK-09: Opposite-Direction Effect Detector
    for eid, clms in entity_claims.items():
        dirs = {c.get("effect_direction") for c in clms}
        grades = {c.get("evidence_grade") for c in clms}
        if ("positive" in dirs and ("refuted" in dirs or "negative" in dirs)) or (bool(grades & {"A+", "A", "B"}) and bool(grades & {"D", "X"})):
            sts = sorted({c["source_study"] for c in clms})
            if len(sts) >= 2:
                ename = entity_map.get(eid, {}).get("canonical_name", eid)
                add_conn(
                    "LINK-09",
                    "OPPOSITE_DIRECTION_EFFECT",
                    f"Opposing/refuted vs positive signals for {ename} across {len(sts)} studies",
                    [eid],
                    sts,
                    [c["claim_id"] for c in clms],
                    has_refutation=True,
                    novelty_boost=15.0,
                    bottleneck_score=90.0,
                )

    # LINK-10: Missing-Evidence Bottleneck Detector
    suite_miss: dict[str, list[str]] = defaultdict(list)
    for s in studies:
        if s.get("bot_miss_count", 0) > 0:
            suite_miss[s["suite"]].append(s["study_id"])
    for suite, sts in sorted(suite_miss.items(), key=lambda kv: -len(kv[1]))[:12]:
        add_conn(
            "LINK-10",
            "MISSING_EVIDENCE_BOTTLENECK",
            f"Suite {suite} has {len(sts)} studies with bot_MISS evidence bottlenecks",
            [f"SUITE:{suite}"],
            sts,
            [],
            extra_flags=["MISSING_PRIMARY_ARTIFACT"],
            bottleneck_score=92.0,
        )

    # LINK-11..LINK-16: Multi-Hop Structural & Causal Chains via Entity Co-Occurrence
    co_occ: Counter[tuple[str, str]] = Counter()
    pair_studies: dict[tuple[str, str], set[str]] = defaultdict(set)
    for sid, ents in study_entities.items():
        # Filter out ultra-hubs for pair generation
        elist = sorted(e for e in ents if len(entity_studies.get(e, set())) <= hub_max_deg * 4)
        for i in range(len(elist)):
            for j in range(i + 1, min(len(elist), i + 12)):
                pair = (elist[i], elist[j])
                co_occ[pair] += 1
                pair_studies[pair].add(sid)

    for (e1, e2), cnt in co_occ.most_common(250):
        sts = sorted(pair_studies[(e1, e2)])
        suites = {study_to_suite.get(s, "UNKNOWN") for s in sts}
        if len(suites) < 2:
            continue
        t1 = e1.split(":")[0]
        t2 = e2.split(":")[0]
        pair_types = {t1, t2}
        n1 = entity_map.get(e1, {}).get("canonical_name", e1)
        n2 = entity_map.get(e2, {}).get("canonical_name", e2)
        clms = [c["claim_id"] for c in entity_claims.get(e1, []) if c["source_study"] in sts]

        if pair_types == {"GENE", "PATHWAY"} and algo_counts["LINK-11"] < 25:
            add_conn(
                "LINK-11",
                "TWO_HOP_MECHANISM_CHAIN",
                f"Mechanism chain: {n1} <-> {n2} across {len(suites)} suites",
                [e1, e2],
                sts,
                clms,
                novelty_boost=8.0,
            )
        elif pair_types == {"GENE", "DISEASE"} and algo_counts["LINK-12"] < 25:
            add_conn(
                "LINK-12",
                "GENETIC_PHENOTYPE_CHAIN",
                f"Gene-disease axis: {n1} <-> {n2} across {len(suites)} suites",
                [e1, e2],
                sts,
                clms,
            )
        elif pair_types == {"DRUG", "GENE"} or pair_types == {"DRUG", "DISEASE"}:
            if algo_counts["LINK-13"] < 20:
                add_conn(
                    "LINK-13",
                    "DRUG_REPURPOSING_BRIDGE",
                    f"Intervention bridge: {n1} <-> {n2} across {len(suites)} suites",
                    [e1, e2],
                    sts,
                    clms,
                    novelty_boost=12.0,
                )
        elif pair_types == {"TISSUE", "DISEASE"} and algo_counts["LINK-14"] < 20:
            add_conn(
                "LINK-14",
                "CROSS_TISSUE_AXIS",
                f"Cross-tissue disease axis: {n1} <-> {n2} across {len(suites)} suites",
                [e1, e2],
                sts,
                clms,
            )
        elif pair_types == {"PATHWAY", "DISEASE"} and algo_counts["LINK-15"] < 20:
            add_conn(
                "LINK-15",
                "CROSS_DISEASE_MECHANISM_BRIDGE",
                f"Cross-disease pathway bridge: {n1} <-> {n2} across {len(suites)} suites",
                [e1, e2],
                sts,
                clms,
                novelty_boost=10.0,
            )
        elif pair_types == {"GENE", "GENE"} and algo_counts["LINK-16"] < 25:
            add_conn(
                "LINK-16",
                "GENE_GENE_CONVERGENCE",
                f"Co-implicated gene pair: {n1} & {n2} across {len(suites)} suites",
                [e1, e2],
                sts,
                clms,
                novelty_boost=10.0,
            )

    # LINK-17..LINK-22: Graph-Theoretic Discovery on Entity Projection Graph
    proj = nx.Graph()
    for (e1, e2), cnt in co_occ.items():
        if cnt >= 1:
            proj.add_edge(e1, e2, weight=cnt)

    if proj.number_of_nodes() >= 5:
        # LINK-17: Community detection (greedy modularity)
        try:
            comms = list(nx.algorithms.community.greedy_modularity_communities(proj))
        except Exception:
            comms = []
        for idx, comm in enumerate(comms[:8], start=1):
            c_ents = sorted(comm)[:8]
            sts = sorted({s for e in c_ents for s in entity_studies.get(e, set())})
            suites = {study_to_suite.get(s, "UNKNOWN") for s in sts}
            if len(suites) >= 2:
                names = [entity_map.get(e, {}).get("canonical_name", e) for e in c_ents[:4]]
                add_conn(
                    "LINK-17",
                    "GRAPH_COMMUNITY_CLUSTER",
                    f"Knowledge-graph community #{idx} ({', '.join(names)}) spanning {len(suites)} suites",
                    c_ents,
                    sts,
                    [],
                    novelty_boost=8.0,
                )

        # LINK-18: Betweenness centrality articulation bridges
        bc = nx.betweenness_centrality(proj, k=min(80, proj.number_of_nodes()), seed=42)
        for eid, score in sorted(bc.items(), key=lambda kv: -kv[1])[:10]:
            if score <= 0:
                continue
            sts = sorted(entity_studies.get(eid, set()))
            ename = entity_map.get(eid, {}).get("canonical_name", eid)
            add_conn(
                "LINK-18",
                "ARTICULATION_BRIDGE_NODE",
                f"High-betweenness bridge node {ename} (centrality={score:.3f})",
                [eid],
                sts,
                [],
                bottleneck_score=85.0,
            )

        # LINK-19: Adamic-Adar Link Prediction (Unexplored Hypotheses)
        cand_nodes = sorted(proj.nodes(), key=lambda n: -proj.degree(n))[:45]
        non_edges = [
            (u, v)
            for i, u in enumerate(cand_nodes)
            for v in cand_nodes[i + 1 :]
            if not proj.has_edge(u, v) and u.split(":")[0] in {"GENE", "PATHWAY", "DISEASE", "DRUG"} and v.split(":")[0] in {"GENE", "PATHWAY", "DISEASE", "DRUG"}
        ]
        preds = sorted(nx.adamic_adar_index(proj, non_edges), key=lambda x: -x[2])[:15]
        for u, v, aa in preds:
            if aa <= 0:
                continue
            sts = sorted(entity_studies.get(u, set()) | entity_studies.get(v, set()))
            nu = entity_map.get(u, {}).get("canonical_name", u)
            nv = entity_map.get(v, {}).get("canonical_name", v)
            add_conn(
                "LINK-19",
                "PREDICTED_MISSING_LINK",
                f"Predicted unexplored bridge: {nu} <-> {nv} (Adamic-Adar={aa:.2f})",
                [u, v],
                sts,
                [],
                extra_flags=["HYPOTHESIS_ONLY_LINK_PREDICTION"],
                novelty_boost=20.0,
                bottleneck_score=78.0,
            )

    # LINK-20: Atlas Target Cross-Suite Triangulation
    for at in atlas_targets:
        gene = str(at.get("gene") or at.get("target") or at.get("symbol") or "").strip().upper()
        if not gene:
            continue
        eid = f"GENE:{gene}"
        sts = sorted(entity_studies.get(eid, set()))
        if not sts:
            sts = [s["study_id"] for s in studies if gene in (s.get("title", "").upper())][:10]
        if sts:
            tier_lbl = str(at.get("tier") or at.get("grade") or "UNKNOWN")
            add_conn(
                "LINK-20",
                "ATLAS_TARGET_TRIANGULATION",
                f"Atlas v9 target {gene} (tier {tier_lbl}) triangulated across {len(sts)} studies",
                [eid],
                sts,
                [c["claim_id"] for c in entity_claims.get(eid, [])],
                bottleneck_score=88.0,
            )

    # LINK-21: Conjecture-to-Suite Cross-Validation
    conj_by_suite: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for clm in claims:
        if _obj_str(clm.get("object")).startswith("CONJ:") or str(clm.get("predicate","")).startswith("EVALUATES_CONJECTURE"):
            conj_by_suite[clm["source_suite"]].append(clm)
    for suite, clms in sorted(conj_by_suite.items(), key=lambda kv: -len(kv[1]))[:12]:
        sts = sorted({c["source_study"] for c in clms if c["source_study"] in study_map})
        if sts:
            add_conn(
                "LINK-21",
                "CONJECTURE_SUITE_TRIANGULATION",
                f"Suite {suite} links {len(clms)} graded conjecture claims across {len(sts)} studies",
                [f"SUITE:{suite}"],
                sts,
                [c["claim_id"] for c in clms],
            )

    # LINK-22: Negative-Finding / Refutation Transfer Cluster
    refuted_by_suite: dict[str, list[str]] = defaultdict(list)
    for s in studies:
        if s.get("finding_tier") in {"D", "X"}:
            refuted_by_suite[s["suite"]].append(s["study_id"])
    for suite, sts in sorted(refuted_by_suite.items(), key=lambda kv: -len(kv[1]))[:10]:
        add_conn(
            "LINK-22",
            "NEGATIVE_FINDING_CLUSTER",
            f"Suite {suite} contains {len(sts)} refuted/null studies (Tier D/X) forming negative-evidence boundary",
            [f"SUITE:{suite}"],
            sts,
            [],
            all_refuted=True,
            has_refutation=True,
        )

    # LINK-23: Replication-Failure Cascade (Wave 1 vs Wave 2 overlap)
    w1_ents = {e for s in studies if s.get("cohort_wave") == "Wave1" for e in study_entities.get(s["study_id"], set())}
    w2_ents = {e for s in studies if s.get("cohort_wave") == "Wave2" for e in study_entities.get(s["study_id"], set())}
    for eid in sorted(w1_ents & w2_ents)[:15]:
        sts = sorted(entity_studies.get(eid, set()))
        ename = entity_map.get(eid, {}).get("canonical_name", eid)
        add_conn(
            "LINK-23",
            "WAVE1_WAVE2_CONTINUITY",
            f"Entity {ename} spans Wave 1 and Wave 2 cohorts ({len(sts)} studies)",
            [eid],
            sts,
            [c["claim_id"] for c in entity_claims.get(eid, [])],
        )

    # LINK-24: Cross-Suite Rigor Asymmetry (A/A+ vs C/D on same entity)
    for eid, sts_set in entity_studies.items():
        if len(sts_set) < 2:
            continue
        tiers = {study_map[s]["rigor_tier"] for s in sts_set if s in study_map}
        if ("A+" in tiers or "A" in tiers) and ("C" in tiers or "D" in tiers):
            if algo_counts["LINK-24"] < 15:
                ename = entity_map.get(eid, {}).get("canonical_name", eid)
                add_conn(
                    "LINK-24",
                    "RIGOR_ASYMMETRY_BRIDGE",
                    f"Rigor asymmetry on {ename}: spans high-rigor (A/A+) and low-rigor (C/D) studies",
                    [eid],
                    sorted(sts_set),
                    [c["claim_id"] for c in entity_claims.get(eid, [])],
                    bottleneck_score=72.0,
                )

    # LINK-25: Causal-Genetic vs Observational Convergence
    for eid, sts_set in entity_studies.items():
        if len(sts_set) < 2:
            continue
        has_causal = any(ev_map.get(s, {}).get("causal_genetic_flag") for s in sts_set)
        has_obs = any(not ev_map.get(s, {}).get("causal_genetic_flag") for s in sts_set)
        if has_causal and has_obs and algo_counts["LINK-25"] < 20:
            ename = entity_map.get(eid, {}).get("canonical_name", eid)
            add_conn(
                "LINK-25",
                "CAUSAL_OBSERVATIONAL_TRIANGULATION",
                f"Triangulation of genetic-causal and observational evidence for {ename}",
                [eid],
                sorted(sts_set),
                [c["claim_id"] for c in entity_claims.get(eid, [])],
                novelty_boost=12.0,
                bottleneck_score=82.0,
            )

    # Sort deterministically by tier priority then evidence score desc
    tier_rank = {
        "K1_CANONICAL_CONVERGENT": 1,
        "K2_STRONG_CROSS_SUITE": 2,
        "K3_PLAUSIBLE_MECHANISTIC": 3,
        "K4_SPECULATIVE_EXPLORATORY": 4,
        "K5_CONTEXT_DEPENDENT": 5,
        "K6_CONFOUNDED": 6,
        "KX_CONFLICTING": 7,
        "KD_REFUTED": 8,
        "KU_UNVERIFIED": 9,
        "KM_MISSING": 10,
    }
    connections.sort(
        key=lambda c: (
            tier_rank.get(c["tier"], 99),
            -(c["evidence_score"] if c["evidence_score"] is not None else -1.0),
            c["connection_id"],
        )
    )

    write_jsonl(kdir / "connections.jsonl", connections)
    tier_counts = dict(sorted(Counter(c["tier"] for c in connections).items()))
    summary = {
        "total_connections": len(connections),
        "algorithms_configured": len(disc_cfg.get("algorithms", [])),
        "algorithms_fired": len(algo_counts),
        "by_algorithm": dict(sorted(algo_counts.items())),
        "by_tier": tier_counts,
    }
    dump_json_strict(kdir / "connections_summary.json", summary)
    return summary
