"""Ontology registry for biological entity types, canonicalization, and quarantine."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

from enter_connections.config import load_yaml_config


class OntologyRegistry:
    def __init__(self, repo_root: Path | None = None) -> None:
        cfg = load_yaml_config("ontology.yaml", repo_root)
        self.reference_version: str = cfg.get("reference_version", "ENTER-ONTOLOGY-2026.1")
        self.aliases: dict[str, str] = cfg.get("aliases", {})
        self.ambiguous_quarantine: set[str] = set(cfg.get("ambiguous_quarantine", []))
        self.catalogs: dict[str, list[str]] = {
            "GENE": cfg.get("curated_genes", []),
            "PATHWAY": cfg.get("curated_pathways", []),
            "INTERVENTION": cfg.get("curated_interventions", []),
            "TISSUE": cfg.get("curated_tissues", []),
            "CELL_TYPE": cfg.get("curated_cell_types", []),
            "METHOD": cfg.get("curated_methods", []),
            "CONFOUNDER": cfg.get("curated_confounders", []),
        }
        self._compiled: list[tuple[str, str, re.Pattern[str]]] = []
        for etype, names in self.catalogs.items():
            for name in names:
                token = name.replace("_", "[ _/-]?")
                pat = re.compile(rf"(?<![A-Za-z0-9]){token}(?![A-Za-z0-9])", re.IGNORECASE if etype not in ("GENE",) else 0)
                self._compiled.append((etype, name, pat))

        # Dataset & cohort patterns
        self._gse_pat = re.compile(r"\b(GSE\d{4,7}|PXD\d{6}|E-MTAB-\d+|ds\d{6}|QTD\d{6}|QTS\d{6})\b")
        self._cohort_pat = re.compile(r"\b(GTEx|TCGA|SEA-AD|BrainSpan|OpenFDA|FAERS|LINCS|L1000|DepMap|CCLE|AnAge|ChEMBL|METABRIC|ROSMAP|PsychENCODE|PGC3|PhysioNet|BIDMC|Tabula Sapiens|MACA|I-SPY2|CPTAC|eQTLGen|HPA)\b", re.IGNORECASE)
        self._disease_pat = re.compile(
            r"\b(schizophrenia|SCZ|major depressive disorder|MDD|Alzheimer'?s|ALS|FTLD|FTD|MND|autism|ASD|PTSD|bipolar|BIP|OCD|breast cancer|TNBC|sarcopenia|heart failure|DCM|atherosclerosis|CAD|atopic dermatitis|ME/CFS|Long COVID|HIV|SLE|PCOS|epilepsy|myocarditis|fatigue|longevity|ageing|aging)\b",
            re.IGNORECASE,
        )

    def normalize_name(self, raw: str, suite: str | None = None) -> tuple[str, bool]:
        """Return (canonical_name, quarantined_flag)."""
        s = raw.strip()
        if s.upper() == "AD":
            if suite in ("103B", "103E"):
                return ("ATOPIC_DERMATITIS", False)
            return ("ALZHEIMERS_DISEASE", True)
        if s in self.aliases:
            return (self.aliases[s], s in self.ambiguous_quarantine)
        low = s.lower()
        for k, v in self.aliases.items():
            if k.lower() == low:
                return (v, k in self.ambiguous_quarantine)
        return (s, s in self.ambiguous_quarantine)

    def extract_mentions(self, text: str, suite: str | None = None) -> list[dict[str, Any]]:
        mentions: list[dict[str, Any]] = []
        seen: set[tuple[str, str]] = set()

        for etype, canonical, pat in self._compiled:
            if pat.search(text):
                key = (etype, canonical)
                if key not in seen:
                    seen.add(key)
                    mentions.append({
                        "entity_type": etype,
                        "canonical_name": canonical,
                        "raw_name": canonical,
                        "quarantined": canonical in self.ambiguous_quarantine,
                    })

        for m in self._gse_pat.finditer(text):
            acc = m.group(1)
            key = ("DATASET", acc)
            if key not in seen:
                seen.add(key)
                mentions.append({"entity_type": "DATASET", "canonical_name": acc, "raw_name": acc, "quarantined": False})

        for m in self._cohort_pat.finditer(text):
            coh = m.group(1).upper() if m.group(1).upper() in ("GTEX", "TCGA", "FAERS", "LINCS", "L1000", "CCLE", "ROSMAP", "PGC3", "BIDMC", "MACA", "CPTAC", "HPA") else m.group(1)
            if coh == "GTEX":
                coh = "GTEx"
            key = ("COHORT", coh)
            if key not in seen:
                seen.add(key)
                mentions.append({"entity_type": "COHORT", "canonical_name": coh, "raw_name": m.group(1), "quarantined": False})

        for m in self._disease_pat.finditer(text):
            raw = m.group(1)
            canon, quar = self.normalize_name(raw, suite=suite)
            canon_u = canon.upper().replace(" ", "_").replace("'", "").replace("/", "_")
            if canon_u == "AGING":
                canon_u = "AGEING"
            key = ("DISEASE_OR_PHENOTYPE", canon_u)
            if key not in seen:
                seen.add(key)
                mentions.append({"entity_type": "DISEASE_OR_PHENOTYPE", "canonical_name": canon_u, "raw_name": raw, "quarantined": quar})

        return mentions
