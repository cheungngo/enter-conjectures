"""GEO SOFT metadata parser and animal/donor biological-replicate identity reconstructor."""
from __future__ import annotations

import gzip
import re
from pathlib import Path
from typing import Any


def parse_geo_soft_gz(path: Path) -> dict[str, Any]:
    """Parse a GEO *_family.soft.gz file into series metadata and per-GSM sample records."""
    series_meta: dict[str, Any] = {}
    samples: list[dict[str, Any]] = []
    cur: dict[str, Any] | None = None
    in_series = False

    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if line.startswith("^SERIES"):
                in_series = True
                cur = None
                series_meta["series_id"] = line.split("=", 1)[1].strip()
            elif line.startswith("^SAMPLE"):
                in_series = False
                if cur is not None:
                    samples.append(cur)
                cur = {
                    "gsm": line.split("=", 1)[1].strip(),
                    "title": "",
                    "source_name": "",
                    "organism": "",
                    "library_strategy": "",
                    "characteristics": {},
                    "supplementary_files": [],
                }
            elif line.startswith("^PLATFORM"):
                in_series = False
                if cur is not None:
                    samples.append(cur)
                    cur = None
            elif in_series and line.startswith("!Series_"):
                key, _, val = line[8:].partition(" = ")
                if key in ("title", "summary", "overall_design", "geo_accession"):
                    series_meta[key] = (series_meta.get(key, "") + " " + val).strip()
            elif cur is not None and line.startswith("!Sample_"):
                key, _, val = line[8:].partition(" = ")
                if key == "title":
                    cur["title"] = val.strip()
                elif key == "source_name_ch1":
                    cur["source_name"] = val.strip()
                elif key == "organism_ch1":
                    cur["organism"] = val.strip()
                elif key == "library_strategy":
                    cur["library_strategy"] = val.strip()
                elif key == "characteristics_ch1":
                    if ":" in val:
                        ck, cv = val.split(":", 1)
                        cur["characteristics"][ck.strip().lower()] = cv.strip()
                    else:
                        cur["characteristics"][f"attr_{len(cur['characteristics'])}"] = val.strip()
                elif key.startswith("supplementary_file"):
                    if val.strip() and val.strip().upper() != "NONE":
                        cur["supplementary_files"].append(val.strip())

    if cur is not None:
        samples.append(cur)
    return {"series": series_meta, "n_samples": len(samples), "samples": samples}


def reconstruct_gse161626_animals(parsed: dict[str, Any]) -> list[dict[str, Any]]:
    """Reconstruct exact animal-by-library-by-timepoint map for GSE161626 (84 GSMs)."""
    rows = []
    for s in parsed["samples"]:
        title = s["title"]
        chars = s["characteristics"]
        # Infer assay
        t_low = title.lower()
        strat = s["library_strategy"].lower()
        if "chip" in strat or "h3k27" in t_low or "chip" in t_low or "input" in t_low:
            assay = "ChIP_Input" if "input" in t_low else "H3K27ac_ChIP"
        elif "rna" in strat or "rna" in t_low:
            assay = "RNA_seq"
        else:
            assay = strat or "UNKNOWN"

        # Infer timepoint / treatment
        tp = chars.get("time", chars.get("treatment", ""))
        if not tp:
            m = re.search(r"(7d|48h|24h|veh|saline|control|doi)", title, re.I)
            tp = m.group(1) if m else "UNKNOWN"
        # Normalize timepoint
        tp_low = (tp + " " + title).lower()
        if "7d" in tp_low or "7 d" in tp_low or "day 7" in tp_low or "7day" in tp_low:
            timepoint = "7d"
            treatment = "DOI" if "veh" not in tp_low and "sal" not in tp_low else "Vehicle"
        elif "48h" in tp_low or "48 h" in tp_low:
            timepoint = "48h"
            treatment = "DOI" if "veh" not in tp_low and "sal" not in tp_low else "Vehicle"
        elif "24h" in tp_low or "24 h" in tp_low:
            timepoint = "24h"
            treatment = "DOI" if "veh" not in tp_low and "sal" not in tp_low else "Vehicle"
        elif "veh" in tp_low or "sal" in tp_low or "ctrl" in tp_low or "control" in tp_low:
            timepoint = "Vehicle"
            treatment = "Vehicle"
        else:
            timepoint = tp or "UNKNOWN"
            treatment = "DOI" if "doi" in tp_low else "UNKNOWN"

        # Extract animal / replicate ID and technical replicate suffix
        m_rep = re.search(r"(?:rep|mouse|animal|m|s)?[_\- ]?(\d+)(?:[_\-](r\d+|rep\d+|tech\d+|a|b))?$", title, re.I)
        animal_token = chars.get("animal", chars.get("mouse", chars.get("replicate", "")))
        if not animal_token and m_rep:
            animal_token = f"{treatment}_{timepoint}_M{m_rep.group(1)}"
        elif animal_token:
            animal_token = f"{treatment}_{timepoint}_{animal_token}"
        else:
            animal_token = f"{treatment}_{timepoint}_{s['gsm']}"

        tech_rep = m_rep.group(2) if (m_rep and m_rep.group(2)) else "1"
        rows.append({
            "gsm": s["gsm"],
            "title": title,
            "assay": assay,
            "library_strategy": s["library_strategy"],
            "treatment": treatment,
            "timepoint": timepoint,
            "inferred_animal_id": animal_token,
            "tech_rep": tech_rep,
            "n_suppl_files": len(s["supplementary_files"]),
            "suppl_basenames": ";".join(Path(u).name for u in s["supplementary_files"]),
        })
    return rows
