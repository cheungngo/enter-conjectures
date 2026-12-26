import os
"""Revision 2 (rHerbs_R2) live open-access patch ingestion for OpenFDA FAERS True-PS & GWAS Catalog v2."""
from __future__ import annotations

import json
import subprocess
import time
import urllib.parse
from pathlib import Path
from typing import Any, Dict, List

CACHE = Path(os.environ.get("RHERBS_CACHE_DIR", str(Path.cwd() / "cache")))
UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"


def _curl_json(url: str, timeout: int = 20) -> Dict[str, Any] | None:
    cmd = ["curl", "-4", "-sSL", "--max-time", str(timeout), "-H", f"User-Agent: {UA}", url]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0 or not proc.stdout.strip():
        return None
    try:
        return json.loads(proc.stdout)
    except json.JSONDecodeError:
        return None


def patch_faers() -> Dict[str, Any]:
    fp = CACHE / "faers_true_ps.json"
    data: Dict[str, Any] = json.loads(fp.read_text(encoding="utf-8")) if fp.exists() else {}
    hepatic_terms = ("HEPAT", "LIVER", "JAUNDICE", "TRANSAMINASE", "BILIRUBIN", "CHOLESTAS", "DILI")
    psych_terms = ("ANXIETY", "DEPRESS", "AGITAT", "INSOMNIA", "PSYCHOS", "HALLUCIN", "SEROTONIN", "MANIA")

    for term, rec in list(data.items()):
        if rec.get("status") == "OK":
            continue
        q = urllib.parse.quote(f'patient.drug.medicinalproduct:"{term}"')
        url = f"https://api.fda.gov/drug/event.json?search={q}&limit=100"
        d = _curl_json(url, timeout=18)
        time.sleep(0.35)
        if not d or "results" not in d:
            continue
        results = d["results"]
        meta_res = d.get("meta", {}).get("results", {})
        raw_total = int(meta_res["total"]) if "total" in meta_res and meta_res["total"] is not None else len(results)
        true_ps = 0
        bystander = 0
        hep_all = 0
        hep_ps = 0
        psych_ps = 0
        female_ps = 0
        for ev in results:
            pat = ev.get("patient", {})
            drugs = pat.get("drug", [])
            is_ps = False
            for dr in drugs:
                mp = str(dr.get("medicinalproduct", "")).upper()
                char = str(dr.get("drugcharacterization", ""))
                if term.upper() in mp and char == "1":
                    is_ps = True
                    break
            reacs = [str(r.get("reactionmeddrapt", "")).upper() for r in pat.get("reaction", [])]
            has_hep = any(any(h in rx for h in hepatic_terms) for rx in reacs)
            has_psych = any(any(px in rx for px in psych_terms) for rx in reacs)
            if has_hep:
                hep_all += 1
            if is_ps:
                true_ps += 1
                if has_hep:
                    hep_ps += 1
                if has_psych:
                    psych_ps += 1
                if str(pat.get("patientsex", "")) == "2":
                    female_ps += 1
            else:
                bystander += 1
        sampled = len(results)
        ratio = round(sampled / true_ps, 3) if true_ps > 0 else None
        data[term] = {
            "status": "OK",
            "raw_total": raw_total,
            "sampled": sampled,
            "true_ps": true_ps,
            "bystander_only": bystander,
            "bystander_inflation_ratio": ratio,
            "hepatic_all_in_sample": hep_all,
            "hepatic_true_ps_in_sample": hep_ps,
            "psych_true_ps_in_sample": psych_ps,
            "female_in_true_ps": female_ps,
        }
    fp.write_text(json.dumps(data, indent=2), encoding="utf-8")
    n_ok = sum(1 for v in data.values() if v.get("status") == "OK")
    print(f"FAERS True-PS patched: {n_ok}/{len(data)} OK")
    return data


def patch_gwas_v2() -> Dict[str, Any]:
    fp = CACHE / "gwas_v2_targets.json"
    data: Dict[str, Any] = json.loads(fp.read_text(encoding="utf-8")) if fp.exists() else {}
    for gene, rec in list(data.items()):
        if rec.get("status") == "OK":
            continue
        url = f"https://www.ebi.ac.uk/gwas/rest/api/v2/associations?mapped_gene={urllib.parse.quote(gene)}&size=50"
        d = _curl_json(url, timeout=18)
        time.sleep(0.25)
        if not d or "_embedded" not in d:
            continue
        assocs = d["_embedded"].get("associations", [])
        page = d.get("page", {})
        total = int(page["totalElements"]) if "totalElements" in page and page["totalElements"] is not None else len(assocs)
        pvals: List[float] = []
        traits: List[str] = []
        for a in assocs:
            pv = a.get("pvalue")
            if pv is not None:
                try:
                    pvals.append(float(pv))
                except (TypeError, ValueError):
                    pass
            efos = a.get("efo_traits", [])
            for ef in efos:
                nm = ef.get("efo_trait")
                if nm and nm not in traits:
                    traits.append(nm)
        data[gene] = {
            "status": "OK",
            "total_associations": total,
            "sampled": len(assocs),
            "min_p": min(pvals) if pvals else None,
            "top_traits": traits[:5],
        }
    fp.write_text(json.dumps(data, indent=2), encoding="utf-8")
    n_ok = sum(1 for v in data.values() if v.get("status") == "OK")
    print(f"GWAS Catalog v2 patched: {n_ok}/{len(data)} OK")
    return data


if __name__ == "__main__":
    patch_faers()
    patch_gwas_v2()
