"""Known bioactivity (ChEMBL) and literature evidence (Europe PMC). Both free, no key."""
from __future__ import annotations

from urllib.parse import quote

CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"


# ---------------------------------------------------------------------------
# ChEMBL
# ---------------------------------------------------------------------------
def chembl_id_for_inchikey(fetcher, inchikey: str) -> str:
    d = fetcher.get(f"{CHEMBL}/molecule.json",
                    {"molecule_structures__standard_inchi_key": inchikey, "limit": 1}, source="chembl")
    mols = (d or {}).get("molecules", [])
    return mols[0]["molecule_chembl_id"] if mols else ""


def chembl_similar(fetcher, smiles: str, threshold: int = 85, limit: int = 10) -> list[dict]:
    d = fetcher.get(f"{CHEMBL}/similarity/{quote(smiles, safe='')}/{threshold}.json",
                    {"limit": limit}, source="chembl", timeout=90)
    return [{"chembl_id": m["molecule_chembl_id"], "similarity": float(m.get("similarity", 0)),
             "pref_name": m.get("pref_name") or ""} for m in (d or {}).get("molecules", [])]


def chembl_activities(fetcher, chembl_id: str, limit: int = 200) -> list[dict]:
    d = fetcher.get(f"{CHEMBL}/activity.json",
                    {"molecule_chembl_id": chembl_id, "pchembl_value__isnull": "false", "limit": limit},
                    source="chembl", timeout=90)
    out = []
    for a in (d or {}).get("activities", []):
        out.append({
            "chembl_id": chembl_id,
            "target": a.get("target_pref_name") or "",
            "target_chembl_id": a.get("target_chembl_id") or "",
            "organism": a.get("target_organism") or "",
            "type": a.get("standard_type") or "",
            "value": a.get("standard_value"),
            "units": a.get("standard_units") or "",
            "pchembl": float(a["pchembl_value"]) if a.get("pchembl_value") else None,
            "assay": (a.get("assay_description") or "")[:160],
            "document": a.get("document_chembl_id") or "",
        })
    return out


def compound_bioactivity(fetcher, cid: str, name: str, inchikey: str, smiles: str,
                         use_similar: bool, sim_threshold: int) -> list[dict]:
    """Exact compound first; optionally close analogues (marked as such)."""
    rows = []
    exact = chembl_id_for_inchikey(fetcher, inchikey)
    if exact:
        for a in chembl_activities(fetcher, exact):
            rows.append({"compound_id": cid, "name": name, "basis": "exact compound", "similarity": 1.0, **a})
    if use_similar:
        for s in chembl_similar(fetcher, smiles, sim_threshold):
            if s["chembl_id"] == exact:
                continue
            for a in chembl_activities(fetcher, s["chembl_id"], limit=60):
                rows.append({"compound_id": cid, "name": name,
                             "basis": f"analogue {s['pref_name'] or s['chembl_id']}",
                             "similarity": round(s["similarity"] / 100, 3), **a})
    return rows


# ---------------------------------------------------------------------------
# Europe PMC
# ---------------------------------------------------------------------------
def literature(fetcher, compound: str, species_names: list[str], extra_term: str = "") -> dict:
    sp = " OR ".join(f'"{s}"' for s in species_names if s)
    q = f'"{compound}" AND ({sp})'
    if extra_term:
        q += f" AND ({extra_term})"
    d = fetcher.get(EPMC, {"query": q, "format": "json", "pageSize": 5, "resultType": "lite",
                           "sort": "CITED desc"}, source="europepmc")
    res = (d or {}).get("resultList", {}).get("result", [])
    papers = [f"{r.get('authorString', '')[:40]} ({r.get('pubYear', '')}) {r.get('title', '')[:120]}"
              f" [{'doi:' + r['doi'] if r.get('doi') else 'PMID:' + str(r.get('pmid', ''))}]" for r in res]
    return {"epmc_hits": int((d or {}).get("hitCount", 0)) if d else None,
            "epmc_top_papers": " || ".join(papers),
            "epmc_query": q}
