"""Step 1 - plant identity via the GBIF Backbone Taxonomy (free, no key)."""
from __future__ import annotations

GBIF = "https://api.gbif.org/v1"


def resolve_species(fetcher, name: str) -> dict:
    """Match a name to GBIF, follow synonyms to the accepted name, list synonyms."""
    out = {"query": name, "matched": False}
    m = fetcher.get(f"{GBIF}/species/match", {"name": name, "verbose": "false"}, source="gbif")
    if not m or m.get("matchType") == "NONE":
        return out
    out.update({
        "matched": True,
        "match_type": m.get("matchType"),
        "confidence": m.get("confidence"),
        "usage_key": m.get("usageKey"),
        "scientific_name": m.get("scientificName"),
        "canonical_name": m.get("canonicalName"),
        "status": m.get("status"),
        "rank": m.get("rank"),
        "kingdom": m.get("kingdom"), "phylum": m.get("phylum"),
        "order": m.get("order"), "family": m.get("family"), "genus": m.get("genus"),
    })
    accepted_key = m.get("acceptedUsageKey") or m.get("usageKey")
    acc = fetcher.get(f"{GBIF}/species/{accepted_key}", source="gbif") or {}
    out["accepted_key"] = accepted_key
    out["accepted_name"] = acc.get("canonicalName") or m.get("canonicalName")
    out["accepted_authorship"] = acc.get("scientificName")
    syn = fetcher.get(f"{GBIF}/species/{accepted_key}/synonyms", {"limit": 200}, source="gbif") or {}
    names = []
    for s in syn.get("results", []):
        cn = s.get("canonicalName")
        if cn and cn not in names and cn != out["accepted_name"]:
            names.append(cn)
    out["synonyms"] = names
    vern = fetcher.get(f"{GBIF}/species/{accepted_key}/vernacularNames", {"limit": 50}, source="gbif") or {}
    out["vernacular"] = sorted({v.get("vernacularName") for v in vern.get("results", [])
                                if v.get("language") in ("eng", "en", None) and v.get("vernacularName")})[:15]
    return out
