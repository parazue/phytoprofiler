"""Step 9 - pathway hypotheses from KEGG REST (free for academic use)."""
from __future__ import annotations

from urllib.parse import quote

KEGG = "https://rest.kegg.jp"


def _lines(txt):
    return [l.split("\t") for l in (txt or "").strip().splitlines() if "\t" in l]


def kegg_compound(fetcher, name: str, formula: str) -> dict:
    """Exact-name match first; formula-only match is reported as weak."""
    if name:
        for cid, names in _lines(fetcher.get(f"{KEGG}/find/compound/{quote(name)}", source="kegg", as_json=False)):
            if name.lower() in [n.strip().lower() for n in names.split(";")]:
                return {"kegg_id": cid.replace("cpd:", ""), "kegg_match": "exact name"}
    if formula:
        hits = _lines(fetcher.get(f"{KEGG}/find/compound/{formula}/formula", source="kegg", as_json=False))
        hits = [h for h in hits if h[1].strip() == formula]
        if hits:
            return {"kegg_id": "; ".join(h[0].replace("cpd:", "") for h in hits[:5]),
                    "kegg_match": f"formula only ({len(hits)} isomers) - weak"}
    return {"kegg_id": "", "kegg_match": "none"}


_pathway_names: dict = {}


def pathway_names(fetcher) -> dict:
    global _pathway_names
    if not _pathway_names:
        for pid, nm in _lines(fetcher.get(f"{KEGG}/list/pathway", source="kegg", as_json=False)):
            _pathway_names[pid.replace("path:", "").replace("map", "")] = nm
    return _pathway_names


def kegg_pathways(fetcher, kegg_id: str) -> list[tuple[str, str]]:
    names = pathway_names(fetcher)
    out = []
    for kid in kegg_id.split("; ")[:1]:  # only the first/best KEGG id
        for _, p in _lines(fetcher.get(f"{KEGG}/link/pathway/cpd:{kid}", source="kegg", as_json=False)):
            p = p.replace("path:", "")
            if p.startswith("map"):
                out.append((p, names.get(p[3:], "")))
    return out
