"""Step 2-3 - reported phytochemicals and structures from free sources.

* LOTUS  -> queried through Wikidata SPARQL (LOTUS is published in Wikidata)
* KNApSAcK -> organism search page (HTML)
* IMPPAT  -> phytochemical page for Indian medicinal plants (HTML)
* PubChem -> PUG REST for structures / identifiers
* User upload -> literature records transcribed by the team (CSV)
"""
from __future__ import annotations

import html
import re
from io import StringIO
from urllib.parse import quote

import pandas as pd

WIKIDATA_SPARQL = "https://query.wikidata.org/sparql"
KNAPSACK = "http://www.knapsackfamily.com/knapsack_core"
IMPPAT = "https://cb.imsc.res.in/imppat"
PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"

RECORD_COLS = ["name", "source_db", "source_id", "species_reported", "plant_part",
               "reference", "doi", "inchikey", "smiles", "formula", "evidence"]


def _empty():
    return pd.DataFrame(columns=RECORD_COLS)


# ----------------------------------------------------------------------------
# LOTUS via Wikidata
# ----------------------------------------------------------------------------
def lotus_wikidata(fetcher, names: list[str], include_infraspecific: bool = True) -> pd.DataFrame:
    values = " ".join(f'"{n}"' for n in names if n)
    path = "wdt:P171*" if include_infraspecific else ""
    taxon_line = f"?taxon {path} ?target ." if include_infraspecific else "BIND(?target AS ?taxon)"
    query = f"""
SELECT DISTINCT ?compound ?compoundLabel ?inchikey ?smiles ?iso ?taxonName ?ref ?refLabel ?doi WHERE {{
  VALUES ?name {{ {values} }}
  ?target wdt:P225 ?name .
  {taxon_line}
  ?taxon wdt:P225 ?taxonName .
  ?compound p:P703 ?st . ?st ps:P703 ?taxon .
  ?compound wdt:P235 ?inchikey .
  OPTIONAL {{ ?compound wdt:P233 ?smiles }}
  OPTIONAL {{ ?compound wdt:P2017 ?iso }}
  OPTIONAL {{ ?st prov:wasDerivedFrom ?d . ?d pr:P248 ?ref . OPTIONAL {{ ?ref wdt:P356 ?doi }} }}
  SERVICE wikibase:label {{ bd:serviceParam wikibase:language "en".
      ?compound rdfs:label ?compoundLabel . ?ref rdfs:label ?refLabel . }}
}}"""
    data = fetcher.get(WIKIDATA_SPARQL, {"query": query, "format": "json"}, source="lotus_wikidata",
                       headers={"Accept": "application/sparql-results+json"}, timeout=120)
    if not data:
        return _empty()
    rows = []
    for b in data.get("results", {}).get("bindings", []):
        g = lambda k: b.get(k, {}).get("value", "")
        qid = g("compound").rsplit("/", 1)[-1]
        rows.append({
            "name": g("compoundLabel") or qid,
            "source_db": "LOTUS (Wikidata)",
            "source_id": qid,
            "species_reported": g("taxonName"),
            "plant_part": "",
            "reference": g("refLabel"),
            "doi": g("doi"),
            "inchikey": g("inchikey"),
            "smiles": g("iso") or g("smiles"),
            "formula": "",
            "evidence": "database: reported occurrence",
        })
    df = pd.DataFrame(rows, columns=RECORD_COLS)
    if df.empty:
        return df
    # one row per compound, references merged
    agg = df.groupby("source_id", as_index=False).agg({
        **{c: "first" for c in RECORD_COLS if c not in ("reference", "doi", "source_id")},
        "reference": lambda s: " | ".join(sorted({x for x in s if x})),
        "doi": lambda s: " | ".join(sorted({x for x in s if x})),
    })
    return agg[RECORD_COLS]


# ----------------------------------------------------------------------------
# KNApSAcK
# ----------------------------------------------------------------------------
def _strip(cell: str) -> str:
    return html.unescape(re.sub(r"<[^>]+>", "", cell)).strip()


def knapsack(fetcher, names: list[str]) -> pd.DataFrame:
    rows = []
    for nm in names:
        txt = fetcher.get(f"{KNAPSACK}/result.php", {"sname": "organism", "word": nm},
                          source="knapsack", as_json=False)
        if not txt:
            continue
        for tr in re.findall(r"<tr[^>]*>(.*?)</tr>", txt, flags=re.S | re.I):
            cells = [_strip(c) for c in re.findall(r"<td[^>]*>(.*?)</td>", tr, flags=re.S | re.I)]
            if len(cells) >= 6 and re.fullmatch(r"C\d{8}", cells[0]):
                organism = cells[5]
                if nm.lower().split()[0] not in organism.lower():
                    continue
                rows.append({
                    "name": cells[2], "source_db": "KNApSAcK", "source_id": cells[0],
                    "species_reported": organism, "plant_part": "",
                    "reference": f"KNApSAcK {cells[0]}", "doi": "",
                    "inchikey": "", "smiles": "", "formula": cells[3],
                    "evidence": "database: reported occurrence",
                })
    df = pd.DataFrame(rows, columns=RECORD_COLS)
    return df.drop_duplicates(subset=["source_id"]) if not df.empty else df


def knapsack_structure(fetcher, cid: str) -> dict:
    """Read SMILES / InChIKey from a KNApSAcK information page."""
    txt = fetcher.get(f"{KNAPSACK}/information.php", {"word": cid}, source="knapsack", as_json=False)
    out = {}
    if not txt:
        return out
    for label, key in (("SMILES", "smiles"), ("InChIKey", "inchikey")):
        m = re.search(rf">\s*{label}\s*<.*?<td[^>]*>(.*?)</td>", txt, flags=re.S | re.I)
        if m:
            out[key] = _strip(m.group(1))
    return out


# ----------------------------------------------------------------------------
# IMPPAT (Indian Medicinal Plants)
# ----------------------------------------------------------------------------
def imppat(fetcher, names: list[str]) -> pd.DataFrame:
    rows = []
    for nm in names:
        txt = fetcher.get(f"{IMPPAT}/phytochemical/{quote(nm)}", source="imppat", as_json=False)
        if not txt or "IMPHY" not in txt:
            continue
        try:
            tables = pd.read_html(StringIO(txt))
        except Exception:
            tables = []
        for t in tables:
            cols = [str(c).lower() for c in t.columns]
            if not any("identifier" in c for c in cols):
                continue
            t.columns = cols
            idc = next(c for c in cols if "identifier" in c)
            namec = next((c for c in cols if "name" in c and "plant" not in c), idc)
            partc = next((c for c in cols if "part" in c), None)
            refc = next((c for c in cols if "reference" in c), None)
            for _, r in t.iterrows():
                rows.append({
                    "name": str(r[namec]), "source_db": "IMPPAT", "source_id": str(r[idc]),
                    "species_reported": nm,
                    "plant_part": str(r[partc]) if partc else "",
                    "reference": str(r[refc]) if refc else "", "doi": "",
                    "inchikey": "", "smiles": "", "formula": "",
                    "evidence": "database: reported occurrence",
                })
    df = pd.DataFrame(rows, columns=RECORD_COLS)
    if df.empty:
        return df
    return df.groupby(["source_id"], as_index=False).agg({
        **{c: "first" for c in RECORD_COLS if c not in ("plant_part", "reference", "source_id")},
        "plant_part": lambda s: "; ".join(sorted({x for x in s if x and x != "nan"})),
        "reference": lambda s: " | ".join(sorted({x for x in s if x and x != "nan"})),
    })[RECORD_COLS]


# ----------------------------------------------------------------------------
# PubChem
# ----------------------------------------------------------------------------
_PROPS_NEW = "MolecularFormula,MonoisotopicMass,InChIKey,SMILES,ConnectivitySMILES,IUPACName"
_PROPS_OLD = "MolecularFormula,MonoisotopicMass,InChIKey,IsomericSMILES,CanonicalSMILES,IUPACName"


def _pubchem_props(fetcher, namespace: str, value: str) -> dict:
    for props in (_PROPS_NEW, _PROPS_OLD):
        url = f"{PUBCHEM}/compound/{namespace}/{quote(value, safe='')}/property/{props}/JSON"
        d = fetcher.get(url, source="pubchem")
        if d and "PropertyTable" in d:
            p = d["PropertyTable"]["Properties"][0]
            return {
                "pubchem_cid": p.get("CID"),
                "formula": p.get("MolecularFormula", ""),
                "monoisotopic_mass": float(p.get("MonoisotopicMass") or 0) or None,
                "inchikey": p.get("InChIKey", ""),
                "smiles": p.get("SMILES") or p.get("IsomericSMILES") or p.get("ConnectivitySMILES")
                          or p.get("CanonicalSMILES") or "",
                "iupac": p.get("IUPACName", ""),
            }
    return {}


def pubchem_by_name(fetcher, name: str) -> dict:
    return _pubchem_props(fetcher, "name", name) if name else {}


def pubchem_by_inchikey(fetcher, key: str) -> dict:
    return _pubchem_props(fetcher, "inchikey", key) if key else {}


def pubchem_by_smiles(fetcher, smi: str) -> dict:
    if not smi:
        return {}
    url = f"{PUBCHEM}/compound/smiles/property/{_PROPS_NEW}/JSON"
    d = fetcher.get(url, {"smiles": smi}, source="pubchem")
    if d and "PropertyTable" in d:
        return _pubchem_props(fetcher, "cid", str(d["PropertyTable"]["Properties"][0]["CID"]))
    return {}


# ----------------------------------------------------------------------------
# Team literature records (CSV upload)
# ----------------------------------------------------------------------------
def from_upload(df: pd.DataFrame) -> pd.DataFrame:
    """Accept any CSV with at least a 'name' or 'smiles' column."""
    d = df.copy()
    d.columns = [c.strip().lower() for c in d.columns]
    if "name" not in d.columns and "smiles" not in d.columns:
        raise ValueError("Uploaded file needs a 'name' and/or 'smiles' column.")
    for c in RECORD_COLS:
        if c not in d.columns:
            d[c] = ""
    d["source_db"] = d["source_db"].replace("", "Literature (team upload)").fillna("Literature (team upload)")
    d["evidence"] = d["evidence"].replace("", "literature: transcribed").fillna("literature: transcribed")
    return d[RECORD_COLS].fillna("").astype(str)
