"""Network pharmacology: compound targets (ChEMBL) x disease targets (Open Targets) x PPI/enrichment (STRING)."""
from __future__ import annotations

import pandas as pd

OT = "https://api.platform.opentargets.org/api/v4/graphql"
STRING = "https://string-db.org/api/json"
CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"


def disease_search(fetcher, text: str) -> list[dict]:
    q = """query($q:String!){ search(queryString:$q, entityNames:["disease"], page:{index:0,size:10}){
             hits{ id name description } } }"""
    d = fetcher.post(OT, json_body={"query": q, "variables": {"q": text}}, source="opentargets")
    return [{"id": h["id"], "name": h["name"]} for h in ((d or {}).get("data") or {}).get("search", {}).get("hits", [])]


def disease_targets(fetcher, efo_id: str, max_targets: int = 2000) -> pd.DataFrame:
    q = """query($id:String!,$i:Int!,$s:Int!){ disease(efoId:$id){ name
             associatedTargets(page:{index:$i,size:$s}){ count rows{ score target{ id approvedSymbol approvedName } } } } }"""
    rows, i, size = [], 0, 500
    while len(rows) < max_targets:
        d = fetcher.post(OT, json_body={"query": q, "variables": {"id": efo_id, "i": i, "s": size}},
                         source="opentargets", timeout=120)
        at = (((d or {}).get("data") or {}).get("disease") or {}).get("associatedTargets") or {}
        batch = at.get("rows", [])
        rows += [{"gene": r["target"]["approvedSymbol"], "ensembl": r["target"]["id"],
                  "target_name": r["target"]["approvedName"], "ot_score": round(r["score"], 4)} for r in batch]
        if len(batch) < size or len(rows) >= at.get("count", 0):
            break
        i += 1
    return pd.DataFrame(rows)


def chembl_target_genes(fetcher, target_chembl_id: str) -> dict:
    d = fetcher.get(f"{CHEMBL}/target/{target_chembl_id}.json", source="chembl") or {}
    genes = []
    for comp in d.get("target_components", []) or []:
        for syn in comp.get("target_component_synonyms", []) or []:
            if syn.get("syn_type") == "GENE_SYMBOL" and syn.get("component_synonym"):
                genes.append(syn["component_synonym"].upper())
                break
    return {"target_chembl_id": target_chembl_id, "target_type": d.get("target_type", ""),
            "organism": d.get("organism", ""), "genes": sorted(set(genes))}


def string_network(fetcher, genes: list[str], species: int = 9606, required_score: int = 400) -> pd.DataFrame:
    if len(genes) < 2:
        return pd.DataFrame()
    d = fetcher.post(f"{STRING}/network", data={"identifiers": "\r".join(genes), "species": species,
                                                  "required_score": required_score,
                                                  "caller_identity": "PhytoProfiler"}, source="string")
    if not isinstance(d, list):
        return pd.DataFrame()
    df = pd.DataFrame(d)
    if df.empty:
        return df
    df = df.rename(columns={"preferredName_A": "a", "preferredName_B": "b", "score": "combined_score"})
    return df[["a", "b", "combined_score"]].drop_duplicates()


def string_enrichment(fetcher, genes: list[str], species: int = 9606) -> pd.DataFrame:
    if len(genes) < 2:
        return pd.DataFrame()
    d = fetcher.post(f"{STRING}/enrichment", data={"identifiers": "\r".join(genes), "species": species,
                                                     "caller_identity": "PhytoProfiler"}, source="string")
    if not isinstance(d, list):
        return pd.DataFrame()
    df = pd.DataFrame(d)
    if df.empty:
        return df
    keep = ["category", "term", "description", "number_of_genes", "number_of_genes_in_background", "fdr",
            "inputGenes"]
    df = df[[c for c in keep if c in df]]
    if "inputGenes" in df:
        df["inputGenes"] = df["inputGenes"].apply(lambda x: ", ".join(x) if isinstance(x, list) else x)
    return df.sort_values("fdr")
