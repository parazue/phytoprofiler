"""Shared pipeline used by both the Streamlit app and the batch command line (cli.py)."""
from __future__ import annotations

from typing import Callable, Optional

import pandas as pd

from . import chem, classify, sources, spectra

Progress = Optional[Callable[[int, int, str], None]]


def _run(fetcher, func, items, workers, progress: Progress, label: str) -> list:
    items = list(items)
    out = [None] * len(items)
    for n, (i, res) in enumerate(fetcher.pmap(func, items, workers), 1):
        out[i] = res
        if progress:
            progress(n, len(items), label)
    return out


# ---------------------------------------------------------------------------
def retrieve(fetcher, names: list[str], *, lotus=True, infraspecific=True, knapsack=True, imppat=True,
             upload: pd.DataFrame | None = None, log: Callable[[str], None] | None = None,
             genus_fallback: int = 0):
    """Search species names; if fewer than `genus_fallback` records, add genus-level records
    (other species of the same genus), clearly marked as context-only evidence."""
    parts, used = [], []
    steps = [(lotus, "LOTUS (Wikidata)", lambda: sources.lotus_wikidata(fetcher, names, infraspecific)),
             (knapsack, "KNApSAcK", lambda: sources.knapsack(fetcher, names)),
             (imppat, "IMPPAT", lambda: sources.imppat(fetcher, names))]
    for on, label, fn in steps:
        if not on:
            continue
        d = fn()
        parts.append(d)
        used.append(label)
        if log:
            log(f"{label}: {len(d)} records")
    if upload is not None and not upload.empty:
        d = sources.from_upload(upload)
        parts.append(d)
        used.append("Team literature upload")
        if log:
            log(f"Upload: {len(d)} records")
    parts = [p for p in parts if p is not None and not p.empty]
    n_species = sum(len(p) for p in parts)
    genus = names[0].split()[0] if names and names[0].strip() else ""
    if genus_fallback and n_species < genus_fallback and genus and " " in names[0].strip():
        seen = {(r.source_db, r.source_id) for p in parts for r in p.itertuples()}
        gparts = []
        if lotus:
            gparts.append(sources.lotus_wikidata(fetcher, [genus], True))
        if knapsack:
            gparts.append(sources.knapsack(fetcher, [genus]))
        g = pd.concat([x for x in gparts if x is not None and not x.empty], ignore_index=True) if gparts else None
        if g is not None and not g.empty:
            g = g[[(r.source_db, r.source_id) not in seen for r in g.itertuples()]]
            g["evidence"] = "genus-level (related species) - context only"
            parts.append(g)
            used.append(f"Genus fallback ({genus})")
            if log:
                log(f"Only {n_species} species-level records; added {len(g)} genus-level records for {genus}")
    raw = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=sources.RECORD_COLS)
    if not raw.empty:
        raw.insert(0, "record_id", [f"R{i + 1:05d}" for i in range(len(raw))])
        raw = raw.fillna("").astype(str)
    return raw, used


# ---------------------------------------------------------------------------
def resolve_record(fetcher, r: dict) -> dict:
    """Network part of structure resolution (safe to run in a worker thread)."""
    r.setdefault("structure_source", "")
    pc = {}
    if not r.get("smiles"):
        if r.get("inchikey"):
            pc = sources.pubchem_by_inchikey(fetcher, r["inchikey"])
        if not pc and r.get("source_db") == "KNApSAcK":
            ks = sources.knapsack_structure(fetcher, r["source_id"])
            r["smiles"] = ks.get("smiles", "")
            r["inchikey"] = r.get("inchikey") or ks.get("inchikey", "")
            r["structure_source"] = "KNApSAcK" if r["smiles"] else ""
        if not r.get("smiles") and not pc:
            pc = sources.pubchem_by_name(fetcher, r.get("name", ""))
            if pc:
                r["structure_source"] = "PubChem (name match - verify)"
        if pc and not r.get("smiles"):
            r["smiles"] = pc.get("smiles", "")
            if not r.get("structure_source"):
                r["structure_source"] = "PubChem"
    else:
        r["structure_source"] = r.get("source_db", "")
        if r.get("inchikey"):
            pc = sources.pubchem_by_inchikey(fetcher, r["inchikey"])
    r["pubchem_cid"] = pc.get("pubchem_cid", "") if pc else ""
    return r


def curate(fetcher, raw: pd.DataFrame, species: str, prefix: str = "CMP", workers: int = 4,
           progress: Progress = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    raw_dicts = [r.to_dict() for _, r in raw.iterrows()]
    recs = _run(fetcher, lambda r: resolve_record(fetcher, r), raw_dicts, workers, progress, "Resolving structures")
    recs = [r if isinstance(r, dict) and "_error" not in r else d for r, d in zip(recs, raw_dicts)]
    for r in recs:  # RDKit in the main thread
        r.update(chem.standardize(r.get("smiles", "")))
    allr = pd.DataFrame(recs).fillna("")
    for c in ("structure_source", "pubchem_cid"):
        if c not in allr:
            allr[c] = ""
    ok = allr[allr["std_status"] == "ok"]
    excluded = allr[allr["std_status"] != "ok"][["record_id", "name", "source_db", "source_id", "smiles",
                                                 "std_status"]]
    join = lambda s: " | ".join(sorted({str(x) for x in s if str(x) not in ("", "nan")}))
    lib = ok.groupby("std_inchikey", sort=False).agg(
        name=("name", "first"), synonyms=("name", join), source_db=("source_db", join),
        source_ids=("source_id", join), species_reported=("species_reported", join),
        plant_part=("plant_part", join), reference=("reference", join), doi=("doi", join),
        pubchem_cid=("pubchem_cid", join), structure_source=("structure_source", join),
        std_smiles=("std_smiles", "first"), std_notes=("std_notes", join),
        record_ids=("record_id", join), evidence=("evidence", join)).reset_index()
    lib["species_level"] = ~lib["evidence"].str.contains("genus-level") | lib["evidence"].str.contains(r"database: reported|literature")
    lib.insert(0, "compound_id", [f"{prefix}{i + 1:04d}" for i in range(len(lib))])
    lib["n_sources"] = lib["source_db"].str.count(r"\|") + 1
    lib["species"] = species
    if not lib.empty:
        desc = pd.DataFrame([chem.descriptors(s) for s in lib["std_smiles"]])
        scf = pd.DataFrame([chem.scaffolds(s) for s in lib["std_smiles"]])
        lib = pd.concat([lib, desc, scf], axis=1)
        lib["skeleton_key"] = lib["std_inchikey"].str[:14]
        dup = lib["skeleton_key"].duplicated(keep=False)
        lib.loc[dup, "std_notes"] = (lib.loc[dup, "std_notes"] + "; stereoisomer of another entry").str.strip("; ")
    return lib, excluded


# ---------------------------------------------------------------------------
def classify_library(fetcher, lib: pd.DataFrame, use_classyfire: bool = False, workers: int = 4,
                     progress: Progress = None, focus_sel: dict | None = None) -> pd.DataFrame:
    def _cls(row):
        d = classify.npclassifier(fetcher, row[0])
        if use_classyfire:
            d.update(classify.classyfire(fetcher, row[1]))
        return d
    res = _run(fetcher, _cls, list(zip(lib["std_smiles"], lib["std_inchikey"])), workers, progress, "Classifying")
    cls = pd.DataFrame([r if r and "_error" not in r else {"npc_status": "failed"} for r in res])
    lib = lib.drop(columns=[c for c in cls.columns if c in lib.columns])
    lib = pd.concat([lib.reset_index(drop=True), cls], axis=1)
    lib = classify.apply_focus(lib, focus_sel)
    if "review_note" not in lib:
        lib["review_note"] = ""
    return lib


def massbank(fetcher, lib: pd.DataFrame, workers: int = 4, progress: Progress = None) -> pd.DataFrame:
    res = _run(fetcher, lambda k: spectra.massbank_lookup(fetcher, k), lib["std_inchikey"].tolist(), workers,
               progress, "MassBank")
    mb = pd.DataFrame([r if r and "_error" not in r else {"massbank_n": 0, "massbank_status": "failed"} for r in res])
    mb.insert(0, "compound_id", lib["compound_id"].tolist())
    out = lib.drop(columns=[c for c in mb.columns if c != "compound_id" and c in lib]).merge(mb, on="compound_id",
                                                                                             how="left")
    out["spectrum_status"] = (out["massbank_n"].fillna(0) > 0).map(
        {True: "measured (MassBank)", False: "none found - predict (CFM-ID)"})
    return out


def working_set(lib: pd.DataFrame, focus_sel: dict | None, apply: bool = True) -> pd.DataFrame:
    """The compound subset every downstream step uses."""
    if not apply or classify.sel_empty(focus_sel) or "focus_final" not in lib:
        return lib
    return lib[lib["focus_final"].astype(str).str.lower() == "true"]

