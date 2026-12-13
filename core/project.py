"""Team project folders: save / load / export everything for one plant."""
from __future__ import annotations

import datetime as _dt
import io
import json
import platform
import re
import zipfile
from pathlib import Path

import pandas as pd

PROJECTS = Path("projects")
TABLES = ["raw_records", "library", "excluded", "suspects", "pathways", "datasets",
          "scaffold_table", "edges", "feature_matches", "candidates",
          "bioactivity", "msms_matches", "stats_results", "compound_targets", "disease_targets",
          "netpharm_edges", "ppi", "enrichment"]
# methodology-bearing content lives only inside the encrypted 'project.enc' (settings, parameters, access log)
ENC_NAME = "project.enc"


def slug(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", name.strip()).strip("_") or "project"


def _pack_meta(meta: dict, state: dict, key: str | None) -> bytes:
    from .security import encrypt
    log = state.get("access_log")
    blob = {"meta": meta, "access_log": log.to_dict("records") if isinstance(log, pd.DataFrame) else []}
    return encrypt(json.dumps(blob, default=str).encode("utf-8"), key)


def _unpack_meta(data: bytes, key: str | None) -> tuple[dict, pd.DataFrame]:
    from .security import decrypt
    blob = json.loads(decrypt(data, key).decode("utf-8"))
    if "meta" not in blob:                      # old plain project.json
        return blob, pd.DataFrame()
    return blob["meta"], pd.DataFrame(blob.get("access_log", []))


def list_projects(base: Path = PROJECTS, all_owners: bool = False) -> list[str]:
    """Project names relative to base; with all_owners, 'owner/project' for every user folder."""
    base.mkdir(parents=True, exist_ok=True)
    marker = lambda d: (d / ENC_NAME).exists() or (d / "project.json").exists()
    if all_owners:
        return sorted(f"{o.name}/{p.name}" for o in base.iterdir() if o.is_dir()
                      for p in o.iterdir() if p.is_dir() and marker(p))
    return sorted(p.name for p in base.iterdir() if p.is_dir() and marker(p))


def save(state: dict, meta: dict, base: Path = PROJECTS, key: str | None = None) -> Path:
    d = base / slug(meta["species"])
    d.mkdir(parents=True, exist_ok=True)
    for t in TABLES:
        df = state.get(t)
        if isinstance(df, pd.DataFrame):
            df.to_csv(d / f"{t}.csv", index=False)
    meta = {**meta, "saved_utc": _dt.datetime.utcnow().isoformat(timespec="seconds")}
    (d / ENC_NAME).write_bytes(_pack_meta(meta, state, key))
    (d / "project.json").unlink(missing_ok=True)
    return d


def _clean(df: pd.DataFrame) -> pd.DataFrame:
    return df.rename(columns={"alkaloid_final": "focus_final", "alkaloid_suggestion": "focus_suggestion"})


def load(name: str, base: Path = PROJECTS, key: str | None = None) -> tuple[dict, dict]:
    d = base / name
    if (d / ENC_NAME).exists():
        meta, log = _unpack_meta((d / ENC_NAME).read_bytes(), key)
    else:
        meta, log = json.loads((d / "project.json").read_text(encoding="utf-8")), pd.DataFrame()
    state = {"access_log": log}
    for t in TABLES:
        f = d / f"{t}.csv"
        if f.exists():
            state[t] = _clean(pd.read_csv(f, keep_default_na=False))
    return state, meta


def software_versions() -> dict:
    v = {"python": platform.python_version()}
    for mod in ("rdkit", "pandas", "numpy", "scipy", "sklearn", "networkx", "streamlit", "plotly"):
        try:
            m = __import__(mod)
            v[mod] = getattr(m, "__version__", "")
        except Exception:  # noqa: BLE001
            v[mod] = "not installed"
    try:
        from rdkit import rdBase
        v["rdkit"] = rdBase.rdkitVersion
    except Exception:  # noqa: BLE001
        pass
    return v


def _focus(s: dict) -> str:
    from .classify import focus_label
    return focus_label(s.get("focus_sel"))


def _stats_text(st: dict | None) -> str:
    if not st:
        return "Not performed."
    return (f"Features were filtered (sample/blank ratio >= {st['blank_ratio']}, presence >= {st['min_presence']:.0%} "
            f"in at least one group, QC RSD <= {st['qc_rsd']:.0%} when >= 3 QCs), missing values imputed "
            f"({st['imputation']}), normalized ({st['normalization']}), transformed ({st['transformation']}) and "
            f"scaled ({st['scaling']}). PCA and PLS-DA ({st['plsda_components']} components; stratified k-fold "
            f"cross-validation; {st['permutations']} permutations) were computed with scikit-learn. Group "
            f"differences were tested with {st['test']} and Benjamini-Hochberg FDR (FDR <= {st['fdr']}, "
            f"|log2FC| >= {st['log2fc']}).")


def methods_text(meta: dict, state: dict) -> str:
    lib = state.get("library")
    n_raw = len(state.get("raw_records", [])) if isinstance(state.get("raw_records"), pd.DataFrame) else 0
    n_lib = len(lib) if isinstance(lib, pd.DataFrame) else 0
    n_exc = len(state.get("excluded", [])) if isinstance(state.get("excluded"), pd.DataFrame) else 0
    n_alk = int((lib["focus_final"] == True).sum()) if isinstance(lib, pd.DataFrame) and "focus_final" in lib else 0  # noqa: E712
    s = meta.get("settings", {})
    v = software_versions()
    sources = ", ".join(meta.get("sources_used", []))
    return f"""# Methods (auto-generated by PhytoProfiler)

Generated: {_dt.datetime.utcnow().isoformat(timespec='seconds')} UTC
Plant: *{meta.get('species')}*  (accepted name: {meta.get('taxonomy', {}).get('accepted_name', 'n/a')}; GBIF key {meta.get('taxonomy', {}).get('accepted_key', 'n/a')})
Names searched (accepted + synonyms): {', '.join(meta.get('search_names', []))}

## Data retrieval
Reported phytochemicals were retrieved from {sources or 'n/a'}. Records were kept with their source
database identifiers and references. {n_raw} raw records were retrieved. Structures were obtained from the
source record where available, otherwise from PubChem (PUG REST) by InChIKey or compound name.
Database access dates and every request URL are listed in access_log.csv.

## Standardization
Structures were standardized with RDKit {v.get('rdkit')} (sanitization, rdMolStandardize cleanup,
largest organic fragment, neutralization where possible). Stereochemistry was retained.
Records were deduplicated on the standard InChIKey. {n_lib} unique structures were retained and
{n_exc} records were excluded or left unresolved (excluded.csv).

## Classification
Chemical classes were assigned with NPClassifier (GNPS2 web API){' and ClassyFire' if s.get('use_classyfire') else ''}.
Compounds matching the focus class ({_focus(s)}) were suggested from the classifier output and reviewed
manually; {n_alk} compounds were confirmed. {'All downstream analyses used this focus subset.' if s.get('focus_all_steps', True) and n_alk else ''} Records from related species of the same genus, where added,
are flagged as genus-level context and are not treated as reported constituents.

## Descriptors, chemical space and similarity
Descriptors (MW, exact mass, Crippen logP, TPSA, HBD, HBA, rotatable bonds, rings, Fsp3) were computed in RDKit.
Descriptors were z-scaled before PCA (scikit-learn {v.get('sklearn')}). Morgan fingerprints
(radius {s.get('fp_radius', 2)}, {s.get('fp_bits', 2048)} bits) were compared by Tanimoto similarity;
average-linkage hierarchical clustering was applied to 1 - Tanimoto distance. Network edges were drawn at
Tanimoto >= {s.get('sim_cutoff', 0.7)}. Bemis-Murcko scaffolds were computed in RDKit.

## Spectral suspect library
Theoretical m/z values were computed for {', '.join(s.get('adducts', []))} using monoisotopic masses
(proton mass 1.007276 Da). MassBank Europe was queried by InChIKey for experimental spectra. Predicted spectra
(CFM-ID) are kept separate from measured spectra.

## Literature and bioactivity
Co-mention of each compound with the plant name or synonyms was counted in Europe PMC. Known bioactivities
were retrieved from ChEMBL by exact InChIKey and, where selected, for close analogues (Tanimoto similarity
threshold set in the app); analogue data are labelled and treated as hypotheses.

## Drug-likeness
QED, Lipinski, Veber, Egan and Ghose rules and PAINS/Brenk/NIH substructure alerts were computed in RDKit.

## MS/MS matching (if used)
Experimental MS/MS spectra were compared with reference spectra by cosine similarity on square-root
intensities after removing peaks below 1% and the precursor region. Matches to measured library spectra are
reported as MSI level 2; matches to predicted spectra and precursor-only matches as level 3.

## Statistical analysis (if used)
{_stats_text(s.get('stats'))}

## Network pharmacology (if used)
ChEMBL targets meeting the pChEMBL threshold were mapped to human gene symbols and intersected with
targets associated with {s.get('disease', {}).get('name', 'the selected disease')} in Open Targets
({s.get('disease', {}).get('id', '')}). Protein-protein interactions and functional enrichment of the overlapping
targets were obtained from STRING. These are computational hypotheses.

## Pathways
KEGG compound IDs were matched by exact name (or formula, flagged as weak) and linked to KEGG reference
pathways. These links are hypotheses and do not show pathway activity in the plant.

## Limitations
Database records establish reported occurrence, not presence or abundance in a given plant batch.
Predicted spectra are not measured spectra. Chemical similarity networks are not experimental molecular
networks. Precursor-mass matches are MSI level 3 (putative) annotations at most.

## Software
{json.dumps(v, indent=2)}
"""


def export_zip(state: dict, meta: dict, sdf_text: str | None, *, key: str | None = None,
               include_methods: bool = False, exported_by: str = "") -> bytes:
    buf = io.BytesIO()
    stamp = _dt.datetime.utcnow().strftime("%Y-%m-%d %H:%M UTC")
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for t in TABLES:
            df = state.get(t)
            if isinstance(df, pd.DataFrame) and not df.empty:
                z.writestr(f"{t}.csv", df.to_csv(index=False))
        if sdf_text:
            z.writestr("library.sdf", sdf_text)
        full = state.get("library_full")
        if isinstance(full, pd.DataFrame) and not full.empty:
            z.writestr("library_full.csv", full.to_csv(index=False))
        for k in ("similarity_matrix", "descriptor_matrix"):
            df = state.get(k)
            if isinstance(df, pd.DataFrame):
                z.writestr(f"{k}.csv", df.to_csv())
        if state.get("graphml"):
            z.writestr("similarity_network.graphml", state["graphml"])
        if state.get("cfmid"):
            z.writestr("cfmid_batch_input.txt", state["cfmid"])
        if include_methods:
            z.writestr("METHODS.md", methods_text(meta, state))
        z.writestr(ENC_NAME, _pack_meta({**meta, "exported_by": exported_by, "exported_utc": stamp}, state, key))
        z.writestr("CONFIDENTIAL.txt",
                   f"PhytoProfiler export - {meta.get('species', '')}\nExported by: {exported_by or 'n/a'}\n"
                   f"Date: {stamp}\n\nConfidential research data of the owning research group. Project settings "
                   f"and methodology are stored encrypted in {ENC_NAME} and can only be opened in the group's "
                   f"PhytoProfiler.\n")
    return buf.getvalue()


ZIP_ALLOWED = ({f"{t}.csv" for t in TABLES} | {"library_full.csv", "library.sdf", "similarity_matrix.csv",
               "descriptor_matrix.csv", "similarity_network.graphml", "cfmid_batch_input.txt", "METHODS.md",
               ENC_NAME, "project.json", "CONFIDENTIAL.txt", "access_log.csv"})


def load_zip(data: bytes, key: str | None = None) -> tuple[dict, dict]:
    """Restore a project from the 'Everything (ZIP)' export (checked for unsafe content)."""
    from .security import safe_zip
    z = safe_zip(data, ZIP_ALLOWED)
    names = set(z.namelist())
    if ENC_NAME in names:
        meta, log = _unpack_meta(z.read(ENC_NAME), key)
    elif "project.json" in names:
        meta, log = json.loads(z.read("project.json").decode("utf-8")), pd.DataFrame()
    else:
        raise ValueError("Not a PhytoProfiler project ZIP.")
    state = {"access_log": log}
    for t in TABLES + ["library_full"]:
        if f"{t}.csv" in names:
            state[t] = _clean(pd.read_csv(io.BytesIO(z.read(f"{t}.csv")), keep_default_na=False))
    if "library_full" in state:
        state["library"] = state.pop("library_full")
    if not meta.get("species"):
        raise ValueError("Not a PhytoProfiler project ZIP.")
    return state, meta
