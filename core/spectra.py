"""Steps 8 and 11 - suspect list (adduct m/z), MassBank lookup, feature matching."""
from __future__ import annotations

from urllib.parse import quote

import numpy as np
import pandas as pd

PROTON = 1.00727646688
ELECTRON = 0.00054858

# name: (mass shift added to M, charge, polarity)
ADDUCTS = {
    "[M+H]+": (PROTON, 1, "pos"),
    "[M+Na]+": (22.98922070, 1, "pos"),
    "[M+K]+": (38.96315790, 1, "pos"),
    "[M+NH4]+": (18.03382555, 1, "pos"),
    "[M+H-H2O]+": (PROTON - 18.01056468, 1, "pos"),
    "[M+2H]2+": (2 * PROTON, 2, "pos"),
    "[M]+": (-ELECTRON, 1, "pos"),          # permanently charged cations (e.g. quaternary ammonium)
    "[M-H]-": (-PROTON, 1, "neg"),
    "[M+HCOO]-": (44.99820285, 1, "neg"),
    "[M+Cl]-": (34.96940126, 1, "neg"),
}
DEFAULT_ADDUCTS = ["[M+H]+", "[M+Na]+", "[M-H]-"]

MASSBANK_API = "https://massbank.eu/MassBank-api/records"


def adduct_mz(exact_mass: float, adduct: str, formal_charge: int = 0) -> float | None:
    if exact_mass is None or np.isnan(exact_mass):
        return None
    shift, z, _ = ADDUCTS[adduct]
    if formal_charge > 0:
        # RDKit exact mass of a cation already lacks electrons; only [M]+ applies
        if adduct != "[M]+":
            return None
        return round(exact_mass, 6)
    if adduct == "[M]+":
        return None
    return round((exact_mass + shift) / z, 6)


def suspect_table(lib: pd.DataFrame, adducts: list[str]) -> pd.DataFrame:
    rows = []
    for _, r in lib.iterrows():
        for a in adducts:
            mz = adduct_mz(float(r.get("exact_mass", np.nan) or np.nan), a, int(r.get("formal_charge", 0) or 0))
            if mz is None:
                continue
            rows.append({"compound_id": r["compound_id"], "name": r["name"], "formula": r.get("formula_rdkit", ""),
                         "inchikey": r.get("std_inchikey", ""), "adduct": a, "polarity": ADDUCTS[a][2],
                         "theoretical_mz": mz})
    return pd.DataFrame(rows)


def massbank_lookup(fetcher, inchikey: str) -> dict:
    d = fetcher.get(MASSBANK_API, {"inchi_key": inchikey}, source="massbank", timeout=60, retries=2)
    recs = []
    if isinstance(d, dict):
        recs = d.get("data") or d.get("records") or d.get("results") or []
    elif isinstance(d, list):
        recs = d
    acc, modes, ces = [], set(), set()
    for rec in recs:
        if not isinstance(rec, dict):
            continue
        a = rec.get("accession") or rec.get("ACCESSION") or rec.get("id")
        if a:
            acc.append(str(a))
        ac = rec.get("acquisition") or {}
        ms = (ac.get("mass_spectrometry") or {}) if isinstance(ac, dict) else {}
        for sub in (ms.get("subtags") or []) if isinstance(ms, dict) else []:
            if isinstance(sub, dict) and sub.get("subtag") == "ION_MODE":
                modes.add(sub.get("value"))
            if isinstance(sub, dict) and sub.get("subtag") == "COLLISION_ENERGY":
                ces.add(sub.get("value"))
    return {
        "massbank_n": len(acc),
        "massbank_accessions": "; ".join(acc[:20]),
        "massbank_ion_modes": "; ".join(sorted(m for m in modes if m)),
        "massbank_collision_energies": "; ".join(sorted(c for c in ces if c))[:200],
        "massbank_status": "queried" if d is not None else "failed",
    }


def links(inchikey: str, name: str, smiles: str) -> dict:
    return {
        "massbank_link": f"https://massbank.eu/MassBank/search?inchikey={inchikey}",
        "gnps_library_link": f"https://library.gnps2.org/?search={quote(name)}",
        "cfmid_link": "https://cfmid.wishartlab.com/predict",
        "pubchem_link": f"https://pubchem.ncbi.nlm.nih.gov/#query={inchikey}",
    }


def cfmid_batch(lib: pd.DataFrame) -> str:
    """CFM-ID batch input: '<id> <SMILES>' per line."""
    return "\n".join(f"{r.compound_id} {r.std_smiles}" for r in lib.itertuples() if r.std_smiles)


# ---------------------------------------------------------------------------
# Experimental feature matching (MZmine / MS-DIAL feature table)
# ---------------------------------------------------------------------------
def match_features(features: pd.DataFrame, suspects: pd.DataFrame, mz_col: str, rt_col: str | None,
                   ppm: float = 5.0, polarity: str = "pos") -> pd.DataFrame:
    s = suspects[suspects["polarity"] == polarity].sort_values("theoretical_mz").reset_index(drop=True)
    if s.empty:
        return pd.DataFrame()
    mzs = s["theoretical_mz"].to_numpy()
    out = []
    for idx, f in features.iterrows():
        try:
            obs = float(f[mz_col])
        except (TypeError, ValueError):
            continue
        tol = obs * ppm / 1e6
        lo, hi = np.searchsorted(mzs, obs - tol), np.searchsorted(mzs, obs + tol, side="right")
        for j in range(lo, hi):
            t = s.iloc[j]
            out.append({
                "feature_id": f.get("feature_id", f.get("row ID", idx)),
                "observed_mz": obs,
                "rt": f[rt_col] if rt_col else "",
                "compound_id": t.compound_id, "name": t["name"], "adduct": t.adduct,
                "theoretical_mz": t.theoretical_mz,
                "mass_error_ppm": round((obs - t.theoretical_mz) / t.theoretical_mz * 1e6, 2),
                "annotation_level": "MSI level 3 (putative, precursor mass only)",
            })
    return pd.DataFrame(out)
