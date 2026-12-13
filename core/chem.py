"""Steps 4, 6, 7 - RDKit standardization, descriptors, fingerprints, scaffolds."""
from __future__ import annotations

from io import StringIO

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger, rdBase
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")
RDKIT_VERSION = rdBase.rdkitVersion

_chooser = rdMolStandardize.LargestFragmentChooser(preferOrganic=True)
_uncharger = rdMolStandardize.Uncharger()


def standardize(smiles: str) -> dict:
    """Return standardized SMILES + flags. Stereochemistry is kept. Never guesses."""
    res = {"std_smiles": "", "std_inchikey": "", "std_status": "", "std_notes": ""}
    if not smiles or not isinstance(smiles, str):
        res["std_status"] = "unresolved: no structure"
        return res
    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    if mol is None:
        res["std_status"] = "excluded: unparsable SMILES"
        return res
    problems = Chem.DetectChemistryProblems(mol)
    if problems:
        res["std_status"] = "excluded: " + "; ".join(p.GetType() for p in problems)
        return res
    try:
        Chem.SanitizeMol(mol)
        notes = []
        clean = rdMolStandardize.Cleanup(mol)
        nfrag = len(Chem.GetMolFrags(clean))
        parent = _chooser.choose(clean)
        if nfrag > 1:
            notes.append(f"salt/solvent removed ({nfrag} fragments)")
        neutral = _uncharger.uncharge(parent)
        if Chem.GetFormalCharge(neutral) != 0:
            notes.append(f"permanent charge {Chem.GetFormalCharge(neutral):+d} (e.g. quaternary N)")
        elif Chem.GetFormalCharge(parent) != 0:
            notes.append("neutralized")
        res["std_smiles"] = Chem.MolToSmiles(neutral, isomericSmiles=True)
        res["std_inchikey"] = Chem.MolToInchiKey(neutral)
        res["std_status"] = "ok"
        res["std_notes"] = "; ".join(notes)
    except Exception as e:  # noqa: BLE001
        res["std_status"] = f"excluded: {type(e).__name__}"
    return res


def mol(smi: str):
    return Chem.MolFromSmiles(smi) if smi else None


def descriptors(smi: str) -> dict:
    m = mol(smi)
    if m is None:
        return {}
    n_n = sum(1 for a in m.GetAtoms() if a.GetSymbol() == "N")
    d = {
        "formula_rdkit": rdMolDescriptors.CalcMolFormula(m),
        "MW": round(Descriptors.MolWt(m), 4),
        "exact_mass": round(Descriptors.ExactMolWt(m), 6),
        "formal_charge": Chem.GetFormalCharge(m),
        "logP": round(Crippen.MolLogP(m), 3),
        "TPSA": round(rdMolDescriptors.CalcTPSA(m), 2),
        "HBD": Lipinski.NumHDonors(m),
        "HBA": Lipinski.NumHAcceptors(m),
        "RotB": Lipinski.NumRotatableBonds(m),
        "rings": rdMolDescriptors.CalcNumRings(m),
        "aromatic_rings": rdMolDescriptors.CalcNumAromaticRings(m),
        "heavy_atoms": m.GetNumHeavyAtoms(),
        "fsp3": round(rdMolDescriptors.CalcFractionCSP3(m), 3),
        "n_N": n_n,
        "stereocentres": len(Chem.FindMolChiralCenters(m, includeUnassigned=True)),
    }
    d["lipinski_violations"] = int(d["MW"] > 500) + int(d["logP"] > 5) + int(d["HBD"] > 5) + int(d["HBA"] > 10)
    # rough CNS-likeness flags, useful when prioritizing for CNS targets
    d["bbb_like"] = bool(d["TPSA"] < 90 and d["MW"] < 450 and d["HBD"] <= 3)
    return d


def scaffolds(smi: str) -> dict:
    m = mol(smi)
    if m is None:
        return {"murcko_scaffold": "", "generic_scaffold": ""}
    try:
        sc = MurckoScaffold.GetScaffoldForMol(m)
        s = Chem.MolToSmiles(sc) if sc.GetNumAtoms() else "(acyclic)"
        g = Chem.MolToSmiles(MurckoScaffold.MakeScaffoldGeneric(sc)) if sc.GetNumAtoms() else "(acyclic)"
    except Exception:  # noqa: BLE001
        s, g = "", ""
    return {"murcko_scaffold": s, "generic_scaffold": g}


def fingerprints(smiles: list[str], radius: int = 2, nbits: int = 2048):
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=nbits)
    return [gen.GetFingerprint(mol(s)) for s in smiles]


def tanimoto_matrix(fps) -> np.ndarray:
    n = len(fps)
    sim = np.zeros((n, n))
    for i in range(n):
        sim[i, :] = DataStructs.BulkTanimotoSimilarity(fps[i], fps)
    return sim


def fps_to_array(fps) -> np.ndarray:
    arr = np.zeros((len(fps), fps[0].GetNumBits()), dtype=np.uint8) if fps else np.zeros((0, 0))
    for i, fp in enumerate(fps):
        DataStructs.ConvertToNumpyArray(fp, arr[i])
    return arr


def to_sdf(df: pd.DataFrame, smiles_col: str = "std_smiles") -> str:
    buf = StringIO()
    w = Chem.SDWriter(buf)
    for _, r in df.iterrows():
        m = mol(r.get(smiles_col, ""))
        if m is None:
            continue
        m.SetProp("_Name", str(r.get("name", r.get("compound_id", ""))))
        for k, v in r.items():
            if k != smiles_col and pd.notna(v) and str(v) != "":
                m.SetProp(str(k), str(v))
        w.write(m)
    w.close()
    return buf.getvalue()


def grid_image(smiles: list[str], legends: list[str], per_row: int = 4):
    from rdkit.Chem import Draw
    ms = [mol(s) for s in smiles]
    keep = [(m, l) for m, l in zip(ms, legends) if m is not None]
    if not keep:
        return None
    return Draw.MolsToGridImage([k[0] for k in keep], molsPerRow=per_row, subImgSize=(260, 220),
                                legends=[k[1][:30] for k in keep])
