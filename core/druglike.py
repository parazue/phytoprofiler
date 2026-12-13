"""Drug-likeness rules, QED, structural alerts (PAINS/Brenk/NIH), NP-likeness and SA score."""
from __future__ import annotations

import os
import sys

from rdkit import Chem
from rdkit.Chem import QED, Crippen, Descriptors, Lipinski, rdMolDescriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

_params = FilterCatalogParams()
for _c in (FilterCatalogParams.FilterCatalogs.PAINS, FilterCatalogParams.FilterCatalogs.BRENK,
           FilterCatalogParams.FilterCatalogs.NIH):
    _params.AddCatalog(_c)
_CATALOG = FilterCatalog(_params)

# Optional RDKit Contrib scorers (present in most conda / pip builds)
_np_model = _sascore = _npscore = None
try:
    from rdkit.Chem import RDConfig
    sys.path.extend([os.path.join(RDConfig.RDContribDir, "NP_Score"),
                     os.path.join(RDConfig.RDContribDir, "SA_Score")])
    import npscorer as _npscore  # type: ignore
    import sascorer as _sascore  # type: ignore
    _np_model = _npscore.readNPModel()
except Exception:  # noqa: BLE001
    _np_model = None


def profile(smiles: str) -> dict:
    m = Chem.MolFromSmiles(smiles) if smiles else None
    if m is None:
        return {}
    mw, logp = Descriptors.MolWt(m), Crippen.MolLogP(m)
    tpsa, hbd, hba = rdMolDescriptors.CalcTPSA(m), Lipinski.NumHDonors(m), Lipinski.NumHAcceptors(m)
    rotb, mr, atoms = Lipinski.NumRotatableBonds(m), Crippen.MolMR(m), m.GetNumAtoms()
    alerts = [e.GetDescription() for e in _CATALOG.GetMatches(m)]
    out = {
        "QED": round(QED.qed(m), 3),
        "lipinski_pass": int(mw > 500) + int(logp > 5) + int(hbd > 5) + int(hba > 10) <= 1,
        "veber_pass": rotb <= 10 and tpsa <= 140,
        "egan_pass": tpsa <= 131.6 and logp <= 5.88,
        "ghose_pass": 160 <= mw <= 480 and -0.4 <= logp <= 5.6 and 40 <= mr <= 130 and 20 <= atoms <= 70,
        "cns_rule_of_thumb": tpsa < 90 and mw < 450 and hbd <= 3 and 1 <= logp <= 4,
        "n_alerts": len(alerts),
        "alerts": "; ".join(sorted(set(alerts)))[:300],
    }
    if _np_model is not None:
        try:
            out["NP_likeness"] = round(_npscore.scoreMol(m, _np_model), 2)
            out["SA_score"] = round(_sascore.calculateScore(m), 2)
        except Exception:  # noqa: BLE001
            pass
    return out
