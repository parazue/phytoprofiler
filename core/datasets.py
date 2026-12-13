"""Step 10 - public experimental metabolomics datasets."""
from __future__ import annotations

from urllib.parse import quote

import pandas as pd

EBI_SEARCH = "https://www.ebi.ac.uk/ebisearch/ws/rest/metabolights"
MW_REST = "https://www.metabolomicsworkbench.org/rest/study/study_title/{}/summary"


def metabolights(fetcher, names: list[str]) -> pd.DataFrame:
    rows = []
    for n in names:
        d = fetcher.get(EBI_SEARCH, {"query": f'"{n}"', "format": "json", "size": 100,
                                     "fields": "name,description,organism,technology_type"},
                        source="metabolights")
        for e in (d or {}).get("entries", []):
            f = e.get("fields", {})
            rows.append({"repository": "MetaboLights", "accession": e.get("id"), "query": n,
                         "title": "; ".join(f.get("name", [])),
                         "organism": "; ".join(f.get("organism", [])),
                         "technology": "; ".join(f.get("technology_type", [])),
                         "url": f"https://www.ebi.ac.uk/metabolights/{e.get('id')}"})
    return pd.DataFrame(rows)


def metabolomics_workbench(fetcher, names: list[str]) -> pd.DataFrame:
    rows = []
    for n in names:
        d = fetcher.get(MW_REST.format(quote(n)), source="metabolomics_workbench")
        if not d:
            continue
        items = d.values() if isinstance(d, dict) and "study_id" not in d else [d]
        for s in items:
            if isinstance(s, dict) and s.get("study_id"):
                rows.append({"repository": "Metabolomics Workbench", "accession": s["study_id"], "query": n,
                             "title": s.get("study_title", ""), "organism": s.get("subject_species", ""),
                             "technology": s.get("analysis_type", ""),
                             "url": f"https://www.metabolomicsworkbench.org/data/DRCCMetadata.php?StudyID={s['study_id']}"})
    return pd.DataFrame(rows)


def manual_links(name: str) -> dict:
    q = quote(name)
    return {
        "GNPS / MassIVE datasets": f"https://massive.ucsd.edu/ProteoSAFe/datasets.jsp#%7B%22query%22%3A%7B%22title_input%22%3A%22{q}%22%7D%7D",
        "MetaboLights": f"https://www.ebi.ac.uk/metabolights/search?search={q}",
        "Metabolomics Workbench": "https://www.metabolomicsworkbench.org/data/DRCCStudySummary.php",
        "PlantCyc / PMN": f"https://pmn.plantcyc.org/search?q={q}",
        "Google Scholar (isolation papers)": f"https://scholar.google.com/scholar?q=%22{q}%22+isolated+compounds",
    }
