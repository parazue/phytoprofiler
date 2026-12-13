"""Self-contained HTML report (interactive figures + key tables) for sharing with the team."""
from __future__ import annotations

import datetime as _dt
import html

import pandas as pd

CSS = """
body{font-family:Segoe UI,Roboto,Arial,sans-serif;max-width:1150px;margin:28px auto;padding:0 18px;color:#1d2b24}
h1{color:#1f5a3d;margin-bottom:4px} h2{color:#1f5a3d;border-bottom:2px solid #d9e7de;padding-bottom:4px;margin-top:34px}
.kpis{display:flex;flex-wrap:wrap;gap:12px;margin:16px 0}
.kpi{background:#f1f7f3;border-radius:10px;padding:10px 16px;min-width:140px}
.kpi b{display:block;font-size:1.6em;color:#1f5a3d}
table{border-collapse:collapse;font-size:12.5px;width:100%;margin:8px 0}
th,td{border:1px solid #dde5e0;padding:4px 6px;text-align:left;vertical-align:top}
th{background:#eef5f0} .note{color:#5b6b63;font-size:13px}
"""


def _table(df: pd.DataFrame, cols: list[str], n: int = 50) -> str:
    cols = [c for c in cols if c in df.columns]
    if df is None or df.empty or not cols:
        return "<p class='note'>Not run.</p>"
    return df[cols].head(n).to_html(index=False, escape=True, na_rep="")


def build(meta: dict, state: dict, figs: dict, methods_md: str, prepared_for: str = "") -> str:
    lib = state.get("library")
    lib = lib if isinstance(lib, pd.DataFrame) else pd.DataFrame()
    k = {
        "Raw records": len(state.get("raw_records", [])) if isinstance(state.get("raw_records"), pd.DataFrame) else 0,
        "Unique structures": len(lib),
        "Focus class (reviewed)": int((lib.get("focus_final", pd.Series(dtype=bool)) == True).sum()),  # noqa: E712
        "With MassBank spectra": int((lib.get("massbank_n", pd.Series(dtype=float)).fillna(0) > 0).sum()),
        "Species-level records": int((lib.get("species_level", pd.Series(True, index=lib.index)) == True).sum()),  # noqa: E712
        "Literature-supported": int((lib.get("epmc_hits", pd.Series(dtype=float)).fillna(0) > 0).sum()),
    }
    parts = [f"<!DOCTYPE html><html><head><meta charset='utf-8'><title>{html.escape(meta.get('species', ''))}"
             f" - PhytoProfiler report</title><style>{CSS}</style></head><body>",
             f"<h1><i>{html.escape(meta.get('species', ''))}</i></h1>",
             f"<p class='note'>PhytoProfiler report · {_dt.datetime.now():%d %b %Y %H:%M} · "
             f"family {html.escape(str(meta.get('taxonomy', {}).get('family', 'n/a')))} · names searched: "
             f"{html.escape(', '.join(meta.get('search_names', [])))}</p>",
             "<div class='kpis'>" + "".join(f"<div class='kpi'><b>{v}</b>{h}</div>" for h, v in k.items()) + "</div>"]
    first = True
    for title, fig in figs.items():
        parts.append(f"<h2>{html.escape(title)}</h2>")
        parts.append(fig.to_html(full_html=False, include_plotlyjs="cdn" if first else False))
        first = False
    from .classify import focus_label
    fa = meta.get("settings", {}).get("focus_sel")
    parts.append(f"<h2>Focus-class shortlist: {html.escape(focus_label(fa))}</h2>")
    alk = lib[lib["focus_final"] == True] if "focus_final" in lib else pd.DataFrame()  # noqa: E712
    parts.append(_table(alk, ["compound_id", "name", "formula_rdkit", "exact_mass", "npc_class", "mz_[M+H]+",
                              "spectrum_status", "epmc_hits", "QED", "n_alerts"]))
    parts.append("<h2>Compound library (first 100)</h2>")
    parts.append(_table(lib, ["compound_id", "name", "formula_rdkit", "exact_mass", "npc_pathway", "npc_superclass",
                              "source_db", "epmc_hits"], 100))
    for key, title, cols in [
        ("bioactivity", "Top bioactivities (ChEMBL)", ["name", "basis", "target", "type", "pchembl", "organism"]),
        ("msms_matches", "MS/MS library matches", ["query_id", "rt_min", "ref_name", "cosine", "matched_peaks",
                                                   "in_plant_suspect_list", "annotation_level"]),
        ("datasets", "Public dataset inventory", ["repository", "accession", "title", "organism", "url"]),
    ]:
        d = state.get(key)
        if isinstance(d, pd.DataFrame) and not d.empty:
            if key == "bioactivity":
                d = d.sort_values("pchembl", ascending=False)
            parts.append(f"<h2>{title}</h2>" + _table(d, cols, 60))
    if methods_md:
        parts.append("<h2>Methods</h2><pre style='white-space:pre-wrap;font-size:12.5px'>"
                     + html.escape(methods_md) + "</pre>")
    parts.append(f"<p class='note' style='margin-top:40px;border-top:1px solid #ddd;padding-top:8px'>"
                 f"CONFIDENTIAL · prepared for {html.escape(prepared_for or 'research group')} · "
                 f"{_dt.datetime.now():%d %b %Y %H:%M} · not for redistribution</p></body></html>")
    return "\n".join(parts)
