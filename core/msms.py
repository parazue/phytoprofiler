"""MS/MS matching: read MGF / MSP files and score query spectra against a reference library.

Reference spectra can be downloaded free from MassBank (MSP), GNPS (MGF/MSP) or MoNA (MSP),
or come from CFM-ID predictions (kept labelled as predicted).
"""
from __future__ import annotations

import math
import re

import numpy as np
import pandas as pd


def _norm_key(k: str) -> str:
    return re.sub(r"[^a-z]", "", k.lower())


def read_mgf(text: str) -> list[dict]:
    specs, cur = [], None
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.upper() == "BEGIN IONS":
            cur = {"meta": {}, "mz": [], "intensity": []}
        elif line.upper() == "END IONS":
            if cur:
                specs.append(cur)
            cur = None
        elif cur is not None:
            if "=" in line and not line[0].isdigit():
                k, v = line.split("=", 1)
                cur["meta"][_norm_key(k)] = v.strip()
            else:
                parts = re.split(r"[\s,;]+", line)
                if len(parts) >= 2:
                    try:
                        cur["mz"].append(float(parts[0])); cur["intensity"].append(float(parts[1]))
                    except ValueError:
                        pass
    return [_finish(s) for s in specs]


def read_msp(text: str) -> list[dict]:
    specs, cur = [], {"meta": {}, "mz": [], "intensity": []}
    for raw in text.splitlines() + [""]:
        line = raw.strip()
        if not line:
            if cur["mz"]:
                specs.append(cur)
            cur = {"meta": {}, "mz": [], "intensity": []}
            continue
        if ":" in line and not line[0].isdigit():
            k, v = line.split(":", 1)
            cur["meta"][_norm_key(k)] = v.strip()
        else:
            for pair in re.findall(r"([\d.]+)[\s:,]+([\d.eE+-]+)", line):
                cur["mz"].append(float(pair[0])); cur["intensity"].append(float(pair[1]))
    return [_finish(s) for s in specs]


def _finish(s: dict) -> dict:
    m = s["meta"]
    pm = m.get("pepmass") or m.get("precursormz") or m.get("precursor") or ""
    try:
        pmz = float(str(pm).split()[0])
    except (ValueError, IndexError):
        pmz = float("nan")
    rt = m.get("rtinseconds") or m.get("retentiontime") or m.get("rt") or ""
    try:
        rt = float(rt)
        rt = rt / 60 if "rtinseconds" in m else rt
    except ValueError:
        rt = None
    return {
        "id": m.get("featureid") or m.get("scans") or m.get("title") or m.get("name") or m.get("dbnumber") or "",
        "name": m.get("name") or m.get("compoundname") or m.get("title") or "",
        "inchikey": (m.get("inchikey") or "").strip(),
        "precursor_mz": pmz, "rt_min": rt,
        "mode": (m.get("ionmode") or m.get("iontype") or m.get("precursortype") or "")[:20],
        "mz": np.array(s["mz"], float), "intensity": np.array(s["intensity"], float),
    }


def clean(spec: dict, min_rel: float = 0.01, top_n: int = 100, remove_precursor: bool = True,
          tol: float = 0.02) -> tuple[np.ndarray, np.ndarray]:
    mz, it = spec["mz"], spec["intensity"]
    if len(mz) == 0:
        return mz, it
    keep = it >= it.max() * min_rel
    if remove_precursor and not math.isnan(spec["precursor_mz"]):
        keep &= mz < spec["precursor_mz"] - tol
    mz, it = mz[keep], it[keep]
    if len(mz) > top_n:
        idx = np.argsort(it)[-top_n:]
        mz, it = mz[idx], it[idx]
    o = np.argsort(mz)
    return mz[o], np.sqrt(it[o])  # square-root scaling


def cosine(a: dict, b: dict, tol: float = 0.02, modified: bool = False) -> tuple[float, int]:
    """Greedy cosine; modified=True also allows peaks shifted by the precursor mass difference."""
    m1, i1 = clean(a, tol=tol)
    m2, i2 = clean(b, tol=tol)
    if len(m1) == 0 or len(m2) == 0:
        return 0.0, 0
    shifts = [0.0]
    if modified and not (math.isnan(a["precursor_mz"]) or math.isnan(b["precursor_mz"])):
        d = a["precursor_mz"] - b["precursor_mz"]
        if abs(d) > tol:
            shifts.append(d)
    cands = []
    for sh in shifts:
        for i, mz in enumerate(m1):
            lo, hi = np.searchsorted(m2, mz - sh - tol), np.searchsorted(m2, mz - sh + tol, side="right")
            for j in range(lo, hi):
                cands.append((i1[i] * i2[j], i, j))
    cands.sort(reverse=True)
    used1, used2, score, n = set(), set(), 0.0, 0
    for s, i, j in cands:
        if i in used1 or j in used2:
            continue
        used1.add(i); used2.add(j); score += s; n += 1
    denom = math.sqrt((i1 ** 2).sum() * (i2 ** 2).sum())
    return (score / denom if denom else 0.0), n


def search(queries: list[dict], library: list[dict], suspects: pd.DataFrame | None,
           prec_ppm: float = 10, frag_tol: float = 0.02, min_score: float = 0.6, min_peaks: int = 4,
           modified: bool = False, precursor_filter: bool = True) -> pd.DataFrame:
    lib_pmz = np.array([s["precursor_mz"] for s in library])
    rows = []
    for q in queries:
        qpm = q["precursor_mz"]
        # suspect (database) candidates by precursor mass
        sus_hits = pd.DataFrame()
        if suspects is not None and not math.isnan(qpm):
            tol = qpm * prec_ppm / 1e6
            sus_hits = suspects[(suspects["theoretical_mz"] - qpm).abs() <= tol]
        if precursor_filter and not math.isnan(qpm):
            idx = np.where(np.abs(lib_pmz - qpm) <= max(qpm * prec_ppm / 1e6, 0.01))[0]
        else:
            idx = range(len(library))
        best = []
        for j in idx:
            sc, n = cosine(q, library[j], frag_tol, modified)
            if sc >= min_score and n >= min_peaks:
                best.append((sc, n, j))
        best.sort(reverse=True)
        for sc, n, j in best[:3]:
            ref = library[j]
            in_sus = (not sus_hits.empty and ref["inchikey"]
                      and ref["inchikey"][:14] in set(sus_hits["inchikey"].str[:14]))
            rows.append({
                "query_id": q["id"], "query_precursor_mz": qpm, "rt_min": q["rt_min"],
                "ref_name": ref["name"], "ref_id": ref["id"], "ref_inchikey": ref["inchikey"],
                "ref_precursor_mz": ref["precursor_mz"], "cosine": round(sc, 3), "matched_peaks": n,
                "in_plant_suspect_list": bool(in_sus),
                "suspect_candidates": "; ".join(sorted(set(sus_hits["name"])))[:200] if not sus_hits.empty else "",
                "annotation_level": "MSI level 2 (probable, library MS/MS match)",
            })
        if not best and not sus_hits.empty:
            rows.append({"query_id": q["id"], "query_precursor_mz": qpm, "rt_min": q["rt_min"],
                         "ref_name": "", "ref_id": "", "ref_inchikey": "", "ref_precursor_mz": None,
                         "cosine": None, "matched_peaks": 0, "in_plant_suspect_list": True,
                         "suspect_candidates": "; ".join(sorted(set(sus_hits["name"])))[:200],
                         "annotation_level": "MSI level 3 (precursor mass only)"})
    return pd.DataFrame(rows)


def mirror_data(q: dict, r: dict):
    m1, i1 = clean(q, remove_precursor=False)
    m2, i2 = clean(r, remove_precursor=False)
    n1 = i1 / i1.max() * 100 if len(i1) else i1
    n2 = i2 / i2.max() * 100 if len(i2) else i2
    return m1, n1, m2, -n2
