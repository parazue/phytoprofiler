"""Batch mode: profile many plants without opening the app (e.g. overnight).

Examples
--------
python cli.py "Curcuma longa"
python cli.py --plants plants.txt --massbank --literature --workers 6
python cli.py "Ginkgo biloba" "Panax ginseng" --focus Terpenoids --genus-fallback 30

Each plant is saved as a project in projects/<Species>/ (open it in the app afterwards) and a ZIP plus
HTML report are written to outputs/.
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import pandas as pd

import os

from core import bioactivity, chem, druglike, pipeline, project, report, security, spectra, taxonomy


def _project_key() -> str | None:
    """Same key as the app: env PHYTOPROFILER_PROJECT_KEY or [security].project_key in .streamlit/secrets.toml."""
    if os.environ.get("PHYTOPROFILER_PROJECT_KEY"):
        return os.environ["PHYTOPROFILER_PROJECT_KEY"]
    f = Path(".streamlit/secrets.toml")
    if f.exists():
        try:
            import tomllib
            return tomllib.loads(f.read_text(encoding="utf-8")).get("security", {}).get("project_key")
        except Exception:  # noqa: BLE001 - Python < 3.11 or bad file
            return None
    return None
from core.http import Fetcher


def bar(n, total, label):
    w = 30
    done = int(w * n / max(total, 1))
    sys.stdout.write(f"\r   {label:<22} [{'#' * done}{'.' * (w - done)}] {n}/{total}")
    sys.stdout.flush()
    if n == total:
        print()


def run_one(F: Fetcher, species: str, a) -> dict:
    t0 = time.time()
    print(f"\n=== {species} ===")
    fsel = {"pathways": a.focus, "superclasses": a.superclass, "classes": a.npc_class, "cf_classes": [],
            "keyword": a.focus_keyword}
    meta = {"species": species, "settings": {"prefix": a.prefix, "workers": a.workers, "focus_sel": fsel,
                                               "focus_all_steps": not a.focus_shortlist_only,
                                               "adducts": a.adducts, "use_classyfire": a.classyfire}}
    tx = taxonomy.resolve_species(F, species)
    meta["taxonomy"] = tx
    names = [tx["accepted_name"]] + tx.get("synonyms", []) if tx.get("matched") else [species]
    if a.no_synonyms:
        names = names[:1]
    meta["search_names"] = list(dict.fromkeys(names + [species]))
    print(f"   GBIF: {tx.get('accepted_name', 'no match')} ({tx.get('family', '?')}); "
          f"{len(meta['search_names'])} names searched")

    upload = pd.read_csv(a.literature_csv, keep_default_na=False) if a.literature_csv else None
    raw, used = pipeline.retrieve(F, meta["search_names"], lotus=not a.no_lotus, knapsack=not a.no_knapsack,
                                  imppat=not a.no_imppat, upload=upload, log=lambda m: print("   " + m),
                                  genus_fallback=a.genus_fallback)
    meta["sources_used"] = used
    state = {"raw_records": raw}
    if raw.empty:
        print("   No records found.")
        project.save(state, {**meta, "owner": a.owner}, project.PROJECTS / a.owner, _project_key())
        return {"species": species, "records": 0, "compounds": 0}

    lib, exc = pipeline.curate(F, raw, species, a.prefix, a.workers, bar)
    full_lib = lib
    print(f"   {len(lib)} unique structures, {len(exc)} excluded")
    if not a.no_classify and not lib.empty:
        lib = pipeline.classify_library(F, lib, a.classyfire, a.workers, bar, fsel)
    full_lib = lib
    lib = pipeline.working_set(lib, fsel, not a.focus_shortlist_only)
    if len(lib) != len(full_lib):
        print(f"   Focus {list(filter(None, [*fsel['pathways'], *fsel['superclasses'], *fsel['classes'], fsel['keyword']]))}: "
              f"{len(lib)} of {len(full_lib)} compounds carried forward")
    if not lib.empty:
        dlk = pd.DataFrame([druglike.profile(s) for s in lib["std_smiles"]])
        lib = pd.concat([lib.reset_index(drop=True), dlk], axis=1)
    if a.massbank and not lib.empty:
        lib = pipeline.massbank(F, lib, a.workers, bar)
    if a.literature and not lib.empty:
        res = pipeline._run(F, lambda n: bioactivity.literature(F, n, meta["search_names"]), lib["name"].tolist(),
                            a.workers, bar, "Europe PMC")
        lit = pd.DataFrame([r if r and "_error" not in r else {} for r in res])
        lib = pd.concat([lib.reset_index(drop=True), lit], axis=1)
    extra = [col for col in lib.columns if col not in full_lib.columns]
    full = full_lib.merge(lib[["compound_id"] + extra], on="compound_id", how="left") if extra else full_lib
    state.update({"library": lib, "excluded": exc,
                  "suspects": spectra.suspect_table(lib, a.adducts) if not lib.empty else pd.DataFrame(),
                  "access_log": pd.DataFrame(F.log)})
    key = _project_key()
    project.save({**state, "library": full}, {**meta, "owner": a.owner}, project.PROJECTS / a.owner, key)
    security.audit(f"cli:{a.owner}", "batch run", species)
    out = Path(a.outdir)
    out.mkdir(exist_ok=True)
    stem = project.slug(species)
    sdf = chem.to_sdf(lib) if not lib.empty else ""
    (out / f"{stem}_PhytoProfiler.zip").write_bytes(project.export_zip(state, meta, sdf, key=key,
                                                                                   include_methods=True,
                                                                                   exported_by=f"cli:{a.owner}"))
    (out / f"{stem}_report.html").write_text(report.build(meta, state, {}, project.methods_text(meta, state)),
                                             encoding="utf-8")
    n_alk = int(lib.get("focus_final", pd.Series(dtype=bool)).fillna(False).astype(bool).sum())
    print(f"   Done in {time.time() - t0:.0f}s → {out / (stem + '_PhytoProfiler.zip')}")
    return {"species": species, "records": len(raw), "compounds": len(full), "working_set": len(lib),
            "focus_matches": n_alk,
            "excluded": len(exc), "seconds": round(time.time() - t0)}


def main():
    p = argparse.ArgumentParser(description="PhytoProfiler batch runner")
    p.add_argument("species", nargs="*", help="Plant names (binomial)")
    p.add_argument("--plants", help="Text file, one species per line (or CSV with a 'species' column)")
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--prefix", default="CMP")
    p.add_argument("--adducts", nargs="+", default=["[M+H]+", "[M+Na]+", "[M-H]-", "[M]+"])
    p.add_argument("--no-lotus", action="store_true")
    p.add_argument("--no-knapsack", action="store_true")
    p.add_argument("--no-imppat", action="store_true")
    p.add_argument("--no-synonyms", action="store_true", help="Search only the accepted name")
    p.add_argument("--no-classify", action="store_true")
    p.add_argument("--classyfire", action="store_true")
    p.add_argument("--focus", nargs="*", default=[], choices=["Alkaloids", "Terpenoids",
                   "Shikimates and Phenylpropanoids", "Polyketides", "Fatty acids", "Amino acids and Peptides",
                   "Carbohydrates"], help="Focus class(es) for the shortlist (default: all compounds)")
    p.add_argument("--superclass", nargs="*", default=[], help='NPClassifier superclass(es), e.g. "Flavonoids" Coumarins')
    p.add_argument("--npc-class", nargs="*", default=[], help="NPClassifier class name(s)")
    p.add_argument("--focus-keyword", default="", help="Class keyword, e.g. flavon, coumarin, saponin")
    p.add_argument("--focus-shortlist-only", action="store_true",
                   help="Only flag the focus class; run later steps on all compounds")
    p.add_argument("--genus-fallback", type=int, default=20,
                   help="Add genus-level records if fewer than N species records (0 = off)")
    p.add_argument("--massbank", action="store_true", help="Query MassBank for measured spectra")
    p.add_argument("--literature", action="store_true", help="Europe PMC co-mention counts")
    p.add_argument("--literature-csv", help="Team literature records CSV to add to every plant")
    p.add_argument("--refresh", action="store_true", help="Ignore cache and re-download")
    p.add_argument("--outdir", default="outputs")
    p.add_argument("--owner", default="batch", help="Username whose project list receives the results")
    a = p.parse_args()

    plants = list(a.species)
    if a.plants:
        txt = Path(a.plants)
        if txt.suffix.lower() == ".csv":
            plants += pd.read_csv(txt)["species"].dropna().astype(str).tolist()
        else:
            plants += [l.strip() for l in txt.read_text(encoding="utf-8").splitlines() if l.strip()
                       and not l.startswith("#")]
    if not plants:
        p.error("Give at least one species name or --plants file")
    F = Fetcher("cache", use_cache=not a.refresh)
    summary = []
    for sp in dict.fromkeys(plants):
        try:
            summary.append(run_one(F, sp, a))
        except Exception as e:  # noqa: BLE001 - keep the batch going
            print(f"   FAILED: {e}")
            summary.append({"species": sp, "error": str(e)[:200]})
    s = pd.DataFrame(summary)
    Path(a.outdir).mkdir(exist_ok=True)
    s.to_csv(Path(a.outdir) / "batch_summary.csv", index=False)
    print("\n" + s.to_string(index=False))


if __name__ == "__main__":
    main()
