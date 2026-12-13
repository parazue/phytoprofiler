"""Offline tests (no internet, no RDKit needed). Run: python -m pytest tests"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from core import msms, report, spectra  # noqa: E402

MGF = """BEGIN IONS
FEATURE_ID=101
PEPMASS=221.0709
RTINSECONDS=312
100.0 10
140.05 50
165.07 100
193.08 80
END IONS
"""
MSP = """Name: Canthin-6-one
InChIKey: TYKRWSCWZUGOAH-UHFFFAOYSA-N
PrecursorMZ: 221.0709
Num Peaks: 4
100.001 12
140.049 45
165.071 100
193.077 70

Name: Unrelated
PrecursorMZ: 221.0712
Num Peaks: 3
55.0 100
70.0 50
90.0 20
"""


def test_adducts():
    assert abs(spectra.adduct_mz(220.063663, "[M+H]+") - 221.070939) < 1e-5
    assert abs(spectra.adduct_mz(220.063663, "[M-H]-") - 219.056387) < 1e-5
    assert spectra.adduct_mz(220.0, "[M]+", formal_charge=0) is None


def test_parse_and_match():
    q, r = msms.read_mgf(MGF), msms.read_msp(MSP)
    assert len(q) == 1 and len(r) == 2 and q[0]["id"] == "101"
    assert abs(q[0]["rt_min"] - 5.2) < 1e-9
    sc, n = msms.cosine(q[0], r[0])
    assert sc > 0.95 and n == 4
    assert msms.cosine(q[0], r[1])[0] < 0.1
    sus = pd.DataFrame([{"compound_id": "C1", "name": "Canthin-6-one", "inchikey": "TYKRWSCWZUGOAH-UHFFFAOYSA-N",
                         "adduct": "[M+H]+", "polarity": "pos", "theoretical_mz": 221.070939}])
    res = msms.search(q, r, sus, min_score=0.7, min_peaks=3)
    assert len(res) == 1 and res.iloc[0]["ref_name"] == "Canthin-6-one" and res.iloc[0]["in_plant_suspect_list"]


def test_feature_matching():
    sus = spectra.suspect_table(pd.DataFrame([{"compound_id": "C1", "name": "x", "exact_mass": 220.063663,
                                               "formal_charge": 0}]), ["[M+H]+", "[M-H]-"])
    m = spectra.match_features(pd.DataFrame({"mz": [221.0710, 300.0]}), sus, "mz", None, 5, "pos")
    assert len(m) == 1 and abs(m.iloc[0]["mass_error_ppm"]) < 1


def test_report():
    h = report.build({"species": "Test plant", "search_names": ["Test plant"]},
                     {"library": pd.DataFrame({"compound_id": ["C1"], "name": ["x"], "focus_final": [True]})},
                     {}, "methods")
    assert "<i>Test plant</i>" in h and "Focus-class shortlist" in h


def test_stats_pipeline():
    import numpy as np
    from core import stats
    rng = np.random.default_rng(1)
    samples = [f"A{i}" for i in range(6)] + [f"B{i}" for i in range(6)] + ["QC1", "QC2", "QC3", "BL1"]
    X = pd.DataFrame(rng.lognormal(10, 0.2, (60, len(samples))), columns=samples,
                     index=[f"F{i}" for i in range(60)])
    X.loc["F0", [s for s in samples if s.startswith("B")]] *= 4        # true difference
    X["BL1"] = 100.0
    X.loc["F59", :] = 50.0                                             # blank-level feature
    meta = pd.DataFrame({"sample": samples,
                         "group": ["ctrl"] * 6 + ["treat"] * 6 + ["QC"] * 3 + ["blank"],
                         "type": ["sample"] * 12 + ["QC"] * 3 + ["blank"]})
    Xs, norm, log = stats.preprocess(X, meta)
    assert "F59" not in Xs.index and log["final"] >= 50
    real = meta[meta["type"] == "sample"]
    g = real.set_index("sample")["group"]
    sc, load, ev = stats.pca_scores(Xs[g.index])
    assert sc.shape[0] == 12
    res = stats.plsda(Xs[g.index], g, n_perm=20)
    assert res["vip"].idxmax() == "F0" and res["cv_accuracy"] >= 0.8
    uni = stats.univariate(norm, np.log2(norm), g, "ctrl", "treat")
    assert uni.loc["F0", "FDR"] < 0.01 and uni.loc["F0", "log2FC"] > 1.5


class _FakeFetcher:
    def post(self, url, data=None, json_body=None, **k):
        if "opentargets" in url and "search" in json_body["query"]:
            return {"data": {"search": {"hits": [{"id": "MONDO_0005180", "name": "Parkinson disease"}]}}}
        if "opentargets" in url:
            return {"data": {"disease": {"name": "PD", "associatedTargets": {"count": 2, "rows": [
                {"score": 0.9, "target": {"id": "ENSG1", "approvedSymbol": "MAOB", "approvedName": "monoamine oxidase B"}},
                {"score": 0.5, "target": {"id": "ENSG2", "approvedSymbol": "SNCA", "approvedName": "synuclein"}}]}}}}
        if url.endswith("/network"):
            return [{"preferredName_A": "MAOB", "preferredName_B": "SNCA", "score": 0.7}]
        if url.endswith("/enrichment"):
            return [{"category": "KEGG", "term": "hsa05012", "description": "Parkinson disease", "number_of_genes": 2,
                     "number_of_genes_in_background": 250, "fdr": 1e-3, "inputGenes": ["MAOB", "SNCA"]}]

    def get(self, url, *a, **k):
        return {"target_type": "SINGLE PROTEIN", "organism": "Homo sapiens", "target_components": [
            {"target_component_synonyms": [{"syn_type": "GENE_SYMBOL", "component_synonym": "MAOB"}]}]}


def test_netpharm_parsers():
    from core import netpharm
    f = _FakeFetcher()
    assert netpharm.disease_search(f, "Parkinson")[0]["id"] == "MONDO_0005180"
    dt = netpharm.disease_targets(f, "MONDO_0005180")
    assert list(dt["gene"]) == ["MAOB", "SNCA"]
    assert netpharm.chembl_target_genes(f, "CHEMBL2039")["genes"] == ["MAOB"]
    assert len(netpharm.string_network(f, ["MAOB", "SNCA"])) == 1
    assert netpharm.string_enrichment(f, ["MAOB", "SNCA"]).iloc[0]["inputGenes"] == "MAOB, SNCA"


def test_focus_selection_keeps_manual_review():
    from core import classify
    lib = pd.DataFrame({
        "compound_id": ["C1", "C2", "C3", "C4"], "name": ["quercetin", "berberine", "ursolic acid", "x"],
        "npc_pathway": ["Shikimates and Phenylpropanoids", "Alkaloids", "Terpenoids", ""],
        "npc_superclass": ["Flavonoids", "Tyrosine alkaloids", "Triterpenoids", ""],
        "npc_class": ["Flavonols", "Protoberberine alkaloids", "Ursane triterpenoids", ""], "n_N": [0, 1, 0, 0]})
    sel = {"superclasses": ["Flavonoids"]}
    out = classify.apply_focus(lib, sel)
    assert list(out["focus_final"]) == [True, False, False, False]
    assert out.loc[3, "focus_suggestion"] == "unclassified - review"
    out.loc[3, "focus_manual"] = "True"                        # team adds C4 by hand
    out2 = classify.apply_focus(out, {"pathways": ["Terpenoids"], "keyword": "berber"})
    assert list(out2["focus_final"]) == [False, True, True, True]  # manual decision survives the change
    assert classify.focus_label(None) == "All compounds"
    assert "Flavonoids" in classify.class_options(lib)["superclasses"]
    assert "Protoberberine alkaloids" in classify.class_options(lib)["classes"]
    assert classify.norm_sel((["Alkaloids"], "kw"))["pathways"] == ["Alkaloids"]


def test_security(tmp_path=None):
    import os
    import tempfile
    from core import project, security
    h = security.hash_password("Corr3ct-Horse!")
    assert h.startswith("pbkdf2_sha256$600000$")
    assert security.verify_password("Corr3ct-Horse!", h) and not security.verify_password("wrong", h)
    assert security.password_problems("short") and not security.password_problems("Corr3ct-Horse!")
    assert security.can("admin", "view_methods") and not security.can("member", "view_methods")
    assert security.can("member", "download_data") and not security.can("viewer", "download_data")
    old = security.SEC_DIR
    security.SEC_DIR = __import__("pathlib").Path(tempfile.mkdtemp())
    try:
        for _ in range(3):
            security.register_attempt("eve", False, max_attempts=3, lockout_min=1)
        assert security.locked_for("eve") > 0
        security.audit("eve", "login failed")
        assert security.read_audit()[-1]["user"] == "eve"
    finally:
        security.SEC_DIR = old
    key = security.new_key()
    assert security.decrypt(security.encrypt(b"secret", key), key) == b"secret"
    # project ZIP: settings encrypted, methods hidden for members, wrong key rejected
    lib = pd.DataFrame({"compound_id": ["C1"], "name": ["a"]})
    meta = {"species": "Test plant", "settings": {"fp_radius": 2}}
    z = project.export_zip({"library": lib}, meta, None, key=key, include_methods=False, exported_by="bob")
    import io, zipfile
    names = zipfile.ZipFile(io.BytesIO(z)).namelist()
    assert "METHODS.md" not in names and "project.enc" in names and "project.json" not in names
    assert b"fp_radius" not in zipfile.ZipFile(io.BytesIO(z)).read("project.enc")
    st_, m = project.load_zip(z, key)
    assert m["settings"]["fp_radius"] == 2 and m["exported_by"] == "bob"
    try:
        project.load_zip(z, security.new_key()); raise AssertionError("wrong key accepted")
    except ValueError:
        pass
    bad = io.BytesIO()
    with zipfile.ZipFile(bad, "w") as zz:
        zz.writestr("../evil.py", "x")
    try:
        project.load_zip(bad.getvalue(), key); raise AssertionError("unsafe zip accepted")
    except ValueError:
        pass
    # encrypted save/load in a per-user folder
    d = __import__("pathlib").Path(tempfile.mkdtemp())
    project.save({"library": lib}, meta, d / "alice", key)
    assert project.list_projects(d, all_owners=True) == ["alice/Test_plant"]
    assert project.load("Test_plant", d / "alice", key)[1]["species"] == "Test plant"
