"""PhytoProfiler - computational phytochemical profiling & metabolomics suspect-library builder.

Started by app.py (web) or desktop/launcher.py (standalone).
Works for any plant species. All data sources are free/public.
"""
from __future__ import annotations

import json
import os

import networkx as nx
import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
from scipy.cluster.hierarchy import fcluster, leaves_list, linkage
from scipy.spatial.distance import squareform
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

from core import (bioactivity, netpharm, pipeline, stats, chem, classify, datasets, druglike, msms, pathways, project, report, sources,
                  spectra, taxonomy)
from core import security
from core.http import Fetcher
import secrets as _pysecrets
import time as _time
import traceback as _tb
from pathlib import Path as _Path

st.set_page_config(page_title="PhytoProfiler", page_icon="🌿", layout="wide")


HIDE_CHROME = """<style>
#MainMenu, header [data-testid="stToolbar"], [data-testid="stDecoration"], footer,
.stDeployButton, [data-testid="stStatusWidget"] a, [data-testid="manage-app-button"] {display:none !important;}
</style>"""
st.markdown(HIDE_CHROME, unsafe_allow_html=True)


DESKTOP = os.environ.get("PHYTOPROFILER_DESKTOP") == "1"
SECRETS_FILE = _Path(".streamlit") / "secrets.toml"


def _secret(section: str) -> dict:
    if DESKTOP:
        try:
            import tomllib
            return tomllib.loads(SECRETS_FILE.read_text(encoding="utf-8")).get(section, {}) \
                if SECRETS_FILE.exists() else {}
        except Exception:  # noqa: BLE001
            return {}
    try:
        v = st.secrets.get(section, {})
        return {k: (dict(x) if hasattr(x, "keys") else x) for k, x in dict(v).items()}
    except Exception:  # noqa: BLE001 - no secrets file
        return {}


SEC = _secret("security")
USERS = {k.lower(): v for k, v in _secret("users").items()}
PROJECT_KEY = SEC.get("project_key") or None
TIMEOUT_MIN = int(SEC.get("session_timeout_min", 30))


def _logout(reason="logout"):
    u = st.session_state.get("_user", {}).get("username", "?")
    security.audit(u, reason)
    for k in list(st.session_state.keys()):
        del st.session_state[k]
    st.rerun()


def _login_gate() -> dict:
    """Returns the logged-in user dict, or stops the script with the login form."""
    if security.env_open_mode():
        return {"username": "local", "name": "Local user", "role": "admin"}
    u = st.session_state.get("_user")
    if u:
        if _time.time() - st.session_state.get("_last_active", 0) > TIMEOUT_MIN * 60:
            security.audit(u["username"], "session timeout")
            for k in list(st.session_state.keys()):
                del st.session_state[k]
            st.warning("Signed out after inactivity. Please sign in again.")
        else:
            st.session_state["_last_active"] = _time.time()
            return u
    st.title("🌿 PhytoProfiler")
    if not USERS:
        if not DESKTOP:
            st.error("No user accounts are configured, so the app is locked.")
        if DESKTOP:
            st.markdown("Welcome! Create the first **admin** account for this computer.")
        else:
          st.markdown("Create the first **admin** account below, copy the text it produces, and paste it into "
                    "the app's **Secrets** (Streamlit Cloud → your app → ⋮ → Settings → Secrets) or into "
                    "`.streamlit/secrets.toml`. Only the app owner can edit Secrets, so this page cannot be "
                    "used to break in. It disappears once accounts exist.")
        with st.form("setup"):
            c1, c2 = st.columns(2)
            un = c1.text_input("Admin username (a-z, 0-9, _ -)").strip().lower()
            nm = c2.text_input("Full name", key="setup_name")
            pw1 = c1.text_input("Password", type="password", key="setup_pw")
            pw2 = c2.text_input("Repeat password", type="password")
            go = st.form_submit_button("Generate secrets", type="primary")
        if go:
            import re as _re
            probs = security.password_problems(pw1)
            if not _re.fullmatch(r"[a-z0-9_-]{3,32}", un or ""):
                st.error("Username: 3-32 characters a-z, 0-9, _ or -")
            elif probs:
                st.error("Password needs " + ", ".join(probs))
            elif pw1 != pw2:
                st.error("Passwords do not match")
            else:
                _setup_block = ("[security]\n"
                        f'project_key = "{security.new_key()}"\n'
                        "session_timeout_min = 30\nmax_attempts = 5\nlockout_min = 15\nconfidential_mode = false\n\n"
                        f"[users.{un}]\n"
                        f'name = "{(nm or un).replace(chr(34), "")}"\n'
                        'role = "admin"\n'
                        f'password_hash = "{security.hash_password(pw1)}"\n')
                st.code(_setup_block, language="toml")
                if DESKTOP:
                    SECRETS_FILE.parent.mkdir(exist_ok=True)
                    if not SECRETS_FILE.exists():
                        SECRETS_FILE.write_text(_setup_block, encoding="utf-8")
                        security.audit(un, "first admin created (desktop)")
                    st.success("Account created on this computer. Keep a private copy of the project_key shown "
                               "above. Click Continue to sign in.")
                    st.button("Continue to sign in")
                else:
                    st.success("Paste this into Secrets and save; the app restarts with login enabled. Keep a "
                               "private copy of project_key: encrypted project files cannot be opened without it.")
        st.stop()
    with st.form("login", clear_on_submit=False):
        un = st.text_input("Username", key="login_user").strip().lower()
        pw = st.text_input("Password", type="password", key="login_pw")
        ok = st.form_submit_button("Sign in", type="primary")
    if ok and un:
        wait = security.locked_for(un)
        if wait:
            security.audit(un, "login blocked (locked)")
            st.error(f"Too many failed attempts. Try again in {wait // 60 + 1} min.")
            st.stop()
        rec = USERS.get(un)
        good = bool(rec) and security.verify_password(pw, rec.get("password_hash", ""))
        security.register_attempt(un, good, int(SEC.get("max_attempts", 5)), int(SEC.get("lockout_min", 15)))
        if good:
            user = {"username": un, "name": rec.get("name", un), "role": rec.get("role", "viewer")}
            st.session_state["_user"] = user
            st.session_state["_last_active"] = _time.time()
            security.audit(un, "login")
            st.rerun()
        security.audit(un, "login failed")
        _time.sleep(1.5)                       # slows password guessing
        st.error("Wrong username or password.")
    st.caption("Authorised research-group members only. All activity is logged.")
    st.stop()


USER = _login_gate()
ROLE = USER["role"]


def allowed(perm: str) -> bool:
    return security.can(ROLE, perm)


def audit(action: str, detail: str = ""):
    security.audit(USER["username"], action, detail)

# ---------------------------------------------------------------------------
# Session state
# ---------------------------------------------------------------------------
S = st.session_state
if "state" not in S:
    S.state = {}
if "meta" not in S:
    S.meta = {"species": "", "taxonomy": {}, "search_names": [], "sources_used": [], "settings": {}}
if "fetcher" not in S:
    S.fetcher = Fetcher("cache")
F: Fetcher = S.fetcher
F.offline = bool(SEC.get("confidential_mode", False)) or not allowed("external_queries") or \
    bool(S.get("_confidential", False))
USER_DIR = project.PROJECTS / USER["username"]
T: dict = S.state
M: dict = S.meta


def df(name) -> pd.DataFrame | None:
    x = T.get(name)
    return x if isinstance(x, pd.DataFrame) and not x.empty else None


def dl(label, data, fname, mime="text/csv", key=None):
    if not allowed("download_data"):
        return
    if isinstance(data, pd.DataFrame):
        data = data.to_csv(index=False).encode()
    st.download_button(label, data, file_name=fname, mime=mime, key=key or fname,
                       on_click=audit, args=("download", fname))


def have(name, msg) -> bool:
    if df(name) is None:
        st.info(msg)
        return False
    return True


if "figs" not in S:
    S.figs = {}


def show_fig(fig, title: str | None = None):
    """Display a plotly figure and keep it for the HTML report."""
    t = title or (fig.layout.title.text if fig.layout.title and fig.layout.title.text else None)
    if t:
        S.figs[t] = fig
    st.plotly_chart(fig, use_container_width=True)


def run_parallel(func, items, label: str, workers: int = 4) -> list:
    """Parallel network calls with a progress bar; results returned in input order."""
    items = list(items)
    out = [None] * len(items)
    if not items:
        return out
    bar = st.progress(0.0, label)
    for n, (i, res) in enumerate(F.pmap(func, items, workers), 1):
        out[i] = res
        bar.progress(n / len(items), f"{label} {n}/{len(items)}")
    bar.empty()
    return out


class StProgress:
    """Adapter: pipeline progress callback -> Streamlit progress bar."""
    def __init__(self):
        self.bar = st.progress(0.0)

    def __call__(self, n, total, label):
        self.bar.progress(n / max(total, 1), f"{label} {n}/{total}")


def focus_sel() -> dict:
    return classify.norm_sel(M.get("settings", {}).get("focus_sel"))


def work_lib() -> pd.DataFrame:
    """Working set used by every step after classification (sidebar focus)."""
    return pipeline.working_set(T["library"], focus_sel(), M["settings"].get("focus_all_steps", True))


def scope_banner():
    lib = T.get("library")
    if not isinstance(lib, pd.DataFrame):
        return
    w = work_lib()
    if len(w) == len(lib):
        st.caption(f"🎯 Working set: all {len(lib)} compounds"
                   + ("" if classify.sel_empty(focus_sel()) else " (classify in tab 4 to apply the focus)"))
    else:
        st.info(f"🎯 Working set: **{classify.focus_label(focus_sel())}** — {len(w)} of {len(lib)} compounds. "
                "Change it in the sidebar (Compound class focus).")


def sync_log():
    T["access_log"] = pd.DataFrame(F.log)
    n = len(F.log)
    if n > S.get("_audited_n", 0):
        audit("database queries", f"{n - S.get('_audited_n', 0)} requests ({M.get('species', '')})")
        S["_audited_n"] = n


# ---------------------------------------------------------------------------
# Sidebar: projects
# ---------------------------------------------------------------------------
with st.sidebar:
    st.title("🌿 PhytoProfiler")
    c1, c2 = st.columns([3, 1])
    c1.caption(f"👤 **{USER['name']}** · {ROLE}")
    if c2.button("Sign out", disabled=security.env_open_mode()):
        _logout()
    if allowed("external_queries") and not SEC.get("confidential_mode", False):
        S["_confidential"] = st.toggle("🔒 Confidential mode (no outside lookups)", value=S.get("_confidential", False),
                                       help="Nothing is sent to PubChem, ChEMBL or other services; only cached data "
                                            "and your own uploads are used.")
    elif F.offline:
        st.caption("🔒 Confidential / view-only mode: outside lookups are disabled.")

    all_view = allowed("view_all_projects")
    base = project.PROJECTS if all_view else USER_DIR
    existing = project.list_projects(base, all_owners=all_view)
    if existing:
        pick = st.selectbox("Open a saved project" + (" (all users)" if all_view else ""), ["—"] + existing)
        if st.button("Load project", disabled=pick == "—"):
            try:
                T_new, M_new = project.load(pick, base, PROJECT_KEY)
                S.state, S.meta, S.figs = T_new, M_new, {}
                audit("load project", pick)
                st.rerun()
            except Exception as e:  # noqa: BLE001
                st.error(f"Could not open project: {e}")

    zup = st.file_uploader("…or restore a project ZIP", type=["zip"], key="proj_zip",
                           help="Upload the 'Everything (ZIP)' file exported from tab 17 to continue earlier work.")
    if zup is not None and st.button("Restore from ZIP"):
        try:
            security.check_upload(zup, (".zip",))
            S.state, S.meta = project.load_zip(zup.getvalue(), PROJECT_KEY)
            audit("restore zip", zup.name)
            S.figs = {}
            st.rerun()
        except Exception as e:  # noqa: BLE001
            audit("restore zip failed", str(e))
            st.error(f"Could not restore: {e}")

    species = st.text_input("Plant species (binomial)", value=M.get("species") or "",
                            placeholder="e.g. Ocimum tenuiflorum, Curcuma longa, Ginkgo biloba")
    if species != M.get("species"):
        M["species"] = species.strip()

    M.setdefault("settings", {}).setdefault("prefix", "CMP")
    if allowed("change_settings"):
        with st.expander("Settings"):
            F.use_cache = st.checkbox("Use cached downloads (reproducible re-runs)", value=F.use_cache)
            F.delay = st.slider("Delay between requests (s)", 0.0, 2.0, F.delay, 0.05,
                                help="Be polite to public servers; PubChem allows max 5 requests/s.")
            M["settings"]["prefix"] = st.text_input("Compound ID prefix", value=M["settings"]["prefix"])
            M["settings"]["workers"] = st.slider("Parallel requests", 1, 8, int(M["settings"].get("workers", 4)),
                                                 help="Per-server rate limits are always respected.")

    with st.expander("🎯 Compound class focus", expanded=True):
        old = focus_sel()
        opts = classify.class_options(T.get("library"))
        keep = lambda vals, options: [v for v in vals if v in options]
        new = {
            "pathways": st.multiselect("Pathway (NPClassifier)", classify.NPC_PATHWAYS,
                                       default=keep(old["pathways"], classify.NPC_PATHWAYS)),
            "superclasses": st.multiselect("Superclass", opts["superclasses"],
                                           default=keep(old["superclasses"], opts["superclasses"])),
            "classes": st.multiselect("Class (found in this plant)", opts["classes"],
                                      default=keep(old["classes"], opts["classes"]),
                                      help="Filled after classification (tab 4) with every class detected."),
            "cf_classes": st.multiselect("ClassyFire class", opts["cf_classes"],
                                         default=keep(old["cf_classes"], opts["cf_classes"]),
                                         help="Filled when ClassyFire was used in tab 4."),
            "keyword": st.text_input("Keyword", value=old["keyword"],
                                     help="Any part of a class name or compound name, e.g. flavon, coumarin, glycoside"),
        }
        M["settings"]["focus_all_steps"] = st.toggle(
            "Use this focus in all steps until export", value=M["settings"].get("focus_all_steps", True))
        if new != old:
            M["settings"]["focus_sel"] = new
            lib_ = T.get("library")
            if isinstance(lib_, pd.DataFrame) and "npc_pathway" in lib_:
                T["library"] = classify.apply_focus(lib_, new)  # manual decisions are kept
        if isinstance(T.get("library"), pd.DataFrame):
            st.caption(f"Working set: {len(work_lib())} / {len(T['library'])} compounds")

    c1, c2 = st.columns(2)
    if c1.button("💾 Save project", disabled=not M.get("species") or not allowed("save_projects")):
        sync_log()
        p = project.save(T, {**M, "owner": USER["username"]}, USER_DIR, PROJECT_KEY)
        audit("save project", p.name)
        st.success(f"Saved: {p.name}")
    if c2.button("🆕 New / clear"):
        audit("clear session")
        S.state, S.meta = {}, {"species": "", "taxonomy": {}, "search_names": [], "sources_used": [], "settings": {}}
        S.figs = {}
        F.log.clear()
        st.rerun()
    if allowed("view_methods"):
        st.caption(f"Requests logged this session: {len(F.log)}")

    st.markdown("---")
    st.caption("Steps")
    for lbl, key in [("Taxonomy", "taxonomy"), ("Raw records", "raw_records"), ("Curated library", "library"),
                     ("Suspect list", "suspects"), ("Pathways", "pathways"), ("Datasets", "datasets")]:
        done = bool(M.get("taxonomy")) if key == "taxonomy" else df(key) is not None
        st.write(("✅ " if done else "⬜ ") + lbl)

if not M.get("species"):
    st.header("PhytoProfiler")
    st.write("Enter a plant species name in the sidebar to start, or load a saved team project.")
    st.markdown("""
**Workflow (one tab per step):** taxonomy → reported phytochemicals → structures & curation →
classification / focus-class review → descriptors & chemical space → similarity, scaffolds & network →
spectral suspect library → pathway hypotheses → public datasets → experimental feature matching → export.

Free sources: GBIF, LOTUS (Wikidata), KNApSAcK, IMPPAT, PubChem, NPClassifier, ClassyFire, MassBank,
KEGG, MetaboLights, Metabolomics Workbench.
""")
    st.stop()

st.header(f"*{M['species']}*")


# ---------------------------------------------------------------------------
# 1 Taxonomy
# ---------------------------------------------------------------------------
def _tab_0():
    st.subheader("Step 1 · Establish plant identity (GBIF Backbone)")
    if st.button("Resolve name with GBIF", type="primary"):
        with st.spinner("Querying GBIF…"):
            M["taxonomy"] = taxonomy.resolve_species(F, M["species"])
            tx = M["taxonomy"]
            if tx.get("matched"):
                M["search_names"] = [tx["accepted_name"]] + tx.get("synonyms", [])
        sync_log()
    tx = M.get("taxonomy") or {}
    if tx and not tx.get("matched"):
        st.error("No GBIF match. Check spelling; you can still continue with the name as typed.")
        M["search_names"] = M["search_names"] or [M["species"]]
    if tx.get("matched"):
        a, b, c = st.columns(3)
        a.metric("Accepted name", tx.get("accepted_name", ""))
        b.metric("Family", tx.get("family", ""))
        c.metric("Match", f"{tx.get('match_type')} ({tx.get('confidence')}%)")
        if tx.get("status") not in ("ACCEPTED", "DOUBTFUL"):
            st.warning(f"'{M['species']}' is a {tx.get('status')} in GBIF; searches use the accepted name + synonyms.")
        st.json({k: tx.get(k) for k in ("accepted_authorship", "rank", "kingdom", "order", "genus", "vernacular")},
                expanded=False)
    if M.get("search_names") or tx:
        opts = list(dict.fromkeys((M.get("search_names") or []) + [M["species"]]))
        M["search_names"] = st.multiselect(
            "Names used for database searches (keep only verified synonyms)", opts, default=opts)
        extra = st.text_input("Add another verified synonym")
        if extra and extra not in M["search_names"]:
            M["search_names"].append(extra)
    else:
        M["search_names"] = [M["species"]]
    M["plant_part_note"] = st.text_input("Plant part / voucher details (for your records)",
                                         value=M.get("plant_part_note", ""))

# ---------------------------------------------------------------------------
# 2 Phytochemicals
# ---------------------------------------------------------------------------
def _tab_1():
    st.subheader("Step 2 · Retrieve reported phytochemicals")
    names = M.get("search_names") or [M["species"]]
    st.caption("Searching: " + ", ".join(names))
    c1, c2, c3 = st.columns(3)
    use_lotus = c1.checkbox("LOTUS (via Wikidata)", True)
    infra = c1.checkbox("Include subspecies/varieties", True)
    use_knap = c2.checkbox("KNApSAcK", True)
    use_imppat = c3.checkbox("IMPPAT (Indian medicinal plants)", True)
    gfb = c3.number_input("Genus fallback if fewer than N records", 0, 500, 20,
                          help="Adds records from other species of the same genus, marked 'genus-level - context only'. "
                               "0 = off.")
    up = st.file_uploader("Optional: team literature records (CSV with 'name' and/or 'smiles', plus "
                          "plant_part, reference, doi…)", type=["csv"])
    try:
        security.check_upload(up, ('.csv',))
    except ValueError as _e:
        st.error(str(_e)); up = None
    with st.expander("CSV template"):
        st.code("name,smiles,plant_part,reference,doi\nquercetin,,leaves,Author 2015 J Nat Prod,10.xxxx/xxxx")

    if st.button("Retrieve records", type="primary"):
        with st.status("Searching databases…", expanded=True) as stat:
            raw, used = pipeline.retrieve(
                F, names, lotus=use_lotus, infraspecific=infra, knapsack=use_knap, imppat=use_imppat,
                upload=pd.read_csv(up, keep_default_na=False) if up is not None else None, log=st.write,
                genus_fallback=int(gfb))
            stat.update(label="Done", state="complete")
        T["raw_records"] = raw
        M["sources_used"] = used
        sync_log()

    raw = df("raw_records")
    if raw is not None:
        st.success(f"{len(raw)} uncurated records")
        st.bar_chart(raw["source_db"].value_counts())
        st.dataframe(raw, use_container_width=True, height=350)
        dl("Download uncurated master list", raw, "raw_records.csv")
    elif "raw_records" in T:
        st.warning("No records found. Try synonyms, the genus, or upload literature records.")

# ---------------------------------------------------------------------------
# 3 Structures & curation
# ---------------------------------------------------------------------------
def _tab_2():
    st.subheader("Steps 3-4 · Retrieve structures, standardize, deduplicate")
    if not have("raw_records", "Retrieve records in step 2 first."):
        return
    if st.button("Resolve structures & curate", type="primary"):
        lib, exc = pipeline.curate(F, T["raw_records"], M["species"], M["settings"]["prefix"],
                                   int(M["settings"].get("workers", 4)), StProgress())
        T["excluded"] = exc
        T["library"] = lib
        for k in ("suspects", "pathways", "edges", "scaffold_table", "similarity_matrix"):
            T.pop(k, None)
        sync_log()

    lib = df("library")
    if lib is not None:
        exc = T.get("excluded", pd.DataFrame())
        a, b, c = st.columns(3)
        a.metric("Raw records", len(T["raw_records"]))
        b.metric("Unique curated structures", len(lib))
        c.metric("Excluded / unresolved", len(exc))
        st.warning("Names matched to PubChem by name only are marked 'name match - verify'. "
                   "Check these against the original isolation paper.")
        if "species_level" in lib and (~lib["species_level"]).any():
            st.info(f"{int((~lib['species_level']).sum())} compounds come only from related species of the genus "
                    "(species_level = False). Treat them as context, not as reported constituents.")
        st.dataframe(lib[[c for c in ["compound_id", "name", "source_db", "n_sources", "species_level",
                                      "formula_rdkit", "exact_mass", "std_inchikey", "structure_source", "std_notes"]
                          if c in lib]], use_container_width=True, height=350)
        with st.expander("Structure gallery (first 40)"):
            img = chem.grid_image(lib["std_smiles"].head(40).tolist(), lib["name"].head(40).tolist())
            if img is not None:
                st.image(img)
        with st.expander(f"Exclusion log ({len(exc)})"):
            st.dataframe(exc, use_container_width=True)
        c1, c2, c3 = st.columns(3)
        with c1:
            dl("Curated library CSV", lib, "curated_library.csv")
        with c2:
            dl("Curated library SDF", chem.to_sdf(lib), "curated_library.sdf", "chemical/x-mdl-sdfile")
        with c3:
            dl("Exclusion log", exc, "exclusion_log.csv")

# ---------------------------------------------------------------------------
# 4 Classification
# ---------------------------------------------------------------------------
def _tab_3():
    st.subheader("Step 5 · Classify metabolites and review the focus class")
    if not have("library", "Curate structures in step 3 first."):
        return
    use_cf = st.checkbox("Also query ClassyFire (slower, server is often unavailable)", False)
    M["settings"]["use_classyfire"] = use_cf
    if st.button("Run NPClassifier", type="primary"):
        T["library"] = pipeline.classify_library(F, T["library"], use_cf, int(M["settings"].get("workers", 4)),
                                                 StProgress(), focus_sel())
        st.rerun()
        sync_log()

    lib = T["library"]
    if "npc_pathway" in lib:
        top = lib["npc_pathway"].replace("", "Unclassified").str.split("; ").explode()
        fig = px.bar(top.value_counts().reset_index(), x="count", y="npc_pathway", orientation="h",
                     title="NPClassifier pathway distribution", labels={"npc_pathway": ""})
        show_fig(fig)
        sc = lib["npc_superclass"].replace("", "Unclassified").value_counts().head(20).reset_index()
        show_fig(px.bar(sc, x="count", y="npc_superclass", orientation="h", title="Top superclasses",
                               labels={"npc_superclass": ""}))

        if "focus_final" not in lib:
            lib = classify.apply_focus(lib, focus_sel())
            T["library"] = lib
        fl = classify.focus_label(focus_sel())
        st.markdown(f"**Manual review — focus: {fl}.** Set via the sidebar. Tick or untick `focus_final` "
                    "after checking each structure; your decisions are kept when the focus changes.")
        show = lib[~lib["focus_suggestion"].isin(["outside focus"])] if st.checkbox(
            "Show only focus matches and compounds needing review", True) else lib
        edited = st.data_editor(
            show.assign(review_note=show.get("review_note", "")).reindex(
                columns=["compound_id", "name", "focus_suggestion", "focus_final", "npc_superclass",
                         "npc_class", "formula_rdkit", "review_note"]),
            disabled=["compound_id", "name", "focus_suggestion", "npc_superclass", "npc_class", "formula_rdkit"],
            use_container_width=True, key="alk_editor", height=350)
        if st.button("Save review"):
            upd = edited.set_index("compound_id")
            lib = lib.set_index("compound_id")
            changed = upd["focus_final"] != lib.loc[upd.index, "focus_final"].astype(bool)
            lib.loc[upd.index[changed], "focus_manual"] = upd.loc[changed, "focus_final"].astype(str)
            lib.loc[upd.index, "focus_final"] = upd["focus_final"]
            lib.loc[upd.index, "review_note"] = upd["review_note"].fillna("")
            T["library"] = lib.reset_index()
            st.success("Review saved")
        alk = T["library"][T["library"]["focus_final"] == True]  # noqa: E712
        st.metric(f"Confirmed in focus ({fl})", len(alk))
        dl("Focus-class shortlist CSV", alk, "focus_shortlist.csv")

    st.markdown("---")
    st.markdown("**Literature candidate screening** — check named compounds against the curated library")
    cand_txt = st.text_area("One compound name per line",
                            placeholder="quercetin\nursolic acid\nberberine")
    if st.button("Screen candidates") and cand_txt.strip():
        rows = []
        lib = T["library"]
        for nm in [x.strip() for x in cand_txt.splitlines() if x.strip()]:
            hit = lib[lib["synonyms"].str.lower().str.contains(nm.lower(), regex=False)]
            pc = sources.pubchem_by_name(F, nm)
            in_lib = not hit.empty or (pc and pc.get("inchikey") in set(lib["std_inchikey"]))
            rows.append({"candidate": nm, "in_curated_library": bool(in_lib),
                         "compound_id": hit["compound_id"].iloc[0] if not hit.empty else "",
                         "pubchem_cid": pc.get("pubchem_cid", ""), "inchikey": pc.get("inchikey", ""),
                         "smiles": pc.get("smiles", ""),
                         "status": "database-supported" if in_lib else
                         ("structure found, plant association NOT verified" if pc else "not found")})
        T["candidates"] = pd.DataFrame(rows)
        sync_log()
    if df("candidates") is not None:
        st.dataframe(T["candidates"], use_container_width=True)
        st.caption("Candidates not in the library need an original isolation reference before inclusion.")

# ---------------------------------------------------------------------------
# 5 Chemical space
# ---------------------------------------------------------------------------
DESC = ["MW", "exact_mass", "logP", "TPSA", "HBD", "HBA", "RotB", "rings", "aromatic_rings", "fsp3", "heavy_atoms"]
def _tab_4():
    st.subheader("Step 6 · Descriptors and chemical space")
    if not have("library", "Curate structures in step 3 first."):
        return
    scope_banner()
    sub = work_lib()
    feats = st.multiselect("Descriptors for PCA", DESC, default=[d for d in DESC if d != "exact_mass"])
    color_opts = [c for c in ("npc_pathway", "npc_superclass", "focus_suggestion", "bbb_like", "source_db")
                  if c in sub]
    color = st.selectbox("Colour by", color_opts) if color_opts else None
    if len(sub) >= 3 and len(feats) >= 2:
        X = StandardScaler().fit_transform(sub[feats].astype(float).fillna(0))
        pca = PCA(n_components=2).fit(X)
        pcs = pca.transform(X)
        plot = sub.assign(PC1=pcs[:, 0], PC2=pcs[:, 1])
        ev = pca.explained_variance_ratio_ * 100
        fig = px.scatter(plot, x="PC1", y="PC2", color=color, hover_data=["compound_id", "name", "formula_rdkit"],
                         title=f"Chemical space (PCA; PC1 {ev[0]:.1f}%, PC2 {ev[1]:.1f}%)",
                         labels={"PC1": f"PC1 ({ev[0]:.1f}%)", "PC2": f"PC2 ({ev[1]:.1f}%)"})
        show_fig(fig)
        load = pd.DataFrame(pca.components_.T, index=feats, columns=["PC1", "PC2"]).round(3)
        with st.expander("PCA loadings"):
            st.dataframe(load)
        st.caption("PCA shows structural diversity, not metabolite abundance.")
    dsel = st.selectbox("Distribution of", DESC, index=3)
    show_fig(px.histogram(sub, x=dsel, color=color, nbins=30))
    dm = sub.set_index("compound_id")[["name"] + DESC + ["lipinski_violations", "bbb_like"]]
    T["descriptor_matrix"] = dm
    st.dataframe(dm, use_container_width=True, height=300)
    dl("Descriptor matrix CSV", dm.reset_index(), "descriptor_matrix.csv")

# ---------------------------------------------------------------------------
# 6 Similarity, scaffolds, network
# ---------------------------------------------------------------------------
def _tab_5():
    st.subheader("Step 7 · Structural similarity, scaffolds, network")
    if not have("library", "Curate structures in step 3 first."):
        return
    c1, c2, c3, c4 = st.columns(4)
    rad = c1.number_input("Morgan radius", 1, 4, 2)
    bits = c2.selectbox("Bits", [1024, 2048, 4096], index=1)
    cut = c3.slider("Network edge cutoff (Tanimoto)", 0.3, 1.0, 0.7, 0.05)
    clt = c4.slider("Cluster distance threshold", 0.1, 0.9, 0.6, 0.05)
    scope_banner()
    M["settings"].update({"fp_radius": int(rad), "fp_bits": int(bits), "sim_cutoff": cut, "cluster_threshold": clt})
    if st.button("Compute similarity", type="primary"):
        lib = T["library"]
        sub = work_lib().reset_index(drop=True)
        fps = chem.fingerprints(sub["std_smiles"].tolist(), int(rad), int(bits))
        sim = chem.tanimoto_matrix(fps)
        ids = sub["compound_id"].tolist()
        T["similarity_matrix"] = pd.DataFrame(sim.round(4), index=ids, columns=ids)
        if len(sub) > 2:
            Z = linkage(squareform(1 - sim, checks=False), "average")
            clusters = fcluster(Z, t=clt, criterion="distance")
            order = leaves_list(Z)
        else:
            clusters, order = np.ones(len(sub), int), np.arange(len(sub))
        cl_map = dict(zip(ids, clusters))
        lib["cluster"] = lib["compound_id"].map(cl_map).fillna(0).astype(int)
        T["library"] = lib
        T["sim_order"] = [ids[i] for i in order]
        iu, ju = np.triu_indices(len(ids), k=1)
        keep = sim[iu, ju] >= cut
        edges = [{"source": ids[i], "target": ids[j], "tanimoto": round(float(sim[i, j]), 4)}
                 for i, j in zip(iu[keep], ju[keep])]
        T["edges"] = pd.DataFrame(edges, columns=["source", "target", "tanimoto"])
        G = nx.Graph()
        for _, r in sub.iterrows():
            G.add_node(r["compound_id"], name=str(r["name"]), pathway=str(r.get("npc_pathway", "")),
                       scaffold=str(r["murcko_scaffold"]), cluster=int(cl_map[r["compound_id"]]))
        for e in edges:
            G.add_edge(e["source"], e["target"], weight=e["tanimoto"])
        T["graphml"] = "\n".join(nx.generate_graphml(G))
        T["_graph"] = G
        scf = sub.groupby("murcko_scaffold").agg(n=("compound_id", "size"),
                                                  compounds=("name", lambda s: "; ".join(s[:10]))).reset_index()
        T["scaffold_table"] = scf.sort_values("n", ascending=False)

    if df("similarity_matrix") is not None:
        sm = T["similarity_matrix"]
        order = T.get("sim_order", list(sm.index))
        sm_o = sm.loc[order, order]
        names = T["library"].set_index("compound_id")["name"]
        fig = px.imshow(sm_o.values, x=order, y=order, color_continuous_scale="Viridis", zmin=0, zmax=1,
                        title="Tanimoto similarity (clustered order)", aspect="auto")
        fig.update_traces(customdata=np.array([[names.get(a, "")] * len(order) for a in order]),
                          hovertemplate="%{y} vs %{x}<br>Tanimoto %{z:.2f}<extra>%{customdata}</extra>")
        show_fig(fig)

        G = T.get("_graph")
        if G is not None and G.number_of_edges():
            pos = nx.spring_layout(G, seed=42, k=0.6)
            ex, ey = [], []
            for a, b in G.edges():
                ex += [pos[a][0], pos[b][0], None]
                ey += [pos[a][1], pos[b][1], None]
            nodes = [n for n in G.nodes() if G.degree(n) > 0]
            nd = pd.DataFrame({"id": nodes, "x": [pos[n][0] for n in nodes], "y": [pos[n][1] for n in nodes],
                               "name": [G.nodes[n]["name"] for n in nodes],
                               "pathway": [G.nodes[n]["pathway"] or "Unclassified" for n in nodes]})
            fig = px.scatter(nd, x="x", y="y", color="pathway", hover_data=["id", "name"],
                             title=f"Structure similarity network (Tanimoto ≥ {cut}; singletons hidden)")
            fig.add_trace(go.Scatter(x=ex, y=ey, mode="lines", line=dict(width=0.6, color="#999"),
                                     hoverinfo="skip", showlegend=False))
            fig.data = fig.data[::-1]
            fig.update_xaxes(visible=False); fig.update_yaxes(visible=False)
            show_fig(fig)
            st.caption("Chemical similarity network — not an experimental (MS/MS) molecular network.")
        st.markdown("**Bemis–Murcko scaffolds**")
        st.dataframe(T["scaffold_table"], use_container_width=True, height=250)
        nodes_df = work_lib()[["compound_id", "name", "murcko_scaffold", "cluster"] +
                                [c for c in ("npc_pathway", "npc_superclass", "focus_final") if c in T["library"]]]
        c1, c2, c3, c4 = st.columns(4)
        with c1:
            dl("Similarity matrix", sm.reset_index().rename(columns={"index": "compound_id"}), "similarity_matrix.csv")
        with c2:
            dl("Cytoscape nodes", nodes_df, "cytoscape_nodes.csv")
        with c3:
            dl("Cytoscape edges", T["edges"], "cytoscape_edges.csv")
        with c4:
            dl("GraphML", T["graphml"], "similarity_network.graphml", "application/xml")

# ---------------------------------------------------------------------------
# 7 Spectral suspect library
# ---------------------------------------------------------------------------
def _tab_6():
    st.subheader("Step 8 · Spectral suspect library")
    if not have("library", "Curate structures in step 3 first."):
        return
    adds = st.multiselect("Adducts", list(spectra.ADDUCTS), default=spectra.DEFAULT_ADDUCTS + ["[M]+"],
                          help="[M]+ is used only for permanently charged cations (e.g. quaternary ammonium compounds).")
    M["settings"]["adducts"] = adds
    lib = T["library"]
    scope_banner()
    sub = work_lib()
    c1, c2 = st.columns(2)
    if c1.button("Build suspect list", type="primary"):
        T["suspects"] = spectra.suspect_table(sub, adds)
    if c2.button("Search MassBank for measured spectra"):
        res = run_parallel(lambda k: spectra.massbank_lookup(F, k), sub["std_inchikey"].tolist(),
                           "Searching MassBank…", int(M["settings"].get("workers", 4)))
        mb = pd.DataFrame([r if isinstance(r, dict) and "_error" not in r
                           else {"massbank_n": 0, "massbank_status": "failed"} for r in res])
        for c in ("massbank_n", "massbank_accessions", "massbank_ion_modes",
                  "massbank_collision_energies", "massbank_status"):
            if c not in mb:
                mb[c] = 0 if c == "massbank_n" else ""
        mb.insert(0, "compound_id", sub["compound_id"].tolist())
        lib = lib.drop(columns=[c for c in mb.columns if c != "compound_id" and c in lib]).merge(
            mb, on="compound_id", how="left")
        lib["spectrum_status"] = np.where(lib["massbank_n"].fillna(0) > 0, "measured (MassBank)",
                                          "none found - predict (CFM-ID)")
        T["library"] = lib
        sync_log()
    if df("suspects") is not None:
        st.dataframe(T["suspects"], use_container_width=True, height=300)
        dl("Suspect list CSV", T["suspects"], "suspect_list.csv")
        piv = T["suspects"].pivot_table(index=["compound_id", "name", "formula"], columns="adduct",
                                        values="theoretical_mz").reset_index()
        dl("Suspect list (wide, for MZmine/MS-DIAL import)", piv, "suspect_list_wide.csv", key="wide")
    if "spectrum_status" in T["library"]:
        st.dataframe(T["library"][["compound_id", "name", "spectrum_status", "massbank_n", "massbank_accessions",
                                   "massbank_ion_modes"]], use_container_width=True, height=250)
    st.markdown("**Predicted spectra (CFM-ID)** — submit the batch file to CFM-ID 4 "
                "([web server](https://cfmid.wishartlab.com/predict) or Docker). Keep predicted spectra "
                "separate from measured ones and record the collision energies used.")
    T["cfmid"] = spectra.cfmid_batch(sub)
    dl("CFM-ID batch input", T["cfmid"], "cfmid_batch_input.txt", "text/plain")
    st.caption("GNPS spectral libraries: search compounds at https://library.gnps2.org/ ; "
               "use MetFrag / SIRIUS when you have observed MS/MS spectra.")

# ---------------------------------------------------------------------------
# 8 Pathways
# ---------------------------------------------------------------------------
def _tab_7():
    st.subheader("Step 9 · Pathway hypotheses (KEGG)")
    if not have("library", "Curate structures in step 3 first."):
        return
    lib = T["library"]
    scope_banner()
    sub = work_lib()
    if st.button("Map to KEGG", type="primary"):
        pathways.pathway_names(F)

        def _kegg(row):
            k = pathways.kegg_compound(F, row[0], row[1])
            return k, (pathways.kegg_pathways(F, k["kegg_id"]) if k["kegg_match"] == "exact name" else [])
        res = run_parallel(_kegg, list(zip(sub["name"], sub["formula_rdkit"])), "Querying KEGG…", 3)
        rows = []
        for r, out in zip(sub.itertuples(), res):
            k, pws = out if isinstance(out, tuple) else ({"kegg_id": "", "kegg_match": "failed"}, [])
            if pws:
                for pid, pname in pws:
                    rows.append({"compound_id": r.compound_id, "name": r.name, **k, "pathway_id": pid,
                                 "pathway": pname, "evidence": "KEGG reference map - hypothesis only"})
            else:
                rows.append({"compound_id": r.compound_id, "name": r.name, **k, "pathway_id": "", "pathway": "",
                             "evidence": "no pathway link" if k["kegg_id"] else "not in KEGG"})
        T["pathways"] = pd.DataFrame(rows)
        sync_log()
    if df("pathways") is not None:
        pw = T["pathways"]
        cnt = pw[pw["pathway"] != ""]["pathway"].value_counts().head(25).reset_index()
        if not cnt.empty:
            show_fig(px.bar(cnt, x="count", y="pathway", orientation="h", title="Pathway hits",
                                   labels={"pathway": ""}))
        st.dataframe(pw, use_container_width=True, height=300)
        dl("Pathway evidence table", pw, "pathway_evidence.csv")
        st.caption("Formula-only KEGG matches are not linked to pathways. Check PlantCyc/PMN manually: "
                   + datasets.manual_links(M["species"])["PlantCyc / PMN"])

# ---------------------------------------------------------------------------
# 9 Public datasets
# ---------------------------------------------------------------------------
def _tab_8():
    st.subheader("Step 10 · Public experimental datasets")
    names = M.get("search_names") or [M["species"]]
    genus = st.checkbox("Also search the genus (related species = context only)", False)
    q = names + ([M["species"].split()[0]] if genus else [])
    if st.button("Search repositories", type="primary"):
        parts = [datasets.metabolights(F, q), datasets.metabolomics_workbench(F, q)]
        inv = pd.concat([p for p in parts if not p.empty], ignore_index=True) if any(not p.empty for p in parts) \
            else pd.DataFrame(columns=["repository", "accession", "query", "title", "organism", "technology", "url"])
        for c in ("tissue", "extraction", "acquisition_mode", "raw_files_available", "relevance", "notes"):
            inv[c] = ""
        T["datasets"] = inv.drop_duplicates(subset=["repository", "accession"])
        sync_log()
    st.markdown("Manual checks: " + " · ".join(f"[{k}]({v})" for k, v in datasets.manual_links(M["species"]).items()))
    if "datasets" in T:
        st.caption("Fill in the metadata columns after opening each study. Add rows for GNPS/MassIVE hits.")
        T["datasets"] = st.data_editor(T["datasets"], num_rows="dynamic", use_container_width=True, key="ds_ed")
        if T["datasets"].empty:
            st.info("No datasets found automatically — availability for this species remains unconfirmed.")
        dl("Dataset inventory", T["datasets"], "dataset_inventory.csv")

# ---------------------------------------------------------------------------
# 10 Experimental feature matching
# ---------------------------------------------------------------------------
def _tab_9():
    st.subheader("Steps 11-12 · Match an experimental feature table to the suspect list")
    st.caption("Upload a feature table exported from MZmine, MS-DIAL or XCMS (one row per feature).")
    if not have("suspects", "Build the suspect list in step 7 first."):
        return
    ft = st.file_uploader("Feature table (CSV)", type=["csv"], key="ft")
    try:
        security.check_upload(ft, ('.csv',))
    except ValueError as _e:
        st.error(str(_e)); ft = None
    if ft is not None:
        feats = pd.read_csv(ft)
        cols = list(feats.columns)
        guess = lambda keys: next((i for i, c in enumerate(cols) if any(k in c.lower() for k in keys)), 0)
        c1, c2, c3, c4 = st.columns(4)
        mzc = c1.selectbox("m/z column", cols, index=guess(["m/z", "mz", "mass"]), key="fm_mz")
        rtc = c2.selectbox("RT column", ["(none)"] + cols, index=guess(["rt", "retention"]) + 1, key="fm_rt")
        ppm = c3.number_input("Tolerance (ppm)", 0.5, 50.0, 5.0, 0.5)
        pol = c4.radio("Polarity", ["pos", "neg"], horizontal=True)
        if st.button("Match", type="primary"):
            res = spectra.match_features(feats, T["suspects"], mzc, None if rtc == "(none)" else rtc, ppm, pol)
            T["feature_matches"] = res
        if df("feature_matches") is not None:
            res = T["feature_matches"]
            st.success(f"{res['feature_id'].nunique()} features matched to {res['compound_id'].nunique()} compounds")
            st.dataframe(res, use_container_width=True, height=350)
            show_fig(px.histogram(res, x="mass_error_ppm", nbins=40, title="Mass error distribution"),
                            use_container_width=True)
            dl("Feature matches", res, "feature_matches.csv")
        st.info("Precursor m/z matches are putative (MSI level 3). Level 2 needs MS/MS library match "
                "(GNPS/MassBank/SIRIUS); level 1 needs an authentic standard (m/z + RT + MS/MS).")

# ---------------------------------------------------------------------------
# 11 Export
# ---------------------------------------------------------------------------
def _tab_10():
    st.subheader("Step 13 · Master library, report and project export")
    if not have("library", "Curate structures in step 3 first."):
        return
    scope_banner()
    full = st.toggle("Export the full library instead of the working set", value=False,
                     disabled=len(work_lib()) == len(T["library"]))
    lib = (T["library"] if full else work_lib()).copy()
    sus = df("suspects")
    if sus is not None:
        wide = sus.pivot_table(index="compound_id", columns="adduct", values="theoretical_mz")
        wide.columns = [f"mz_{c}" for c in wide.columns]
        lib = lib.merge(wide, left_on="compound_id", right_index=True, how="left")
    pw = df("pathways")
    if pw is not None:
        lib = lib.merge(pw.groupby("compound_id").agg(kegg_id=("kegg_id", "first"),
                                                      kegg_pathways=("pathway", lambda s: "; ".join(x for x in s if x))),
                        left_on="compound_id", right_index=True, how="left")
    lib["annotation_confidence"] = "database record (no experimental confidence)"
    master_cols = ["compound_id", "name", "synonyms", "species", "plant_part", "source_db", "source_ids", "reference",
                   "doi", "pubchem_cid", "std_smiles", "std_inchikey", "formula_rdkit", "exact_mass", "npc_pathway",
                   "npc_superclass", "npc_class", "cf_superclass", "cf_class", "focus_suggestion", "focus_final",
                   "species_level", "murcko_scaffold", "cluster"] + \
                  [c for c in lib.columns if c.startswith("mz_")] + \
                  ["massbank_accessions", "spectrum_status", "kegg_id", "kegg_pathways", "epmc_hits",
                   "top_targets", "best_pchembl", "activity_basis", "QED", "lipinski_pass", "cns_rule_of_thumb",
                   "n_alerts", "annotation_confidence", "std_notes", "review_note"]
    master = lib[[c for c in master_cols if c in lib.columns]]
    st.dataframe(master, use_container_width=True, height=350)
    sdf = chem.to_sdf(master)
    c1, c2, c3 = st.columns(3)
    with c1:
        dl("Master library CSV", master, f"{project.slug(M['species'])}_master_library.csv")
    with c2:
        dl("Master library SDF", sdf, f"{project.slug(M['species'])}_master_library.sdf", "chemical/x-mdl-sdfile")
    sync_log()
    with c3:
        st.download_button("📦 Everything (ZIP)",
                           project.export_zip({**T, "library": master, "library_full": T["library"]}, M, sdf,
                                              key=PROJECT_KEY, include_methods=allowed("download_methods"),
                                              exported_by=USER["username"]),
                           on_click=audit, args=("download", "project ZIP"), disabled=not allowed("download_data"),
                           file_name=f"{project.slug(M['species'])}_PhytoProfiler.zip", mime="application/zip")
    html_rep = report.build(M, {**T, "library": lib}, S.figs,
                            project.methods_text(M, T) if allowed("view_methods") else "", USER["name"])
    st.download_button("📄 Interactive HTML report (share with the team)", html_rep.encode("utf-8"),
                       file_name=f"{project.slug(M['species'])}_report.html", mime="text/html",
                       on_click=audit, args=("download", "HTML report"), disabled=not allowed("download_data"))
    st.caption(f"The report includes the {len(S.figs)} figures shown in the other tabs this session "
               "(open each tab once to include its figures).")
    if not allowed("view_methods"):
        st.caption("🔐 Methods, parameters and the access log are available to administrators only.")
        return
    with st.expander("Auto-generated methods section"):
        st.markdown(project.methods_text(M, T))
    st.caption("On a hosted web app, storage is temporary: download the ZIP to keep your work and restore it "
               "later from the sidebar.")
    with st.expander(f"Access log ({len(F.log)} requests)"):
        st.dataframe(T["access_log"])


# ---------------------------------------------------------------------------
# Bioactivity & literature
# ---------------------------------------------------------------------------
def _scope_subset(label: str, key: str) -> pd.DataFrame:  # noqa: ARG001 - kept for call sites
    return work_lib()


def _tab_bio():
    st.subheader("Literature verification and known bioactivity")
    if not have("library", "Curate structures in step 3 first."):
        return
    scope_banner()
    workers = int(M["settings"].get("workers", 4))

    st.markdown("#### A · Literature co-mention (Europe PMC)")
    st.caption("Counts papers that mention the compound together with the plant name or a synonym. "
               "Use it to prioritize which records to check in the original isolation paper.")
    sub = _scope_subset("Scope", "lit_scope")
    extra = st.text_input("Optional extra term (Europe PMC syntax)", placeholder='anti-inflammatory OR antioxidant OR antidiabetic',
                          key="lit_extra")
    if st.button("Search literature", type="primary"):
        names = M.get("search_names") or [M["species"]]
        res = run_parallel(lambda n: bioactivity.literature(F, n, names, extra), sub["name"].tolist(),
                           "Searching Europe PMC…", workers)
        lit = pd.DataFrame([r if isinstance(r, dict) and "_error" not in r else {"epmc_hits": None}
                            for r in res])
        for c in ("epmc_hits", "epmc_top_papers", "epmc_query"):
            if c not in lit:
                lit[c] = None
        lit.insert(0, "compound_id", sub["compound_id"].tolist())
        lib = T["library"]
        lib = lib.drop(columns=[c for c in lit.columns if c != "compound_id" and c in lib]).merge(
            lit, on="compound_id", how="left")
        T["library"] = lib
        sync_log()
    lib = T["library"]
    if "epmc_hits" in lib:
        v = lib[lib["epmc_hits"].notna()]
        a, b = st.columns(2)
        a.metric("Compounds with ≥1 co-mention paper", int((v["epmc_hits"] > 0).sum()))
        b.metric("Without co-mention (verify manually)", int((v["epmc_hits"] == 0).sum()))
        st.dataframe(v.sort_values("epmc_hits", ascending=False)[
            ["compound_id", "name", "source_db", "epmc_hits", "epmc_top_papers"]], use_container_width=True, height=300)
        st.caption("Zero hits does not disprove occurrence: names, synonyms and full-text coverage vary.")

    st.markdown("---")
    st.markdown("#### B · Known bioactivity (ChEMBL)")
    sub = _scope_subset("Scope ", "bio_scope")
    c1, c2 = st.columns(2)
    use_sim = c1.checkbox("Include close analogues", True,
                          help="Activities of structurally similar ChEMBL compounds; labelled as analogue data.")
    thr = c2.slider("Analogue similarity threshold (%)", 70, 100, 85, disabled=not use_sim)
    if st.button("Fetch ChEMBL bioactivity", type="primary"):
        items = list(zip(sub["compound_id"], sub["name"], sub["std_inchikey"], sub["std_smiles"]))
        res = run_parallel(lambda t: bioactivity.compound_bioactivity(F, *t, use_sim, thr), items,
                           "Querying ChEMBL…", min(workers, 4))
        rows = [x for r in res if isinstance(r, list) for x in r]
        T["bioactivity"] = pd.DataFrame(rows)
        sync_log()
    bio = df("bioactivity")
    if bio is not None:
        bio = bio[bio["compound_id"].isin(work_lib()["compound_id"])]
        kw = st.text_input("Filter targets (comma-separated keywords)",
                           placeholder="monoamine oxidase, acetylcholinesterase, dopamine, synuclein, LRRK2")
        human = st.checkbox("Human targets only", True, key="bio_human")
        minp = st.slider("Minimum pChEMBL", 4.0, 9.0, 5.0, 0.5)
        f = bio[bio["pchembl"].fillna(0) >= minp]
        if human:
            f = f[f["organism"] == "Homo sapiens"]
        if kw.strip():
            pat = "|".join(k.strip() for k in kw.split(",") if k.strip())
            f = f[f["target"].str.contains(pat, case=False, regex=True)]
        a, b, c = st.columns(3)
        a.metric("Activity records", len(f))
        b.metric("Compounds", f["compound_id"].nunique())
        c.metric("Targets", f["target"].nunique())
        if not f.empty:
            top = (f.groupby("target").agg(compounds=("compound_id", "nunique"), best_pchembl=("pchembl", "max"))
                   .sort_values(["compounds", "best_pchembl"], ascending=False).head(25).reset_index())
            show_fig(px.bar(top, x="compounds", y="target", orientation="h", color="best_pchembl",
                            color_continuous_scale="Viridis", title="Most frequent targets (filtered)"))
            st.dataframe(f.sort_values("pchembl", ascending=False), use_container_width=True, height=320)
        if bio.empty:
            st.info("No bioactivity records for the current working set.")
            return
        summ = (bio.sort_values("pchembl", ascending=False).groupby("compound_id")
                .agg(n_activities=("target", "size"),
                     top_targets=("target", lambda s: "; ".join(list(dict.fromkeys(s))[:5])),
                     best_pchembl=("pchembl", "max"),
                     activity_basis=("basis", lambda s: "exact" if (s == "exact compound").any() else "analogue only"))
                .reset_index())
        lib = T["library"]
        lib = lib.drop(columns=[c for c in summ.columns if c != "compound_id" and c in lib]).merge(
            summ, on="compound_id", how="left")
        T["library"] = lib
        st.caption("ChEMBL data are in-vitro/in-vivo records from the literature. Analogue activities are "
                   "hypotheses for the plant compound, not measurements of it.")
        dl("Bioactivity table", f, "chembl_bioactivity_filtered.csv")


# ---------------------------------------------------------------------------
# Drug-likeness
# ---------------------------------------------------------------------------
def _tab_drug():
    st.subheader("Drug-likeness, CNS rules of thumb and structural alerts")
    if not have("library", "Curate structures in step 3 first."):
        return
    scope_banner()
    if st.button("Compute drug-likeness", type="primary") or ("QED" not in T["library"] and len(T["library"]) < 3000):
        lib = T["library"]
        dlk = pd.DataFrame([druglike.profile(s) for s in lib["std_smiles"]])
        if "QED" not in dlk:
            st.error("No structures could be profiled; check the curated library in step 3.")
            return
        lib = lib.drop(columns=[c for c in dlk.columns if c in lib])
        T["library"] = pd.concat([lib.reset_index(drop=True), dlk], axis=1)
    lib = T["library"]
    if "QED" not in lib:
        return
    sub = _scope_subset("Scope", "drug_scope")
    a, b, c, d = st.columns(4)
    a.metric("Lipinski pass", f"{int(sub['lipinski_pass'].sum())}/{len(sub)}")
    b.metric("Veber pass", int(sub["veber_pass"].sum()))
    c.metric("CNS rule-of-thumb", int(sub["cns_rule_of_thumb"].sum()))
    d.metric("With PAINS/Brenk/NIH alerts", int((sub["n_alerts"] > 0).sum()))
    color = "npc_pathway" if "npc_pathway" in sub else None
    show_fig(px.scatter(sub.assign(QED=sub["QED"].fillna(0.05)), x="logP", y="TPSA", color=color, size="QED", hover_data=["compound_id", "name"],
                        title="Polarity vs lipophilicity (Crippen logP ≈ WLOGP)")
             .add_hline(y=90, line_dash="dot", annotation_text="TPSA 90 (CNS)")
             .add_hline(y=140, line_dash="dot", annotation_text="TPSA 140 (oral)"))
    cols = ["compound_id", "name", "QED", "lipinski_pass", "veber_pass", "egan_pass", "ghose_pass",
            "cns_rule_of_thumb", "NP_likeness", "SA_score", "n_alerts", "alerts"]
    st.dataframe(sub[[c for c in cols if c in sub]].sort_values("QED", ascending=False),
                 use_container_width=True, height=350)
    st.caption("Rules of thumb only; they do not replace ADMET experiments. Alerts flag substructures "
               "that often cause assay interference or reactivity.")
    dl("Drug-likeness table", sub[[c for c in cols if c in sub]], "druglikeness.csv")


# ---------------------------------------------------------------------------
# MS/MS spectral matching
# ---------------------------------------------------------------------------
def _read_spectra(files) -> list[dict]:
    out = []
    for f in files or []:
        security.check_upload(f, (".mgf", ".msp", ".txt"))
        txt = f.getvalue().decode("utf-8", errors="ignore")
        out += msms.read_mgf(txt) if "BEGIN IONS" in txt.upper() else msms.read_msp(txt)
    return out


def _tab_msms():
    st.subheader("MS/MS library matching (towards MSI level 2)")
    st.markdown("Upload your **experimental MS/MS** (MGF from MZmine / MS-DIAL / SIRIUS export) and one or "
                "more **reference libraries** (MSP/MGF from MassBank, GNPS, MoNA, or CFM-ID predictions).")
    c1, c2 = st.columns(2)
    qf = c1.file_uploader("Experimental spectra (MGF/MSP)", type=["mgf", "msp", "txt"], accept_multiple_files=True)
    rf = c2.file_uploader("Reference library (MGF/MSP)", type=["mgf", "msp", "txt"], accept_multiple_files=True)
    ref_kind = c2.radio("Reference type", ["Measured", "Predicted (CFM-ID)"], horizontal=True)
    c1, c2, c3, c4, c5 = st.columns(5)
    ppm = c1.number_input("Precursor tol (ppm)", 1.0, 50.0, 10.0)
    ftol = c2.number_input("Fragment tol (Da)", 0.001, 0.5, 0.02, format="%.3f")
    mins = c3.slider("Min cosine", 0.3, 1.0, 0.7, 0.05)
    minp = c4.number_input("Min matched peaks", 1, 20, 4)
    mod = c5.checkbox("Modified cosine", False, help="Also matches peaks shifted by the precursor mass difference "
                                                     "(finds analogues; use with precursor filter off).")
    pf = st.checkbox("Only compare spectra with matching precursor m/z", True)
    if qf and rf and st.button("Run MS/MS matching", type="primary"):
        q, r = _read_spectra(qf), _read_spectra(rf)
        st.write(f"{len(q)} query spectra · {len(r)} reference spectra")
        with st.spinner("Scoring…"):
            res = msms.search(q, r, df("suspects"), ppm, ftol, mins, int(minp), mod, pf)
        if not res.empty and ref_kind.startswith("Predicted"):
            res.loc[res["cosine"].notna(), "annotation_level"] = "MSI level 3 (match to predicted spectrum)"
        T["msms_matches"] = res
        S["_msms_q"], S["_msms_r"] = q, r
    res = df("msms_matches")
    if res is not None:
        a, b, c = st.columns(3)
        a.metric("Queries with library match", res.loc[res["cosine"].notna(), "query_id"].nunique())
        b.metric("…of which in plant suspect list", res.loc[res["in_plant_suspect_list"] & res["cosine"].notna(),
                                                           "query_id"].nunique())
        c.metric("Precursor-only suspects", int((res["cosine"].isna()).sum()))
        st.dataframe(res, use_container_width=True, height=330)
        dl("MS/MS matches", res, "msms_matches.csv")
        hits = res[res["cosine"].notna()].reset_index(drop=True)
        if not hits.empty and S.get("_msms_q"):
            pick = st.selectbox("Mirror plot", hits.index,
                                format_func=lambda i: f"{hits.at[i, 'query_id']} ↔ {hits.at[i, 'ref_name']} "
                                                      f"(cos {hits.at[i, 'cosine']})")
            qs = next((x for x in S["_msms_q"] if x["id"] == hits.at[pick, "query_id"]), None)
            rs = next((x for x in S["_msms_r"] if x["id"] == hits.at[pick, "ref_id"]), None)
            if qs and rs:
                m1, i1, m2, i2 = msms.mirror_data(qs, rs)
                fig = go.Figure()
                fig.add_bar(x=m1, y=i1, name="experimental", width=0.6, marker_color="#1f5a3d")
                fig.add_bar(x=m2, y=i2, name="reference", width=0.6, marker_color="#c0504d")
                fig.update_layout(title="Mirror plot", xaxis_title="m/z", yaxis_title="relative intensity (√)",
                                  bargap=0)
                st.plotly_chart(fig, use_container_width=True)
    st.info("Level 2 = MS/MS match to a measured library spectrum. Level 1 needs an authentic standard run "
            "under the same conditions (m/z, RT and MS/MS).")


# ---------------------------------------------------------------------------
# Compare plants
# ---------------------------------------------------------------------------
def _tab_compare():
    st.subheader("Compare plants (saved team projects)")
    all_view = allowed("view_all_projects")
    base = project.PROJECTS if all_view else USER_DIR
    projs = project.list_projects(base, all_owners=all_view)
    cur = project.slug(M["species"]) if not all_view else f"{USER['username']}/{project.slug(M['species'])}"
    choice = st.multiselect("Projects to compare", projs, default=[p for p in projs if p == cur])
    level = st.radio("Match compounds by", ["Skeleton (InChIKey first block, ignores stereo)", "Exact InChIKey"],
                     horizontal=True)
    if len(choice) < 2:
        st.info("Save at least two plant projects (sidebar → Save project), then pick them here.")
        return
    sets, names = {}, {}
    for p in choice:
        st_, _ = project.load(p, base, PROJECT_KEY)
        lib = st_.get("library")
        if lib is None or lib.empty:
            continue
        key = lib["std_inchikey"].str[:14] if level.startswith("Skeleton") else lib["std_inchikey"]
        sets[p] = set(key)
        names.update(dict(zip(key, lib["name"])))
    if len(sets) < 2:
        st.warning("Selected projects need curated libraries.")
        return
    allk = sorted(set().union(*sets.values()))
    pres = pd.DataFrame({p: [k in s for k in allk] for p, s in sets.items()}, index=allk)
    pres.insert(0, "name", [names.get(k, "") for k in allk])
    pres["n_plants"] = pres[list(sets)].sum(axis=1)
    a, b = st.columns(2)
    a.metric("Compounds in all selected plants", int((pres["n_plants"] == len(sets)).sum()))
    b.metric("Total unique compounds", len(pres))
    uniq = pd.DataFrame({"plant": list(sets), "total": [len(s) for s in sets.values()],
                         "unique": [int((pres[p] & (pres["n_plants"] == 1)).sum()) for p in sets]})
    show_fig(px.bar(uniq.melt(id_vars="plant"), x="plant", y="value", color="variable", barmode="group",
                    title="Compounds per plant (total vs unique)"))
    ks = list(sets)
    jac = pd.DataFrame([[len(sets[x] & sets[y]) / max(len(sets[x] | sets[y]), 1) for y in ks] for x in ks],
                       index=ks, columns=ks)
    show_fig(px.imshow(jac.round(2), text_auto=True, zmin=0, zmax=1, color_continuous_scale="Greens",
                       title="Jaccard similarity of compound sets"))
    st.dataframe(pres.sort_values("n_plants", ascending=False), use_container_width=True, height=330)
    dl("Presence/absence matrix", pres.reset_index().rename(columns={"index": "key"}), "plant_comparison.csv")


# ---------------------------------------------------------------------------
# Experimental statistics
# ---------------------------------------------------------------------------
def _memo(name: str, parts: tuple, fn, spinner: str):
    """Small per-session cache (st.cache_data needs source code, which compiled builds do not ship)."""
    import hashlib
    h = hashlib.sha1(name.encode())
    for p in parts:
        if isinstance(p, (pd.DataFrame, pd.Series)):
            h.update(pd.util.hash_pandas_object(p, index=True).values.tobytes())
            h.update(str(list(getattr(p, "columns", [p.name]))).encode())
        else:
            h.update(repr(p).encode())
    store = S.setdefault("_memo", {})
    k = h.hexdigest()
    if k not in store:
        with st.spinner(spinner):
            store[k] = fn()
        if len(store) > 12:
            store.pop(next(iter(store)))
    return store[k]


def _preprocess_cached(X, meta, br, mp, rsd, imp, norm, tr, sc):
    return _memo("pre", (X, meta, br, mp, rsd, imp, norm, tr, sc),
                 lambda: stats.preprocess(X, meta, blank_ratio=br, min_present=mp, qc_rsd=rsd, impute=imp,
                                          norm=norm, transform=tr, scale=sc), "Pre-processing...")


def _plsda_cached(Xs, g, ncomp, nperm):
    return _memo("pls", (Xs, g, ncomp, nperm), lambda: stats.plsda(Xs, g, ncomp, nperm),
                 "PLS-DA with cross-validation and permutations...")


def _guess_type(name: str) -> str:
    n = name.lower()
    return "QC" if "qc" in n or "pool" in n else ("blank" if "blank" in n or "blk" in n else "sample")


def _tab_stats():
    st.subheader("Statistics on your LC-MS feature table")
    st.caption("Feature table from MZmine / MS-DIAL / XCMS: one row per feature, one column per sample "
               "(peak areas or heights). Works without the database steps too.")
    ft = st.file_uploader("Feature table (CSV)", type=["csv"], key="st_ft")
    try:
        security.check_upload(ft, ('.csv',))
    except ValueError as _e:
        st.error(str(_e)); ft = None
    if ft is None:
        st.info("Upload a feature table to start. Tip: include QC (pooled) and blank injections; name them "
                "with 'QC' / 'blank' so they are detected automatically.")
        return
    raw = pd.read_csv(ft)
    cols = list(raw.columns)
    guess = lambda keys, d=0: next((i for i, c in enumerate(cols) if any(k in c.lower() for k in keys)), d)
    c1, c2, c3 = st.columns(3)
    idc = c1.selectbox("Feature ID column", cols, index=guess(["row id", "feature", "id", "alignment"]))
    mzc = c2.selectbox("m/z column", ["(none)"] + cols, index=guess(["m/z", "mz"], -1) + 1, key="stats_mz")
    rtc = c3.selectbox("RT column", ["(none)"] + cols, index=guess(["retention", "rt"], -1) + 1, key="stats_rt")
    numeric = [c for c in cols if c not in (idc, mzc, rtc) and pd.api.types.is_numeric_dtype(raw[c])]
    area = [c for c in numeric if "area" in c.lower()] or [c for c in numeric if "height" in c.lower()] or numeric
    samples = st.multiselect("Sample intensity columns", numeric, default=area)
    if len(samples) < 4:
        st.warning("Select at least 4 sample columns.")
        return
    st.markdown("**Sample metadata** — set group and type (sample / QC / blank). You can also upload it.")
    mf = st.file_uploader("Metadata CSV (sample, group, type)", type=["csv"], key="st_meta")
    try:
        security.check_upload(mf, ('.csv',))
    except ValueError as _e:
        st.error(str(_e)); mf = None
    if mf is not None:
        meta = pd.read_csv(mf)
        meta.columns = [c.lower() for c in meta.columns]
    else:
        base = pd.DataFrame({"sample": samples, "group": "", "type": [_guess_type(s) for s in samples]})
        meta = st.data_editor(base, use_container_width=True, key="st_meta_ed", height=260,
                              column_config={"type": st.column_config.SelectboxColumn(
                                  options=["sample", "QC", "blank"])})
    meta = meta[meta["sample"].isin(samples)].copy()
    meta["type"] = meta["type"].fillna("sample").astype(str)
    meta["group"] = meta["group"].fillna("").astype(str).str.strip()
    meta.loc[meta["type"].str.lower() == "qc", "group"] = meta["group"].replace("", "QC")
    meta.loc[meta["type"].str.lower() == "blank", "group"] = meta["group"].replace("", "blank")
    real = meta[meta["type"].str.lower() == "sample"]
    if real["group"].replace("", np.nan).isna().any() or real["group"].nunique() < 2:
        st.info("Give every biological sample a group (at least two groups).")
        return

    with st.expander("Pre-processing settings", expanded=False):
        c1, c2, c3, c4 = st.columns(4)
        br = c1.number_input("Blank ratio (sample/blank ≥)", 0.0, 20.0, 3.0)
        mp = c2.slider("Min. presence in ≥1 group", 0.0, 1.0, 0.5, 0.05)
        rsd = c3.slider("Max QC RSD", 0.0, 1.0, 0.30, 0.05, help="Applied when ≥3 QC injections")
        imp = c4.selectbox("Imputation", ["min/5", "half-min", "median"])
        c1, c2, c3 = st.columns(3)
        norm = c1.selectbox("Normalization", ["PQN", "Sum (TIC)", "Median", "None"])
        tr = c2.selectbox("Transformation", ["log2", "log10", "cube root", "None"])
        sc = c3.selectbox("Scaling", ["Pareto", "Auto (UV)", "Mean-centre", "None"])
    X = raw.set_index(raw[idc].astype(str))[samples]
    Xs, normd, plog = _preprocess_cached(X, meta, br, mp, rsd, imp, norm, tr, sc)
    st.write("Features: " + " → ".join(f"{k.replace('_', ' ')} {v}" for k, v in plog.items()))
    if Xs.shape[0] < 3:
        st.error("Too few features left after filtering; relax the settings.")
        return
    logX = np.log2(normd)
    g_all = meta.set_index("sample")["group"]
    g = real.set_index("sample")["group"]

    # PCA (with QCs, for QC clustering check)
    no_blank = meta.loc[meta["type"].str.lower() != "blank", "sample"].tolist()
    scs, _, ev = stats.pca_scores(Xs[[s for s in Xs.columns if s in no_blank]])
    plot = scs.join(g_all.rename("group"))
    show_fig(px.scatter(plot, x="PC1", y="PC2", color="group", hover_name=plot.index,
                        labels={"PC1": f"PC1 ({ev[0]:.1f}%)", "PC2": f"PC2 ({ev[1]:.1f}%)"},
                        title="PCA scores (QCs should cluster tightly)"))

    # PLS-DA
    st.markdown("#### PLS-DA")
    c1, c2 = st.columns(2)
    ncomp = c1.number_input("Components", 1, 5, 2)
    nperm = c2.number_input("Permutations", 0, 1000, 100, 50)
    res = _plsda_cached(Xs[g.index], g, int(ncomp), int(nperm))
    a, b, c, d = st.columns(4)
    a.metric("R²Y", f"{res['R2Y']:.2f}")
    b.metric("Q² (CV)", f"{res['Q2']:.2f}" if not np.isnan(res["Q2"]) else "n/a")
    c.metric("CV accuracy", f"{res['cv_accuracy']:.2f}" if not np.isnan(res["cv_accuracy"]) else "n/a")
    d.metric("Permutation p", f"{res['perm_p']:.3f}" if not np.isnan(res["perm_p"]) else "n/a")
    if not np.isnan(res["Q2"]) and res["Q2"] < 0.4:
        st.warning("Q² < 0.4 or a non-significant permutation test means the separation may be overfitted.")
    show_fig(px.scatter(res["scores"].join(g), x="t1", y="t2", color="group", hover_name=res["scores"].index,
                        title="PLS-DA scores"))

    # univariate
    st.markdown("#### Univariate comparison")
    grp = sorted(g.unique())
    c1, c2, c3 = st.columns(3)
    g1 = c1.selectbox("Reference group", grp, index=0)
    g2 = c2.selectbox("Comparison group", grp, index=1 if len(grp) > 1 else 0)
    test = c3.selectbox("Test", ["Welch t-test", "Mann-Whitney U"])
    c1, c2 = st.columns(2)
    fdr_cut = c1.number_input("FDR cut-off", 0.001, 0.5, 0.05)
    fc_cut = c2.number_input("|log2FC| cut-off", 0.0, 5.0, 1.0)
    uni = stats.univariate(normd, logX, g, g1, g2, test) if g1 != g2 else pd.DataFrame()
    out = pd.DataFrame(index=Xs.index)
    if mzc != "(none)":
        out["mz"] = raw.set_index(raw[idc].astype(str))[mzc].reindex(out.index)
    if rtc != "(none)":
        out["rt"] = raw.set_index(raw[idc].astype(str))[rtc].reindex(out.index)
    out["VIP"] = res["vip"].round(3)
    if len(grp) > 2:
        out = out.join(stats.anova(logX[g.index], g).add_prefix("anova_"))
    if not uni.empty:
        out = out.join(uni)
        out["significant"] = (out["FDR"] <= fdr_cut) & (out["log2FC"].abs() >= fc_cut)
    # annotations from other tabs
    ann = []
    if df("feature_matches") is not None:
        fm = T["feature_matches"].assign(feature_id=lambda d: d["feature_id"].astype(str))
        ann.append(fm.groupby("feature_id")["name"].agg(lambda s: "; ".join(dict.fromkeys(s)))
                   .rename("suspect_match (L3)"))
    if df("msms_matches") is not None:
        mm = T["msms_matches"][T["msms_matches"]["cosine"].notna()].assign(
            query_id=lambda d: d["query_id"].astype(str))
        ann.append(mm.sort_values("cosine", ascending=False).groupby("query_id")["ref_name"].first()
                   .rename("msms_match (L2)"))
    for a_ in ann:
        out = out.join(a_)
    out.index.name = "feature_id"
    T["stats_results"] = out.reset_index()

    if not uni.empty:
        v = out.reset_index()
        v["label"] = np.where(v["significant"], np.where(v["log2FC"] > 0, f"up in {g2}", f"down in {g2}"), "n.s.")
        show_fig(px.scatter(v, x="log2FC", y="minus_log10_p", color="label", hover_data=[
            c for c in ["feature_id", "mz", "rt", "FDR", "VIP", "suspect_match (L3)", "msms_match (L2)"] if c in v],
            color_discrete_map={"n.s.": "#bbbbbb"}, title=f"Volcano plot: {g2} vs {g1}",
            labels={"minus_log10_p": "-log10 p"}))
    top = out.sort_values("VIP", ascending=False).head(25).reset_index()
    show_fig(px.bar(top[::-1], x="VIP", y="feature_id", orientation="h", title="Top 25 features by VIP"))
    n_hm = st.slider("Heatmap: top features by VIP", 10, 100, 40, 5)
    hm_ids = out.sort_values("VIP", ascending=False).head(n_hm).index
    Z = logX.loc[hm_ids, g.sort_values().index]
    Z = Z.sub(Z.mean(axis=1), axis=0).div(Z.std(axis=1).replace(0, 1), axis=0)
    if len(Z) > 2:
        Z = Z.iloc[leaves_list(linkage(Z.values, "average"))]
    show_fig(px.imshow(Z, color_continuous_scale="RdBu_r", zmin=-2.5, zmax=2.5, aspect="auto",
                       title="Heatmap (z-scored log intensities)"))
    pick = st.selectbox("Box plot of feature", out.sort_values("VIP", ascending=False).index[:200])
    bx = logX.loc[pick, g.index].rename("log2 intensity").to_frame().join(g)
    st.plotly_chart(px.box(bx, x="group", y="log2 intensity", points="all", title=f"Feature {pick}"),
                    use_container_width=True)
    st.dataframe(out.sort_values("VIP", ascending=False), use_container_width=True, height=330)
    dl("Statistics results", out.reset_index(), "statistics_results.csv")
    dl("Processed (scaled) matrix", Xs.reset_index(), "processed_matrix.csv", key="pm")
    M["settings"]["stats"] = {"blank_ratio": br, "min_presence": mp, "qc_rsd": rsd, "imputation": imp,
                              "normalization": norm, "transformation": tr, "scaling": sc, "plsda_components": int(ncomp),
                              "permutations": int(nperm), "test": test, "fdr": fdr_cut, "log2fc": fc_cut}


# ---------------------------------------------------------------------------
# Network pharmacology
# ---------------------------------------------------------------------------
def _tab_netpharm():
    st.subheader("Network pharmacology: compounds → targets → disease")
    if not have("bioactivity", "Fetch ChEMBL bioactivity first (tab 'Literature & bioactivity')."):
        return
    st.caption("Works for any disease or phenotype in Open Targets (e.g. diabetes, cancers, inflammation, "
               "neurodegeneration, infections).")
    scope_banner()
    bio = T["bioactivity"]
    bio = bio[bio["compound_id"].isin(work_lib()["compound_id"])]
    c1, c2, c3 = st.columns(3)
    minp = c1.slider("Min pChEMBL for a compound-target link", 4.0, 9.0, 6.0, 0.5,
                     help="6 = 1 µM; 5 = 10 µM")
    exact_only = c2.checkbox("Exact compounds only (no analogue data)", False)
    human = c3.checkbox("Human targets only", True, key="np_human")
    b = bio[bio["pchembl"].fillna(0) >= minp]
    if human:
        b = b[b["organism"] == "Homo sapiens"]
    if exact_only:
        b = b[b["basis"] == "exact compound"]
    st.caption(f"{b['compound_id'].nunique()} compounds · {b['target_chembl_id'].nunique()} ChEMBL targets after filters")

    st.markdown("#### Disease")
    c1, c2 = st.columns([3, 1])
    dtext = c1.text_input("Disease name", value=M.get("settings", {}).get("disease_text", ""),
                          placeholder="e.g. type 2 diabetes, Alzheimer disease, rheumatoid arthritis, breast cancer")
    if c2.button("Search Open Targets"):
        S["_dis_hits"] = netpharm.disease_search(F, dtext)
        M["settings"]["disease_text"] = dtext
    hits = S.get("_dis_hits") or ([M["settings"]["disease"]] if M.get("settings", {}).get("disease") else [])
    if not hits:
        st.info("Search a disease to continue.")
        return
    dis = st.selectbox("Disease", hits, format_func=lambda h: f"{h['name']} ({h['id']})")
    min_ot = st.slider("Min Open Targets association score", 0.0, 1.0, 0.2, 0.05)
    tids = sorted(b["target_chembl_id"].dropna().unique()) if "target_chembl_id" in b else []
    if st.button("Build network", type="primary", disabled=not len(tids)):
        M["settings"]["disease"] = dis
        with st.spinner("Disease targets (Open Targets)…"):
            dt = netpharm.disease_targets(F, dis["id"])
        if dt is None or dt.empty:
            st.warning(f"Open Targets returned no targets for {dis['name']}. Try another disease term, or "
                       "check the connection and run it again.")
            return
        tg = run_parallel(lambda t: netpharm.chembl_target_genes(F, t), tids, "Mapping targets to genes…", 4)
        rows = [x for x in tg if isinstance(x, dict) and "_error" not in x and x.get("genes")]
        if not rows:
            st.warning(f"None of the {len(tids)} ChEMBL targets could be mapped to a human gene symbol. "
                       "This usually means the targets are cell lines or protein complexes rather than single "
                       "proteins. Lower the pChEMBL threshold or untick 'Exact compounds only' to widen the set.")
            return
        tmap = pd.DataFrame(rows).explode("genes").dropna(subset=["genes"])
        ct = b.merge(tmap[["target_chembl_id", "genes"]], on="target_chembl_id").rename(columns={"genes": "gene"})
        if ct.empty:
            st.warning("No compound-to-gene links survived the filters. Lower the pChEMBL threshold.")
            return
        ct = (ct.sort_values("pchembl", ascending=False)
              .groupby(["compound_id", "name", "gene"], as_index=False)
              .agg(best_pchembl=("pchembl", "max"), basis=("basis", "first"), activity_type=("type", "first")))
        T["compound_targets"] = ct
        T["disease_targets"] = dt
        sync_log()
    if not len(tids):
        st.warning("No ChEMBL targets pass the current filters, so there is nothing to map. Lower the minimum "
                   "pChEMBL, untick 'Exact compounds only', or widen the compound class focus in the sidebar.")
        return
    ct, dt = df("compound_targets"), df("disease_targets")
    if ct is None or dt is None:
        return
    dsel = dt[dt["ot_score"] >= min_ot]
    overlap = sorted(set(ct["gene"]) & set(dsel["gene"]))
    a, b_, c = st.columns(3)
    a.metric("Compound targets (genes)", ct["gene"].nunique())
    b_.metric("Disease targets", len(dsel))
    c.metric("Overlap", len(overlap))
    if not overlap:
        st.warning("No overlapping targets. Lower the pChEMBL or Open Targets thresholds, or include analogues.")
        return
    core = ct[ct["gene"].isin(overlap)].merge(dsel[["gene", "ot_score", "target_name"]], on="gene")
    T["netpharm_edges"] = core
    st.dataframe(core.sort_values(["ot_score", "best_pchembl"], ascending=False), use_container_width=True, height=260)

    # tripartite network
    comps = core.drop_duplicates("compound_id")
    ots = dsel.groupby("gene")["ot_score"].max()
    genes = sorted(overlap, key=lambda x: -ots[x])
    ypos = lambda n, i: (i - (n - 1) / 2)
    pos = {f"c:{r.compound_id}": (0, ypos(len(comps), i)) for i, r in enumerate(comps.itertuples())}
    pos.update({f"g:{gn}": (1, ypos(len(genes), i) * max(len(comps), 1) / max(len(genes), 1)) for i, gn in enumerate(genes)})
    pos["d"] = (2, 0)
    ex, ey = [], []
    for r in core.itertuples():
        for a1, a2 in ((f"c:{r.compound_id}", f"g:{r.gene}"), (f"g:{r.gene}", "d")):
            ex += [pos[a1][0], pos[a2][0], None]
            ey += [pos[a1][1], pos[a2][1], None]
    fig = go.Figure(go.Scatter(x=ex, y=ey, mode="lines", line=dict(width=0.5, color="#aaa"), hoverinfo="skip",
                               showlegend=False))
    names = dict(zip(comps["compound_id"], comps["name"]))
    for kind, color, label in (("c", "#1f5a3d", "compound"), ("g", "#d08c2f", "target"), ("d", "#c0504d", "disease")):
        ks = [k for k in pos if k.startswith(kind)]
        txt = [names.get(k[2:], k[2:]) if kind == "c" else (k[2:] if kind == "g" else M["settings"]["disease"]["name"])
               for k in ks]
        fig.add_scatter(x=[pos[k][0] for k in ks], y=[pos[k][1] for k in ks], mode="markers+text", text=txt,
                        textposition="middle left" if kind == "c" else "middle right", name=label,
                        marker=dict(size=10 if kind != "d" else 22, color=color))
    fig.update_layout(title="Compound–target–disease network", height=max(450, 18 * max(len(comps), len(genes))))
    fig.update_xaxes(visible=False); fig.update_yaxes(visible=False)
    show_fig(fig)

    # STRING PPI and enrichment
    st.markdown("#### Protein interactions and enrichment (STRING)")
    conf = st.select_slider("STRING confidence", [150, 400, 700, 900], value=400)
    if st.button("Run STRING PPI + enrichment"):
        T["ppi"] = netpharm.string_network(F, overlap, required_score=conf)
        T["enrichment"] = netpharm.string_enrichment(F, overlap)
        sync_log()
    ppi = df("ppi")
    if ppi is not None:
        G = nx.from_pandas_edgelist(ppi, "a", "b", ["combined_score"])
        hub = pd.DataFrame({"gene": list(G.nodes()), "degree": [G.degree(n) for n in G.nodes()],
                            "betweenness": pd.Series(nx.betweenness_centrality(G)).reindex(list(G.nodes())).round(3).values})
        hub = hub.sort_values(["degree", "betweenness"], ascending=False)
        posg = nx.spring_layout(G, seed=7)
        ex, ey = [], []
        for u, v in G.edges():
            ex += [posg[u][0], posg[v][0], None]
            ey += [posg[u][1], posg[v][1], None]
        f2 = go.Figure(go.Scatter(x=ex, y=ey, mode="lines", line=dict(width=0.6, color="#bbb"), hoverinfo="skip",
                                  showlegend=False))
        f2.add_scatter(x=[posg[n][0] for n in hub["gene"]], y=[posg[n][1] for n in hub["gene"]],
                       mode="markers+text", text=hub["gene"], textposition="top center", showlegend=False,
                       marker=dict(size=8 + 2 * hub["degree"], color=hub["degree"], colorscale="Viridis"))
        f2.update_layout(title="PPI network of overlapping targets (size = degree)")
        f2.update_xaxes(visible=False); f2.update_yaxes(visible=False)
        show_fig(f2)
        st.markdown("**Hub targets**")
        st.dataframe(hub.head(20), use_container_width=True)
    enr = df("enrichment")
    if enr is not None:
        cats = sorted(enr["category"].unique())
        cat = st.selectbox("Enrichment category", cats, index=cats.index("KEGG") if "KEGG" in cats else 0)
        e = enr[enr["category"] == cat].head(20).copy()
        e["-log10 FDR"] = -np.log10(e["fdr"])
        show_fig(px.bar(e[::-1], x="-log10 FDR", y="description", orientation="h", color="number_of_genes",
                        title=f"Enrichment: {cat}", labels={"description": ""}))
        st.dataframe(enr, use_container_width=True, height=260)
    c1, c2, c3 = st.columns(3)
    with c1:
        dl("Compound-target-disease edges", core, "netpharm_edges.csv")
    with c2:
        if ppi is not None:
            dl("PPI edges", ppi, "ppi_edges.csv")
    with c3:
        if enr is not None:
            dl("Enrichment table", enr, "enrichment.csv")
    st.caption("Network pharmacology produces hypotheses from database links. It does not show that the plant "
               "extract reaches or modulates these targets; validate experimentally.")


# ---------------------------------------------------------------------------
# Admin
# ---------------------------------------------------------------------------
def _tab_admin():
    st.subheader("Security & audit")
    a, b, c, d = st.columns(4)
    a.metric("Users", len(USERS))
    b.metric("Encryption key", "set" if PROJECT_KEY else "MISSING")
    c.metric("Session timeout", f"{TIMEOUT_MIN} min")
    d.metric("Confidential mode", "forced" if SEC.get("confidential_mode") else "per user")
    if not PROJECT_KEY:
        st.error("No project_key in secrets: saved project settings are NOT encrypted. Run make_user.py.")
    if security.env_open_mode():
        st.warning("PHYTOPROFILER_OPEN=1 is set: login is disabled. Use only on a single-user PC.")
    st.markdown("**Accounts** (from Secrets; passwords are stored only as hashes)")
    st.dataframe(pd.DataFrame([{"username": u, "name": v.get("name", ""), "role": v.get("role", ""),
                                "locked_minutes": security.locked_for(u) // 60} for u, v in USERS.items()]),
                 use_container_width=True)
    with st.expander("➕ Add a team member"):
        st.caption("Generates a block to append to Secrets. Passwords are hashed here and never stored in plain text.")
        with st.form("add_user"):
            c1, c2, c3 = st.columns(3)
            un = c1.text_input("Username", key="adduser_user").strip().lower()
            nm = c2.text_input("Full name", key="adduser_name")
            rl = c3.selectbox("Role", ["member", "viewer", "admin"],
                              help="member: run & download data · viewer: look only · admin: everything incl. "
                                   "methods, audit and all projects")
            p1 = c1.text_input("Temporary password", type="password")
            go = st.form_submit_button("Generate")
        if go:
            import re as _re
            probs = security.password_problems(p1)
            if not _re.fullmatch(r"[a-z0-9_-]{3,32}", un or ""):
                st.error("Username: 3-32 characters a-z, 0-9, _ or -")
            elif un in USERS:
                st.error("That username already exists")
            elif probs:
                st.error("Password needs " + ", ".join(probs))
            else:
                _blk = (f"[users.{un}]\nname = \"{(nm or un).replace(chr(34), '')}\"\nrole = \"{rl}\"\n"
                        f"password_hash = \"{security.hash_password(p1)}\"\n")
                if DESKTOP:
                    with open(SECRETS_FILE, "a", encoding="utf-8") as _f:
                        _f.write("\n" + _blk)
                    st.success(f"User {un} added on this computer.")
                else:
                    st.code(_blk, language="toml")
                audit("user block generated", f"{un} ({rl})")
                st.caption("Append to Secrets and save. To remove someone, delete their block from Secrets.")
    log = pd.DataFrame(security.read_audit())
    if log.empty:
        st.info("Audit log is empty.")
        return
    c1, c2 = st.columns(2)
    fu = c1.multiselect("User", sorted(log["user"].unique()))
    fa = c2.multiselect("Action", sorted(log["action"].unique()))
    v = log[(log["user"].isin(fu) if fu else True) & (log["action"].isin(fa) if fa else True)]
    st.dataframe(v.iloc[::-1], use_container_width=True, height=380)
    fails = log[log["action"].str.startswith("login failed")]
    if not fails.empty:
        st.warning(f"{len(fails)} failed sign-ins recorded "
                   f"({fails['user'].value_counts().head(3).to_dict()}).")
    st.download_button("Download audit log", v.to_csv(index=False).encode(), "audit_log.csv", "text/csv")
    st.caption("On Streamlit Community Cloud the audit log is reset when the app restarts; download it "
               "regularly, or host on your own server for a permanent log.")


# ---------------------------------------------------------------------------
TAB_ORDER = [("1 Taxonomy", _tab_0), ("2 Phytochemicals", _tab_1), ("3 Structures", _tab_2),
             ("4 Classes", _tab_3), ("5 Literature & bioactivity", _tab_bio), ("6 Chemical space", _tab_4),
             ("7 Drug-likeness", _tab_drug), ("8 Similarity", _tab_5), ("9 Spectra", _tab_6),
             ("10 Pathways", _tab_7), ("11 Datasets", _tab_8), ("12 Match features", _tab_9),
             ("13 MS/MS match", _tab_msms), ("14 Statistics", _tab_stats),
             ("15 Network pharmacology", _tab_netpharm), ("16 Compare plants", _tab_compare),
             ("17 Export", _tab_10)]
if allowed("view_audit"):
    TAB_ORDER.append(("🔐 Admin", _tab_admin))
for _tab, (_lbl, _fn) in zip(st.tabs([t[0] for t in TAB_ORDER]), TAB_ORDER):
    with _tab:
        try:
            _fn()
        except Exception as _e:  # noqa: BLE001 - never show internals to non-admins
            _ref = _pysecrets.token_hex(4)
            audit("error", f"{_ref} {_lbl}: {''.join(_tb.format_exception(_e))[-1500:]}")
            st.error(f"Something went wrong in this step (reference {_ref}). It has been logged for the admin.")
            if allowed("error_details"):
                st.exception(_e)
