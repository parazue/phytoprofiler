# PhytoProfiler

A Streamlit app that builds a curated, traceable phytochemical and spectral suspect library for **any
plant species**, following the database-first computational metabolomics methodology
(taxonomy → reported compounds → structures → curation → classes → chemical space → similarity →
spectral suspects → pathways → public datasets → experimental matching → export).

Everything uses free, public resources. No API keys are needed.

## Security

| Protection | How |
|---|---|
| Individual accounts and roles | admin / member / viewer, stored in Secrets (never in code or GitHub) |
| Strong passwords | salted PBKDF2-SHA256, 600,000 iterations; ≥10 chars with upper, lower, number, symbol |
| Brute-force protection | lockout after 5 wrong attempts (15 min) + delay on each failure |
| Session timeout | automatic sign-out after 30 min idle |
| Methodology protection | Python code runs only on the server (users never receive it; keep the GitHub repo private). Methods text, parameters and the access log are admin-only. Saved and exported project settings are **encrypted** (`project.enc`, Fernet/AES) and can only be opened by your own PhytoProfiler with your key. Error messages show a reference number, never code. The Streamlit developer menu is hidden. |
| Data privacy | each user sees only their own saved projects (admins see all); exports are watermarked with user and time |
| Confidential mode | per user (or forced for all in Secrets): nothing is sent to PubChem, ChEMBL or any outside service |
| Audit log | sign-ins, failed attempts, lookups, saves, loads, downloads and errors, viewable in the 🔐 Admin tab |
| Safe uploads | file-type and size limits; project ZIPs checked for unsafe paths, unexpected files and ZIP bombs |
| Transport | HTTPS on Streamlit Cloud / Hugging Face; XSRF protection on, CORS off |

| Permission | admin | member | viewer |
|---|:-:|:-:|:-:|
| Run analyses and database lookups | ✓ | ✓ | – |
| Download data tables, ZIP and report | ✓ | ✓ | – |
| Save projects | ✓ | ✓ | – |
| See methods, parameters, access log | ✓ | – | – |
| Change technical settings | ✓ | – | – |
| See all users' projects, audit log, add users | ✓ | – | – |

Good practice: keep the GitHub repository **private**, store `project_key` somewhere safe (lost key = encrypted
projects cannot be reopened), remove leavers by deleting their block in Secrets, and download the audit log
regularly (on Streamlit Cloud it resets when the app restarts; a lab server keeps it permanently).
Note: anyone who can use the app sees its screens and results; the protections above stop them copying the
code, parameters and methods text, not from describing what they saw.

`PHYTOPROFILER_OPEN=1` switches login off — only for a private single-user PC, never on a server.

## Run it as a web app (free, no installation for users)

### Option A — Streamlit Community Cloud (recommended)
1. Create a free GitHub account and a new repository (e.g. `phytoprofiler`); it can be private.
2. Upload the *contents* of this folder (app.py, core/, requirements.txt, packages.txt, .streamlit/ …) to the
   repository root (GitHub → "Add file" → "Upload files", drag everything in, "Commit").
3. Go to https://share.streamlit.io, sign in with GitHub, click **Create app**, pick the repository,
   branch `main`, main file `app.py`. Under **Advanced settings** choose Python 3.11.
4. Click **Deploy**. The app opens **locked** with a setup form: create the first admin account there,
   copy the generated text into **⋮ → Settings → Secrets**, save. The app restarts with login enabled.
5. Add team members from the **🔐 Admin** tab (it generates the Secrets block for each person).
6. In Streamlit Cloud **Settings → Sharing**, make the app private and invite only your team's e-mails
   (a second lock in front of the login).

The first build The first build takes 5–10 minutes (it installs RDKit). You get a link like
   `https://phytoprofiler.streamlit.app` to share with the team.

Notes for the hosted app
* Storage is temporary: when the app sleeps or restarts, saved projects and the cache are cleared.
  Download **📦 Everything (ZIP)** from the Export tab and restore it later via the sidebar
  ("…or restore a project ZIP").
* Free apps sleep after a few days without visitors; opening the link wakes them up (about a minute).
* Free resources are about 1 GB RAM: fine for libraries of a few thousand compounds and typical
  feature tables. For very large studies run it on a lab PC or server (below).

### Option B — Hugging Face Spaces
Create a new Space, choose **Docker**, upload this folder (the included Dockerfile is used), and add the contents of
`.streamlit/secrets.toml` as the Space's secrets file, and make the Space private.

### Option C — your lab PC or institute server (permanent storage)
`streamlit run app.py --server.address 0.0.0.0` and share `http://<PC-IP>:8501` on the campus network,
or use the Docker command below. The launch scripts ask you to create the first admin account (make_user.py).

## Install and run locally

**Windows:** install Python 3.10–3.12 from python.org (tick "Add to PATH"), then double-click `run_app.bat`.
The first run installs packages (a few minutes); later runs start straight away.

**macOS / Linux:** `bash run_app.sh`

**Manual / conda:**
```
pip install -r requirements.txt        # or: conda install -c conda-forge rdkit streamlit plotly ...
streamlit run app.py
```
The app opens at http://localhost:8501.

### Sharing with the research team
* On one lab PC: `streamlit run app.py --server.address 0.0.0.0` and teammates open
  `http://<that-PC-IP>:8501` on the same network.
* Free cloud hosting: push the folder to a GitHub repository and deploy on Streamlit Community Cloud
  (share.streamlit.io). Note that saved projects on the cloud are not permanent; download the ZIP export.
* Saved projects live in `projects/<Species_name>/` (CSV + `project.json`). Put this folder on a shared
  drive to let everyone open each other's runs ("Open a saved team project" in the sidebar).

## Works for any plant
Type any species (or genus) name. Names are checked against GBIF and synonyms are searched too. If a
species has few records, the genus fallback adds compounds reported from related species of the same genus;
these are marked `species_level = False` (context only).

## Compound class focus (sidebar) — one selection for the whole study
Choose any combination of:
* **Pathway** (NPClassifier): Alkaloids, Terpenoids, Shikimates and Phenylpropanoids, Polyketides, Fatty acids,
  Amino acids and Peptides, Carbohydrates
* **Superclass**: about 50 common ones offered up front (flavonoids, coumarins, lignans, iridoids, triterpenoids,
  steroids, tryptophan/tyrosine alkaloids, xanthones…) plus every superclass found in your plant
* **Class**: every NPClassifier class detected in your plant (filled after tab 4)
* **ClassyFire class** (if ClassyFire was used) and a free **keyword** (e.g. `flavon`, `glycoside`)

With "Use this focus in all steps until export" on (default), the selection becomes the **working set** for
every later step — literature, bioactivity, chemical space, drug-likeness, similarity, spectra, pathways,
network pharmacology, report and export. Each tab shows a 🎯 banner with the working set. You can change the
focus at any time; manual review decisions (tab 4) are kept. Export can still give the full library.
Leave the focus empty to analyse all compounds.

Batch equivalent:
```
python cli.py "Citrus sinensis" --focus "Shikimates and Phenylpropanoids" --superclass Flavonoids Coumarins
python cli.py "Catharanthus roseus" --focus Alkaloids --massbank --literature
python cli.py "Glycyrrhiza glabra" --focus-keyword saponin
```

## What each tab does

| Tab | Purpose | Free source / tool |
|---|---|---|
| 1 Taxonomy | Accepted name, synonyms, family | GBIF Backbone API |
| 2 Phytochemicals | Reported compounds with references | LOTUS (Wikidata SPARQL), KNApSAcK, IMPPAT, your CSV of literature records |
| 3 Structures | SMILES/InChIKey, standardization, dedup, exclusion log, CSV/SDF | Source record → PubChem PUG REST; RDKit |
| 4 Classes | NPClassifier pathway/superclass/class, manual alkaloid review, candidate screening | NPClassifier (GNPS2), ClassyFire (optional) |
| 5 Literature & bioactivity | Compound + plant co-mention counts and top papers; known targets and potencies (exact compound or close analogues), target keyword filter | Europe PMC, ChEMBL |
| 6 Chemical space | MW, exact mass, logP, TPSA, HBD/HBA, RotB, Fsp3; PCA | RDKit, scikit-learn |
| 7 Drug-likeness | QED, Lipinski/Veber/Egan/Ghose, CNS rule of thumb, PAINS/Brenk/NIH alerts, NP-likeness, SA score | RDKit |
| 8 Similarity | Morgan/Tanimoto matrix, clustering, Murcko scaffolds, network → Cytoscape | RDKit, SciPy, NetworkX |
| 9 Spectra | Adduct m/z suspect list, MassBank measured spectra, CFM-ID batch file | MassBank Europe API |
| 10 Pathways | KEGG compound → reference pathway (hypotheses) | KEGG REST |
| 11 Datasets | Public study inventory with editable metadata columns | MetaboLights (EBI Search), Metabolomics Workbench |
| 12 Match features | Match an MZmine / MS-DIAL feature table by ppm (MSI level 3) | built in |
| 13 MS/MS match | Cosine / modified-cosine scoring of your MGF against MassBank/GNPS/MoNA/CFM-ID MSP or MGF; mirror plots (MSI level 2) | built in |
| 14 Statistics | Blank / missing-value / QC-RSD filtering, imputation, PQN/TIC/median normalization, log + Pareto/UV scaling; PCA, PLS-DA (R²Y, Q², CV accuracy, permutation test, VIP), Welch t / Mann-Whitney with FDR, ANOVA, volcano, clustered heatmap, box plots; joins your L2/L3 annotations | SciPy, scikit-learn |
| 15 Network pharmacology | Compound → ChEMBL target genes ∩ disease targets (any disease), tripartite network, STRING PPI with hub genes, KEGG/Reactome/GO enrichment, Cytoscape exports | ChEMBL, Open Targets, STRING |
| 16 Compare plants | Shared and unique compounds across saved projects, Jaccard heatmap | built in |
| 17 Export | Master library, SDF, ZIP with all tables, METHODS.md, interactive HTML report | built in |

### Where to get reference MS/MS libraries (free)
* MassBank Europe: https://github.com/MassBank/MassBank-data/releases (MSP)
* GNPS libraries: https://external.gnps2.org/gnpslibrary (MGF/MSP)
* MoNA: https://mona.fiehnlab.ucdavis.edu/downloads (MSP)
Filter by your suspect list first if the file is very large (the matcher compares only spectra with a
matching precursor m/z by default, so large libraries still run quickly).

### Statistics input
* Feature table CSV: a feature-ID column, optional m/z and RT columns, and one intensity column per injection
  (MZmine "Peak area" columns are picked automatically).
* Metadata: fill the table in the app, or upload a CSV with `sample, group, type` where type is
  `sample`, `QC` or `blank`. With ≥3 pooled-QC injections the QC-RSD filter and QC-based PQN are used.

### Batch mode (no browser)
```
python cli.py "Curcuma longa" "Ocimum tenuiflorum" --massbank --literature
python cli.py --plants plants_example.txt --workers 6
```
Each plant is saved as a project (open it in the app later for review, statistics and networks) and a ZIP
+ HTML report go to `outputs/`, with `batch_summary.csv` for the whole run.

### Docker
```
docker build -t phytoprofiler .
docker run -p 8501:8501 -v "$PWD/projects:/app/projects" -v "$PWD/cache:/app/cache" phytoprofiler
```

### Speed
Network steps run in parallel (sidebar → Settings → Parallel requests) while respecting each server's rate
limit (e.g. PubChem ≤ 5 requests/s). Re-runs read from the cache and are near-instant.

### Tests
`python -m pytest tests` runs offline checks of the m/z, feature-matching, MS/MS and report code.

## Reproducibility
* Every web request is logged (time, URL, status) → `access_log.csv`.
* Raw responses are cached in `cache/<source>/`, separate from processed tables. Re-runs with the cache on
  give identical results; untick "Use cached downloads" to refresh from the databases.
* Software versions, fingerprint settings, cutoffs and adducts go into `METHODS.md` in the ZIP export.

## Notes and limits
* Database records show reported occurrence, not presence or abundance in your plant batch.
* Names matched to PubChem by name only are flagged "name match - verify"; check them against the original paper.
* Predicted (CFM-ID) and measured (MassBank) spectra are kept separate. Similarity networks are not MS/MS molecular networks.
* Raw LC-MS processing (ProteoWizard → MZmine/MS-DIAL → SIRIUS/GNPS FBMN) is done in those tools; import
  their feature table in tab 10.
* Public servers can be slow or down (ClassyFire often is). The app retries, logs failures, and carries on.
  For large plants (500+ compounds) the first run can take 20–40 minutes; later runs use the cache.
* IMPPAT and KNApSAcK are read from their web pages; if a site changes its layout, that source may return
  zero records — use the CSV upload for those records meanwhile.
* KEGG REST is free for academic use.

## Project layout
```
app.py              Streamlit interface (one tab per step)
cli.py              batch runner
core/pipeline.py    shared retrieval / curation / classification pipeline
core/stats.py       filtering, normalization, PCA, PLS-DA, univariate tests
core/netpharm.py    Open Targets, ChEMBL target genes, STRING
core/http.py        retries, cache, access log
core/taxonomy.py    GBIF
core/sources.py     LOTUS/Wikidata, KNApSAcK, IMPPAT, PubChem, CSV upload
core/chem.py        RDKit standardization, descriptors, fingerprints, scaffolds, SDF
core/classify.py    NPClassifier, ClassyFire, alkaloid suggestion
core/spectra.py     adducts, MassBank, CFM-ID input, feature matching
core/pathways.py    KEGG
core/datasets.py    MetaboLights, Metabolomics Workbench, manual links
core/project.py     save/load projects, METHODS.md, ZIP export
core/druglike.py    QED, rule filters, structural alerts
core/bioactivity.py ChEMBL activities, Europe PMC literature
core/msms.py        MGF/MSP readers, cosine scoring, mirror plots
core/report.py      HTML report
core/security.py    accounts, hashing, lockout, audit, encryption, upload checks
make_user.py        create users and the encryption key
tests/              offline tests
```
