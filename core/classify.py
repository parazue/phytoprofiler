"""Step 5 - chemical classification (NPClassifier, ClassyFire fallback)."""
from __future__ import annotations

NPC_URL = "https://npclassifier.gnps2.org/classify"
CLASSYFIRE_URL = "http://classyfire.wishartlab.com/entities/{}.json"


def npclassifier(fetcher, smiles: str) -> dict:
    d = fetcher.get(NPC_URL, {"smiles": smiles}, source="npclassifier", timeout=90)
    if not d:
        return {"npc_pathway": "", "npc_superclass": "", "npc_class": "", "npc_glycoside": "",
                "npc_status": "failed"}
    j = lambda k: "; ".join(d.get(k) or [])
    return {
        "npc_pathway": j("pathway_results"),
        "npc_superclass": j("superclass_results"),
        "npc_class": j("class_results"),
        "npc_glycoside": bool(d.get("isglycoside")),
        "npc_status": "ok",
    }


def classyfire(fetcher, inchikey: str) -> dict:
    d = fetcher.get(CLASSYFIRE_URL.format(inchikey), source="classyfire", timeout=40, retries=1)
    if not d:
        return {"cf_superclass": "", "cf_class": "", "cf_subclass": ""}
    n = lambda k: (d.get(k) or {}).get("name", "") if isinstance(d.get(k), dict) else ""
    return {"cf_superclass": n("superclass"), "cf_class": n("class"), "cf_subclass": n("subclass")}


NPC_PATHWAYS = ["Alkaloids", "Terpenoids", "Shikimates and Phenylpropanoids", "Polyketides", "Fatty acids",
                "Amino acids and Peptides", "Carbohydrates"]

# Common NPClassifier superclasses offered before classification. After classification the app adds every
# superclass / class actually found, so the lists cover the whole plant. Matching is case-insensitive.
COMMON_SUPERCLASSES = [
    # shikimates & phenylpropanoids
    "Flavonoids", "Isoflavonoids", "Coumarins", "Lignans", "Phenylpropanoids (C6-C3)", "Phenolic acids (C6-C1)",
    "Stilbenoids", "Diarylheptanoids", "Phenylethanoids (C6-C2)", "Tannins",
    # terpenoids
    "Monoterpenoids", "Iridoids", "Sesquiterpenoids", "Diterpenoids", "Sesterterpenoids", "Triterpenoids",
    "Steroids", "Saponins", "Carotenoids (C40)", "Meroterpenoids",
    # alkaloids
    "Tryptophan alkaloids", "Tyrosine alkaloids", "Ornithine alkaloids", "Lysine alkaloids",
    "Nicotinic acid alkaloids", "Anthranilic acid alkaloids", "Histidine alkaloids", "Pseudoalkaloids",
    "Peptide alkaloids",
    # polyketides
    "Chromanes", "Xanthones", "Naphthalenes", "Anthraquinones and anthrones", "Aromatic polyketides",
    "Polycyclic aromatic polyketides", "Macrolides",
    # fatty acids, peptides, carbohydrates
    "Fatty acids and Conjugates", "Fatty esters", "Fatty amides", "Glycerolipids", "Sphingolipids",
    "Eicosanoids", "Octadecanoids", "Oligopeptides", "Small peptides", "Cyclic peptides", "Saccharides",
    "Nucleosides", "Glycosides",
]

EMPTY_SEL = {"pathways": [], "superclasses": [], "classes": [], "cf_classes": [], "keyword": ""}


def norm_sel(sel) -> dict:
    """Accept the new dict format or the old (list, keyword) format."""
    if isinstance(sel, dict):
        return {**EMPTY_SEL, **sel}
    if isinstance(sel, (list, tuple)) and len(sel) == 2:
        return {**EMPTY_SEL, "pathways": list(sel[0] or []), "keyword": sel[1] or ""}
    return dict(EMPTY_SEL)


def sel_empty(sel) -> bool:
    s = norm_sel(sel)
    return not any(s[k] for k in ("pathways", "superclasses", "classes", "cf_classes")) and not s["keyword"]


def _split(v) -> list[str]:
    return [x.strip().lower() for x in str(v or "").split(";") if x.strip()]


def focus_flag(row, sel) -> str:
    """Machine suggestion for the team's class selection; the team can override it manually."""
    s = norm_sel(sel)
    if sel_empty(s):
        return "all compounds (no focus)"
    pw, sc, cl = _split(row.get("npc_pathway")), _split(row.get("npc_superclass")), _split(row.get("npc_class"))
    cf = _split(row.get("cf_superclass")) + _split(row.get("cf_class")) + _split(row.get("cf_subclass"))
    hit = lambda wanted, have: any(w.lower() == h or w.lower() in h for w in wanted for h in have)
    if (hit(s["pathways"], pw) or hit(s["superclasses"], sc + cl + cf) or hit(s["classes"], cl + cf)
            or hit(s["cf_classes"], cf)):
        return "match (classifier)"
    if s["keyword"] and s["keyword"].lower() in " ".join(pw + sc + cl + cf + [str(row.get("name", "")).lower()]):
        return "match (keyword)"
    if "Alkaloids" in s["pathways"] and (row.get("n_N", 0) or 0) > 0:
        return "N-containing - review"
    if not pw:
        return "unclassified - review"
    return "outside focus"


def apply_focus(lib, sel):
    """Recompute suggestions; manual decisions in 'focus_manual' (True/False) always win."""
    lib = lib.copy()
    lib["focus_suggestion"] = lib.apply(lambda r: focus_flag(r, sel), axis=1)
    auto = lib["focus_suggestion"].str.startswith(("match", "all compounds"))
    if "focus_manual" not in lib:
        lib["focus_manual"] = ""
    man = lib["focus_manual"].astype(str).str.lower()
    lib["focus_final"] = auto.where(~man.isin(["true", "false"]), man == "true")
    return lib


def focus_label(sel) -> str:
    s = norm_sel(sel)
    parts = s["pathways"] + s["superclasses"] + s["classes"] + s["cf_classes"] + \
        ([f"'{s['keyword']}'"] if s["keyword"] else [])
    if not parts:
        return "All compounds"
    return ", ".join(parts[:4]) + (f" +{len(parts) - 4} more" if len(parts) > 4 else "")


def class_options(lib) -> dict:
    """All classes present in a classified library (for the selectors)."""
    out = {"superclasses": set(COMMON_SUPERCLASSES), "classes": set(), "cf_classes": set()}
    if lib is not None and "npc_superclass" in lib:
        for col, key in (("npc_superclass", "superclasses"), ("npc_class", "classes"),
                         ("cf_superclass", "cf_classes"), ("cf_class", "cf_classes"), ("cf_subclass", "cf_classes")):
            if col in lib:
                for v in lib[col].dropna().astype(str):
                    out[key].update(x.strip() for x in v.split(";") if x.strip())
    return {k: sorted(v, key=str.lower) for k, v in out.items()}
