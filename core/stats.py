"""Experimental metabolomics statistics: filtering, normalization, PCA, PLS-DA (VIP), univariate tests.

Input: a feature table (rows = features, columns include sample intensities) and sample metadata
(columns: sample, group; optional: type = sample / QC / blank).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats as sps
from sklearn.cross_decomposition import PLSRegression
from sklearn.decomposition import PCA
from sklearn.model_selection import StratifiedKFold


# ---------------------------------------------------------------------------
# Pre-processing
# ---------------------------------------------------------------------------
def bh_fdr(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, float)
    n = np.sum(~np.isnan(p))
    out = np.full_like(p, np.nan)
    idx = np.where(~np.isnan(p))[0]
    order = idx[np.argsort(p[idx])]
    ranked = p[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out[order] = np.minimum(ranked, 1)
    return out


def preprocess(X: pd.DataFrame, meta: pd.DataFrame, *, blank_ratio: float = 3.0, min_present: float = 0.5,
               qc_rsd: float = 0.30, impute: str = "min/5", norm: str = "PQN", transform: str = "log2",
               scale: str = "Pareto") -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """X: features x samples (raw intensities). Returns (scaled matrix, normalized-unscaled matrix, log)."""
    log = {"start": X.shape[0]}
    X = X.apply(pd.to_numeric, errors="coerce").replace(0, np.nan)
    types = meta.set_index("sample")["type"].reindex(X.columns).fillna("sample").str.lower()
    groups = meta.set_index("sample")["group"].reindex(X.columns)
    real = types[types == "sample"].index
    blanks = types[types == "blank"].index
    qcs = types[types == "qc"].index

    if len(blanks) and blank_ratio > 0:
        keep = X[real].mean(axis=1).fillna(0) >= blank_ratio * X[blanks].mean(axis=1).fillna(0)
        X = X[keep]
    log["after_blank_filter"] = X.shape[0]

    pres = X[real].notna().T.groupby(groups[real]).mean().T if len(real) else pd.DataFrame()
    if not pres.empty:
        X = X[(pres >= min_present).any(axis=1)]
    log["after_missing_filter"] = X.shape[0]

    # imputation
    rowmin = X.min(axis=1)
    if impute == "min/5":
        X = X.apply(lambda r: r.fillna(rowmin[r.name] / 5), axis=1)
    elif impute == "half-min":
        X = X.apply(lambda r: r.fillna(rowmin[r.name] / 2), axis=1)
    elif impute == "median":
        X = X.apply(lambda r: r.fillna(r.median()), axis=1)
    X = X.fillna(X.min().min() / 5 if X.notna().any().any() else 1.0)

    if len(qcs) >= 3 and qc_rsd > 0:
        rsd = X[qcs].std(axis=1) / X[qcs].mean(axis=1)
        X = X[rsd <= qc_rsd]
    log["after_qc_rsd_filter"] = X.shape[0]

    # normalization (column-wise)
    if norm == "Sum (TIC)":
        X = X / X.sum(axis=0) * X.sum(axis=0).median()
    elif norm == "Median":
        X = X / X.median(axis=0) * X.median(axis=0).median()
    elif norm == "PQN":
        ref = X[qcs].median(axis=1) if len(qcs) else X[real].median(axis=1)
        tic = X / X.sum(axis=0)
        reft = ref / ref.sum()
        quot = tic.div(reft, axis=0).median(axis=0)
        X = X / quot
    normalized = X.copy()

    if transform == "log2":
        X = np.log2(X)
    elif transform == "log10":
        X = np.log10(X)
    elif transform == "cube root":
        X = np.cbrt(X)

    c = X.sub(X.mean(axis=1), axis=0)
    sd = X.std(axis=1).replace(0, np.nan)
    if scale == "Auto (UV)":
        X = c.div(sd, axis=0)
    elif scale == "Pareto":
        X = c.div(np.sqrt(sd), axis=0)
    elif scale == "Mean-centre":
        X = c
    X = X.fillna(0)
    log["final"] = X.shape[0]
    return X, normalized, log


# ---------------------------------------------------------------------------
# Multivariate
# ---------------------------------------------------------------------------
def pca_scores(X: pd.DataFrame, n: int = 3):
    p = PCA(n_components=min(n, min(X.shape) - 1 or 1)).fit(X.T.values)
    sc = pd.DataFrame(p.transform(X.T.values), index=X.columns,
                      columns=[f"PC{i + 1}" for i in range(p.n_components_)])
    load = pd.DataFrame(p.components_.T, index=X.index, columns=sc.columns)
    return sc, load, p.explained_variance_ratio_ * 100


def _vip(pls: PLSRegression) -> np.ndarray:
    t, w, q = pls.x_scores_, pls.x_weights_, pls.y_loadings_
    p = w.shape[0]
    ss = np.diag(t.T @ t @ q.T @ q).reshape(-1)
    wn = (w / np.linalg.norm(w, axis=0)) ** 2
    return np.sqrt(p * (wn @ ss) / ss.sum())


def plsda(X: pd.DataFrame, y: pd.Series, n_comp: int = 2, n_perm: int = 100, seed: int = 0) -> dict:
    Xs = X.T.values
    classes = sorted(y.unique())
    Y = pd.get_dummies(y).reindex(columns=classes).values.astype(float)
    n_comp = max(1, min(n_comp, Xs.shape[0] - 1, Xs.shape[1]))
    pls = PLSRegression(n_components=n_comp, scale=False).fit(Xs, Y)
    scores = pd.DataFrame(pls.x_scores_[:, :2] if n_comp > 1 else np.c_[pls.x_scores_, np.zeros(len(Xs))],
                          index=X.columns, columns=["t1", "t2"])
    vip = pd.Series(_vip(pls), index=X.index, name="VIP")
    r2y = 1 - ((Y - pls.predict(Xs)) ** 2).sum() / ((Y - Y.mean(0)) ** 2).sum()

    def cv(yv):
        nfold = int(min(5, pd.Series(yv).value_counts().min()))
        if nfold < 2:
            return np.nan, np.nan
        Yv = pd.get_dummies(pd.Series(yv)).reindex(columns=classes).values.astype(float)
        pred = np.zeros_like(Yv)
        for tr, te in StratifiedKFold(nfold, shuffle=True, random_state=seed).split(Xs, yv):
            m = PLSRegression(n_components=min(n_comp, len(tr) - 1), scale=False).fit(Xs[tr], Yv[tr])
            pred[te] = m.predict(Xs[te])
        q2 = 1 - ((Yv - pred) ** 2).sum() / ((Yv - Yv.mean(0)) ** 2).sum()
        acc = (pred.argmax(1) == Yv.argmax(1)).mean()
        return q2, acc

    q2, acc = cv(y.values)
    rng = np.random.default_rng(seed)
    perm = [cv(rng.permutation(y.values))[1] for _ in range(n_perm)] if n_perm and not np.isnan(acc) else []
    p_perm = (np.sum(np.array(perm) >= acc) + 1) / (len(perm) + 1) if perm else np.nan
    return {"scores": scores, "vip": vip, "R2Y": r2y, "Q2": q2, "cv_accuracy": acc,
            "perm_p": p_perm, "perm_acc": perm, "n_comp": n_comp}


# ---------------------------------------------------------------------------
# Univariate
# ---------------------------------------------------------------------------
def univariate(norm: pd.DataFrame, logX: pd.DataFrame, groups: pd.Series, g1: str, g2: str,
               test: str = "Welch t-test") -> pd.DataFrame:
    a, b = groups[groups == g1].index, groups[groups == g2].index
    if test == "Welch t-test":
        p = sps.ttest_ind(logX[a], logX[b], axis=1, equal_var=False).pvalue
    else:
        p = np.array([sps.mannwhitneyu(logX.loc[i, a], logX.loc[i, b]).pvalue for i in logX.index])
    fc = norm[b].mean(axis=1) / norm[a].mean(axis=1)
    out = pd.DataFrame({"log2FC": np.log2(fc), "p": p}, index=norm.index)
    out["FDR"] = bh_fdr(out["p"].values)
    out["minus_log10_p"] = -np.log10(out["p"])
    return out


def anova(logX: pd.DataFrame, groups: pd.Series) -> pd.DataFrame:
    gs = [logX[groups[groups == g].index] for g in sorted(groups.dropna().unique())]
    p = sps.f_oneway(*gs, axis=1).pvalue
    return pd.DataFrame({"p": p, "FDR": bh_fdr(p)}, index=logX.index)
