#!/usr/bin/env python3
"""
Draft re-implementation of the Olink Explore HT classification pipeline from
Oh et al., JASN 2026 ("Systemic Proteome Profiling to Differentiate Primary
Glomerular Diseases"), GEO GSE308560.

Inputs
------
GSE308560_series_matrix.txt
    - Sample metadata (cohort, disease group, centre, batch, eGFR, UPCR, ...)
    - Bridge-normalised NPX matrix (5438 OIDs x 232 GSM samples). This is the
      matrix the paper modelled on, so it is the primary data source.
GSE308560_Olink_raw_count_data_for_GEO.csv
    - Raw NGS read counts (pre-NPX) keyed by OID, with UniProt + gene (Assay).
    - Used here only for (a) OID -> gene annotation and (b) flagging the 24
      internal control assays. Its sample columns are anonymised numeric IDs in
      a different order from the GSM columns; `link_raw_to_gsm` recovers the
      mapping by correlation, as a QC check.
    - Raw counts cannot be turned back into the published NPX: plate-level
      negative / inter-plate control wells are not included in the file.

Split (taken from the `cohort` field of the series matrix)
-----
    discovery  n=147  (SNUH patients + 24 AJH controls)  -> training / nested CV
    validation n=85   (BRM, DSM, KNU, SSV patients + 14 AJH controls) -> external test

Model
-----
One-vs-rest elastic-net logistic regression (5 binary models, argmax of
probabilities), with Wilcoxon DEP pre-filtering and top-N coefficient
refinement, all inside a 5x5 nested CV so feature selection never sees the
held-out fold.

Usage
-----
    python OLINK_Oh_JASN_2026.py                       # protein-only model
    python OLINK_Oh_JASN_2026.py --clinical            # + eGFR, log UPCR
    python OLINK_Oh_JASN_2026.py --quick               # small grid, smoke test
    python OLINK_Oh_JASN_2026.py --benchmark           # also RF / linear SVM

Each run writes, in the output directory, the CSV/PNG results, run_log.txt
(a copy of the terminal output) and RESULTS.md (a walkthrough of the
analysis with the terminal output appended).
"""

import argparse
import io
import itertools
import sys
import warnings
from datetime import datetime
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, mannwhitneyu
from sklearn.base import BaseEstimator, TransformerMixin, clone
from sklearn.decomposition import PCA
from sklearn.ensemble import RandomForestClassifier
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (classification_report, confusion_matrix,
                             roc_auc_score)
from sklearn.model_selection import (GridSearchCV, StratifiedKFold,
                                     cross_val_predict)
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

warnings.filterwarnings("ignore", category=ConvergenceWarning)

CLASSES = ["Control", "FSGS", "IgAN", "MCD", "MN"]
SEED = 42

SERIES_MATRIX = "GSE308560_series_matrix.txt"
RAW_COUNTS = "GSE308560_Olink_raw_count_data_for_GEO.csv"
SUPP_TABLE_3 = "jsn_2026_03_02_sehoon_1_sdc3.xlsx"

# Controls have no measured UPCR ("U/A albumin negative"). Imputing a constant
# means UPCR alone almost identifies controls -- keep that in mind when reading
# the --clinical results.
CONTROL_UPCR_IMPUTE = 0.05


# --------------------------------------------------------------------------
# Loading
# --------------------------------------------------------------------------
def load_metadata(path):
    """Parse !Sample_* lines of a GEO series matrix into a tidy DataFrame."""
    fields = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                break
            if not line.startswith("!Sample_"):
                continue
            parts = [p.strip().strip('"') for p in line.rstrip("\n").split("\t")]
            key = parts[0][len("!Sample_"):]
            if key == "characteristics_ch1":
                name = parts[1].split(":", 1)[0].strip()
                fields[name] = [p.split(": ", 1)[1] if ": " in p else np.nan
                                for p in parts[1:]]
            elif key in ("title", "geo_accession"):
                fields[key] = parts[1:]

    meta = pd.DataFrame(fields).set_index("geo_accession")
    meta = meta.rename(columns={"disease group": "group",
                                "center name": "center",
                                "proteinuria (upcr g/g)": "upcr"})
    meta["age"] = pd.to_numeric(meta["age"])
    meta["egfr"] = pd.to_numeric(meta["egfr"])
    meta["upcr"] = pd.to_numeric(meta["upcr"], errors="coerce")
    meta.loc[meta["group"] == "Control", "upcr"] = (
        meta.loc[meta["group"] == "Control", "upcr"].fillna(CONTROL_UPCR_IMPUTE))
    meta["log_upcr"] = np.log(meta["upcr"])
    return meta


def load_npx(path):
    """Bridge-normalised NPX table, returned as samples x OIDs."""
    npx = pd.read_csv(path, sep="\t", comment="!", index_col=0)
    return npx.T


def load_raw_counts(path):
    raw = pd.read_csv(path).set_index("ID_REF")
    annot = raw[["UniProt", "Assay"]].copy()
    annot["is_control"] = annot["Assay"].str.contains("_control_")
    counts = raw.drop(columns=["UniProt", "Assay"])
    return annot, counts


def link_raw_to_gsm(counts, npx, annot):
    """Match anonymised raw-count columns to GSM IDs by profile correlation.

    log2(counts) and NPX are both centred per assay, then each raw sample is
    assigned the GSM sample it correlates with best.
    """
    prot = annot.index[~annot["is_control"]]
    L = np.log2(counts.loc[prot].astype(float) + 1)
    N = npx[prot].T
    L = L.sub(L.mean(axis=1), axis=0)
    N = N.sub(N.mean(axis=1), axis=0)
    L = (L - L.mean()) / L.std()
    N = (N - N.mean()) / N.std()
    C = L.T.values @ N.values / len(prot)
    best = C.argmax(axis=1)
    srt = np.sort(C, axis=1)
    link = pd.DataFrame({"raw_id": counts.columns,
                         "gsm": N.columns[best],
                         "r_best": srt[:, -1],
                         "r_second": srt[:, -2]})
    if link["gsm"].nunique() != len(link):
        print("  WARNING: raw->GSM mapping is not one-to-one")
    return link


# --------------------------------------------------------------------------
# Feature selection (fit on training data only)
# --------------------------------------------------------------------------
def _bh(p):
    return false_discovery_control(np.nan_to_num(p, nan=1.0), method="bh")


class DEPSelector(BaseEstimator, TransformerMixin):
    """Wilcoxon rank-sum DEPs, as described in the paper's Methods.

    (1) one-vs-rest per class, keeping proteins significant in exactly one class
    (2) all pairwise class comparisons
    Union of proteins with BH-FDR < `fdr` in either.
    `keep` = indices of columns always passed through (e.g. clinical variables).
    """

    def __init__(self, fdr=0.01, keep=()):
        self.fdr = fdr
        self.keep = keep

    def fit(self, X, y):
        X = np.asarray(X)
        y = np.asarray(y)
        labels = np.unique(y)
        cand = np.setdiff1d(np.arange(X.shape[1]), self.keep)
        Xc = X[:, cand]

        ovr_sig = np.zeros((len(labels), len(cand)), dtype=bool)
        for i, c in enumerate(labels):
            p = mannwhitneyu(Xc[y == c], Xc[y != c], axis=0).pvalue
            ovr_sig[i] = _bh(p) < self.fdr
        unique_ovr = ovr_sig.sum(axis=0) == 1

        pair_sig = np.zeros(len(cand), dtype=bool)
        for a, b in itertools.combinations(labels, 2):
            p = mannwhitneyu(Xc[y == a], Xc[y == b], axis=0).pvalue
            pair_sig |= _bh(p) < self.fdr

        self.support_ = np.sort(np.concatenate(
            [cand[unique_ovr | pair_sig], np.asarray(self.keep, dtype=int)]))
        return self

    def transform(self, X):
        return np.asarray(X)[:, self.support_]


# --------------------------------------------------------------------------
# One-vs-rest elastic-net model
# --------------------------------------------------------------------------
def make_grid(quick):
    if quick:
        return {"clf__C": [0.1, 1.0], "clf__l1_ratio": [0.5]}
    return {"clf__C": [0.01, 0.05, 0.1, 0.5, 1.0, 5.0],
            "clf__l1_ratio": [0.1, 0.3, 0.5, 0.7, 0.9]}


def base_enet():
    return Pipeline([
        ("scale", StandardScaler()),
        ("clf", LogisticRegression(penalty="elasticnet", solver="saga",
                                   max_iter=5000, tol=1e-3,
                                   class_weight="balanced",
                                   random_state=SEED)),
    ])


class OvRElasticNet:
    """Five independent binary elastic-net models, each tuned for AUROC."""

    def __init__(self, grid, inner_folds=5, n_jobs=-1):
        self.grid = grid
        self.inner_folds = inner_folds
        self.n_jobs = n_jobs

    def fit(self, X, y):
        self.models_ = {}
        inner = StratifiedKFold(self.inner_folds, shuffle=True, random_state=SEED)
        for c in CLASSES:
            gs = GridSearchCV(base_enet(), self.grid, cv=inner,
                              scoring="roc_auc", n_jobs=self.n_jobs)
            gs.fit(X, (y == c).astype(int))
            self.models_[c] = gs.best_estimator_
        return self

    def coef(self):
        """|standardised coefficient| per class, shape (n_features, n_classes)."""
        return np.column_stack([self.models_[c].named_steps["clf"].coef_.ravel()
                                for c in CLASSES])

    def predict_proba(self, X):
        return np.column_stack([self.models_[c].predict_proba(X)[:, 1]
                                for c in CLASSES])

    def predict(self, X):
        return np.array(CLASSES)[self.predict_proba(X).argmax(axis=1)]


def top_n_union(coef, n, keep_local=()):
    """Union of the top-n |coef| features of each one-vs-rest model."""
    idx = set(keep_local)
    for j in range(coef.shape[1]):
        nz = np.flatnonzero(coef[:, j])
        order = nz[np.argsort(-np.abs(coef[nz, j]))]
        idx.update(order[:n].tolist())
    return np.array(sorted(idx), dtype=int)


def fit_full_pipeline(X, y, grid, top_ns, keep):
    """DEP -> elastic net -> refit on each top-N subset. Returns fitted pieces."""
    dep = DEPSelector(keep=keep).fit(X, y)
    Xd = dep.transform(X)
    keep_local = np.flatnonzero(np.isin(dep.support_, keep))
    stage1 = OvRElasticNet(grid).fit(Xd, y)
    coef = stage1.coef()

    refits = {}
    for n in top_ns:
        sub = top_n_union(coef, n, keep_local)
        refits[n] = (sub, OvRElasticNet(grid).fit(Xd[:, sub], y))
    return dep, stage1, refits


def ovr_aucs(y, proba):
    return {c: roc_auc_score((y == c).astype(int), proba[:, j])
            for j, c in enumerate(CLASSES)}


def bootstrap_auc_ci(y, proba, n_boot=1000):
    rng = np.random.default_rng(SEED)
    out = {c: [] for c in CLASSES}
    for _ in range(n_boot):
        i = rng.integers(0, len(y), len(y))
        for j, c in enumerate(CLASSES):
            t = (y[i] == c).astype(int)
            if 0 < t.sum() < len(t):
                out[c].append(roc_auc_score(t, proba[i, j]))
    return {c: np.percentile(v, [2.5, 97.5]) for c, v in out.items()}


# --------------------------------------------------------------------------
# Main steps
# --------------------------------------------------------------------------
def nested_cv(X, y, grid, top_ns, keep, outer_folds=5):
    outer = StratifiedKFold(outer_folds, shuffle=True, random_state=SEED)
    rows = []
    oof = {n: np.zeros((len(y), len(CLASSES))) for n in top_ns}
    fold_deps = []
    for k, (tr, te) in enumerate(outer.split(X, y), 1):
        dep, _, refits = fit_full_pipeline(X[tr], y[tr], grid, top_ns, keep)
        Xte = dep.transform(X[te])
        fold_deps.append(len(dep.support_))
        print(f"  outer fold {k}: {len(dep.support_)} DEPs")
        for n, (sub, model) in refits.items():
            p = model.predict_proba(Xte[:, sub])
            oof[n][te] = p
            for c, a in ovr_aucs(y[te], p).items():
                rows.append({"fold": k, "top_n": n, "n_features": len(sub),
                             "class": c, "auroc": a})
    res = pd.DataFrame(rows)
    summary = res.groupby(["top_n", "class"])["auroc"].mean().unstack()
    summary["mean"] = summary.mean(axis=1)
    return summary, oof, fold_deps


def benchmark(X, y, keep, outer_folds=5):
    """Nested-CV comparison against non-linear traditional models."""
    outer = StratifiedKFold(outer_folds, shuffle=True, random_state=SEED)
    models = {
        "random_forest": RandomForestClassifier(
            n_estimators=500, class_weight="balanced", random_state=SEED, n_jobs=-1),
        "linear_svm": Pipeline([("scale", StandardScaler()),
                                ("clf", SVC(kernel="linear", C=0.01,
                                            probability=True,
                                            class_weight="balanced",
                                            random_state=SEED))]),
    }
    out = {}
    for name, m in models.items():
        pipe = Pipeline([("dep", DEPSelector(keep=keep)), ("model", m)])
        proba = cross_val_predict(pipe, X, y, cv=outer, method="predict_proba")
        aucs = ovr_aucs(y, proba)
        aucs["mean"] = np.mean(list(aucs.values()))
        out[name] = aucs
    return pd.DataFrame(out).T


def plot_pca(npx, meta, out):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    for ax, cohort in zip(axes, ["discovery", "validation"]):
        ids = meta.index[meta["cohort"] == cohort]
        Z = StandardScaler().fit_transform(npx.loc[ids])
        pca = PCA(2, random_state=SEED).fit(Z)
        pc = pca.transform(Z)
        for c in CLASSES:
            m = (meta.loc[ids, "group"] == c).values
            ax.scatter(pc[m, 0], pc[m, 1], s=14, label=c)
        ev = pca.explained_variance_ratio_ * 100
        ax.set(title=f"{cohort} (n={len(ids)})",
               xlabel=f"PC1 ({ev[0]:.1f}%)", ylabel=f"PC2 ({ev[1]:.1f}%)")
    axes[1].legend(frameon=False)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def load_published_features(path):
    if not Path(path).exists():
        return None
    t = pd.read_excel(path, sheet_name="Without Clinical", header=None)
    genes = t.iloc[5:, 1].dropna().astype(str).str.strip()
    return set(genes[~genes.str.contains("egfr|upcr", case=False)])


# --------------------------------------------------------------------------
# Reporting
# --------------------------------------------------------------------------
# Published validation AUROCs (Figure 3C), for side-by-side comparison.
PAPER_VAL_AUROC = {
    False: {"Control": 0.98, "FSGS": 0.80, "IgAN": 0.80, "MCD": 0.97, "MN": 0.98},
    True: {"Control": 0.98, "FSGS": 0.83, "IgAN": 0.82, "MCD": 0.96, "MN": 0.98},
}


class Tee(io.TextIOBase):
    """Write to the terminal and keep a copy for the log / report."""

    def __init__(self, stream):
        self.stream = stream
        self.buffer_ = io.StringIO()

    def write(self, s):
        self.stream.write(s)
        self.buffer_.write(s)
        return len(s)

    def flush(self):
        self.stream.flush()

    def getvalue(self):
        return self.buffer_.getvalue()


def _md(df, digits=3):
    return df.round(digits).to_markdown()


def write_report(path, ctx, log_text):
    """RESULTS.md: methods walkthrough, result tables, then the terminal log."""
    a = ctx["args"]
    model_name = "proteins + eGFR + log(UPCR)" if a.clinical else "proteins only"
    cv = ctx["cv_summary"]
    aucs, cis = ctx["val_aucs"], ctx["val_cis"]
    paper = PAPER_VAL_AUROC[a.clinical]
    cm = ctx["cm"]
    acc = np.trace(cm.values) / cm.values.sum()
    recall = pd.Series(np.diag(cm.values) / cm.values.sum(axis=1), index=CLASSES)

    val_tbl = pd.DataFrame({
        "AUROC (this run)": [aucs[c] for c in CLASSES],
        "95% CI": [f"{cis[c][0]:.2f}-{cis[c][1]:.2f}" for c in CLASSES],
        "AUROC (paper, Fig 3C)": [paper[c] for c in CLASSES],
        "Correct / n": [f"{cm.values[i, i]} / {cm.values[i].sum()}"
                        for i in range(len(CLASSES))],
    }, index=CLASSES)

    best_n = cv["mean"].idxmax()
    best_cls = max(aucs, key=aucs.get)
    worst_cls = min(aucs, key=aucs.get)
    worst_row = cm.loc[f"true_{worst_cls}"].drop(f"pred_{worst_cls}")
    worst_to = worst_row.idxmax().replace("pred_", "")

    top = []
    for c in CLASSES:
        s = ctx["coefs"][c].sort_values(ascending=False)
        s = s[s > 0].head(8)
        top.append(f"| {c} | " + ", ".join(f"{g} ({v:.2f})" for g, v in s.items()) + " |")

    L = []
    w = L.append
    w(f"# GSE308560 Olink Explore HT: GN subtype classification ({model_name})\n")
    w(f"_Generated by `OLINK_Oh_JASN_2026.py` on "
      f"{datetime.now():%Y-%m-%d %H:%M}. Command: `{ctx['cmd']}`_\n")
    w("Re-analysis of Oh et al., *JASN* 2026;37:1923-1935 "
      "(doi:10.1681/ASN.0000001054). The task is to classify plasma samples as "
      "healthy control, FSGS, IgA nephropathy (IgAN), minimal change disease "
      "(MCD) or anti-PLA2R membranous nephropathy (MN), using Olink Explore HT "
      "proteomics.\n")

    w("## 1. Data\n")
    w("| File | Used for |\n|---|---|")
    w("| `GSE308560_series_matrix.txt` | Sample metadata and the bridge-normalised "
      "NPX matrix (the modelling input) |")
    w("| `GSE308560_Olink_raw_count_data_for_GEO.csv` | OID to gene/UniProt "
      "annotation; flags the internal control assays |\n")
    w(f"- {ctx['n_samples']} samples x {ctx['n_proteins']} proteins after dropping "
      f"{ctx['n_ctrl_assays']} internal control assays (extension, incubation, "
      "amplification).")
    w("- The raw counts can't reproduce NPX: plate-level negative and inter-plate "
      "control wells aren't in the file.")
    if ctx.get("link") is not None:
        lk = ctx["link"]
        w(f"- The raw-count columns are anonymised and in a different order from "
          f"the GSM IDs. Matching by correlation gave a one-to-one map "
          f"(median best r = {lk.r_best.median():.2f} vs next best "
          f"{lk.r_second.median():.2f}); see `raw_count_column_to_gsm.csv`.")
    w("")

    w("## 2. Train / test split\n")
    w("The split comes from the `cohort` field of GEO and is by hospital, so the "
      "validation cohort is a true external test set:\n")
    w(ctx["split"].to_markdown())
    w("\n- **Discovery** (training and nested CV): SNUH patients plus 24 Ajou "
      "(AJH) controls.")
    w("- **Validation** (external test, used once): BRM, DSM, KNU and SSV "
      "patients plus 14 AJH controls.")
    if a.clinical:
        w(f"- Controls have no measured UPCR; it was set to "
          f"{CONTROL_UPCR_IMPUTE} g/g. That almost identifies controls, so the "
          "Control AUROC of the clinical model is inflated.")
    w("\n![PCA by cohort](pca_by_cohort.png)\n")

    w("## 3. Method\n")
    w("1. **Feature filter (training folds only):** Wilcoxon rank-sum tests, "
      "one-vs-rest (keeping proteins significant for exactly one class) plus all "
      "10 pairwise comparisons; Benjamini-Hochberg FDR < 0.01; union of both.")
    w("2. **Classifier:** five one-vs-rest logistic regressions with elastic-net "
      "penalty (`saga`, balanced class weights). C and l1_ratio are tuned by "
      "inner 5-fold `GridSearchCV` on AUROC. The predicted class is the model "
      "with the highest probability.")
    w(f"3. **Refinement:** refit on the union of the top-N |coefficient| "
      f"proteins of each class model, for N in {ctx['top_ns']}.")
    w("4. **Evaluation:** 5x5 nested CV in discovery, then one final fit on all "
      f"of discovery (N = {a.final_n}) scored on the validation cohort. 95% CIs "
      "come from 1,000 bootstrap resamples.")
    w(f"\nHyperparameter grid: `{ctx['grid']}`"
      + (" (**`--quick` smoke-test grid**)" if a.quick else "") + "\n")

    w("## 4. Nested cross-validation (discovery)\n")
    w("Mean one-vs-rest AUROC across the 5 outer folds:\n")
    w(_md(cv))
    w(f"\nBest mean AUROC is at top-N = {best_n} ({cv.loc[best_n, 'mean']:.3f}). "
      f"DEPs per outer fold: {', '.join(map(str, ctx['fold_deps']))}.\n")
    if ctx.get("benchmark") is not None:
        w("### Benchmark: other traditional models\n")
        w("Same DEP filter inside each fold. Out-of-fold AUROC, so not directly "
          "comparable to the fold-averaged numbers above:\n")
        w(_md(ctx["benchmark"]))
        w("")

    w("## 5. Final model\n")
    w(f"- Wilcoxon filter on the full discovery cohort: {ctx['n_deps']} proteins "
      "(paper: 2,096).")
    w(f"- Final feature set: {len(ctx['final_names'])} features "
      f"(paper: {92 if a.clinical else 93}). Coefficients are in "
      "`final_model_coefficients.csv`.")
    if ctx.get("overlap") is not None:
        w(f"- Overlap with the paper's Supplementary Table 3A: "
          f"{ctx['overlap']} of {ctx['n_published']} proteins.")
    w("\nLargest positive standardised coefficients per class model:\n")
    w("| Class | Proteins (coefficient) |\n|---|---|")
    L.extend(top)
    w("")

    w("## 6. External validation (n = 85)\n")
    w(val_tbl.to_markdown(floatfmt=".3f"))
    w(f"\nMean AUROC {np.mean(list(aucs.values())):.3f} "
      f"(paper {np.mean(list(paper.values())):.3f}); overall accuracy "
      f"{acc:.1%}.\n")
    w("Confusion matrix (rows = true, columns = predicted):\n")
    w(cm.to_markdown())
    w("\n```\n" + ctx["clf_report"].rstrip() + "\n```\n")

    w("## 7. Interpretation\n")
    w(f"- Best-separated class: **{best_cls}** (AUROC {aucs[best_cls]:.2f}). "
      f"Weakest: **{worst_cls}** (AUROC {aucs[worst_cls]:.2f}, "
      f"{recall[worst_cls]:.0%} recall), most often predicted as {worst_to}. "
      "The paper also reports FSGS as the hardest subtype.")
    w("- AUROC measures ranking within each one-vs-rest model, while the "
      "confusion matrix reflects the argmax decision across all five. A class "
      "can have a decent AUROC and still be rarely predicted if its "
      "probabilities run lower than the other models'.")
    w("- The training classes are small (FSGS 14, MN 15), so validation AUROCs "
      "have wide CIs. Check whether the paper's value falls inside this run's "
      "CI before reading anything into a difference.")
    w("- Differences from the paper: random fold assignment, the "
      "hyperparameter grid (the paper's exact grid is in its Supplemental "
      "Methods), and the elastic-net solver.\n")

    w("## 8. Output files\n")
    for f in sorted(Path(path).parent.iterdir()):
        if f.name != Path(path).name:
            w(f"- `{f.name}`")
    w("- `RESULTS.md` (this file)\n")

    w("## Appendix: terminal output\n")
    w("```text\n" + log_text.rstrip() + "\n```\n")
    Path(path).write_text("\n".join(L))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data-dir", default=Path(__file__).resolve().parent, type=Path)
    ap.add_argument("--out-dir", default=None, type=Path)
    ap.add_argument("--clinical", action="store_true",
                    help="add eGFR and log(UPCR) as always-kept features")
    ap.add_argument("--top-n", default="5,10,20,50", help="feature-set sizes to try")
    ap.add_argument("--final-n", default=20, type=int,
                    help="top-N per class for the final model (paper: 20)")
    ap.add_argument("--quick", action="store_true", help="tiny grid for smoke testing")
    ap.add_argument("--benchmark", action="store_true",
                    help="compare against random forest / linear SVM")
    ap.add_argument("--link-raw", action="store_true",
                    help="QC: map raw-count columns to GSM IDs")
    args = ap.parse_args()

    d = args.data_dir
    out = args.out_dir or d / ("results_clinical" if args.clinical else "results_protein")
    out.mkdir(parents=True, exist_ok=True)
    top_ns = sorted({int(x) for x in args.top_n.split(",")} | {args.final_n})
    grid = make_grid(args.quick)

    tee = Tee(sys.stdout)
    sys.stdout = tee
    try:
        ctx = run(args, d, out, top_ns, grid)
    finally:
        sys.stdout = tee.stream
    ctx["args"], ctx["top_ns"], ctx["grid"] = args, top_ns, grid
    ctx["cmd"] = "python " + " ".join([Path(sys.argv[0]).name] + sys.argv[1:])
    log_text = tee.getvalue()
    (out / "run_log.txt").write_text(log_text)
    write_report(out / "RESULTS.md", ctx, log_text)
    print(f"Report written to {out / 'RESULTS.md'}")


def run(args, d, out, top_ns, grid):
    ctx = {}

    # ---- load ------------------------------------------------------------
    print("Loading data ...")
    meta = load_metadata(d / SERIES_MATRIX)
    npx = load_npx(d / SERIES_MATRIX)
    annot, counts = load_raw_counts(d / RAW_COUNTS)
    assert set(npx.columns) == set(annot.index), "OID sets differ between files"

    proteins = annot.index[~annot["is_control"]]
    npx = npx.loc[meta.index, proteins]
    npx.columns = annot.loc[proteins, "Assay"].values  # OID -> gene symbol
    print(f"  NPX: {npx.shape[0]} samples x {npx.shape[1]} proteins "
          f"({annot['is_control'].sum()} internal control assays dropped)")
    ctx["split"] = pd.crosstab(meta["group"], meta["cohort"], margins=True,
                               margins_name="Total")
    print(ctx["split"])
    ctx.update(n_samples=npx.shape[0], n_proteins=npx.shape[1],
               n_ctrl_assays=int(annot["is_control"].sum()))

    if args.link_raw:
        link = link_raw_to_gsm(counts, load_npx(d / SERIES_MATRIX), annot)
        ctx["link"] = link
        link.to_csv(out / "raw_count_column_to_gsm.csv", index=False)
        print(f"  raw->GSM link: median r_best={link.r_best.median():.2f}, "
              f"median r_second={link.r_second.median():.2f}")

    plot_pca(npx, meta, out / "pca_by_cohort.png")

    # ---- split -----------------------------------------------------------
    disc = meta["cohort"] == "discovery"
    val = meta["cohort"] == "validation"
    feat = npx.copy()
    keep = ()
    if args.clinical:
        feat["eGFR"] = meta["egfr"]
        feat["log_UPCR"] = meta["log_upcr"]
        keep = (feat.shape[1] - 2, feat.shape[1] - 1)
    names = feat.columns.to_numpy()

    X_tr, y_tr = feat[disc].to_numpy(), meta.loc[disc, "group"].to_numpy()
    X_va, y_va = feat[val].to_numpy(), meta.loc[val, "group"].to_numpy()
    print(f"\nTrain (discovery) n={len(y_tr)} | External test (validation) n={len(y_va)}")

    # ---- nested CV in discovery -----------------------------------------
    print("\nNested 5x5 CV on discovery cohort ...")
    cv_summary, _, fold_deps = nested_cv(X_tr, y_tr, grid, top_ns, keep)
    print(cv_summary.round(3))
    cv_summary.to_csv(out / "nested_cv_auroc.csv")
    ctx.update(cv_summary=cv_summary, fold_deps=fold_deps)

    if args.benchmark:
        print("\nBenchmark (nested CV, DEP-filtered features) ...")
        bm = benchmark(X_tr, y_tr, keep)
        print(bm.round(3))
        bm.to_csv(out / "benchmark_auroc.csv")
        ctx["benchmark"] = bm

    # ---- final model on all discovery, test on validation ---------------
    print(f"\nFitting final model (top {args.final_n} per class) on full discovery ...")
    dep, _, refits = fit_full_pipeline(X_tr, y_tr, grid, [args.final_n], keep)
    sub, model = refits[args.final_n]
    final_names = names[dep.support_][sub]
    print(f"  {len(dep.support_)} DEPs -> {len(final_names)} final features")

    coefs = pd.DataFrame(model.coef(), index=final_names, columns=CLASSES)
    coefs.to_csv(out / "final_model_coefficients.csv")

    proba = model.predict_proba(dep.transform(X_va)[:, sub])
    pred = np.array(CLASSES)[proba.argmax(axis=1)]
    aucs = ovr_aucs(y_va, proba)
    cis = bootstrap_auc_ci(y_va, proba)
    print("\nExternal validation AUROC (95% bootstrap CI):")
    for c in CLASSES:
        print(f"  {c:8s} {aucs[c]:.3f} ({cis[c][0]:.2f}-{cis[c][1]:.2f})")
    print(f"  mean     {np.mean(list(aucs.values())):.3f}")

    cm = pd.DataFrame(confusion_matrix(y_va, pred, labels=CLASSES),
                      index=[f"true_{c}" for c in CLASSES],
                      columns=[f"pred_{c}" for c in CLASSES])
    print("\nConfusion matrix (validation):")
    print(cm)
    report = classification_report(y_va, pred, labels=CLASSES, zero_division=0)
    print(report)
    cm.to_csv(out / "validation_confusion_matrix.csv")
    pd.DataFrame(proba, index=meta.index[val], columns=CLASSES).assign(
        true=y_va, pred=pred).to_csv(out / "validation_predictions.csv")
    ctx.update(n_deps=len(dep.support_), final_names=final_names, coefs=coefs,
               val_aucs=aucs, val_cis=cis, cm=cm, clf_report=report)

    published = load_published_features(d / SUPP_TABLE_3)
    if published:
        ours = {n for n in final_names if n not in ("eGFR", "log_UPCR")}
        ctx.update(overlap=len(ours & published), n_published=len(published))
        print(f"Overlap with published Supp. Table 3A: "
              f"{len(ours & published)}/{len(published)} proteins")

    print(f"\nOutputs written to {out}")
    return ctx


if __name__ == "__main__":
    main()
