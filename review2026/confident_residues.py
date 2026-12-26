"""Structural benchmark restricted to residues the reference model predicts with confidence (v1.5).

The structural benchmark (structural_features.py, supplement S7) uses every substitution in the
primary cohort, including those at residues where the AlphaFold reference model has low confidence
and where burial and packing density carry no structural information (model_vs_crystal.py).
This script asks whether the published results depend on those residues. It repeats the
single-feature comparison and the cross-validated models on three subsets of the same cohort, and
it replaces burial and packing density from the model with the same quantities from crystal
structures where a crystal resolves the residue.

Usage:
  python review2026/confident_residues.py ANNOTATION F8MODEL F9MODEL 2R7E 3CDZ 1RFN 3LC3 [OUTDIR]

ANNOTATION         results/variant_annotation_private.csv, written by structural_features.py.
                   PRIVATE: carries the historical severity label of each variant.
F8MODEL, F9MODEL   AlphaFold DB v6 models AF-P00451-F1 and AF-P00740-F1 (.cif or .pdb)
2R7E, 3CDZ, 1RFN, 3LC3   crystal structures, as for model_vs_crystal.py
OUTDIR             defaults to this script's folder

Writes four aggregate tables, none of which holds a per-variant label:
  results/cohort_by_confidence.csv                  cohort counts by band of pLDDT
  results/confident_residue_benchmark.csv           single-feature AUROC on each subset
  results/confident_residue_models.csv              cross-validated models on each subset
  results/confident_residue_paired_differences.csv  AlphaMissense minus each feature or model
and figures/Figure_S4_Confident_residues.png.

Subsets. "pLDDT 70 and above" and "pLDDT below 70" split the cohort at the conventional boundary
for a confident prediction. "observed in a crystal structure" keeps residues resolved in 2R7E or
3CDZ (factor VIII) or in 1RFN or 3LC3 (factor IXa). Crystal burial and packing density are taken
from the first of the two entries that resolves the residue and are computed with Biopython, as
in model_vs_crystal.py; the row "model, same method" gives the model value computed the same way,
so that the crystal and model rows differ only in the structure.

Statistics are those of structural_features.py: tie-aware AUROC with higher meaning more severe
after the fixed sign, percentile intervals from 2,500 residue-cluster bootstrap draws within the
subset (seed 20261222), and nested residue-grouped cross-validation (ten outer folds, five inner
folds, ten repeats). Paired differences, AlphaMissense minus the feature or model, follow
bootstrap_stability.py: ten runs of 20,000 residue-cluster draws (seeds 20261226 to 20261235),
pooled to 200,000, because a limit close to zero is not stable at 2,500 draws.

Needs: numpy, pandas, scipy, scikit-learn, biopython, matplotlib.
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GridSearchCV, GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, str(Path(__file__).parent))
from bootstrap_stability import auroc as weighted_auroc        # noqa: E402
from model_vs_crystal import crystal, reference_model          # noqa: E402

warnings.filterwarnings("ignore")
SEED, N_BOOT, N_REPEAT = 20261222, 2500, 10
DRAWS, RUNS, SEED_PAIRED, CHUNK = 20_000, 10, 20261226, 2_000
BANDS = [("below 50", 0, 50), ("50 to 70", 50, 70), ("70 to 90", 70, 90), ("90 and above", 90, 101)]
# Directions as fixed in structural_features.py: +1 means higher = predicted more severe.
SIGN = {"AM": 1, "REVEL": 1, "BLOSUM_damage": 1, "plddt": 1, "rsa": -1, "packing": 1, "dist_site": -1,
        "in_disulfide": 1, "ss_structured": 1, "abs_d_vol": 1, "abs_d_hydro": 1, "abs_d_charge": 1,
        "pro_introduced": 1, "gly_lost": 1, "cys_change": 1, "buried_charge": 1, "buried_vol_inc": 1}
PUB = ["AM", "REVEL", "BLOSUM_damage", "plddt"]
STRUCT = [f for f in SIGN if f not in PUB]
EXTRA = {"rsa_crystal": -1, "packing_crystal": 1, "rsa_model_same_method": -1, "packing_model_same_method": 1}
GRID = {"logisticregression__C": [.01, .03, .1, .3, 1, 3, 10]}


def auc(y, s):
    """Tie-aware AUROC: P(score of a severe > score of a moderate), half credit for ties."""
    y = np.asarray(y)
    n1 = y.sum()
    n0 = len(y) - n1
    if n1 == 0 or n0 == 0:
        return np.nan
    return (rankdata(s)[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def cluster_draws(pos, rng):
    groups = {r: np.where(pos == r)[0] for r in np.unique(pos)}
    keys = np.array(list(groups))
    return [np.concatenate([groups[k] for k in rng.choice(keys, len(keys), replace=True)]) for _ in range(N_BOOT)]


def single_features(rows, gene, name, sub, feats, rng):
    y = (sub.historical_category == "severe").values.astype(int)
    draws = cluster_draws(sub.pos.values, rng)
    V = {f: sub[f].values.astype(float) * s for f, s in feats.items()}
    boot = {f: np.array([auc(y[ix], V[f][ix]) for ix in draws]) for f in feats}
    for f in feats:
        rows.append(dict(gene=gene, residue_set=name, feature=f, n_severe=int(y.sum()), n_moderate=int(len(y) - y.sum()),
                         residues=sub.pos.nunique(), AUROC=round(auc(y, V[f]), 3),
                         lo=round(np.nanpercentile(boot[f], 2.5), 3), hi=round(np.nanpercentile(boot[f], 97.5), 3)))
    return y, draws, V


def paired_differences(rows, gene, name, pos, y, scores):
    """AlphaMissense minus each other score: ten runs of 20,000 residue-cluster draws, pooled."""
    u, ix = np.unique(pos, return_inverse=True)
    yf = y.astype(float)
    point = {c: weighted_auroc(yf, v, np.ones((1, len(yf))))[0] for c, v in scores.items()}
    others = [c for c in scores if c != "AM"]
    diffs = {c: [] for c in others}
    for run in range(RUNS):
        rng = np.random.default_rng(SEED_PAIRED + run)
        z = {c: [] for c in scores}
        for _ in range(DRAWS // CHUNK):
            W = rng.multinomial(len(u), np.ones(len(u)) / len(u), size=CHUNK)[:, ix].astype(float)
            for c, v in scores.items():
                z[c].append(weighted_auroc(yf, v, W))
        z = {c: np.concatenate(v) for c, v in z.items()}
        for c in others:
            diffs[c].append(z["AM"] - z[c])
    for c in others:
        lim = np.array([np.nanquantile(x, [.025, .975]) for x in diffs[c]])
        x = np.concatenate(diffs[c])
        lo, hi = np.nanquantile(x, [.025, .975])
        rows.append(dict(gene=gene, residue_set=name, comparator=c, n=len(yf), residues=len(u),
                         AM_minus=round(point["AM"] - point[c], 3), lcl=round(lo, 3), ucl=round(hi, 3),
                         draws=DRAWS * RUNS, lcl_lowest_run=round(lim[:, 0].min(), 3), lcl_highest_run=round(lim[:, 0].max(), 3),
                         ucl_lowest_run=round(lim[:, 1].min(), 3), ucl_highest_run=round(lim[:, 1].max(), 3),
                         share_at_or_below_zero=round(float(np.nanmean(x <= 0)), 4)))


def nested_cv(Z, y, grp):
    reps = []
    for rep in range(N_REPEAT):
        r2 = np.random.default_rng(1000 + rep)
        uq = np.unique(grp)
        perm = dict(zip(uq, r2.permutation(len(uq))))
        gshuf = np.array([perm[v] for v in grp])
        oof = np.full(len(y), np.nan)
        for tr, te in GroupKFold(n_splits=10).split(Z, y, gshuf):
            gs = GridSearchCV(make_pipeline(StandardScaler(), LogisticRegression(max_iter=5000)), GRID,
                              scoring="roc_auc", cv=GroupKFold(n_splits=5).split(Z[tr], y[tr], gshuf[tr]))
            gs.fit(Z[tr], y[tr])
            oof[te] = gs.predict_proba(Z[te])[:, 1]
        reps.append(oof)
    return np.array(reps)


def figure(B, C, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "xtick.labelsize": 8,
                         "ytick.labelsize": 8, "axes.spines.top": False, "axes.spines.right": False})
    items = [("AlphaMissense", "AM"), ("REVEL", "REVEL"), ("pLDDT", "plddt"), ("Burial, model", "rsa"),
             ("Burial, crystal", "rsa_crystal"), ("Packing density, model", "packing"),
             ("Packing density, crystal", "packing_crystal"), ("Model: combined 17", "combined")]
    sets = [("all substitutions", "o", "#1F3A5F", "#1F3A5F", "All substitutions"),
            ("pLDDT 70 and above", "s", "white", "#1F3A5F", "pLDDT 70 and above"),
            ("observed in a crystal structure", "^", "#9A9A9A", "#555555", "Observed in a crystal structure")]
    fig, ax = plt.subplots(1, 2, figsize=(7.0, 3.6), sharey=True,
                           gridspec_kw=dict(wspace=.07, left=.235, right=.985, top=.92, bottom=.235))
    for a, gene, title in zip(ax, ("F8", "F9"), ("Factor VIII", "Factor IX")):
        a.axvline(.5, ls=":", lw=.8, color="#999999", zorder=0)
        for k, (_, key) in enumerate(items):
            yk = len(items) - 1 - k
            for j, (name, mk, fc, ec, _) in enumerate(sets):
                if key == "combined":
                    r = C[(C.gene == gene) & (C.residue_set == name) & (C.feature_set == "combined")]
                    r = r.rename(columns={"CV_AUROC": "AUROC"})
                else:
                    r = B[(B.gene == gene) & (B.residue_set == name) & (B.feature == key)]
                if r.empty:
                    continue
                r = r.iloc[0]
                yy = yk + (1 - j) * .24
                a.plot([r.lo, r.hi], [yy, yy], color=ec, lw=1.0, zorder=2)
                a.plot([r.AUROC], [yy], mk, ms=4.6, mfc=fc, mec=ec, mew=1.0, zorder=3)
        a.set_yticks(range(len(items)))
        a.set_yticklabels([n for n, _ in items][::-1])
        a.set_ylim(-.6, len(items) - .4)
        a.set_xlim(.42, .70)
        a.set_xticks([.45, .5, .55, .6, .65])
        a.set_title(title, loc="left")
        a.tick_params(axis="y", length=0)
    fig.supxlabel("AUROC, severe versus moderate", fontsize=9, y=.115)
    fig.legend(handles=[Line2D([], [], marker=mk, ls="", ms=4.6, mfc=fc, mec=ec, mew=1.0, label=lab)
                        for _, mk, fc, ec, lab in sets],
               loc="lower center", ncols=3, frameon=False, fontsize=8, bbox_to_anchor=(.6, 0))
    fig.savefig(path, dpi=300)
    plt.close(fig)


def main():
    ANN, F8MODEL, F9MODEL, X2R7E, X3CDZ, X1RFN, X3LC3 = (Path(a) for a in sys.argv[1:8])
    OUT = Path(sys.argv[8]) if len(sys.argv) > 8 else Path(__file__).parent
    (OUT / "results").mkdir(parents=True, exist_ok=True)
    (OUT / "figures").mkdir(parents=True, exist_ok=True)

    A = pd.read_csv(ANN)
    A["ss_structured"] = (A.ss.fillna("L") != "L").astype(int)
    for c in EXTRA:
        A[c] = np.nan
    A["in_crystal"] = False
    for gene, mpath, x1, x2 in (("F8", F8MODEL, X2R7E, X3CDZ), ("F9", F9MODEL, X1RFN, X3LC3)):
        m, seq, pl = reference_model(mpath)
        c1, c2 = crystal(x1, seq), crystal(x2, seq)
        k = A.gene == gene
        # stop if the model disagrees with the annotation
        assert (A[k].ref_aa.values == np.array([seq[p - 1] for p in A[k].pos])).all(), "reference residue mismatch"
        assert np.allclose(A[k].plddt.values, [pl[p] for p in A[k].pos], atol=.01), "pLDDT mismatch"
        cx = {p: c1.get(p, c2.get(p)) for p in set(c1) | set(c2)}
        A.loc[k, "in_crystal"] = A[k].pos.isin(cx).values
        A.loc[k, "rsa_model_same_method"] = [m[p][0] for p in A[k].pos]
        A.loc[k, "packing_model_same_method"] = [m[p][1] for p in A[k].pos]
        A.loc[k, "rsa_crystal"] = [cx[p][0] if p in cx else np.nan for p in A[k].pos]
        A.loc[k, "packing_crystal"] = [cx[p][1] if p in cx else np.nan for p in A[k].pos]

    counts, rows, cvrows, prows = [], [], [], []
    for gene in ("F8", "F9"):
        G = A[A.gene == gene]
        for name, lo, hi in BANDS + [("70 and above", 70, 101), ("all", 0, 101)]:
            b = G[(G.plddt >= lo) & (G.plddt < hi)]
            counts.append(dict(gene=gene, pLDDT_band=name, severe=int((b.historical_category == "severe").sum()),
                               moderate=int((b.historical_category == "moderate").sum()), residues=b.pos.nunique(),
                               observed_in_crystal=int(b.in_crystal.sum())))
        subsets = [("all substitutions", G, SIGN),
                   ("pLDDT 70 and above", G[G.plddt >= 70], SIGN),
                   ("pLDDT below 70", G[G.plddt < 70], SIGN),
                   ("observed in a crystal structure", G[G.in_crystal], {**SIGN, **EXTRA})]
        for name, sub, feats in subsets:
            rng = np.random.default_rng(SEED)
            y, draws, scores = single_features(rows, gene, name, sub, feats, rng)
            for label, cols in (("published 4 scores", PUB), ("combined", PUB + STRUCT)):
                if name == "pLDDT below 70":
                    break                                   # too few substitutions to fit a model
                Z = sub[cols].values.astype(float)
                reps = nested_cv(Z, y, sub.pos.values)
                O = reps.mean(0)
                bsd = np.array([auc(y[ix], O[ix]) for ix in draws])
                scores["model: " + label] = O
                apparent = make_pipeline(StandardScaler(), LogisticRegression(max_iter=5000, C=1)).fit(Z, y)
                cvrows.append(dict(gene=gene, residue_set=name, feature_set=label, n_features=len(cols),
                                   n_severe=int(y.sum()), n_moderate=int(len(y) - y.sum()), residues=sub.pos.nunique(),
                                   CV_AUROC=round(auc(y, O), 3), lo=round(np.nanpercentile(bsd, 2.5), 3),
                                   hi=round(np.nanpercentile(bsd, 97.5), 3),
                                   in_sample=round(auc(y, apparent.predict_proba(Z)[:, 1]), 3)))
            paired_differences(prows, gene, name, sub.pos.values, y, scores)
    pd.DataFrame(counts).to_csv(OUT / "results/cohort_by_confidence.csv", index=False)
    B = pd.DataFrame(rows)
    B.to_csv(OUT / "results/confident_residue_benchmark.csv", index=False)
    C = pd.DataFrame(cvrows)
    C.to_csv(OUT / "results/confident_residue_models.csv", index=False)
    D = pd.DataFrame(prows)
    D.to_csv(OUT / "results/confident_residue_paired_differences.csv", index=False)
    figure(B, C, OUT / "figures/Figure_S4_Confident_residues.png")
    print(pd.DataFrame(counts).to_string(index=False))
    show = ["AM", "REVEL", "plddt", "rsa", "packing"] + list(EXTRA)
    print(B[B.feature.isin(show)].to_string(index=False))
    print(C.to_string(index=False))
    print(D[D.comparator.isin(show + ["model: published 4 scores", "model: combined"])].to_string(index=False))
    print("wrote results/cohort_by_confidence.csv, results/confident_residue_benchmark.csv, "
          "results/confident_residue_models.csv, results/confident_residue_paired_differences.csv")


if __name__ == "__main__":
    main()
