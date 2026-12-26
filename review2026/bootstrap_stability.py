"""Stability of the paired AUROC differences on the primary endpoint.

Reruns the residue-cluster percentile bootstrap of the matched benchmark for
AlphaMissense minus each comparator, severe versus moderate, with 20,000 draws
in each of ten independent runs, and pools the runs. The estimator, the
resampling unit (residue) and the tie handling are those of the v1.0.0
benchmark; only the number of draws and the seeds differ.

It also repeats the 2,500-draw bootstrap of the F8 difference from REVEL 200
times, to show how much a limit at that number of draws varies by chance.

Run:  python review2026/bootstrap_stability.py <path to matched_benchmark_variants.csv>
Writes review2026/results/paired_difference_stability.csv and
review2026/results/paired_difference_draw_count_check.csv (aggregate values only).
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent / "results" / "paired_difference_stability.csv"
SCORES = ["AlphaMissense", "REVEL", "BLOSUM_damage", "pLDDT"]
DRAWS, RUNS, SEED, CHUNK = 20_000, 10, 20261226, 2_000


def auroc(y, s, W):
    """Weighted AUROC with half credit for ties, for each row of weights W."""
    ix = np.argsort(s, kind="stable")
    y, s, W = y[ix], s[ix], W[:, ix]
    k = np.r_[0, np.flatnonzero(np.diff(s)) + 1]
    p = np.add.reduceat(W * y, k, axis=1)
    n = np.add.reduceat(W * (1 - y), k, axis=1)
    a, b = p.sum(1), n.sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where((a > 0) & (b > 0), (p * (np.cumsum(n, 1) - n / 2)).sum(1) / (a * b), np.nan)


def main(path):
    d = pd.read_csv(path)
    rows = []
    for gene in ["F8", "F9"]:
        q = d[(d.dataset == "CDC") & (d.gene == gene) & (d.n_flags == 1)]
        q = q[~q.mild_flag.astype(bool)].dropna(subset=SCORES)
        y = q.label.to_numpy(float)
        u, ix = np.unique(q.pos, return_inverse=True)
        S = {c: q[c].to_numpy(float) for c in SCORES}
        point = {c: auroc(y, S[c], np.ones((1, len(y))))[0] for c in SCORES}
        diffs = {c: [] for c in SCORES[1:]}
        for run in range(RUNS):
            rng = np.random.default_rng(SEED + run)
            z = {c: [] for c in SCORES}
            for _ in range(DRAWS // CHUNK):
                W = rng.multinomial(len(u), np.ones(len(u)) / len(u), size=CHUNK)[:, ix].astype(float)
                for c in SCORES:
                    z[c].append(auroc(y, S[c], W))
            z = {c: np.concatenate(v) for c, v in z.items()}
            for c in SCORES[1:]:
                diffs[c].append(z["AlphaMissense"] - z[c])
        for c in SCORES[1:]:
            base = dict(gene=gene, n=len(q), residues=len(u), comparator=c, delta_AUC=point["AlphaMissense"] - point[c])
            for run, x in enumerate(diffs[c]):
                lo, hi = np.nanquantile(x, [.025, .975])
                rows.append(dict(base, run=f"seed {SEED + run}", draws=DRAWS, lcl=lo, ucl=hi, share_at_or_below_zero=np.nanmean(x <= 0)))
            x = np.concatenate(diffs[c]); lo, hi = np.nanquantile(x, [.025, .975])
            rows.append(dict(base, run="pooled", draws=DRAWS * RUNS, lcl=lo, ucl=hi, share_at_or_below_zero=np.nanmean(x <= 0)))
        if gene == "F8":  # chance variation of the limits at the original 2,500 draws
            lim = []
            for run in range(200):
                rng = np.random.default_rng(1000 + run)
                W = rng.multinomial(len(u), np.ones(len(u)) / len(u), size=2_500)[:, ix].astype(float)
                lim.append(np.nanquantile(auroc(y, S["AlphaMissense"], W) - auroc(y, S["REVEL"], W), [.025, .975]))
            lim = np.array(lim)
            check = dict(gene=gene, comparator="REVEL", draws=2_500, runs=len(lim), seeds="1000 to 1199",
                         lcl_mean=lim[:, 0].mean(), lcl_sd=lim[:, 0].std(ddof=1), lcl_min=lim[:, 0].min(), lcl_max=lim[:, 0].max(),
                         share_of_runs_with_lcl_above_zero=(lim[:, 0] > 0).mean(),
                         ucl_mean=lim[:, 1].mean(), ucl_sd=lim[:, 1].std(ddof=1))
            pd.DataFrame([check]).to_csv(OUT.with_name("paired_difference_draw_count_check.csv"), index=False)
    pd.DataFrame(rows).to_csv(OUT, index=False)
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1])
