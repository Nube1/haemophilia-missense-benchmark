"""Does burial computed from the AlphaFold reference models agree with crystal structures? (v1.4)

The structural benchmark (structural_features.py, supplement S7) takes burial and packing density
from the whole AlphaFold reference model, including regions the model predicts with low
confidence. This script checks those two features against the same quantities computed from
crystal structures, by band of model confidence (pLDDT). It uses no variant and no severity
label, so every input is public.

Usage:
  python review2026/model_vs_crystal.py F8MODEL F9MODEL 2R7E 3CDZ 1RFN 3LC3 [OUTDIR]

F8MODEL, F9MODEL   AlphaFold DB v6 models AF-P00451-F1 and AF-P00740-F1 (.cif or .pdb), the files
                   structural_features.py reads
2R7E, 3CDZ         crystal structures of B-domain-deleted factor VIII (3.70 and 3.98 A)
1RFN, 3LC3         crystal structures of factor IXa (2.80 and 1.90 A)
                   from https://files.rcsb.org/download/<ID>.pdb (or .cif)
OUTDIR             defaults to this script's folder

Writes results/model_vs_crystal_burial.csv, results/model_burial_by_confidence.csv and
figures/Figure_S3_Model_vs_crystal.png.

Method. Relative solvent accessibility (RSA) is the Shrake-Rupley area of a residue divided by
the same residue maxima as in structural_features.py; packing density is the number of other
residues with a C-beta (C-alpha for glycine) within 10 A. Both are computed here with Biopython on
the model and on the crystal, so the two sides of each comparison use one implementation.
structural_features.py uses PyMOL for the area; the two implementations of the same algorithm
can differ slightly in atomic radii. Crystal residues are placed on the reference sequence by
unique seven-residue windows that do not span an unobserved gap; chains A and B of each entry are
used and ligands, ions and water are removed. A residue is called buried when RSA is below 0.25.
Two crystal structures of the same protein are compared with each other to show the agreement
that experimental error and crystal form allow. Intervals are central 95% ranges from 2,000
resamples of circular 30-residue blocks along the sequence (seed 20261222).

The crystals contain no B domain, activation peptide or signal peptide, so the comparison cannot
test the model there. The second table describes what the model gives in those regions.

Needs: numpy, pandas, scipy, biopython, matplotlib.
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from Bio.PDB import MMCIFParser, PDBParser, ShrakeRupley
from Bio.SeqUtils import seq1

warnings.filterwarnings("ignore")

SEED, N_BOOT, BLOCK = 20261222, 2000, 30
BURIED = 0.25
BANDS = [("below 50", 0, 50), ("50 to 70", 50, 70), ("70 to 90", 70, 90), ("90 and above", 90, 101)]
# Tien et al. 2013 theoretical maxima, as in structural_features.py
MAXASA = dict(zip("ARNDCQEGHILKMFPSTWYV",
                  [129, 274, 195, 193, 167, 225, 223, 104, 224, 197, 201, 236, 224, 240, 159, 155, 172, 285, 263, 174]))


def read(path, chains):
    parser = MMCIFParser(QUIET=True) if path.suffix.lower() in (".cif", ".mmcif") else PDBParser(QUIET=True)
    model = parser.get_structure(path.stem, str(path))[0]
    for chain in list(model):
        if chain.id not in chains:
            model.detach_child(chain.id)
            continue
        for res in list(chain):
            if res.id[0] != " " or "CA" not in res or seq1(res.get_resname()) not in MAXASA:
                chain.detach_child(res.id)          # ligands, ions, water, incomplete or non-standard residues
    ShrakeRupley().compute(model, level="R")
    residues = [r for chain in model for r in chain]
    cb = np.array([(r["CB"] if "CB" in r else r["CA"]).coord for r in residues])
    packing = (np.linalg.norm(cb[:, None] - cb[None], axis=2) < 10).sum(1) - 1
    for r, p in zip(residues, packing):
        r.xtra["packing"] = int(p)
    return model


def reference_model(path):
    """Full-length model: position -> (rsa, packing), plus the sequence and pLDDT by position."""
    model = read(path, "A")
    res = sorted((r for r in model["A"]), key=lambda r: r.id[1])
    seq = "".join(seq1(r.get_resname()) for r in res)
    assert [r.id[1] for r in res] == list(range(1, len(seq) + 1)), "model is not numbered 1..N"
    feat = {r.id[1]: (min(r.sasa / MAXASA[a], 1.5), r.xtra["packing"]) for r, a in zip(res, seq)}
    plddt = {r.id[1]: float(r["CA"].get_bfactor()) for r in res}
    return feat, seq, plddt


def crystal(path, seq, chains="AB"):
    """Crystal residues placed on the reference sequence: position -> (rsa, packing)."""
    model = read(path, chains)
    out = {}
    for chain in model:
        res = list(chain)
        s = "".join(seq1(r.get_resname()) for r in res)
        ca = np.array([r["CA"].coord for r in res])
        joined = np.linalg.norm(np.diff(ca, axis=0), axis=1) < 4.5       # consecutive alpha carbons
        for i in range(len(s) - 6):
            w = s[i:i + 7]
            if seq.count(w) == 1 and joined[i:i + 6].all():
                j = seq.index(w)
                for k in range(7):
                    r = res[i + k]
                    out[j + k + 1] = (min(r.sasa / MAXASA[seq[j + k]], 1.5), r.xtra["packing"])
    return out


def agreement(a, b, positions):
    ra, rb = (np.array([d[i][0] for i in positions]) for d in (a, b))
    pa, pb = (np.array([d[i][1] for i in positions]) for d in (a, b))
    return (spearmanr(ra, rb)[0], spearmanr(pa, pb)[0],
            float(np.mean((ra < BURIED) == (rb < BURIED))), float(np.median(np.abs(ra - rb))))


def compare(rows, rng, gene, comparison, residue_set, a, b, length, keep=None):
    positions = [i for i in sorted(set(a) & set(b)) if keep is None or keep(i)]
    if len(positions) < 20:
        return
    rho_rsa, rho_pack, same, med = agreement(a, b, positions)
    inset = np.zeros(length + 1, bool)
    inset[positions] = True
    boot = []
    for _ in range(N_BOOT):
        starts = rng.integers(length, size=(length + BLOCK - 1) // BLOCK)
        draw = ((starts[:, None] + np.arange(BLOCK)).ravel()[:length] % length) + 1
        draw = draw[inset[draw]]
        if len(draw) >= 20:
            boot.append(agreement(a, b, draw)[:2])
    lo, hi = np.nanpercentile(np.array(boot), [2.5, 97.5], axis=0)
    rows.append(dict(gene=gene, comparison=comparison, residue_set=residue_set, residues=len(positions),
                     spearman_rsa=round(rho_rsa, 3), rsa_lo=round(lo[0], 3), rsa_hi=round(hi[0], 3),
                     same_burial_class=round(same, 3), median_abs_rsa_difference=round(med, 3),
                     spearman_packing=round(rho_pack, 3), packing_lo=round(lo[1], 3), packing_hi=round(hi[1], 3)))


def main():
    F8MODEL, F9MODEL, X2R7E, X3CDZ, X1RFN, X3LC3 = (Path(a) for a in sys.argv[1:7])
    OUT = Path(sys.argv[7]) if len(sys.argv) > 7 else Path(__file__).parent
    (OUT / "results").mkdir(parents=True, exist_ok=True)
    (OUT / "figures").mkdir(parents=True, exist_ok=True)

    rng = np.random.default_rng(SEED)
    rows, desc = [], []
    for gene, mpath, x1, x2 in (("F8", F8MODEL, X2R7E, X3CDZ), ("F9", F9MODEL, X1RFN, X3LC3)):
        m, seq, pl = reference_model(mpath)
        c1, c2 = crystal(x1, seq), crystal(x2, seq)
        n1, n2 = x1.stem.upper(), x2.stem.upper()
        L = len(seq)
        compare(rows, rng, gene, f"model vs {n1}", "all observed", m, c1, L)
        for name, lo, hi in BANDS:
            compare(rows, rng, gene, f"model vs {n1}", f"pLDDT {name}", m, c1, L, lambda i: lo <= pl[i] < hi)
        compare(rows, rng, gene, f"model vs {n1}", "pLDDT 70 and above", m, c1, L, lambda i: pl[i] >= 70)
        compare(rows, rng, gene, f"model vs {n2}", "all observed", m, c2, L)
        compare(rows, rng, gene, f"model vs {n2}", "pLDDT 70 and above", m, c2, L, lambda i: pl[i] >= 70)
        compare(rows, rng, gene, f"{n1} vs {n2}", "all observed in both", c1, c2, L)

        p = np.array([pl[i] for i in range(1, L + 1)])
        rsa = np.array([m[i][0] for i in range(1, L + 1)])
        pack = np.array([m[i][1] for i in range(1, L + 1)])
        seen = np.array([i in c1 or i in c2 for i in range(1, L + 1)])
        for name, lo, hi in BANDS + [("all residues", 0, 101)]:
            k = (p >= lo) & (p < hi)
            desc.append(dict(gene=gene, pLDDT_band=name, residues=int(k.sum()),
                             in_either_crystal=int((k & seen).sum()),
                             median_rsa=round(float(np.median(rsa[k])), 3),
                             share_buried=round(float(np.mean(rsa[k] < BURIED)), 3),
                             median_packing=float(np.median(pack[k])),
                             spearman_pLDDT_burial=round(spearmanr(p[k], -rsa[k])[0], 3) if name == "all residues" else np.nan,
                             spearman_pLDDT_packing=round(spearmanr(p[k], pack[k])[0], 3) if name == "all residues" else np.nan))
        k = p >= 70
        desc.append(dict(gene=gene, pLDDT_band="70 and above", residues=int(k.sum()),
                         in_either_crystal=int((k & seen).sum()),
                         median_rsa=round(float(np.median(rsa[k])), 3),
                         share_buried=round(float(np.mean(rsa[k] < BURIED)), 3),
                         median_packing=float(np.median(pack[k])),
                         spearman_pLDDT_burial=round(spearmanr(p[k], -rsa[k])[0], 3),
                         spearman_pLDDT_packing=round(spearmanr(p[k], pack[k])[0], 3)))

    T = pd.DataFrame(rows)
    D = pd.DataFrame(desc)
    T.to_csv(OUT / "results/model_vs_crystal_burial.csv", index=False)
    D.to_csv(OUT / "results/model_burial_by_confidence.csv", index=False)

    # ---------------------------------------------------------------- figure
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8,
                         "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.spines.top": False,
                         "axes.spines.right": False, "savefig.dpi": 300, "savefig.bbox": "tight"})
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    TICK = {"below 50": "below 50", "50 to 70": "50\u201370", "70 to 90": "70\u201390", "90 and above": "90 and above"}
    fig, ax = plt.subplots(1, 2, figsize=(7.0, 3.3), sharey=True,
                           gridspec_kw=dict(wspace=.08, left=.11, right=.99, top=.90, bottom=.27))
    for a, gene, title in zip(ax, ("F8", "F9"), ("Factor VIII", "Factor IX")):
        g = T[T.gene == gene]
        first = g.comparison.iloc[0]
        band = g[(g.comparison == first) & g.residue_set.isin([f"pLDDT {b[0]}" for b in BANDS])].set_index("residue_set")
        ref = g[g.residue_set == "all observed in both"].iloc[0]
        a.axhspan(ref.rsa_lo, ref.rsa_hi, color="#D9D9D9", zorder=0)
        a.axhline(ref.spearman_rsa, color="#555555", lw=1, ls="--", zorder=1)
        for j, (name, *_) in enumerate(BANDS):
            key = f"pLDDT {name}"
            if key not in band.index:
                a.text(j, .5, "fewer than\n20 residues\nin the crystal", ha="center", va="center", fontsize=7,
                       color="#555555")
                continue
            r = band.loc[key]
            for dx, col, lo, hi, mk, fc in ((-.12, "spearman_rsa", "rsa_lo", "rsa_hi", "o", "#1F3A5F"),
                                            (.12, "spearman_packing", "packing_lo", "packing_hi", "s", "white")):
                a.plot([j + dx, j + dx], [r[lo], r[hi]], color="#1F3A5F", lw=1.1, zorder=2)
                a.plot([j + dx], [r[col]], mk, ms=5.5, mfc=fc, mec="#1F3A5F", mew=1.1, zorder=3)
            a.text(j, -.40, f"n = {int(r.residues)}", ha="center", va="center", fontsize=7.5, color="#333333")
        a.set_xticks(range(len(BANDS)))
        a.set_xticklabels([TICK[b[0]] for b in BANDS])
        a.set_xlim(-.6, len(BANDS) - .4)
        a.set_ylim(-.48, 1.02)
        a.axhline(0, color="#999999", lw=.6, ls=":", zorder=0)
        a.set_title(f"{title}: model against {first.split(' vs ')[1]}", loc="left", fontsize=9)
        a.text(-.55, ref.rsa_lo - .03, ref.comparison.replace(' vs ', ' and '), ha="left", va="top",
               fontsize=7, color="#555555")
    ax[0].set_ylabel("Spearman correlation,\nmodel against crystal")
    fig.supxlabel("pLDDT of the residue in the reference model", fontsize=9, y=.135)
    fig.legend(handles=[Line2D([], [], marker="o", ls="", ms=5.5, mfc="#1F3A5F", mec="#1F3A5F", label="Burial (RSA)"),
                        Line2D([], [], marker="s", ls="", ms=5.5, mfc="white", mec="#1F3A5F", mew=1.1, label="Packing density"),
                        Line2D([], [], color="#555555", lw=1, ls="--", label="Two crystals compared, burial"),
                        Patch(color="#D9D9D9", label="its 95% range")],
               loc="lower center", ncols=4, frameon=False, fontsize=7.5, bbox_to_anchor=(.55, 0))
    plt.rcParams["savefig.bbox"] = "standard"
    fig.savefig(OUT / "figures/Figure_S3_Model_vs_crystal.png", dpi=300)
    plt.close(fig)

    print(T.to_string(index=False))
    print()
    print(D.to_string(index=False))
    print("wrote results/model_vs_crystal_burial.csv, results/model_burial_by_confidence.csv, "
          "figures/Figure_S3_Model_vs_crystal.png")


if __name__ == "__main__":
    main()
