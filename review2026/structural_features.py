"""Structural feature benchmark (revision v1.2, supplement S7).

Asks whether features computed from the AlphaFold reference models add
severe-versus-moderate discrimination beyond the four published scores already
benchmarked in Table 1. Reproduces structural_feature_benchmark.csv,
model_cross_validation.csv, variant_annotation_private.csv and
figures/Figure_5_Structure_vs_scores.png.

Usage:
  python review2026/structural_features.py TRACE.csv.gz P00451.cif P00740.cif \
      P00451.txt P00740.txt [OUTDIR]

TRACE            private_audit/statistical_row_trace.csv.gz, from audit_rows.py.
                 PRIVATE: carries historical severity labels per variant.
P00451/P00740    AlphaFold DB v6 models AF-P00451-F1 and AF-P00740-F1, mmCIF,
                 from https://alphafold.ebi.ac.uk/files/AF-<acc>-F1-model_v6.cif
*.txt            UniProtKB flat files, from https://rest.uniprot.org/uniprotkb/<acc>.txt
OUTDIR           defaults to this script's folder.

Needs: pandas, numpy, scipy, scikit-learn, matplotlib, pymol-open-source.

The models are predicted wild-type structures. No mutant structure is modelled
and no severity class is predicted for any variant: the per-variant column is an
out-of-fold benchmark score, not a prediction.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GridSearchCV, GroupKFold, LeaveOneGroupOut
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from pymol import cmd

TRACE, CIF8, CIF9, TXT8, TXT9 = (Path(a) for a in sys.argv[1:6])
OUT = Path(sys.argv[6]) if len(sys.argv) > 6 else Path(__file__).parent
(OUT / "results").mkdir(parents=True, exist_ok=True)
(OUT / "figures").mkdir(parents=True, exist_ok=True)

SEED = 20261222
N_BOOT, N_WITHIN, N_REPEAT = 2500, 6000, 10
ACC = {"F8": "P00451", "F9": "P00740"}
AA = dict(zip("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),
              "ARNDCQEGHILKMFPSTWYV"))
# Tien et al. 2013 theoretical maxima; Zamyatnin 1972 volumes; Kyte-Doolittle 1982 hydropathy
MAXASA = dict(zip("ARNDCQEGHILKMFPSTWYV",
                  [129, 274, 195, 193, 167, 225, 223, 104, 224, 197, 201, 236, 224, 240, 159, 155, 172, 285, 263, 174]))
VOL = dict(zip("ARNDCQEGHILKMFPSTWYV",
               [88.6, 173.4, 114.1, 111.1, 108.5, 143.8, 138.4, 60.1, 153.2, 166.7, 166.7, 168.6, 162.9, 189.9,
                112.7, 89.0, 116.1, 227.8, 193.6, 140.0]))
KD = dict(zip("ARNDCQEGHILKMFPSTWYV",
              [1.8, -4.5, -3.5, -3.5, 2.5, -3.5, -3.5, -0.4, -3.2, 4.5, 3.8, -3.9, 1.9, 2.8, -1.6, -0.8, -0.7,
               -0.9, -1.3, 4.2]))
CHG = {"D": -1, "E": -1, "K": 1, "R": 1, "H": 0.5}
# Direction fixed before any AUROC is computed: +1 means higher = predicted more severe.
SIGN = {"AM": 1, "REVEL": 1, "BLOSUM_damage": 1, "plddt": 1, "rsa": -1, "packing": 1, "dist_site": -1,
        "in_disulfide": 1, "ss_structured": 1, "abs_d_vol": 1, "abs_d_hydro": 1, "abs_d_charge": 1,
        "pro_introduced": 1, "gly_lost": 1, "cys_change": 1, "buried_charge": 1, "buried_vol_inc": 1}
PUB = ["AM", "REVEL", "BLOSUM_damage", "plddt"]
STRUCT = [f for f in SIGN if f not in PUB]
# UniProt feature types used. VARIANT, MUTAGEN and CONFLICT are excluded on purpose:
# those encode disease knowledge and would leak the label into the features.
SITE_TYPES = ("ACT_SITE", "BINDING", "SITE", "MOD_RES", "CARBOHYD")


def uniprot_features(path):
    """Parse a UniProtKB flat file into a list of {type, beg, end, note}."""
    feats, cur = [], None
    for ln in Path(path).read_text(encoding="utf-8").splitlines():
        m = re.match(r"FT\s+([A-Z_]+)\s+<?(\d+)(?:\.\.>?(\d+))?\s*$", ln)
        if m:
            cur = {"type": m[1], "beg": int(m[2]), "end": int(m[3] or m[2]), "note": ""}
            feats.append(cur)
        elif ln.startswith("FT ") and cur is not None and '/note="' in ln:
            cur["note"] = ln.split('/note="', 1)[1].rstrip('"')
    return feats


def residue_features(gene, cif, txt):
    cmd.load(str(cif), gene)
    cmd.set("dot_solvent", 1)
    cmd.set("dot_density", 3)
    # 'd' not 's': inside cmd.iterate, 's' is PyMOL's per-atom settings object.
    plddt = {}
    cmd.iterate(f"{gene} and name CA", "d[int(resi)]=(AA[resn],b)",
                space={"d": plddt, "AA": AA, "int": int})
    cmd.get_area(gene, load_b=1)          # overwrites b with per-atom SASA
    area = {}
    cmd.iterate(gene, "d[int(resi)]=d.get(int(resi),0.0)+b", space={"d": area, "int": int})
    cmd.dss(gene)
    sstr = {}
    cmd.iterate(f"{gene} and name CA", "d[int(resi)]=ss", space={"d": sstr, "int": int})
    xyz = {}
    cmd.iterate_state(1, f"{gene} and (name CB or (resn GLY and name CA))",
                      "d[int(resi)]=(x,y,z)", space={"d": xyz, "int": int})

    order = sorted(xyz)
    idx = {r: i for i, r in enumerate(order)}
    P = np.array([xyz[r] for r in order])
    D = np.linalg.norm(P[:, None] - P[None], axis=2)
    packing = (D < 10).sum(1) - 1

    ft = uniprot_features(txt)
    site = sorted({r for f in ft if f["type"] in SITE_TYPES
                   for r in range(f["beg"], f["end"] + 1)} & set(idx))
    dsite = D[:, [idx[r] for r in site]].min(1)
    disulf = {r for f in ft if f["type"] == "DISULFID" for r in (f["beg"], f["end"])}

    dom = {}
    for want in (("SIGNAL", "PROPEP"),):
        for f in ft:
            if f["type"] in want:
                dom.update({r: "signal/propeptide" for r in range(f["beg"], f["end"] + 1)})
    for f in ft:
        if f["type"] == "REGION" and f["note"] == "B":
            dom.update({r: "B domain" for r in range(f["beg"], f["end"] + 1)})
    for f in ft:
        if f["type"] == "DOMAIN" and not f["note"].startswith("Plastocyanin"):
            dom.update({r: f["note"] for r in range(f["beg"], f["end"] + 1)})
    for f in ft:
        if f["type"] == "PROPEP" and "Activation" in f["note"]:
            dom.update({r: "activation peptide" for r in range(f["beg"], f["end"] + 1)})

    return pd.DataFrame([
        dict(gene=gene, pos=r, ref_aa=aa, plddt=pl, sasa=round(area.get(r, np.nan), 2),
             rsa=round(min(area.get(r, np.nan) / MAXASA[aa], 1.5), 4),
             packing=int(packing[idx[r]]), ss=(sstr.get(r, "") or "L"),
             dist_site=round(float(dsite[idx[r]]), 2), in_disulfide=int(r in disulf),
             domain=dom.get(r, "other/linker"))
        for r, (aa, pl) in plddt.items()])


def auc(y, s):
    """Tie-aware AUROC: P(score of a severe > score of a moderate), half credit for ties."""
    y = np.asarray(y)
    n1 = y.sum()
    n0 = len(y) - n1
    if n1 == 0 or n0 == 0:
        return np.nan
    return (rankdata(s)[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def within_position(sub, y, feat, sign, residues=None):
    """Mean over mixed-label residues of the tie-aware probability over all opposite-label pairs."""
    pos = sub.pos.values
    v = sub[feat].values.astype(float) * sign
    out = []
    for r in (residues if residues is not None else np.unique(pos)):
        m = pos == r
        ys, vs = y[m], v[m]
        if ys.min() == ys.max():
            continue
        a, b = vs[ys == 1][:, None], vs[ys == 0][None, :]
        out.append(float(((a > b) + 0.5 * (a == b)).mean()))
    return (np.mean(out) if out else np.nan), len(out)


# ---------------------------------------------------------------- features
cmd.reinitialize()
R = pd.concat([residue_features("F8", CIF8, TXT8), residue_features("F9", CIF9, TXT9)], ignore_index=True)

d = pd.read_csv(TRACE, low_memory=False)
p = (d[d.primary_CDC_status == "included_collapsed_substitution"]
     .drop_duplicates(["gene", "mutation"]).copy())
p["pos"] = p.mutation.str.extract(r"(\d+)").astype(int)
p["ref_aa"] = p.mutation.str[0]
X = p.drop(columns=["REVEL", "BLOSUM_damage"]).merge(R, on=["gene", "pos", "ref_aa"],
                                                     how="left", validate="many_to_one")
X["ref_aa"], X["alt_aa"] = X.mutation.str[0], X.mutation.str[-1]
# Stop if the model disagrees with the audited reference residue or confidence.
assert X.rsa.notna().all() and (abs(X.pLDDT - X.plddt) < 0.01).all(), "reference residue or pLDDT mismatch"
X = X.rename(columns={"AlphaMissense": "AM", "substitution_REVEL": "REVEL",
                      "substitution_BLOSUM": "BLOSUM_damage"})

X["d_vol"] = X.alt_aa.map(VOL) - X.ref_aa.map(VOL)
X["abs_d_vol"] = X.d_vol.abs()
X["abs_d_hydro"] = (X.alt_aa.map(KD) - X.ref_aa.map(KD)).abs()
X["abs_d_charge"] = (X.alt_aa.map(CHG).fillna(0) - X.ref_aa.map(CHG).fillna(0)).abs()
X["pro_introduced"] = (X.alt_aa == "P").astype(int)
X["gly_lost"] = (X.ref_aa == "G").astype(int)
X["cys_change"] = ((X.ref_aa == "C") | (X.alt_aa == "C")).astype(int)
X["buried_charge"] = X.abs_d_charge * (1 - X.rsa.clip(0, 1))
X["buried_vol_inc"] = X.d_vol.clip(lower=0) * (1 - X.rsa.clip(0, 1))
X["ss_structured"] = (X.ss != "L").astype(int)
print("cohort", X.groupby(["gene", "label"]).size().to_dict())

# ---------------------------------------------------------------- bootstrap design
rng = np.random.default_rng(SEED)
BOOT = {}
for g in ("F8", "F9"):
    sub = X[X.gene == g]
    y = sub.label.values.astype(int)
    groups = {r: np.where(sub.pos.values == r)[0] for r in np.unique(sub.pos.values)}
    keys = np.array(list(groups))
    draws = [np.concatenate([groups[k] for k in rng.choice(keys, len(keys), replace=True)])
             for _ in range(N_BOOT)]
    BOOT[g] = (sub, y, draws)

# ---------------------------------------------------------------- single features
rows = []
for g in ("F8", "F9"):
    sub, y, draws = BOOT[g]
    V = {f: sub[f].values.astype(float) * SIGN[f] for f in SIGN}
    point = {f: auc(y, V[f]) for f in SIGN}
    boot = {f: np.array([auc(y[ix], V[f][ix]) for ix in draws]) for f in SIGN}
    for f in SIGN:
        diff = boot["AM"] - boot[f]
        rows.append(dict(gene=g, feature=f, family="published" if f in PUB else "structural",
                         direction=("higher" if SIGN[f] > 0 else "lower") + " = more severe",
                         n_severe=int(y.sum()), n_moderate=int(len(y) - y.sum()),
                         residues=sub.pos.nunique(), analysis="all substitutions",
                         AUROC=round(point[f], 3),
                         lo=round(np.nanpercentile(boot[f], 2.5), 3),
                         hi=round(np.nanpercentile(boot[f], 97.5), 3),
                         AM_minus=np.nan if f == "AM" else round(point["AM"] - point[f], 3),
                         d_lo=np.nan if f == "AM" else round(np.nanpercentile(diff, 2.5), 3),
                         d_hi=np.nan if f == "AM" else round(np.nanpercentile(diff, 97.5), 3)))

# ---------------------------------------------------------------- within position
WITHIN_FEATS = ["AM", "REVEL", "BLOSUM_damage", "plddt", "rsa", "abs_d_vol", "abs_d_hydro",
                "abs_d_charge", "pro_introduced", "gly_lost", "cys_change", "buried_charge",
                "buried_vol_inc"]
rngw = np.random.default_rng(SEED)
for g in ("F8", "F9"):
    sub, y, _ = BOOT[g]
    pos = sub.pos.values
    mixed = np.array([r for r in np.unique(pos) if y[pos == r].min() != y[pos == r].max()])
    pairs = sum((y[pos == r] == 1).sum() * (y[pos == r] == 0).sum() for r in mixed)
    wdraws = [rngw.choice(mixed, len(mixed), replace=True) for _ in range(N_WITHIN)]
    for f in WITHIN_FEATS:
        pv, _ = within_position(sub, y, f, SIGN[f])
        bb = np.array([within_position(sub, y, f, SIGN[f], w)[0] for w in wdraws])
        rows.append(dict(gene=g, feature=f, family="published" if f in PUB else "structural",
                         direction="", residues=len(mixed), pairs=int(pairs),
                         analysis="within position", AUROC=round(pv, 3),
                         lo=round(np.nanpercentile(bb, 2.5), 3),
                         hi=round(np.nanpercentile(bb, 97.5), 3)))
bench = pd.DataFrame(rows)
bench.to_csv(OUT / "results/structural_feature_benchmark.csv", index=False)

# ---------------------------------------------------------------- combined models
SETS = {"published 4 scores": PUB, "structural only": STRUCT, "combined": PUB + STRUCT}
GRID = {"logisticregression__C": [.01, .03, .1, .3, 1, 3, 10]}
cvrows, OOFREP = [], {}
for g in ("F8", "F9"):
    sub, y, draws = BOOT[g]
    grp = sub.pos.values
    for name, cols in SETS.items():
        Z = sub[cols].values.astype(float)
        reps = []
        for rep in range(N_REPEAT):
            r2 = np.random.default_rng(1000 + rep)
            uq = np.unique(grp)
            perm = dict(zip(uq, r2.permutation(len(uq))))
            gshuf = np.array([perm[v] for v in grp])
            oof = np.full(len(y), np.nan)
            for tr, te in GroupKFold(n_splits=10).split(Z, y, gshuf):
                gs = GridSearchCV(make_pipeline(StandardScaler(), LogisticRegression(max_iter=5000)),
                                  GRID, scoring="roc_auc",
                                  cv=GroupKFold(n_splits=5).split(Z[tr], y[tr], gshuf[tr]))
                gs.fit(Z[tr], y[tr])
                oof[te] = gs.predict_proba(Z[te])[:, 1]
            reps.append(oof)
        reps = np.array(reps)
        O = reps.mean(0)
        if name == "combined":
            OOFREP[g] = reps
        apparent = make_pipeline(StandardScaler(), LogisticRegression(max_iter=5000, C=1)).fit(Z, y)
        bsd = np.array([auc(y[ix], O[ix]) for ix in draws])
        per_rep = [auc(y, o) for o in reps]
        cvrows.append(dict(gene=g, feature_set=name, n_features=len(cols),
                           CV_AUROC=round(auc(y, O), 3),
                           lo=round(np.nanpercentile(bsd, 2.5), 3),
                           hi=round(np.nanpercentile(bsd, 97.5), 3),
                           repeat_spread=f"{min(per_rep):.3f}-{max(per_rep):.3f}",
                           in_sample=round(auc(y, apparent.predict_proba(Z)[:, 1]), 3),
                           analysis="nested residue-grouped CV"))

# ---------------------------------------------------------------- verification
for g in ("F8", "F9"):
    sub, y, _ = BOOT[g]
    grp = sub.pos.values
    Z = sub[PUB + STRUCT].values.astype(float)
    loo = np.full(len(y), np.nan)
    for tr, te in LeaveOneGroupOut().split(Z, y, grp):
        loo[te] = make_pipeline(StandardScaler(), LogisticRegression(max_iter=5000, C=1)) \
            .fit(Z[tr], y[tr]).predict_proba(Z[te])[:, 1]
    perm = []
    for s_ in range(5):
        yp = np.random.default_rng(s_).permutation(y)
        o = np.full(len(y), np.nan)
        for tr, te in GroupKFold(n_splits=10).split(Z, yp, grp):
            o[te] = make_pipeline(StandardScaler(), LogisticRegression(max_iter=5000, C=1)) \
                .fit(Z[tr], yp[tr]).predict_proba(Z[te])[:, 1]
        perm.append(auc(yp, o))
    for r in cvrows:
        if r["gene"] == g:
            r["leave_one_residue_out"] = round(auc(y, loo), 3)
            r["permuted_label_CV"] = f"{np.mean(perm):.3f} (range {min(perm):.3f}-{max(perm):.3f})"
cv = pd.DataFrame(cvrows)
cv.to_csv(OUT / "results/model_cross_validation.csv", index=False)

# ---------------------------------------------------------------- per-variant annotation (PRIVATE)
A = X[["gene", "mutation", "cdna", "pos", "ref_aa", "alt_aa", "domain", "ss", "sasa", "rsa", "packing",
       "dist_site", "in_disulfide", "plddt", "AM", "REVEL", "BLOSUM_damage", "d_vol", "abs_d_vol",
       "abs_d_hydro", "abs_d_charge", "pro_introduced", "gly_lost", "cys_change", "buried_charge",
       "buried_vol_inc"]].copy()
A["historical_category"] = np.where(X.label == 1, "severe", "moderate")
for col, fn in (("combined_cv_score", lambda r: r.mean(0)),
                ("combined_cv_score_lo", lambda r: np.percentile(r, 2.5, axis=0)),
                ("combined_cv_score_hi", lambda r: np.percentile(r, 97.5, axis=0))):
    A[col] = pd.concat([pd.Series(fn(OOFREP[g]), index=A.index[(A.gene == g).values])
                        for g in ("F8", "F9")]).round(4)
A["model_region_reliable"] = ((A.plddt > 50) & (~A.domain.isin(["B domain", "signal/propeptide"]))).astype(int)
A.to_csv(OUT / "results/variant_annotation_private.csv", index=False)

# ---------------------------------------------------------------- figure
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.dpi": 300, "savefig.bbox": "tight",
                     "pdf.fonttype": 42, "ps.fonttype": 42})
NICE = {"AM": "AlphaMissense", "REVEL": "REVEL", "BLOSUM_damage": "\u2212BLOSUM62", "plddt": "pLDDT",
        "rsa": "Burial (low RSA)", "packing": "Packing density", "in_disulfide": "In disulfide",
        "cys_change": "Cysteine gain/loss", "abs_d_vol": "|\u0394 volume|",
        "abs_d_charge": "|\u0394 charge|", "buried_charge": "Buried \u0394 charge",
        "buried_vol_inc": "Buried volume increase", "pro_introduced": "Proline introduced"}
L1 = ["AM", "REVEL", "BLOSUM_damage", "plddt", "rsa", "packing", "in_disulfide", "cys_change",
      "abs_d_vol", "buried_charge"]
L2 = ["AM", "REVEL", "BLOSUM_damage", "plddt", "rsa", "abs_d_vol", "abs_d_charge", "buried_vol_inc",
      "pro_introduced", "cys_change"]
CP = {"published": "#6B6B6B", "structural": "#1F6FA8", "model": "#B3401A"}
MK = {"published": "o", "structural": "s", "model": "D"}
fig, ax = plt.subplots(2, 2, figsize=(7.0, 7.4),
                       gridspec_kw=dict(wspace=.62, hspace=.30, left=.235, right=.985, top=.925, bottom=.075))
for i, g in enumerate(("F8", "F9")):
    sb = bench[(bench.gene == g) & (bench.analysis == "all substitutions")].set_index("feature")
    wp = bench[(bench.gene == g) & (bench.analysis == "within position")].set_index("feature")
    cc = lambda s, f: cv[(cv.gene == g) & (cv.feature_set == s)][f].iloc[0]
    items = [(NICE[f], sb.AUROC[f], sb.lo[f], sb.hi[f], "published" if f in PUB else "structural") for f in L1]
    items += [("Model: published 4", cc("published 4 scores", "CV_AUROC"), cc("published 4 scores", "lo"),
               cc("published 4 scores", "hi"), "model"),
              ("Model: combined 17", cc("combined", "CV_AUROC"), cc("combined", "lo"),
               cc("combined", "hi"), "model")]
    items2 = [(NICE[f], wp.AUROC[f], wp.lo[f], wp.hi[f], "published" if f in PUB else "structural") for f in L2]
    ns = int(BOOT[g][1].sum())
    nm = len(BOOT[g][1]) - ns
    panels = ((items, f"All substitutions: {ns} severe, {nm} moderate"),
              (items2, f"Within position: {int(wp.residues.iloc[0])} mixed residues, {int(wp.pairs.iloc[0])} pairs"))
    for j, (it, ttl) in enumerate(panels):
        a = ax[i, j]
        a.axvline(.5, ls=":", lw=.8, color="#999", zorder=0)
        for k, (_, v, lo, hi, fam) in enumerate(it):
            yk = len(it) - 1 - k
            a.plot([lo, hi], [yk, yk], lw=1.1, color=CP[fam], solid_capstyle="butt", zorder=2)
            a.plot([v], [yk], MK[fam], ms=4.2, color=CP[fam], mec="white", mew=.5, zorder=3)
        a.set_yticks(range(len(it)))
        a.set_yticklabels([n for n, *_ in it][::-1])
        a.set_ylim(-.7, len(it) - .3)
        a.set_xlim(.33, .78)
        a.set_xticks([.4, .5, .6, .7])
        a.set_title(ttl, fontsize=8, loc="left")
        for t, c in zip(a.get_yticklabels(), [CP[f] for *_, f in it][::-1]):
            t.set_color(c)
        for sp in ("left", "bottom"):
            a.spines[sp].set_visible(False)
        a.tick_params(length=0)
        if i == 1:
            a.set_xlabel("AUROC, severe versus moderate")
    ax[i, 0].annotate({"F8": "Factor VIII", "F9": "Factor IX"}[g], xy=(-.57, .5),
                      xycoords="axes fraction", rotation=90, va="center", ha="center", fontsize=9.5)
fig.legend(handles=[Line2D([], [], marker=MK[k], ls="", ms=4.2, color=CP[k], label=l) for k, l in
                    (("published", "Published score"), ("structural", "Structural or substitution feature"),
                     ("model", "Cross-validated model"))],
           loc="outside lower center", ncols=3, frameon=False, fontsize=7.5, bbox_to_anchor=(.5, -.012))
fig.savefig(OUT / "figures/Figure_5_Structure_vs_scores.png", dpi=300)
plt.close(fig)

print(cv.to_string(index=False))
print("wrote results/structural_feature_benchmark.csv, results/model_cross_validation.csv,")
print("      results/variant_annotation_private.csv (PRIVATE), figures/Figure_5_Structure_vs_scores.png")
