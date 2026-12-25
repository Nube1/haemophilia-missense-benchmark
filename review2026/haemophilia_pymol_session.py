"""Build the haemophilia PyMOL session and scene images (open-source PyMOL 3.x or a fork).

Usage:
  python haemophilia_pymol_session.py TRACE.csv.gz REVIEW2026_DIR P00451.cif P00740.cif OUTDIR

TRACE            private_audit/statistical_row_trace.csv.gz (PRIVATE: do not redistribute)
REVIEW2026_DIR   the review2026 folder of the revision overlay
P00451/P00740    AlphaFold DB v6 models AF-P00451-F1 and AF-P00740-F1 (mmCIF)

Needs: pip install pymol-open-source pandas
These are predicted reference (wild-type) models. No mutant structure is modelled.
"""
import sys
from pathlib import Path
import pandas as pd
from pymol import cmd

trace, review, cif8, cif9, out = map(Path, sys.argv[1:6])
out.mkdir(parents=True, exist_ok=True)
AA = dict(zip("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),
              "ARNDCQEGHILKMFPSTWYV"))
# Shown: no signal/propeptide, no FVIII B domain (760-1667), pLDDT (B-factor column) above 50
VIS = {"F8": "(F8 and resi 20-759+1668-2351 and b>50)", "F9": "(F9 and resi 47-461 and b>50)"}

d = pd.read_csv(trace, low_memory=False)
p = d[d.primary_CDC_status == "included_collapsed_substitution"].drop_duplicates(["gene", "mutation"]).copy()
p["pos"] = p.mutation.str.extract(r"(\d+)").astype(int)
cat = p.groupby(["gene", "pos"]).label.agg(
    lambda s: "both" if s.nunique() == 2 else ("severe" if s.iloc[0] == 1 else "moderate")).reset_index()
a8 = pd.read_csv(review / "results/fviii_selected_assay.csv")
a9 = pd.read_csv(review / "results/fix_selected_assay.csv")

cmd.reinitialize()
cmd.load(str(cif8), "F8")
cmd.load(str(cif9), "F9")

# Stop if any variant does not match the model's residue or the audited pLDDT
for g, muts, pos, conf in (("F8", *[p[p.gene == "F8"][c] for c in ("mutation", "pos", "pLDDT")]),
                           ("F9", *[p[p.gene == "F9"][c] for c in ("mutation", "pos", "pLDDT")]),
                           ("F8", a8.protein_variant, a8.position, a8.plddt),
                           ("F9", a9.protein_variant, a9.pos, a9.plddt)):
    ref = {}
    cmd.iterate(f"{g} and name CA", "ref[int(resi)]=(AA[resn],b)", space={"ref": ref, "AA": AA, "int": int})
    for m, r, c in zip(muts, pos, conf):
        assert ref[r][0] == m[0] and abs(ref[r][1] - c) < 0.01, (g, m, ref[r], c)
print("reference residues and pLDDT agree;", p.groupby("gene").size().to_dict(), "substitutions")

COL = {"c_severe": (179, 64, 26), "c_moderate": (31, 111, 168), "c_both": (58, 58, 58),
       "c_lost": (74, 20, 134), "c_low": (128, 125, 186), "c_higher": (217, 164, 0)}
for n, rgb in COL.items():
    cmd.set_color(n, [x / 255 for x in rgb])
for k, v in dict(orthoscopic=1, ray_shadows=0, ambient=0.5, specular=0.15, antialias=2, fog=0,
                 depth_cue=0, cartoon_fancy_helices=1, cartoon_loop_radius=0.35,
                 ray_opaque_background=1).items():
    cmd.set(k, v)
cmd.bg_color("white")


def ca(g, positions):
    return f"{VIS[g]} and name CA and resi " + "+".join(map(str, positions))


def base(g, scale, colour="grey85"):
    cmd.hide("everything")
    cmd.show("cartoon", VIS[g])
    cmd.color(colour, g)
    cmd.set("sphere_scale", scale)


def scene(name, w, h):
    cmd.deselect()
    cmd.scene(name, "store")
    cmd.png(str(out / f"{name}.png"), w, h, ray=1)


for g in VIS:
    for c in ("severe", "moderate", "both"):
        cmd.select(f"{g}_{c}", ca(g, cat[(cat.gene == g) & (cat.label == c)].pos))
        print(g, c, "drawn", cmd.count_atoms(f"{g}_{c}"), "of", ((cat.gene == g) & (cat.label == c)).sum())
    cmd.orient(VIS[g])
    cmd.zoom(VIS[g], 2)
    for c in ("severe", "moderate", "both"):
        base(g, 1.0)
        cmd.show("spheres", f"{g}_{c}")
        cmd.color(f"c_{c}", f"{g}_{c}")
        scene(f"{g}_{c}_only" if c != "both" else f"{g}_both", 1700, 1200)

# Assay positions: a position takes the group of its lowest measured activity
low = a8.assign(v=a8.activity_pct_WT.fillna(-1)).groupby("position").v.min()
groups = {"F8": {"c_lost": low[low < 0].index, "c_low": low[(low >= 0) & (low <= 10)].index,
                 "c_higher": low[low > 10].index},
          "F9": {c: a9[a9.damage_rank == k].pos for c, k in (("c_lost", 2), ("c_low", 1), ("c_higher", 0))}}
for g, focus in (("F8", "F8 and resi 2000-2038"), ("F9", VIS["F9"])):
    base(g, 0.55 if g == "F8" else 1.1)
    if g == "F8":
        cmd.hide("cartoon", "F8 and not resi 1709-2038")
        cmd.color("grey60", focus)
    cmd.orient(focus)
    cmd.zoom(focus, 4 if g == "F8" else 2)
    for c, r in groups[g].items():
        name = f"{g}_assay_{c[2:]}"
        cmd.select(name, ca(g, r))
        cmd.show("spheres", name)
        cmd.color(c, name)
    scene(f"{g}_assay", 1500, 1200)

cmd.scene("F8_severe_only", "recall")
cmd.save(str(out / "haemophilia_variants.pse"))
print("scenes:", cmd.get_scene_list())
