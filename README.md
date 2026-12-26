# Predicted pathogenicity and clinical severity in haemophilia A and B: a benchmark of missense-effect scores

[![Check published numbers](https://github.com/Nube1/haemophilia-missense-benchmark/actions/workflows/check.yml/badge.svg)](https://github.com/Nube1/haemophilia-missense-benchmark/actions/workflows/check.yml)

Code, result tables and figures for a retrospective benchmark that asks one
question: do computational missense-effect scores rank historically severe
*F8* and *F9* substitutions above moderate ones?

**They do, but only weakly.** AlphaMissense, the best of the four scores
tested, separates severe from moderate substitutions with an AUROC of 0.594 in
*F8* (n = 855) and 0.621 in *F9* (n = 386), where 0.5 is chance. The same
scores separate curated pathogenic from benign assertions almost perfectly
(AUROC 0.97 to 1.00). Good performance on pathogenicity therefore does not
imply good performance on severity, and features taken from the AlphaFold
reference models do not improve it.

## Main result

<p align="center">
  <img src="review2026/figures/Figure_2_Endpoints.png" width="560"
       alt="Three stacked panels of AUROC values with 95% intervals for four scores in F8 and F9. Panel A, severe versus moderate, sits just above 0.5. Panel B, severe versus all other categories, sits between 0.5 and 0.75. Panel C, curated assertions, sits near 1.0 for AlphaMissense and REVEL.">
</p>

The figure above (Figure 2 of the manuscript) shows the AUROC of each score
with its 95% interval; the dotted line marks chance. Panel A is the primary
endpoint, severe against moderate. Every score lies close to the chance line in
both genes. Panel B adds the mild category to the comparison group, which
raises the values but rests on a field the two source workbooks define
differently, so it is reported as descriptive only. Panel C shows the curated
ClinGen assertions, where AlphaMissense and REVEL approach 1.0. Read together,
the three panels give the main finding: how well these tools appear to perform
depends mainly on which endpoint is measured.

Table 1 gives the values behind panels A and C.

**Table 1.** AUROC (95% interval) by endpoint, gene and score.

| Score | Severe vs moderate, *F8* (n = 855) | Severe vs moderate, *F9* (n = 386) | Curated assertions, *F8* (n = 66) | Curated assertions, *F9* (n = 45) |
|---|---|---|---|---|
| AlphaMissense | 0.594 (0.555 to 0.633) | 0.621 (0.562 to 0.679) | 0.997 (0.985 to 1.000) | 0.969 (0.882 to 1.000) |
| REVEL | 0.556 (0.518 to 0.594) | 0.586 (0.526 to 0.648) | 0.979 (0.946 to 1.000) | 0.988 (0.952 to 1.000) |
| Negative BLOSUM62 | 0.524 (0.483 to 0.564) | 0.577 (0.523 to 0.629) | 0.674 (0.512 to 0.825) | 0.647 (0.449 to 0.851) |
| AlphaFold pLDDT | 0.554 (0.513 to 0.596) | 0.547 (0.487 to 0.606) | 0.895 (0.784 to 0.985) | 0.633 (0.280 to 0.900) |

Intervals are percentile intervals from 2,500 bootstrap draws that resample
residues, so substitutions at the same position stay together. The curated
samples are small and are not independent of the scores, because computational
evidence is one of the criteria used to make those assertions.

On the primary endpoint AlphaMissense is numerically higher than REVEL, by
0.038 in *F8* (−0.002 to 0.078) and 0.034 in *F9* (−0.020 to 0.089). Both
intervals include zero. These two intervals come from 200,000 pooled draws. With
2,500 draws the *F8* lower limit was 0.001; ten independent runs of 20,000 draws
put it between −0.002 and −0.001, so the positive limit was Monte Carlo error
(`review2026/results/paired_difference_stability.csv`).

Two further checks agree with this result:

- **Within one position.** Where a single residue carries both a severe and a
  moderate substitution (110 positions in *F8*, 61 in *F9*), AlphaMissense
  ranks the pair correctly with probability 0.546 (0.470 to 0.625) in *F8* and
  0.622 (0.514 to 0.726) in *F9*.
- **Measured activity.** In small published sets of recombinant variants, the
  rank correlation between AlphaMissense and loss of activity is 0.41 (−0.18 to
  0.81) for 16 factor VIII variants and 0.86 (0.56 to 0.96) for 9 factor IX
  variants. The intervals are wide, and the variant sets are small and
  selected.

## Does protein structure help?

<p align="center">
  <img src="review2026/figures/Figure_5_Structure_vs_scores.png" width="640"
       alt="Four panels of AUROC values with 95% intervals for published scores, structural features and cross-validated models, for factor VIII and factor IX, across all substitutions and within position. All values lie between about 0.45 and 0.65.">
</p>

The second figure (Figure 5 of the manuscript) places thirteen structural and
physicochemical features beside the four published scores. Grey points are the
published scores, blue squares are single features such as burial and packing
density, and red diamonds are models that combine them. Burial alone reaches
0.608 in *F8*, about the same as AlphaMissense. Combining all seventeen
features gives a cross-validated AUROC of 0.600 (0.563 to 0.638) in *F8* and
0.544 (0.483 to 0.608) in *F9*, against 0.594 and 0.621 for AlphaMissense
alone. Structure taken from the reference models does not
consistently improve discrimination.

## Can burial from the reference model be trusted?

<p align="center">
  <img src="review2026/figures/Figure_S3_Model_vs_crystal.png" width="640"
       alt="Two panels, factor VIII and factor IX. Spearman correlation between burial or packing density computed from the AlphaFold model and from a crystal structure, in four bands of pLDDT, with 95% ranges. In factor VIII the correlation is near zero below pLDDT 50 and reaches the level at which two crystal structures agree with each other at pLDDT 90 and above. In factor IX it is above 0.9 in every band that has enough residues.">
</p>

Burial and packing density in the structural benchmark come from the whole
AlphaFold model, including regions that the model predicts with low confidence.
Version 1.4.0 adds a check of those two features against crystal structures
(`model_vs_crystal.py`). The check uses no variant and no severity label.

- **Where the model is confident, the features are sound.** At residues with
  pLDDT of 70 or more, burial in the model agrees with the crystal structure
  about as well as two crystal structures agree with each other: Spearman 0.83
  against 0.82 in factor VIII, and 0.95 against 0.96 in factor IX.
- **Below pLDDT 50 they carry no structural information.** The 79 such factor
  VIII residues that a crystal resolves show no agreement (0.00, range −0.25 to
  0.31). The model places almost every residue in this band at the surface.
- **In factor VIII this band is large.** It holds 1,082 of the 2,351 residues,
  most of them in the B domain, which no crystal structure contains. Across the
  whole model, burial and packing density therefore rise with pLDDT (Spearman
  0.80 and 0.85), and each partly restates where the model is confident.

## Do the structural results depend on the low-confidence residues?

<p align="center">
  <img src="review2026/figures/Figure_S4_Confident_residues.png" width="640"
       alt="Two panels, factor VIII and factor IX. AUROC with 95% intervals for AlphaMissense, REVEL, pLDDT, burial and packing density from the model and from crystal structures, and the combined model, on three sets of substitutions: all, those at residues with pLDDT of 70 or more, and those at residues observed in a crystal structure. Within each feature the three estimates lie close together and their intervals overlap.">
</p>

Version 1.5.0 repeats the structural benchmark on the substitutions that lie at
confidently predicted residues, and on those at residues a crystal structure
resolves (`confident_residues.py`). Few substitutions are lost: 57 of the 855
in *F8* and 63 of the 386 in *F9* lie at residues with pLDDT below 70.

- **The factor VIII burial result holds.** At pLDDT of 70 or more, burial gives
  0.615 (0.576 to 0.656) against 0.608 over all substitutions, and
  AlphaMissense gives 0.608 (0.568 to 0.648). The difference, AlphaMissense
  minus burial, is −0.007 (−0.056 to 0.041).
- **Burial from a crystal structure gives the same answer.** At residues that
  2R7E or 3CDZ resolves, burial computed from the crystal gives 0.598 (0.559 to
  0.638) and burial from the model 0.619 (0.581 to 0.658).
- **The combined models do not gain.** The cross-validated seventeen-feature
  model gives 0.621 (0.582 to 0.657) in *F8* and 0.558 (0.496 to 0.624) in *F9*
  at pLDDT of 70 or more. AlphaMissense minus the model is −0.012 (−0.046 to
  0.021) and 0.057 (−0.002 to 0.119).

One comparison moves. Over all substitutions the *F8* difference between
AlphaMissense and REVEL is 0.038 (−0.002 to 0.078). At pLDDT of 70 or more it
is 0.051 (0.008 to 0.094), because AlphaMissense does poorly on the 57
substitutions at low-confidence residues (AUROC 0.381, 0.241 to 0.524). This
subset was chosen after the primary analysis, so it does not establish a
difference between the two scores. In *F9* the same difference is 0.015
(−0.047 to 0.079).

Both checks are reported in supplement S9 of the manuscript. They change no
number in the primary analysis or in the structural benchmark.

## Check the numbers without the restricted data

A reader who does not hold the source workbooks can still confirm every
reported value. One script reads the result tables in this repository and
stops with an error if any published number fails to reproduce.

```sh
git clone <repository-url> haemophilia-missense-benchmark
cd haemophilia-missense-benchmark
python -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt
python review2026/check_revision.py
```

The script confirms the eligibility counts, the severe-versus-moderate AUROCs
in Table 1, the within-position values, that the within-position negative
control (pLDDT) equals 0.500 exactly, that no cross-validated value exceeds its
in-sample fit, and that models trained on shuffled labels return to chance. It
also confirms the paired differences in Table 1 against the 200,000-draw rerun
and that the REVEL intervals include zero in all ten runs, and the tables
behind the model-against-crystal and confident-residue checks. It prints five
lines that say the checks passed.

GitHub runs the same script on every push. The badge at the top of this page
shows whether the last run passed.

## Run the full analysis

The full pipeline needs the inputs listed in [`data/README.md`](data/README.md),
some of which are restricted (see below).

```sh
conda install -c conda-forge pymol-open-source   # or another PyMOL build

# 1. primary endpoint, within-position analysis, selected assays, Figures 1-3
python review2026/reanalyse.py

# 2. structural feature benchmark and cross-validated models, Figure 5
python review2026/structural_features.py \
    <trace.csv.gz> <AF-P00451-F1.cif> <AF-P00740-F1.cif> <P00451.txt> <P00740.txt>

# 3. confirm that every published number reproduces
python review2026/check_revision.py

# 4. stability of the paired differences on the primary endpoint (ten runs of 20,000 draws)
python review2026/bootstrap_stability.py <matched_benchmark_variants.csv>

# 5. burial and packing from the reference models against crystal structures (public inputs only)
pip install biopython
python review2026/model_vs_crystal.py \
    <AF-P00451-F1.cif> <AF-P00740-F1.cif> <2R7E.pdb> <3CDZ.pdb> <1RFN.pdb> <3LC3.pdb>

# 6. structural benchmark on confidently predicted and crystal-observed residues
#    (reads results/variant_annotation_private.csv, which step 2 writes)
python review2026/confident_residues.py review2026/results/variant_annotation_private.csv \
    <AF-P00451-F1.cif> <AF-P00740-F1.cif> <2R7E.pdb> <3CDZ.pdb> <1RFN.pdb> <3LC3.pdb>
```

Random seeds are fixed in the scripts (`20261222`; `20261226` to `20261235` for step 4). Step 2 takes a few minutes;
most of that time goes to the nested cross-validation and the within-position
bootstrap. The direction of every structural feature is fixed in the script
before any AUROC is computed, and UniProt `VARIANT` and `MUTAGEN` records are
left out so that no feature can carry the outcome label.

## How the variants were selected

<p align="center">
  <img src="review2026/figures/Figure_1_Eligibility.png" width="560"
       alt="Two parallel flow charts, one for F8 and one for F9, showing source records narrowing step by step to the primary matched sets of 855 and 386 substitutions.">
</p>

The flow chart (Figure 1 of the manuscript) follows the source records down to
the analysed sets. Of 4,050 *F8* and 1,399 *F9* records, 1,803 and 755 are
missense. After reference mapping, rows that give the same protein change are merged,
which leaves 1,748 and 702 unique substitutions, of which 1,491 and 538 carry exactly one severity
category. Keeping only severe and moderate, and only substitutions with all
four scores, leaves the primary sets of 855 and 386.

## What is in the repository

```
review2026/
  reanalyse.py                 primary endpoint, within-position analysis, selected assays, Figures 1-3
  structural_features.py       structural and physicochemical benchmark and models, Figure 5
  haemophilia_pymol_session.py PyMOL session behind Figure 4 and supplementary Figure S2
  audit_rows.py                traces each analysed row to its source row (needs restricted inputs)
  bootstrap_stability.py       reruns the paired differences with 20,000 draws in ten runs (supplement S8)
  model_vs_crystal.py          checks burial and packing from the reference models against crystal structures
  confident_residues.py        repeats the structural benchmark on confident and crystal-observed residues
  check_revision.py            confirms every published number from the result tables
  results/                     aggregate tables behind every reported number (no per-variant labels)
  figures/                     Figures 1-3 as vector PDF and 250 dpi PNG; Figures 4, 5, S2, S3 and S4 as 300 dpi PNG
  manuscript.md                manuscript text at revision 1.1, kept as a record
  references.txt               reference list, numbered as submitted
data/README.md                 where every input file must be placed
provenance/                    record of the version 1.1.0 changes (author names removed)
```

Figure 5 is stored as PNG only; rerunning `structural_features.py` writes a
vector copy. Figure 4 and supplementary Figure S2 are PyMOL renders and exist
as PNG only.

## Data availability and restrictions

**No input data are distributed here.** [`data/README.md`](data/README.md)
lists every input and where to place it.

- **Public inputs** are linked, not copied: AlphaMissense, AlphaFold DB v6, the
  UCSC REVEL track, ClinGen, ProteinGym, MaveDB and UniProtKB. Download
  addresses and SHA-256 checksums are in
  `review2026/results/source_manifest.csv` and
  `review2026/results/ucsc_sources.tsv`.
- **Restricted inputs** must come from their providers under the providers' own
  terms: the CDC CHAMP and CHBMP 2022 workbooks and the EAHAD/LOVD feeds. CDC
  files are for statistical analysis only; attempts to identify individuals or
  to link the files to identifiable data are prohibited.
- **Two outputs cannot be shared at all.**
  `private_audit/statistical_row_trace.csv.gz` and
  `results/variant_annotation_private.csv` hold the historical severity label
  of each variant and so fall under the CDC terms. The scripts regenerate both,
  and `.gitignore` keeps them out of the repository.

Every value in the manuscript can be checked against the aggregate tables here
and the code that produced them. Rerunning the full pipeline also needs the
restricted sources.

No identifiable patient-level records were accessed or linked, and no new
clinical data were collected. This is a secondary analysis of publicly released
variant-level statistical resources and published experimental measurements.

## Reference numbering

The submitted manuscript numbers its references in order of first appearance.
Earlier versions of this analysis used a different numbering.
`review2026/results/reference_crosswalk_v1.2.csv` maps each submitted number to
the number it had in versions 1.1 and 1.2, and marks the seven methods
references that were added after the version 1.1 reference check.

## Licence, citation and status

Code is released under the MIT Licence ([`LICENSE`](LICENSE)). The aggregate
result tables, figures and text are released under CC BY 4.0. Neither licence
covers the third-party inputs listed above, which stay under their own terms.
[`CITATION.cff`](CITATION.cff) gives the citation record.

The manuscript is under double-blind peer review, so author names and
affiliation are withheld from this repository. They, and a DOI for the archived
release, will be added before publication. [`CHANGELOG.md`](CHANGELOG.md) lists
what changed in each version.
