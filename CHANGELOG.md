# Changelog

## v1.5.0 — 26 December 2026

- The structural benchmark is repeated on substitutions at residues with pLDDT
  of 70 or more, on those at residues a crystal structure resolves, and with
  burial and packing density taken from the crystal structures
  (`confident_residues.py`, supplement S9). 57 of 855 *F8* and 63 of 386 *F9*
  substitutions lie at residues with pLDDT below 70.
- The structural results hold. At pLDDT of 70 or more, *F8* burial gives 0.615
  (0.576 to 0.656) and AlphaMissense 0.608 (0.568 to 0.648); burial from the
  crystal gives 0.598 (0.559 to 0.638). The cross-validated combined model
  gives 0.621 (0.582 to 0.657) in *F8* and 0.558 (0.496 to 0.624) in *F9*.
- In this subset the *F8* difference, AlphaMissense minus REVEL, is 0.051
  (0.008 to 0.094), against 0.038 (−0.002 to 0.078) over all substitutions. The
  subset was chosen after the primary analysis and is reported as exploratory.
- Paired differences in the new tables use ten runs of 20,000 draws pooled to
  200,000, as in `bootstrap_stability.py`. On all substitutions the script
  returns the published single-feature AUROCs, models and pooled differences,
  and `check_revision.py` confirms this.
- New tables: `results/cohort_by_confidence.csv`,
  `results/confident_residue_benchmark.csv`,
  `results/confident_residue_models.csv` and
  `results/confident_residue_paired_differences.csv`. New figure:
  `figures/Figure_S4_Confident_residues.png`.
- `model_vs_crystal.py` can now be imported; its results are unchanged.
- No number in the primary analysis or in supplement S7 changes.

## v1.4.0 — 26 December 2026

- New check of burial and packing density, the two residue-level features with
  the highest *F8* AUROC in the structural benchmark, against crystal
  structures of factor VIII (2R7E, 3CDZ) and factor IXa (1RFN, 3LC3), by band
  of model confidence (`model_vs_crystal.py`). It uses no variant and no
  severity label; every input is public.
- At pLDDT of 70 or more, burial in the model agrees with the crystal as well as
  two crystals agree with each other (Spearman 0.83 against 0.82 in *F8*, 0.95
  against 0.96 in *F9*). Below pLDDT 50 there is no agreement in *F8* (0.00,
  range −0.25 to 0.31, 79 residues), and the model places almost every such
  residue at the surface. That band holds 1,082 of the 2,351 factor VIII
  residues, so across the whole model burial and packing density rise with
  pLDDT (Spearman 0.80 and 0.85).
- New tables: `results/model_vs_crystal_burial.csv` and
  `results/model_burial_by_confidence.csv`. New figure:
  `figures/Figure_S3_Model_vs_crystal.png`.
- `check_revision.py` checks the new tables. `requirements.txt` adds Biopython,
  which only `model_vs_crystal.py` needs.
- No published number changes. The rerun of the structural benchmark on
  confident residues followed in version 1.5.0.

## v1.3.0 — 26 December 2026

- Paired AUROC differences on the primary endpoint re-estimated with ten
  independent runs of 20,000 residue-cluster bootstrap draws, pooled to 200,000
  (`bootstrap_stability.py`, supplement S8). The *F8* AlphaMissense minus REVEL
  interval includes zero in every run (pooled −0.002 to 0.078); the lower limit
  of 0.001 at 2,500 draws was Monte Carlo error. The manuscript now reports the
  pooled intervals for the paired differences in Table 1, panel A.
- New tables: `results/paired_difference_stability.csv` and
  `results/paired_difference_draw_count_check.csv` (200 repeats of the
  2,500-draw bootstrap). `results/paired_auc_differences_v1.csv` keeps the
  2,500-draw values as first computed.
- `check_revision.py` now also checks the paired-difference tables, and a
  GitHub Actions workflow (`.github/workflows/check.yml`) runs it on every push.
- Manuscript title changed to "Predicted pathogenicity and clinical severity in haemophilia A and B: a benchmark of missense-effect scores". Earlier files in this
  repository, including `review2026/manuscript.md`, keep the earlier title,
  "Missense-effect scores and historical factor-activity categories in haemophilia A and B: an exploratory benchmark".
- The earlier reference 38 was dropped from the submitted manuscript.
  Reference 38 is now the data citation for this repository; `references.txt`
  lists the 38 references as submitted.

## v1.2.0 — 23 December 2026

- Structural and physicochemical feature benchmark against the AlphaFold DB v6
  reference models (`structural_features.py`), supplement S7: thirteen
  residue-level and substitution-level features, plus published-score and
  combined seventeen-feature penalised logistic models under residue-grouped
  nested cross-validation.
- PyMOL session and scenes behind main-text Figure 4 and supplementary
  Figure S2 (`haemophilia_pymol_session.py`).
- New figures: `Figure_4_Variant_positions.png`,
  `Figure_5_Structure_vs_scores.png`, `Figure_S2_Assay_positions.png`.
- New tables: `results/structural_feature_benchmark.csv`,
  `results/model_cross_validation.csv`.
- `check_revision.py` extended with the structural-benchmark assertions:
  published AUROCs reproduce, within-position negative controls at 0.500,
  cross-validated values below apparent fit, permuted labels at chance.

## v1.1.0 — 22 December 2026

Supplied as `provenance/haemophilia-v1.1.0.patch` (upstream commit
`f4ea3ee5ec163a72074bf5ee4fde09db3655fa89`), 28 files.

- Primary endpoint revised to historical severe versus moderate single-category
  substitutions; the mild-containing comparison demoted to a descriptive
  sensitivity because of the contradictory CHAMP/CHBMP mild field definitions.
- Within-position analysis, eligibility flow, threshold tables, selected-assay
  comparisons and leave-one-out sensitivity (`reanalyse.py`).
- Figures 1–3 as vector PDF plus PNG.
- Private source-row provenance trace (`audit_rows.py`), restricted inputs.

## v1.0.0

Upstream analysis repository. Not included here: it contains third-party data
and images that are not cleared for redistribution. Its frozen outputs are the
inputs listed in `data/README.md`.

## Submission packaging — 25 December 2026

- References renumbered to Vancouver first-appearance order; `references.txt`
  updated and `results/reference_crosswalk_v1.2.csv` added.
- Repository prepared for public release: README, licence, citation metadata,
  dependency list, input-path documentation, `.gitignore` covering the two
  restricted outputs.

## Anonymised for double-blind peer review (25 December 2026)

No analysis code, result table or figure content is changed.

- Author names, affiliation and the repository address removed from
  `README.md`, `LICENSE`, `CITATION.cff` and `review2026/manuscript.md`.
- Creation timestamps inside `Figure_1` to `Figure_3` PDFs rewritten in UTC;
  the drawn content is untouched.
- `provenance/haemophilia-v1.1.0.patch` regenerated without author names; see
  `provenance/upstream_commit.txt`.
- The repository is published without its earlier commits or version tags,
  because those commits named the authors.
- `README.md` rewritten to state the main result first, show Figures 1, 2 and 5,
  and put the check that needs no restricted data before the full pipeline.
