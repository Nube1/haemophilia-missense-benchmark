# Changelog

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
