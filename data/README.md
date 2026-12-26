# Input data: where each file must be placed

No input data are distributed in this repository. The scripts in `review2026/`
read from the paths below, which are the paths used for the archived run. Create
them under `data/` (git-ignored) and point the scripts at them, or place this
repository's `review2026/` folder inside a checkout of the upstream v1.0.0
analysis repository, which is the layout the scripts were written against
(`R = <repo root>`, `P = <repo root>/review2026`).

## 1. Frozen upstream analysis outputs (`reanalyse.py`)

Produced by the v1.0.0 pipeline. Not redistributable here, because they are
derived row-for-row from the restricted sources in section 3.

| Path relative to repo root | Used for |
|---|---|
| `peer_revision/results/matched_benchmark_variants.csv` | matched four-score complete cases; also the argument of `bootstrap_stability.py` |
| `peer_revision/results/paired_predictor_benchmark.csv` | paired AUROC differences |
| `peer_revision/results/revel_observed_snv_matches.csv` | REVEL allele mapping (audit only) |
| `closure/results/cdc_variant_severity.csv` | historical severity flags per substitution |
| `closure/results/cdc_mapping_flow.csv` | eligibility counts for Figure 1 |
| `closure/results/clingen_assertion_matches.csv` | ClinGen assertions (audit only) |
| `extension/results/fviii_external_assay.csv` | Lombardi et al. FVIII exon 19 activities |
| `extension/inputs/F8.json` | F8 canonical sequence record |
| `remaining/results/fix_activity_mapped.csv` | Lee et al. FIX ordinal categories |
| `remaining/inputs/canonical/F9.json` | F9 canonical sequence record |

## 2. Reference models and sequence records (`structural_features.py`, `haemophilia_pymol_session.py`)

Public downloads. Passed as command-line arguments, so any location works.

| File | Source |
|---|---|
| `AF-P00451-F1-model_v6.cif` | AlphaFold DB v6, https://alphafold.ebi.ac.uk/entry/P00451 (CC BY 4.0) |
| `AF-P00740-F1-model_v6.cif` | AlphaFold DB v6, https://alphafold.ebi.ac.uk/entry/P00740 (CC BY 4.0) |
| `P00451.txt` | UniProtKB flat file, https://rest.uniprot.org/uniprotkb/P00451.txt (CC BY 4.0) |
| `P00740.txt` | UniProtKB flat file, https://rest.uniprot.org/uniprotkb/P00740.txt (CC BY 4.0) |

`model_vs_crystal.py` reads the two model files above and four crystal
structures, as `.pdb` or `.cif`. It needs nothing else. `confident_residues.py`
reads the same six files and `results/variant_annotation_private.csv`, which
`structural_features.py` writes and which is not distributed.

| File | Source |
|---|---|
| `2R7E.pdb`, `3CDZ.pdb` | B-domain-deleted factor VIII, https://files.rcsb.org/download/2R7E.pdb and `3CDZ.pdb` (CC0 1.0) |
| `1RFN.pdb`, `3LC3.pdb` | factor IXa, https://files.rcsb.org/download/1RFN.pdb and `3LC3.pdb` (CC0 1.0) |

## 3. Restricted sources (`audit_rows.py` only)

Obtain directly from the providers, under their own data-use conditions. These
are required only to regenerate the private source-row trace; every number
reported in the manuscript can be checked against the aggregate tables in
`review2026/results/` without them.

| Path relative to repo root | Source and conditions |
|---|---|
| `closure/inputs/CHAMP.xlsx` (sheet `CHAMP Variant List`) | CDC CHAMP 2022 variant list. CDC data-use restrictions apply: statistical analysis only; attempted identification or linkage to identifiable data is prohibited. |
| `closure/inputs/CHBMP.xlsx` (sheet `CHBMP Variant List`) | CDC CHBMP 2022 variant list. Same restrictions. |
| `closure/inputs/F8_v4.gb`, `closure/inputs/F9_v4.gb` | GenBank records for NM_000132.4 / NM_000133.4 |
| `audit_extension/inputs/VWF.gb` | GenBank record for NM_000552.5 |
| `audit_extension/inputs/lovd_api2.txt`, `lovd_F9.xml`, `lovd_VWF.xml` | EAHAD/LOVD Coagulation Factor Variant Database feeds, under their terms |

## 4. Outputs that must never be committed

`audit_rows.py` writes `review2026/private_audit/statistical_row_trace.csv.gz`
and `structural_features.py` writes
`review2026/results/variant_annotation_private.csv`. Both carry the historical
severity label for each variant and therefore inherit the CDC data-use
restrictions. Both are listed in `.gitignore`. The aggregate tables and all
figures in this repository carry no per-variant severity labels.
