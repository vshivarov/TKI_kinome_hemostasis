# Drug-centered pharmacovigilance of hemostatic and vascular events across kinase inhibitors

Reproducibility repository for:

> Shivarov V. Drug-centered pharmacovigilance of hemostatic and vascular events across kinase inhibitors with exploratory kinome annotation. *Blood Vessels, Thrombosis & Hemostasis*. 2026;100241. https://doi.org/10.1016/j.bvth.2026.100241

## Scope

This archival repository accompanies the published article. It contains the accepted published supplement, the published supporting-data workbook, and a consolidated R workflow documenting the principal analysis and figure-generation steps.

The repository is not intended to require a new analysis run for interpretation of the published results. The accepted numerical results are contained in the published Excel workbook under `publication_supplements/`. Restricted source matrices, MedDRA terminology, and the report-level FAERS cohort are not redistributed. Consequently, the consolidated script is provided as transparent methodological documentation and is not immediately executable from the public repository alone.

The molecular scores are exploratory annotations. They are not validated measures of in vivo target engagement and cannot guide treatment selection or individualized risk management.

## Repository structure

```text
R/
  BloodVTH_end_to_end.R
data/
  derived/
    README.md
    [optional computational inputs not included]
  README.md
metadata/
  DATA_DICTIONARY.md
  INPUT_MANIFEST.csv
  EXPECTED_OUTPUTS.csv
publication_supplements/
  bvth_vth-2026-000651-mmc1.pdf
  bvth_vth-2026-000651-mmc2.xlsx
  README.md
results/                    generated, not version controlled
CITATION.cff
LICENSE
environment/package_versions.csv
UPLOAD_CHECKLIST.md
.gitignore
```

## Optional local reproduction

This section is optional and is relevant only to the author or another investigator who has lawful access to the required source data. No rerun is required before depositing this repository.

1. Install R 4.4.1 or a compatible later version.
2. Install the packages listed below. The package versions used for the accepted revision are recorded in `environment/package_versions.csv`.
3. From the repository root, run:

```r
Sys.setenv(BLOODVTH_MODE = "reproduce")
source("R/BloodVTH_end_to_end.R")
```

Required packages: `data.table`, `ggplot2`, `scales`, `clubSandwich`, and `patchwork`.

Outputs are written to `results/tables`, `results/figures`, and `results/qc`.

## Optional creation of grouped inputs

The grouped inputs are not included in this archival release. An authorized user can optionally create them from a local retained cohort:

```r
Sys.setenv(
  BLOODVTH_MODE = "export",
  BLOODVTH_COHORT_FILE = "FULL/PATH/ps_ss_single_tki_hemostasis_cohort.csv",
  BLOODVTH_SCORE_FILE = "FULL/PATH/hemostasis_drug_scores_three_parallel_models.csv",
  BLOODVTH_PAIR_FILE = "FULL/PATH/matched_endpoint_score_pairs_used.csv",
  BLOODVTH_PROMISCUITY_FILE = "FULL/PATH/drug_level_general_kinome_promiscuity_metrics.csv",
  BLOODVTH_PAEC_ENRICHMENT_FILE = "FULL/PATH/PAEC_GRN_enrichment_for_main_figure.csv",
  BLOODVTH_PAEC_SCORE_FILE = "FULL/PATH/PAEC_GRN_network_weighted_drug_score_validation.csv"
)
source("R/BloodVTH_end_to_end.R")
```

Inspect `results/qc/export_QC.csv` before using any newly generated files. The expected report count is 989,578, with 60 drugs, 12 endpoints, and 18 prespecified endpoint-annotation pairs. Do not upload report-level data.

## Data availability and restrictions

FAERS quarterly data are publicly available from the US Food and Drug Administration. MedDRA terminology is licensed and is not redistributed. Human Protein Atlas expression data, ChEMBL bioactivity data, the Carna Biosciences profiling matrix, and the published pulmonary arterial endothelial cell network remain subject to their original licenses and terms.

This repository should contain only the aggregate/model-ready derived files described in `data/README.md`. Do not upload raw FAERS files, MedDRA dictionaries, case narratives, credentials, local absolute paths, or proprietary source matrices.

## Interpretation

FAERS lacks exposure denominators and cannot estimate incidence, comparative clinical risk, or causality. The primary contribution is descriptive drug-centered pharmacovigilance. The expression-weighted kinome layer is exploratory and did not show multiplicity-supported class-independent prediction in the final clustered analyses.

## Published supplementary files

The repository bundle includes unchanged copies of the two files published with the article: the Supplemental Methods, Tables, and Figures PDF and the Supplemental Data Excel workbook. Their source, checksums, and reuse notice are recorded in `publication_supplements/README.md`. These publication files are reference outputs; the compact derived inputs under `data/derived/` are still required for computational reproduction.

## License

Code is released under the MIT License. Optional computational inputs remain governed by their source-specific terms and `data/README.md`. Published supplementary files retain the publisher's CC BY-NC-ND license described in `publication_supplements/README.md`.

