# GitHub deposition checklist

## Before the first public push

- No rerun is required for this archival deposition.
- Confirm that the two files in `publication_supplements/` remain byte-identical to the publisher downloads using the recorded SHA-256 checksums.
- Confirm that the repository contains no PRIMARYID, CASEID, case narratives, credentials, raw FAERS files, MedDRA dictionaries, or local absolute paths.
- Confirm that `README.md` identifies the consolidated R script as methodological documentation rather than a self-contained executable reproduction.
- Add the repository URL and release DOI to `CITATION.cff` if a Zenodo release is created.

## Files intentionally excluded

- Raw FAERS quarterly files and case-level retained cohort.
- MedDRA dictionaries and other licensed terminology.
- Proprietary or license-restricted kinase/source matrices.
- Manuscript production files, author correspondence, reviewer-response documents, and the publisher-formatted main-article PDF.
- Local caches, temporary outputs, credentials, and absolute-path manifests.

## Suggested release tag

`v1.0.0-article`
