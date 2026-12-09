# Uploading this repository with GitHub Desktop

## 1. Extract the package

Extract `BloodVTH_GitHub_UPLOAD_READY_20261209.zip` to a permanent folder, for example:

`D:\Velizar_2026\GitHub\TKI_kinome_hemostasis`

Open the extracted `TKI_kinome_hemostasis_GitHub` folder. Its top level should contain `README.md`, `CITATION.cff`, `LICENSE`, `R`, `metadata`, `environment`, `data`, and `publication_supplements`.

## 2. Create the local repository

1. Open GitHub Desktop.
2. Select **File > New repository**.
3. Use repository name `TKI_kinome_hemostasis`.
4. Choose the parent folder where you want the repository stored.
5. Leave **Initialize this repository with a README** unchecked because the supplied folder already contains a README.
6. Select **Create repository**.

If the repository already exists on GitHub, instead select **File > Clone repository**, choose `vshivarov/TKI_kinome_hemostasis`, and select **Clone**.

## 3. Copy the supplied files

Copy everything inside the extracted `TKI_kinome_hemostasis_GitHub` folder into the local repository folder created or cloned by GitHub Desktop. Do not copy the outer ZIP file into the repository.

Return to GitHub Desktop. The **Changes** tab should list the supplied files.

## 4. Commit

1. Review the changed files.
2. In **Summary**, enter: `Add publication reproducibility materials`.
3. Optionally enter: `Add consolidated R workflow, published supplements, metadata, citation, and licensing documentation.`
4. Select **Commit to main**.

## 5. Publish or push

- For a new repository, select **Publish repository**. Keep the name `TKI_kinome_hemostasis`. Clear **Keep this code private** if the repository should be public, then select **Publish repository**.
- For an existing repository, select **Push origin**.

## 6. Verify online

Open the repository on GitHub and confirm that:

- `README.md` is displayed on the repository front page.
- `R/BloodVTH_end_to_end.R` opens correctly.
- Both files under `publication_supplements/` can be downloaded.
- The Excel workbook is approximately 452 KB and the supplement PDF is approximately 2.6 MB.
- No report-level FAERS data or licensed source matrices were uploaded.

## Suggested release

After verification, create a GitHub release tagged `v1.0.0-article` with title `Blood VTH article reproducibility archive`.
