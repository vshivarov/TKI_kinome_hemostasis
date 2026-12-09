# Data dictionary

## model_cells.csv.gz

| Column | Description |
|---|---|
| drug_key | Uppercase canonical drug identifier used for joins. |
| drug_name | Lowercase canonical drug name. |
| drug_class | Prespecified drug-class label. |
| broad_indication | Broad indication group retained for adjustment. |
| age_group | Categorical age group. |
| sex | Categorical sex value. |
| calendar_period | Through 2009, 2010-2014, 2015-2019, 2020 onward, or Unknown. |
| reporter_type | Pooled reporter category used in the deposited model. |
| report_country | Pooled report-country category used in the deposited model. |
| n_reports | Number of retained reports in the aggregate cell. |
| bleeding_any | Bleeding endpoint-positive reports in the cell. |
| mucocutaneous_bleeding | Mucocutaneous bleeding-positive reports. |
| gi_hemorrhage | Gastrointestinal hemorrhage-positive reports. |
| major_hemorrhage | Major hemorrhage-positive reports. |
| intracranial_hemorrhage | Intracranial hemorrhage-positive reports. |
| thrombocytopenia_platelet_decreased | Thrombocytopenia/platelet-decreased-positive reports. |
| arterial_thrombosis | Arterial-thrombosis-positive reports. |
| ischemic_stroke_mi | Ischemic stroke/myocardial infarction-positive reports. |
| thrombosis_any | Broad-thrombosis-positive reports. |
| venous_thromboembolism | Venous-thromboembolism-positive reports. |
| pulmonary_embolism | Pulmonary-embolism-positive reports. |
| coagulopathy_test_abnormal | Coagulopathy/coagulation-test-abnormal-positive reports. |

## drug_annotations.csv

| Column | Description |
|---|---|
| drug_key | Uppercase canonical drug identifier. |
| hemo_expronly_platelet | Platelet/megakaryocyte expression-weighted annotation. |
| hemo_expronly_angiogenesis | Angiogenesis-supportive expression-weighted annotation. |
| hemo_expronly_endothelial | Endothelial/vascular expression-weighted annotation. |
| hemo_expronly_integrated_hemostasis | Integrated-hemostasis annotation. |
| hemo_expronly_myeloid_thromboinflammation | Myeloid/thromboinflammatory annotation. |

Annotations are assay-level exploratory quantities. In inferential models, the deposited script standardizes each annotation by the retained report count, matching the article's report-weighted standardization.

## prespecified_endpoint_annotation_pairs.csv

| Column | Description |
|---|---|
| endpoint | One of the 12 endpoint column identifiers. |
| score_column | Matched expression-weighted annotation. |

The final family contains 18 tests. Naive rows are excluded from multiplicity correction.

