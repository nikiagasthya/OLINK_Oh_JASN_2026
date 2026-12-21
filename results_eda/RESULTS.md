# Exploratory analysis of GSE308560 (Oh et al., JASN 2026)

Generated 2026-10-30 11:34 by `OLINK_Oh_JASN_2026.R`. Data: 232 plasma samples x 5414 Olink Explore HT proteins (bridge-normalised NPX from the GEO series matrix).

## 1. Study design and metadata problems

Counts per group are in `table1_by_group.csv`; the center/cohort/batch layout is in `design_cohort_center_batch_group.csv` and `01_metadata_overview.png`.

- All 38 controls come from a single center (AJH); no patient comes from AJH, so center and control status are fully confounded.
- batch2 contains only validation-cohort patients (71); batch1 holds every control and every discovery patient. Batch, cohort and center are therefore not separable.
- UPCR is text ('U/A albumin negative') for all controls; treated as missing.
- Hypertension = Yes in Control 0/38, FSGS 14/28, IgAN 0/78, MCD 11/63, MN 14/25; it is 'No' for every IgAN patient and control, which looks like a recording artefact.
- Diabetes (2) and immunosuppressant use (11) are too rare to adjust for.
- Bridge samples: 8 flagged, all in batch1; their batch2 replicate measurements are not in GEO, so bridge reproducibility cannot be checked.

Consequence: control-vs-disease differences cannot be separated from AJH-vs-other-center differences, and validation-cohort differences cannot be separated from batch 2. Comparisons between disease groups (all patients) are the most trustworthy.

## 2. Sample QC

Samples flagged as possible outliers (robust |z| > 3 on median NPX, mean correlation or distance in PC1-10): **16** (GSM9248024 FSGS batch1; GSM9248059 IgAN batch1; GSM9248083 MCD batch1; GSM9248106 MCD batch1; GSM9248107 MCD batch1; GSM9248111 MCD batch1; GSM9248114 MCD batch1; GSM9248126 MCD batch1; GSM9248130 MN batch1; GSM9248174 Control batch1; GSM9248192 IgAN batch2; GSM9248193 IgAN batch2; GSM9248199 IgAN batch2; GSM9248201 IgAN batch2; GSM9248234 FSGS batch2; GSM9248235 FSGS batch2). See `qc_sample_metrics.csv`, `02_qc_sample_distributions.png`, `02_qc_sample_correlation_heatmap.png`.

Sex check: a score from INSL3, SPINT3, EDDM3B, TEX101, ACRV1 (higher in men) and PAEP, PZP, OVGP1, LEP, SHBG (higher in women) flags **2** sample(s) whose recorded sex disagrees with the proteins (`04_sex_check.png`).

## 3. What drives variation

`03_pca_all_proteins_by_covariate.png` colours the global PCA by every covariate; `03_pca_covariate_r2_heatmap.png` gives the R² of each covariate with PCs 1-10.

Median per-protein partial R² (all samples, `03_variance_partition.png`): group 0.030, batch 0.010, age 0.003, sex 0.004, egfr 0.002, residual 0.912.

## 4. Clinical associations

Proteins associated (Spearman, FDR < 0.05) with eGFR: **411**; with log10 UPCR in patients: **1431**; with age: **883**. Kidney function and proteinuria shape a large share of the plasma proteome, so they must be considered when interpreting disease signatures. See `04_clinical_associations.png`.

## 5. Differential abundance

limma; one-vs-rest unadjusted and adjusted (batch, age, sex, eGFR), and each disease vs Control (adjusted for age, sex, eGFR). Number of proteins at FDR < 0.05:

| comparison | adjusted | n_fdr05 | n_up | n_down |
| --- | --- | --- | --- | --- |
| FSGS vs rest | FALSE |  555 |  552 |    3 |
| IgAN vs rest | FALSE |  803 |   96 |  707 |
| MCD vs rest | FALSE | 1112 |  898 |  214 |
| MN vs rest | FALSE |  357 |  352 |    5 |
| FSGS vs Control | TRUE | 2106 | 2056 |   50 |
| FSGS vs rest | TRUE |  130 |  130 | 0 |
| IgAN vs Control | TRUE | 1557 | 1498 |   59 |
| IgAN vs rest | TRUE |  484 |   80 |  404 |
| MCD vs Control | TRUE | 1846 | 1707 |  139 |
| MCD vs rest | TRUE | 1146 |  931 |  215 |
| MN vs Control | TRUE |  392 |  379 |   13 |
| MN vs rest | TRUE |    2 |    2 | 0 |

Overlap with the paper's one-vs-rest DEPs (Table S2, FDR < 0.05) using our unadjusted model:

| group | paper_n | ours_unadj_n | overlap | jaccard |
| --- | --- | --- | --- | --- |
| FSGS |  202 |  555 |  170 | 0.29 |
| IgAN |  511 |  803 |  480 | 0.576 |
| MCD |  880 | 1112 |  800 | 0.671 |
| MN |   48 |  357 |   46 | 0.128 |

Discovery vs validation agreement of one-vs-rest log fold changes (`05_discovery_vs_validation_concordance.png`):

| disease | r_all | n_sig_disc | r_sig_disc | sign_agree_sig |
| --- | --- | --- | --- | --- |
| FSGS | 0.15 |  612 | 0.144 | 0.908 |
| IgAN | 0.338 |  703 | 0.68 | 0.905 |
| MCD | 0.489 | 1075 | 0.815 | 0.953 |
| MN | 0.163 |   82 | 0.627 | 0.988 |

Pathway enrichment was not run (clusterProfiler/fgsea not installed); the paper's GO results are in Table S8.

## 6. Raw counts

35 proteins have raw count <= 10 in more than half the samples (likely near the detection limit). Median per-protein Spearman correlation between log2 raw count and NPX: 0.90. See `06_raw_counts_vs_npx.png`, `raw_count_protein_metrics.csv`.

## 7. How well does the published 93-protein panel separate the groups?

The panel is Supplemental Table 3A (elastic-net coefficients, model without clinical variables): **93 proteins** (the paper describes it as roughly 90). Proteins were z-scored using the discovery mean and SD.

**Visual checks**

- `07a_panel_heatmap_all_samples.png`: panel proteins across all 232 samples, grouped by disease.
- `07b_panel_pca_vs_all_vs_random.png`: PCA fitted on discovery with validation projected, for the panel, all proteins, and a random panel of the same size.
- `07d_panel_scores_by_group.png`: each class's signature score by true group, with one-vs-rest AUROC.
- `07c_panel_silhouette_by_group.png`: per-group cluster tightness for the panel vs all proteins vs random panels.
- `07e_panel_probabilities_all_samples.png`: predicted class probabilities for every sample; `07f_panel_validation_confusion_matrix.png`.

**Group separation (mean silhouette width, validation cohort).** `panel_pct_rank` = fraction of 200 random same-size panels that the published panel beats:

| group | panel | all_proteins | random_mean | panel_pct_rank |
| --- | --- | --- | --- | --- |
| Control | 0.203 | 0.104 | 0.103 |    1 |
| FSGS | -0.119 | -0.0785 | -0.0856 | 0.015 |
| IgAN | -0.0611 | -0.064 | -0.0732 | 0.745 |
| MCD | -0.0118 | -0.0123 | -0.0201 | 0.62 |
| MN | 0.0278 | -0.0012 | -0.00511 | 0.895 |

**Classification with the published coefficients.** Accuracy: discovery 1.00 (in-sample, optimistic), validation **0.68**; balanced accuracy: discovery 1.00, validation **0.72**. Validation, per group:

| group | n | auroc_score | sensitivity | ppv |
| --- | --- | --- | --- | --- |
| Control |   14 | 0.985 | 0.857 | 0.667 |
| FSGS |   14 | 0.785 |  0.5 |  0.5 |
| IgAN |   32 |  0.8 | 0.531 | 0.708 |
| MCD |   15 | 0.976 | 0.933 | 0.667 |
| MN |   10 | 0.973 |  0.8 |    1 |

Validation confusion matrix (rows = true, columns = predicted):

| true | Control | FSGS | IgAN | MCD | MN |
| --- | --- | --- | --- | --- | --- |
| Control |   12 | 0 |    2 | 0 | 0 |
| FSGS |    2 |    7 |    3 |    2 | 0 |
| IgAN |    4 |    6 |   17 |    5 | 0 |
| MCD | 0 |    1 | 0 |   14 | 0 |
| MN | 0 | 0 |    2 | 0 |    8 |

Panel proteins: median partial R² for disease group 0.094, eGFR 0.002, batch 0.010; batch explains more than disease for 9 of 93 panel proteins (`panel_variance_partition.csv`).

**Caveats.** The paper does not publish intercepts or its exact feature scaling. Here the coefficients are applied to discovery-standardised NPX, with class intercepts and one global scale fitted on discovery (coefficients fixed). AUROCs of the raw scores do not depend on the intercepts. The panel was chosen on the discovery cohort, so discovery numbers are optimistic; validation is also batch 2, so lower validation performance mixes generalisation error with batch effects.

## Files

- `01_metadata_overview.png`
- `02_qc_sample_correlation_heatmap.png`
- `02_qc_sample_distributions.png`
- `03_heatmap_top500_variable.png`
- `03_pca_all_proteins_by_covariate.png`
- `03_pca_covariate_r2_heatmap.png`
- `03_variance_partition.png`
- `04_clinical_associations.png`
- `04_sex_check.png`
- `05_discovery_vs_validation_concordance.png`
- `05_volcano_one_vs_rest_adjusted.png`
- `06_raw_counts_vs_npx.png`
- `07a_panel_heatmap_all_samples.png`
- `07b_panel_pca_vs_all_vs_random.png`
- `07c_panel_silhouette_by_group.png`
- `07d_panel_scores_by_group.png`
- `07e_panel_probabilities_all_samples.png`
- `07f_panel_validation_confusion_matrix.png`
- `clinical_correlations_per_protein.csv`
- `dep_overlap_with_paper_tableS2.csv`
- `design_cohort_center_batch_group.csv`
- `differential_abundance_limma.csv`
- `differential_abundance_summary.csv`
- `discovery_vs_validation_concordance.csv`
- `discovery_vs_validation_logFC.csv`
- `panel_coefficients_tableS3A.csv`
- `panel_performance_by_group.csv`
- `panel_predictions_all_samples.csv`
- `panel_silhouette_by_group.csv`
- `panel_validation_confusion_matrix.csv`
- `panel_variance_partition.csv`
- `pca_covariate_r2.csv`
- `qc_sample_metrics.csv`
- `raw_count_protein_metrics.csv`
- `raw_count_sample_metrics.csv`
- `RESULTS.md`
- `run_log.txt`
- `sex_differential_proteins.csv`
- `table1_by_group.csv`
- `variance_partition_per_protein.csv`
