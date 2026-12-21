# Oh et al., JASN 2026: re-analysis of GSE308560 (Olink Explore HT)

**Question:** Can the plasma proteome tell primary glomerular diseases apart, and how much of the signal should we trust?

This repository re-analyses the plasma proteome dataset from Oh et al., *"Systemic Proteome Profiling to Differentiate Primary Glomerular Diseases"*, JASN 2026;37:1923–1935 (doi:10.1681/ASN.0000001054). The data are in GEO as [GSE308560](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE308560).

The analysis covers 232 plasma samples × 5,414 proteins in five classes: healthy control, FSGS, IgA nephropathy (IgAN), minimal change disease (MCD) and anti-PLA2R membranous nephropathy (MN).

There are two independent analyses:

- **`OLINK_Oh_JASN_2026.R` → `results_eda/`** asks whether the signal can be trusted. It covers the metadata audit, sample QC, variance partition, clinical associations, limma differential abundance, and an evaluation of the paper's published 93-protein panel.
- **`OLINK_Oh_JASN_2026.py` → `results_protein/`** asks whether the classifier can be rebuilt. It reruns the paper's pipeline (Wilcoxon DEP filter, one-vs-rest elastic net, nested 5 × 5 CV, top-N refinement) on the same split, then tests it once on the external validation set.

The slide deck `Oh_JASN_2026.pptx` connects the two: it checks the model's proteins and errors against the metadata.

---

## Results

### Study design and cohorts

| Cohort | Control | FSGS | IgAN | MCD | MN | Total | Source |
|---|---|---|---|---|---|---|---|
| Discovery | 24 | 14 | 46 | 48 | 15 | 147 | SNUH patients + AJH controls |
| Validation | 14 | 14 | 32 | 15 | 10 | 85 | BRM, DSM, KNU, SSV patients + AJH controls |

### 1. Metadata audit: center, batch and control status overlap by design

- All 38 controls come from one center (AJH), and no patient does. Control vs disease is therefore also AJH vs the other centers.
- Batch 1 holds every control and every discovery patient. Batch 2 holds only validation patients (71). Within validation, control vs patient is also batch 1 vs batch 2.
- The groups differ on clinical covariates (all p < 10⁻⁴):
  - MN is the oldest group (median age 59).
  - MCD is 75% male.
  - Median UPCR ranges from 1.4 g/g (IgAN) to 7.3 g/g (MCD).
- **Recording artefacts:**
  - UPCR is stored as text for every control, so it is treated as missing.
  - Hypertension is "No" for all 78 IgAN patients.
- Diabetes (2 patients) and immunosuppression (11 patients) are too rare to adjust for.
- **Bridge samples:** the paper reports 16, but GEO flags only 8, all in batch 1. Their batch-2 replicates aren't deposited, so the bridging between runs can't be checked.

### 2. QC and what drives variation

- **Sample QC:** 16 samples are flagged as possible outliers (robust |z| > 3). A sex score built from sex-specific proteins flags 2 samples whose recorded sex disagrees with the proteins.
- **Global structure:** disease group drives PC1–2, and center and batch drive PC3 (center R² 0.34, disease ≈ 0).
- **Median per-protein partial R²:**
  - Disease group: 3.0%.
  - Batch: 1.0%.
  - Sex: 0.4%.
  - Age: 0.3%.
  - eGFR: 0.2%.
  - Residual: 91%.
- **Disease group vs batch:** disease group explains more than batch, age, sex and eGFR combined for 2,721 proteins. Batch explains more than disease group for 1,425 proteins.
- **Clinical associations (Spearman, FDR < 0.05):**
  - UPCR (patients only): 1,431 proteins.
  - Age: 883 proteins.
  - eGFR: 411 proteins.

  Because these covariates differ between groups, a classifier could score well by learning them instead of the disease.
- **Raw counts vs NPX:** the median per-protein Spearman ρ is 0.90. 35 proteins sit near the detection limit. Correlation matched the anonymised raw-count columns one-to-one to GSM samples (median best r = 0.93, next best 0.20).

### 3. Classifier reproduction (Python)

Nested 5 × 5 CV in the discovery cohort gives the following mean one-vs-rest AUROC:

| Top-N per class | Control | FSGS | IgAN | MCD | MN | Mean |
|---|---|---|---|---|---|---|
| 5 | 0.971 | 0.602 | 0.882 | 0.913 | 0.903 | 0.854 |
| 10 | 0.985 | 0.617 | 0.874 | 0.941 | 0.882 | 0.860 |
| **20 (final)** | 0.988 | 0.693 | 0.924 | 0.949 | 0.908 | 0.892 |
| 50 | 0.997 | 0.752 | 0.934 | 0.958 | 0.903 | 0.909 |

**Benchmarks:** with the same DEP filter, the mean AUROC was 0.909 for elastic net (N = 50), 0.918 for random forest and 0.900 for linear SVM. FSGS is the weakest class at every panel size and for every model family. The limit is in the features, not the classifier.

**Final model:** 90 proteins, 62 of which are also in the paper's 93-protein panel.

### 4. External validation (n = 85)

| Class | n | Python AUROC (95% CI) | Paper AUROC | Correct: paper · Python · R (paper coefficients) |
|---|---|---|---|---|
| Control | 14 | 0.98 (0.96–1.00) | 0.98 | 12 · 12 · 12 |
| FSGS | 14 | 0.72 (0.56–0.86) | 0.80 | 3 · 0 · 7 |
| IgAN | 32 | 0.79 (0.68–0.88) | 0.80 | 20 · 20 · 17 |
| MCD | 15 | 0.92 (0.85–0.97) | 0.97 | 14 · 15 · 14 |
| MN | 10 | 0.96 (0.90–0.99) | 0.98 | 7 · 7 · 8 |

- **Python rebuild:** mean AUROC 0.874 (the paper reports 0.906) and accuracy 63.5%. Every value the paper reports falls inside the rebuild's bootstrap CI, and the class ranking is the same. With 10–15 validation samples per class, the exact values are not robust.
- **Paper's published coefficients, applied in R:** validation accuracy 68%, balanced accuracy 72%.
- **FSGS:** the Python model called none of the 14 validation FSGS cases FSGS. They were spread across every other class.

### 5. Linking the model to the metadata

**The model's 90 proteins carry about 3× the background disease signal, but they also track proteinuria and sex.**

| Property | 90 model proteins | All 5,414 proteins |
|---|---|---|
| Median variance explained by disease group | 8.8% | 3.0% |
| Median variance explained by batch | 0.9% | 1.0% |
| Batch explains more than disease | 9 (10%) | 1,425 (26%) |
| Associated with UPCR | 55 (61%) | 26% |
| Associated with age | 31 (34%) | 16% |
| Associated with eGFR | 16 (18%) | 8% |
| Sex-differential | 11 (12%) | 6% |

Examples:

- **ACRV1** is in the MN model. It is testis-specific (log2FC 1.9 in men vs women), and the MN group is 68% male.
- **SAFB2** is a top MCD feature, but batch explains more of its variance than disease does (R² 10.4% vs 6.7%).

**FSGS fails because the validation FSGS patients are a different clinical population.** The model learned to recognise heavy proteinuria and sorted the validation cases by proteinuria level.

| FSGS | Median UPCR (g/g) | Nephrotic (UPCR ≥ 3) | eGFR < 60 |
|---|---|---|---|
| Discovery | 5.2 | 14 / 14 | 4 / 14 |
| Validation | 1.6 | 5 / 14 | 3 / 14 |

**The best-performing class is also the most confounded one.** Control has an AUROC of 0.98, and its panel silhouette (0.20) is twice the random-panel mean (0.10). But all controls come from one center and batch 1 only, have fewer NGS reads, and have no proteinuria. Treat 0.98 as an upper bound, not as an estimate of healthy-vs-GN performance in the clinic.

**MCD and MN replicate across hospitals and batches; FSGS does not.**

| Disease | r, all proteins | r, discovery-significant proteins | Sign agreement | Validation recall (Python) | DEP overlap with paper (Jaccard) |
|---|---|---|---|---|---|
| MCD | 0.49 | 0.82 | 95% | 15 / 15 | 0.67 |
| MN | 0.16 | 0.63 | 99% | 7 / 10 | 0.13 |
| IgAN | 0.34 | 0.68 | 91% | 20 / 32 | 0.58 |
| FSGS | 0.15 | 0.14 | 91% | 0 / 14 | 0.29 |

The r values correlate the one-vs-rest log fold changes in discovery with those in validation.

**Covariate adjustment changes the one-vs-rest DEP counts** (limma, adjusted for batch, age, sex and eGFR; FDR < 0.05):

| Group | Unadjusted | Adjusted | Change |
|---|---|---|---|
| FSGS | 555 | 130 | −77% |
| IgAN | 803 | 484 | −40% |
| MCD | 1,112 | 1,146 | +3% |
| MN | 357 | 2 | −99% |

MCD's signal survives adjustment. MN's one-vs-rest signal almost disappears, so its strong AUROC rests on a few proteins (NELL1, SPOCK1, CDCP1). That needs checking against an older, sex-balanced comparison group.

### Takeaways

1. **The paper reproduces from public data.** The independent rebuild gives a mean validation AUROC of 0.874 vs the 0.906 reported, shares 62 of the paper's 93 panel proteins, and ranks the classes the same way.
2. **Olink Explore HT delivers real disease signal.** Disease group dominates PC1–2, the selected proteins carry 3× the background disease variance, and MCD replicates across hospitals (r = 0.82).
3. **The metadata decides how much to believe.** Controls are confounded with center and batch, 61% of the model's proteins track proteinuria, and some features are sex or batch markers.
4. **The FSGS failure has an explanation.** Validation FSGS was mostly sub-nephrotic (5/14 nephrotic vs 14/14 in discovery), and the model sorted those cases by proteinuria level.
5. **Study design is part of the analysis.** Controls from several centers, randomisation across plates, bridge samples and leave-one-center-out validation would make the next study's claims testable.

### Next steps

1. **Covariate-aware evaluation:** stratify validation performance by UPCR band, sex and age, and report UPCR-matched AUROCs. Penalise or residualise sex-specific proteins such as ACRV1.
2. **Leave-one-center-out CV:** pool the cohorts and hold out one hospital at a time.
3. **Batch-robust features:** drop or down-weight proteins where batch R² is greater than disease R². Compare with bridge-based or ComBat adjustment.
4. **A better control design:** controls from several centers, randomised across plates with patients, plus disease controls (DKD, secondary GN).
5. **FSGS as more than one disease:** separate primary from adaptive or genetic FSGS, and pair plasma with biopsy transcriptomics.

Full details are in [`results_eda/RESULTS.md`](results_eda/RESULTS.md) and [`results_protein/RESULTS.md`](results_protein/RESULTS.md).

---

## Contents

| Path | What it is |
|---|---|
| `OLINK_Oh_JASN_2026.py` | Classifier re-implementation: nested CV, external validation and an optional RF/SVM benchmark |
| `OLINK_Oh_JASN_2026.R` | Exploratory analysis and evaluation of the published panel |
| `results_protein/` | Output of the Python script (start with `RESULTS.md`) |
| `results_eda/` | Output of the R script (start with `RESULTS.md`): CSV tables and figures `01`–`07f` |
| `Oh_JASN_2026.pptx` | Slide deck (21 slides) that presents the re-analysis |
| `Oh_JASN_2026_QA_prep.md` | Likely questions and answers for the talk |
| `GSE308560_series_matrix.txt` | GEO series matrix: metadata plus the bridge-normalised NPX (the modelling input) |
| `GSE308560_metadata.txt` | GEO sample characteristics |
| `GSE308560_Olink_raw_count_data_for_GEO.csv` | GEO raw NGS counts, used for annotation and QC |

## Paper and supplementary files (not included)

The publisher's PDF and supplementary files are copyrighted, so they are not in this repository. Download them from the JASN article page and put them in the repository root:

- `jsn_2026_03_02_sehoon_1_sdc2.xlsx`: Table S2, the paper's differentially expressed proteins (the R script uses it)
- `jsn_2026_03_02_sehoon_1_sdc3.xlsx`: Table S3, the model coefficients (both scripts use it)

## Reproducing the results

Run both scripts from the repository root.

```bash
# Python classifier -> results_protein/
pip install -r requirements.txt
python OLINK_Oh_JASN_2026.py --benchmark --link-raw    # add --quick for a fast smoke test

# R exploratory analysis -> results_eda/
# Packages: data.table, ggplot2, patchwork, ggrepel, limma (Bioconductor), pheatmap, readxl, cluster
Rscript OLINK_Oh_JASN_2026.R . results_eda
```

The R script reads `results_protein/raw_count_column_to_gsm.csv` if it exists, so run the Python script first.
