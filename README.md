# Oh et al., JASN 2026: re-analysis of GSE308560 (Olink Explore HT)

This repository re-analyses the plasma proteome dataset from Oh et al., *"Systemic Proteome Profiling to Differentiate Primary Glomerular Diseases"*, JASN 2026;37:1923–1935 (doi:10.1681/ASN.0000001054). The data are in GEO as [GSE308560](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE308560).

The analysis covers 232 plasma samples × 5,414 proteins in five classes: healthy control, FSGS, IgAN, MCD and anti-PLA2R MN.

## Contents

| Path | What it is |
|---|---|
| `OLINK_Oh_JASN_2026.py` | Re-implementation of the classifier: one-vs-rest elastic-net logistic regression with nested CV, external validation and an optional RF/SVM benchmark |
| `OLINK_Oh_JASN_2026.R` | Exploratory analysis: design and confounding, sample QC, variance partition, limma differential abundance, and an evaluation of the paper's published panel |
| `results_protein/` | Output of the Python script; start with `RESULTS.md` |
| `results_eda/` | Output of the R script; start with `RESULTS.md` |
| `Oh_JASN_2026_interview_deck.pptx` | Slide deck that summarises the re-analysis |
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

## Main findings

- **Confounding:** All 38 controls come from one center (AJH), and in the validation cohort controls and patients were run in different batches. Treat the Control AUROC as an upper bound. The comparisons between disease groups are the most trustworthy part of the study.
- See `results_protein/RESULTS.md` for classifier performance and `results_eda/RESULTS.md` for the QC, batch and panel analyses.
