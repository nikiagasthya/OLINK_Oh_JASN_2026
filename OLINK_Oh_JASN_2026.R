#!/usr/bin/env Rscript
# Exploratory data analysis of the Olink Explore HT plasma proteome from
# Oh et al., JASN 2026 (GEO GSE308560), plus an evaluation of the paper's
# published protein panel (Supplemental Table 3A, model without clinical
# variables).
#
# Inputs (in the data directory):
#   GSE308560_metadata.txt                    sample characteristics
#   GSE308560_series_matrix.txt               bridge-normalised NPX matrix
#   GSE308560_Olink_raw_count_data_for_GEO.csv raw counts + OID -> gene
#   results_protein/raw_count_column_to_gsm.csv raw column -> GSM map (optional)
#   jsn_2026_03_02_sehoon_1_sdc2.xlsx         paper DEPs (Table S2)
#   jsn_2026_03_02_sehoon_1_sdc3.xlsx         paper model coefficients (Table S3) # nolint
#
# Usage:
#   Rscript OLINK_Oh_JASN_2026.R [data_dir] [out_dir]
#
# Output: <out_dir> (default results_eda/) with CSV tables, PNG figures,
# run_log.txt and RESULTS.md.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(limma)
  library(pheatmap)
  library(readxl)
  library(cluster)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else "."
out_dir <- if (length(args) >= 2) args[2] else file.path(data_dir, "results_eda")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(2026)

log_con <- file(file.path(out_dir, "run_log.txt"), open = "wt")
sink(log_con, split = TRUE)
on.exit({ sink(); close(log_con) }, add = TRUE)

say <- function(...) cat(sprintf(...), "\n", sep = "")
section <- function(title) cat("\n==== ", title, " ====\n", sep = "")
out <- function(name) file.path(out_dir, name)
save_plot <- function(p, name, w, h) ggsave(out(name), p, width = w, height = h, dpi = 150, bg = "white")

# Results collected for RESULTS.md
md <- list()

GROUPS <- c("Control", "FSGS", "IgAN", "MCD", "MN")
DISEASES <- setdiff(GROUPS, "Control")
# Categorical slots 1-5 of the reference palette, in fixed order; groups also
# get a distinct point shape so identity never relies on colour alone.
GROUP_COLS <- c(Control = "#2a78d6", FSGS = "#eb6834", IgAN = "#1baf7a",
                MCD = "#eda100", MN = "#e87ba4")
GROUP_SHAPES <- c(Control = 16, FSGS = 17, IgAN = 15, MCD = 18, MN = 8)
COHORT_COLS <- c(discovery = "#2a78d6", validation = "#eb6834")
theme_set(theme_minimal(base_size = 10) +
            theme(panel.grid.minor = element_blank(),
                  panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
                  strip.text = element_text(face = "bold")))

# AUROC from the Mann-Whitney statistic (no extra package needed)
auroc <- function(score, positive) {
  r <- rank(score)
  n1 <- sum(positive); n0 <- sum(!positive)
  (sum(r[positive]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# ------------------------------------------------------------------------------
section("0. Load data")

read_geo_rows <- function(path) {
  lines <- readLines(path, warn = FALSE)
  fields <- lapply(strsplit(lines, "\t", fixed = TRUE), function(f) gsub('^"|"$', "", f))
  list(key = sub("^!", "", vapply(fields, `[`, "", 1)), fields = fields)
}

geo <- read_geo_rows(file.path(data_dir, "GSE308560_metadata.txt"))
meta <- data.frame(gsm = geo$fields[[which(geo$key == "Sample_geo_accession")]][-1],
                   title = geo$fields[[which(geo$key == "Sample_title")]][-1])
for (f in geo$fields[geo$key == "Sample_characteristics_ch1"]) {
  v <- f[-1]
  meta[[sub(":.*", "", v[1])]] <- sub("^[^:]*: ?", "", v)
}
rename <- c("disease group" = "group", "center name" = "center", "Sex" = "sex",
            "proteinuria (upcr g/g)" = "upcr_raw", "bridgesample" = "bridge")
names(meta) <- ifelse(names(meta) %in% names(rename), rename[names(meta)], names(meta))

meta$group <- factor(meta$group, levels = GROUPS)
meta$cohort <- factor(meta$cohort, levels = c("discovery", "validation"))
meta$batch <- factor(paste0("batch", meta$batch))
meta$sex <- factor(meta$sex, levels = c("F", "M"))
meta$age <- as.numeric(meta$age)
meta$egfr <- as.numeric(meta$egfr)
# Controls have UPCR recorded as text ("U/A albumin negative"): kept as NA,
# so every UPCR analysis is restricted to patients.
meta$upcr <- suppressWarnings(as.numeric(meta$upcr_raw))
meta$log10_upcr <- log10(pmax(meta$upcr, 0.01))
meta$patient <- meta$group != "Control"
say("Samples: %d; UPCR non-numeric for %d samples (%s)", nrow(meta), sum(is.na(meta$upcr)),
    paste(unique(meta$upcr_raw[is.na(meta$upcr)]), collapse = "; "))

sm <- readLines(file.path(data_dir, "GSE308560_series_matrix.txt"), warn = FALSE)
tb <- grep("^!series_matrix_table_begin", sm)
te <- grep("^!series_matrix_table_end", sm)
npx_dt <- fread(text = sm[(tb + 1):(te - 1)])
rm(sm)

# header = TRUE: the sample column names are numeric IDs, which fools
# fread's header detection.
raw <- fread(file.path(data_dir, "GSE308560_Olink_raw_count_data_for_GEO.csv"), header = TRUE)
ann <- raw[, .(OID = ID_REF, UniProt, Assay)]
control_oids <- ann$OID[grepl("_control_[0-9]+$", ann$Assay)]

npx_all <- as.matrix(npx_dt[, -1])
rownames(npx_all) <- npx_dt$ID_REF
npx_all <- npx_all[, meta$gsm]
keep <- !rownames(npx_all) %in% control_oids
npx <- npx_all[keep, ]
rownames(npx) <- ann$Assay[match(rownames(npx), ann$OID)]
stopifnot(!anyNA(rownames(npx)), !anyDuplicated(rownames(npx)))
say("NPX: %d proteins x %d samples (%d internal control assays dropped); missing values: %d",
    nrow(npx), ncol(npx), sum(!keep), sum(is.na(npx)))

# Raw counts, aligned to GSM order by the correlation-based map from the
# earlier Python run (raw columns are anonymised IDs).
map_path <- file.path(data_dir, "results_protein", "raw_count_column_to_gsm.csv")
raw_counts <- NULL
if (file.exists(map_path)) {
  rmap <- fread(map_path)
  rc <- as.matrix(raw[, as.character(rmap$raw_id), with = FALSE])
  rownames(rc) <- raw$Assay
  colnames(rc) <- rmap$gsm
  raw_counts <- rc[, meta$gsm]
  say("Raw counts aligned to GSM using %s (median r_best = %.2f)",
      basename(map_path), median(rmap$r_best))
} else {
  say("No raw-count -> GSM map found; skipping raw-count QC (section 6)")
}
md$n <- list(samples = ncol(npx), proteins = nrow(npx))

# ------------------------------------------------------------------------------
section("1. Metadata audit and Table 1")

fmt_med <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) return("-")
  q <- quantile(x, c(0.25, 0.5, 0.75))
  sprintf("%.1f [%.1f-%.1f]", q[2], q[1], q[3])
}
table1 <- list()
for (v in c("age", "egfr", "upcr")) {
  vals <- tapply(meta[[v]], meta$group, fmt_med)
  p <- kruskal.test(meta[[v]] ~ meta$group)$p.value
  table1[[v]] <- data.frame(variable = paste(v, "median [IQR]"), t(vals), p_value = p,
                            test = "Kruskal-Wallis", check.names = FALSE)
}
for (v in c("sex", "hypertension", "diabetes", "immunosuppressant", "batch", "cohort",
            "center", "bridge")) {
  tab <- table(meta[[v]], meta$group)
  p <- if (nrow(tab) > 1) fisher.test(tab, simulate.p.value = TRUE, B = 1e4)$p.value else NA
  for (lev in rownames(tab)) {
    pct <- sprintf("%d (%.0f%%)", tab[lev, ], 100 * tab[lev, ] / colSums(tab))
    table1[[paste(v, lev)]] <- data.frame(variable = paste0(v, " = ", lev),
                                          t(setNames(pct, colnames(tab))), p_value = p,
                                          test = "Fisher (simulated)", check.names = FALSE)
  }
}
table1 <- do.call(rbind, table1)
n_row <- data.frame(variable = "n", t(as.character(table(meta$group))), p_value = NA,
                    test = "", check.names = FALSE)
names(n_row) <- names(table1)
table1 <- rbind(n_row, table1)
write.csv(table1, out("table1_by_group.csv"), row.names = FALSE)
print(table1[, -ncol(table1)], row.names = FALSE)

design_tab <- as.data.frame(xtabs(~ cohort + center + batch + group, meta))
design_tab <- design_tab[design_tab$Freq > 0, ]
write.csv(design_tab, out("design_cohort_center_batch_group.csv"), row.names = FALSE)

flags <- c(
  sprintf("All %d controls come from a single center (AJH); no patient comes from AJH, so center and control status are fully confounded.",
          sum(meta$group == "Control")),
  sprintf("batch2 contains only validation-cohort patients (%d); batch1 holds every control and every discovery patient. Batch, cohort and center are therefore not separable.",
          sum(meta$batch == "batch2")),
  "UPCR is text ('U/A albumin negative') for all controls; treated as missing.",
  sprintf("Hypertension = Yes in %s; it is 'No' for every IgAN patient and control, which looks like a recording artefact.",
          paste(sprintf("%s %d/%d", GROUPS, tapply(meta$hypertension == "Yes", meta$group, sum),
                        as.integer(table(meta$group))), collapse = ", ")),
  sprintf("Diabetes (%d) and immunosuppressant use (%d) are too rare to adjust for.",
          sum(meta$diabetes == "Yes"), sum(meta$immunosuppressant == "Yes")),
  sprintf("Bridge samples: %d flagged, all in batch1; their batch2 replicate measurements are not in GEO, so bridge reproducibility cannot be checked.",
          sum(meta$bridge == "Yes"))
)
md$flags <- flags
for (f in flags) say("- %s", f)

p_design <- ggplot(design_tab, aes(group, center, fill = Freq)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = Freq), size = 3) +
  facet_grid(. ~ cohort + batch, scales = "free_x", space = "free_x") +
  scale_fill_gradient(low = "#dbe9fa", high = "#1a5aa6", guide = "none") +
  labs(title = "Samples by center, cohort, batch and group", x = NULL, y = NULL)
clin_long <- rbind(
  data.frame(group = meta$group, var = "Age (years)", value = meta$age),
  data.frame(group = meta$group, var = "eGFR (mL/min/1.73m2)", value = meta$egfr),
  data.frame(group = meta$group, var = "UPCR (g/g, log scale)", value = meta$upcr)
)
p_clin <- ggplot(clin_long[!is.na(clin_long$value), ], aes(group, value, colour = group)) +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  geom_jitter(width = 0.15, size = 0.8, alpha = 0.6) +
  facet_wrap(~ var, scales = "free_y") +
  scale_colour_manual(values = GROUP_COLS, guide = "none") +
  labs(title = "Clinical variables by group (UPCR missing for controls)", x = NULL, y = NULL)
save_plot(p_design / p_clin, "01_metadata_overview.png", 10, 8)

# ------------------------------------------------------------------------------
section("2. Sample-level QC")

qs <- t(apply(npx, 2, quantile, c(0.05, 0.25, 0.5, 0.75, 0.95)))
qc <- data.frame(meta[, c("gsm", "group", "cohort", "batch", "center")],
                 median_npx = qs[, 3], iqr_npx = qs[, 4] - qs[, 2])
cmat <- cor(npx)
qc$mean_cor <- (colSums(cmat) - 1) / (ncol(cmat) - 1)

pca_all <- prcomp(t(npx), center = TRUE, scale. = TRUE)
k <- 10
sc <- scale(pca_all$x[, 1:k])
qc$pca_dist <- sqrt(rowSums(sc^2))
mad_flag <- function(x, dir) {
  z <- (x - median(x)) / mad(x)
  if (dir == "low") z < -3 else z > 3
}
qc$flag_median <- mad_flag(qc$median_npx, "low") | mad_flag(qc$median_npx, "high")
qc$flag_mean_cor <- mad_flag(qc$mean_cor, "low")
qc$flag_pca_dist <- mad_flag(qc$pca_dist, "high")
qc$any_flag <- qc$flag_median | qc$flag_mean_cor | qc$flag_pca_dist
write.csv(qc, out("qc_sample_metrics.csv"), row.names = FALSE)
say("Samples flagged as possible outliers (|robust z| > 3 on median NPX, mean correlation or PCA distance): %d",
    sum(qc$any_flag))
if (any(qc$any_flag)) print(qc[qc$any_flag, c("gsm", "group", "batch", "median_npx", "mean_cor", "pca_dist")],
                            row.names = FALSE)
md$outliers <- qc[qc$any_flag, c("gsm", "group", "batch")]

ord <- order(meta$group, meta$batch, qc$median_npx)
box_df <- data.frame(sample = factor(meta$gsm, levels = meta$gsm[ord]), group = meta$group,
                     ymin = qs[, 1], lower = qs[, 2], middle = qs[, 3], upper = qs[, 4], ymax = qs[, 5])
p_box <- ggplot(box_df, aes(sample, ymin = ymin, lower = lower, middle = middle,
                            upper = upper, ymax = ymax, fill = group)) +
  geom_boxplot(stat = "identity", linewidth = 0.15, colour = "grey30") +
  scale_fill_manual(values = GROUP_COLS) +
  labs(title = "Per-sample NPX distribution (whiskers 5th-95th percentile)",
       x = "Samples, ordered by group, batch, median", y = "NPX", fill = "Group") +
  theme(axis.text.x = element_blank(), panel.grid.major.x = element_blank())
p_cor <- ggplot(qc, aes(median_npx, mean_cor, colour = group, shape = group)) +
  geom_point(size = 2) +
  geom_text_repel(data = qc[qc$any_flag, ], aes(label = gsm), size = 2.5, colour = "black") +
  scale_colour_manual(values = GROUP_COLS) + scale_shape_manual(values = GROUP_SHAPES) +
  labs(title = "Sample QC: median NPX vs mean correlation to other samples",
       x = "Median NPX", y = "Mean Pearson r to other samples", colour = "Group", shape = "Group")
save_plot(p_box / p_cor, "02_qc_sample_distributions.png", 11, 8)

ann_col <- data.frame(Group = meta$group, Batch = meta$batch, Cohort = meta$cohort,
                      row.names = meta$gsm)
ann_colours <- list(Group = GROUP_COLS,
                    Batch = c(batch1 = "#52514e", batch2 = "#c3c2b7"),
                    Cohort = COHORT_COLS)
pheatmap(cmat, annotation_col = ann_col, annotation_row = ann_col, annotation_colors = ann_colours,
         show_rownames = FALSE, show_colnames = FALSE, clustering_method = "average",
         color = colorRampPalette(c("#f7fbff", "#6baed6", "#08306b"))(100),
         main = "Sample-sample Pearson correlation (all proteins)",
         filename = out("02_qc_sample_correlation_heatmap.png"), width = 10, height = 9)

# ------------------------------------------------------------------------------
section("3. Global structure: PCA, variance partitioning, clustering")

ve <- 100 * pca_all$sdev^2 / sum(pca_all$sdev^2)
pc_df <- data.frame(meta, PC1 = pca_all$x[, 1], PC2 = pca_all$x[, 2], PC3 = pca_all$x[, 3])
pc_lab <- function(i) sprintf("PC%d (%.1f%%)", i, ve[i])
pca_panel <- function(var, title, continuous = FALSE) {
  p <- ggplot(pc_df, aes(PC1, PC2, colour = .data[[var]])) +
    geom_point(size = 1.4, alpha = 0.85) +
    labs(title = title, x = pc_lab(1), y = pc_lab(2), colour = NULL)
  if (continuous) p + scale_colour_gradient(low = "#dbe9fa", high = "#08306b", na.value = "grey80")
  else p
}
p_pcs <- (pca_panel("group", "Disease group") + aes(shape = group) +
            scale_colour_manual(values = GROUP_COLS) + scale_shape_manual(values = GROUP_SHAPES) +
            labs(shape = NULL)) +
  (pca_panel("batch", "Batch") + scale_colour_manual(values = c(batch1 = "#2a78d6", batch2 = "#eb6834"))) +
  (pca_panel("cohort", "Cohort") + scale_colour_manual(values = COHORT_COLS)) +
  (pca_panel("center", "Center") + aes(shape = center) + labs(shape = NULL) +
     scale_colour_manual(values = c(AJH = "#2a78d6", SNUH = "#eb6834", BRM = "#1baf7a",
                                    DSM = "#eda100", KNU = "#e87ba4", SSV = "#6250d6"))) +
  (pca_panel("sex", "Sex") + scale_colour_manual(values = c(F = "#2a78d6", M = "#eb6834"))) +
  pca_panel("age", "Age", TRUE) +
  pca_panel("egfr", "eGFR", TRUE) +
  pca_panel("log10_upcr", "log10 UPCR (patients)", TRUE) +
  plot_layout(ncol = 4) +
  plot_annotation(title = "PCA of all proteins (scaled NPX), coloured by each covariate")
save_plot(p_pcs, "03_pca_all_proteins_by_covariate.png", 16, 8)

# How much of each of the first 10 PCs is explained by each covariate (R^2)
pc_vars <- c("group", "batch", "cohort", "center", "sex", "age", "egfr", "log10_upcr",
             "hypertension", "immunosuppressant")
pc_r2 <- expand.grid(PC = paste0("PC", 1:10), variable = pc_vars, stringsAsFactors = FALSE)
pc_r2$r2 <- mapply(function(pc, v) {
  d <- data.frame(y = pca_all$x[, pc], x = meta[[v]])
  summary(lm(y ~ x, d))$r.squared
}, pc_r2$PC, pc_r2$variable)
pc_r2$PC <- factor(pc_r2$PC, levels = paste0("PC", 1:10),
                   labels = sprintf("PC%d\n%.1f%%", 1:10, ve[1:10]))
pc_r2$variable <- factor(pc_r2$variable, levels = rev(pc_vars))
write.csv(pc_r2, out("pca_covariate_r2.csv"), row.names = FALSE)
p_pcr2 <- ggplot(pc_r2, aes(PC, variable, fill = r2)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = ifelse(r2 >= 0.05, sprintf("%.2f", r2), "")), size = 2.8,
            colour = ifelse(pc_r2$r2 > 0.5, "white", "black")) +
  scale_fill_gradient(low = "#f7fbff", high = "#08306b", limits = c(0, 1), name = "R²") +
  labs(title = "Variance of each principal component explained by each covariate",
       subtitle = "R² from a univariate linear model; log10_upcr uses patients only", x = NULL, y = NULL)
save_plot(p_pcr2, "03_pca_covariate_r2_heatmap.png", 9, 5)

# Per-protein variance partitioning: partial R² of each term = drop in
# explained variance when that term is removed from the full linear model.
# Center is omitted because it is collinear with control status and batch.
partial_r2 <- function(Y, df, formula) {
  X <- model.matrix(formula, df)
  assign <- attr(X, "assign")
  terms <- attr(terms(formula), "term.labels")
  Yc <- sweep(Y, 2, colMeans(Y))
  tss <- colSums(Yc^2)
  rss_full <- colSums(qr.resid(qr(X), Y)^2)
  res <- sapply(seq_along(terms), function(i) {
    Xr <- X[, assign != i, drop = FALSE]
    (colSums(qr.resid(qr(Xr), Y)^2) - rss_full) / tss
  })
  colnames(res) <- terms
  cbind(res, residual = rss_full / tss)
}
vp_all <- partial_r2(t(npx), meta, ~ group + batch + age + sex + egfr)
pt <- meta$patient
meta_pt <- droplevels(meta[pt, ])
vp_pt <- partial_r2(t(npx[, pt]), meta_pt,
                    ~ group + batch + age + sex + egfr + log10_upcr + immunosuppressant)
vp_out <- data.frame(protein = rownames(npx),
                     setNames(as.data.frame(vp_all), paste0("all_", colnames(vp_all))),
                     setNames(as.data.frame(vp_pt), paste0("patients_", colnames(vp_pt))))
write.csv(vp_out, out("variance_partition_per_protein.csv"), row.names = FALSE)
vp_long <- rbind(
  data.frame(model = "All samples\n~ group + batch + age + sex + eGFR",
             term = rep(colnames(vp_all), each = nrow(vp_all)), r2 = as.vector(vp_all)),
  data.frame(model = "Patients only\n~ group + batch + age + sex + eGFR + log UPCR + IS",
             term = rep(colnames(vp_pt), each = nrow(vp_pt)), r2 = as.vector(vp_pt))
)
vp_long$term <- factor(vp_long$term, levels = c("group", "egfr", "log10_upcr", "age", "sex",
                                                "batch", "immunosuppressant", "residual"))
vp_med <- aggregate(r2 ~ model + term, vp_long, median)
p_vp <- ggplot(vp_long[vp_long$term != "residual", ], aes(term, 100 * r2)) +
  geom_violin(fill = "#dbe9fa", colour = "#2a78d6", scale = "width", linewidth = 0.3) +
  geom_boxplot(width = 0.12, outlier.size = 0.3, linewidth = 0.3) +
  facet_wrap(~ model) +
  labs(title = "Per-protein partial variance explained by each covariate",
       x = NULL, y = "Partial R² (%)") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_plot(p_vp, "03_variance_partition.png", 11, 5)
say("Median per-protein partial R² (all samples): %s",
    paste(sprintf("%s=%.3f", colnames(vp_all), apply(vp_all, 2, median)), collapse = ", "))
say("Proteins where disease group explains more variance than batch+age+sex+eGFR combined: %d",
    sum(vp_all[, "group"] > rowSums(vp_all[, c("batch", "age", "sex", "egfr")])))
md$vp_median <- apply(vp_all, 2, median)

top_var <- names(sort(apply(npx, 1, sd), decreasing = TRUE))[1:500]
z_top <- t(scale(t(npx[top_var, ])))
z_top[z_top > 3] <- 3; z_top[z_top < -3] <- -3
ann_col2 <- data.frame(Group = meta$group, Batch = meta$batch, Sex = meta$sex, row.names = meta$gsm)
pheatmap(z_top, annotation_col = ann_col2,
         annotation_colors = c(ann_colours, list(Sex = c(F = "#c3c2b7", M = "#52514e"))),
         show_rownames = FALSE, show_colnames = FALSE, clustering_method = "ward.D2",
         color = colorRampPalette(c("#2a78d6", "#f2f2f0", "#e34948"))(101),
         breaks = seq(-3, 3, length.out = 102),
         main = "500 most variable proteins (row z-score, Ward clustering)",
         filename = out("03_heatmap_top500_variable.png"), width = 10, height = 9)

# ------------------------------------------------------------------------------
section("4. Clinical associations")

spearman_all <- function(M, x) {
  ok <- !is.na(x)
  rx <- rank(x[ok])
  rM <- t(apply(M[, ok], 1, rank))
  r <- as.vector(cor(t(rM), rx))
  n <- sum(ok)
  tstat <- r * sqrt((n - 2) / (1 - r^2))
  p <- 2 * pt(-abs(tstat), n - 2)
  data.frame(rho = r, p = p, fdr = p.adjust(p, "BH"))
}
clin <- data.frame(protein = rownames(npx))
for (v in c("egfr", "age")) {
  s <- spearman_all(npx, meta[[v]])
  clin[paste0(v, c("_rho", "_p", "_fdr"))] <- s
}
s <- spearman_all(npx[, pt], meta$log10_upcr[pt])
clin[c("upcr_patients_rho", "upcr_patients_p", "upcr_patients_fdr")] <- s
write.csv(clin, out("clinical_correlations_per_protein.csv"), row.names = FALSE)
md$clin <- c(egfr = sum(clin$egfr_fdr < 0.05), upcr = sum(clin$upcr_patients_fdr < 0.05),
             age = sum(clin$age_fdr < 0.05))
say("Proteins with FDR < 0.05: eGFR %d, log UPCR (patients) %d, age %d",
    md$clin["egfr"], md$clin["upcr"], md$clin["age"])

top_egfr <- head(clin$protein[order(clin$egfr_p)], 6)
top_upcr <- head(clin$protein[order(clin$upcr_patients_p)], 6)
scatter_long <- function(prots, var, label) {
  d <- do.call(rbind, lapply(prots, function(g)
    data.frame(protein = g, x = meta[[var]], npx = npx[g, ], group = meta$group)))
  d$protein <- factor(d$protein, levels = prots)
  ggplot(d[!is.na(d$x), ], aes(x, npx, colour = group, shape = group)) +
    geom_point(size = 1, alpha = 0.7) +
    facet_wrap(~ protein, scales = "free_y", nrow = 1) +
    scale_colour_manual(values = GROUP_COLS) + scale_shape_manual(values = GROUP_SHAPES) +
    labs(x = label, y = "NPX", colour = "Group", shape = "Group")
}
rho_long <- rbind(data.frame(var = "eGFR (all samples)", rho = clin$egfr_rho),
                  data.frame(var = "log10 UPCR (patients)", rho = clin$upcr_patients_rho),
                  data.frame(var = "Age (all samples)", rho = clin$age_rho))
p_rho <- ggplot(rho_long, aes(rho)) +
  geom_histogram(bins = 60, fill = "#2a78d6", colour = "white", linewidth = 0.1) +
  facet_wrap(~ var) +
  labs(title = "Distribution of per-protein Spearman correlations", x = "Spearman rho", y = "Proteins")
p_clin_sc <- p_rho /
  (scatter_long(top_egfr, "egfr", "eGFR") + ggtitle("Top eGFR-associated proteins")) /
  (scatter_long(top_upcr, "log10_upcr", "log10 UPCR") + ggtitle("Top UPCR-associated proteins (patients)")) +
  plot_layout(guides = "collect")
save_plot(p_clin_sc, "04_clinical_associations.png", 13, 10)

# Sex check: score from the strongest sex-differential proteins; samples whose
# score falls on the other sex's side may be mislabelled or mixed up.
fit_sex <- eBayes(lmFit(npx, model.matrix(~ sex, meta)))
tt_sex <- topTable(fit_sex, coef = "sexM", number = Inf)
sex_up <- head(rownames(tt_sex)[tt_sex$logFC > 0], 5)
sex_dn <- head(rownames(tt_sex)[tt_sex$logFC < 0], 5)
zz <- t(scale(t(npx[c(sex_up, sex_dn), ])))
meta$sex_score <- colMeans(zz[sex_up, , drop = FALSE]) - colMeans(zz[sex_dn, , drop = FALSE])
cut_sex <- mean(tapply(meta$sex_score, meta$sex, mean))
meta$sex_pred <- ifelse(meta$sex_score > cut_sex, "M", "F")
sex_mismatch <- meta[meta$sex_pred != meta$sex, c("gsm", "group", "sex", "sex_score")]
write.csv(tt_sex, out("sex_differential_proteins.csv"))
say("Sex markers (M-up: %s; F-up: %s); possible sex mismatches: %d",
    paste(sex_up, collapse = ","), paste(sex_dn, collapse = ","), nrow(sex_mismatch))
if (nrow(sex_mismatch)) print(sex_mismatch, row.names = FALSE)
md$sex <- list(up = sex_up, dn = sex_dn, mismatch = sex_mismatch)
p_sex <- ggplot(meta, aes(sex, sex_score, colour = sex)) +
  geom_hline(yintercept = cut_sex, linetype = 2, colour = "grey50") +
  geom_jitter(width = 0.2, size = 1.5) +
  geom_text_repel(data = sex_mismatch, aes(label = gsm), colour = "black", size = 2.5) +
  scale_colour_manual(values = c(F = "#2a78d6", M = "#eb6834"), guide = "none") +
  labs(title = "Sex check from plasma proteins",
       subtitle = sprintf("Score = mean z(%s) - mean z(%s)", paste(sex_up, collapse = ", "),
                          paste(sex_dn, collapse = ", ")),
       x = "Recorded sex", y = "Protein sex score")
save_plot(p_sex, "04_sex_check.png", 7, 5)

# ------------------------------------------------------------------------------
section("5. Differential abundance (limma)")

run_limma <- function(M, df, formula, coef) {
  fit <- eBayes(lmFit(M, model.matrix(formula, df)))
  tt <- topTable(fit, coef = coef, number = Inf, sort.by = "none")
  data.frame(protein = rownames(M), logFC = tt$logFC, p = tt$P.Value, fdr = tt$adj.P.Val)
}
de <- list()
for (d in DISEASES) {
  df <- meta
  df$target <- factor(df$group == d, levels = c(FALSE, TRUE))
  de[[paste(d, "vs_rest_unadj")]] <- data.frame(comparison = paste(d, "vs rest"), adjusted = FALSE,
    run_limma(npx, df, ~ target, "targetTRUE"))
  de[[paste(d, "vs_rest_adj")]] <- data.frame(comparison = paste(d, "vs rest"), adjusted = TRUE,
    run_limma(npx, df, ~ target + batch + age + sex + egfr, "targetTRUE"))
  sub <- df$group %in% c(d, "Control")
  de[[paste(d, "vs_ctrl_adj")]] <- data.frame(comparison = paste(d, "vs Control"), adjusted = TRUE,
    run_limma(npx[, sub], droplevels(df[sub, ]), ~ target + age + sex + egfr, "targetTRUE"))
}
de_all <- do.call(rbind, de)
rownames(de_all) <- NULL
write.csv(de_all, out("differential_abundance_limma.csv"), row.names = FALSE)
de_summary <- aggregate(cbind(n_fdr05 = fdr < 0.05, n_up = fdr < 0.05 & logFC > 0,
                              n_down = fdr < 0.05 & logFC < 0) ~ comparison + adjusted,
                        de_all, sum)
write.csv(de_summary, out("differential_abundance_summary.csv"), row.names = FALSE)
print(de_summary, row.names = FALSE)
md$de_summary <- de_summary
say("Adjusted models include batch, age, sex and eGFR (disease vs Control: age, sex, eGFR; all controls are batch1).")

vol <- de_all[de_all$adjusted & grepl("vs rest", de_all$comparison), ]
vol$sig <- ifelse(vol$fdr < 0.05, ifelse(vol$logFC > 0, "Up", "Down"), "n.s.")
vol_lab <- do.call(rbind, lapply(split(vol, vol$comparison), function(x) head(x[order(x$p), ], 8)))
p_vol <- ggplot(vol, aes(logFC, -log10(p), colour = sig)) +
  geom_point(size = 0.6, alpha = 0.6) +
  geom_text_repel(data = vol_lab, aes(label = protein), size = 2.4, colour = "black",
                  max.overlaps = 20, segment.size = 0.2) +
  facet_wrap(~ comparison, nrow = 1) +
  scale_colour_manual(values = c(Up = "#e34948", Down = "#2a78d6", n.s. = "grey75")) +
  labs(title = "One-vs-rest differential abundance (limma, adjusted for batch, age, sex, eGFR)",
       x = "log2 fold change (NPX difference)", y = "-log10 P", colour = "FDR < 0.05")
save_plot(p_vol, "05_volcano_one_vs_rest_adjusted.png", 16, 4.8)

# Overlap with the paper's one-vs-rest DEPs (Table S2, Wilcoxon, unadjusted)
s2_path <- file.path(data_dir, "jsn_2026_03_02_sehoon_1_sdc2.xlsx")
if (file.exists(s2_path)) {
  # Explicit range: readxl otherwise drops the sheets' empty first column
  s2 <- suppressMessages(read_excel(s2_path, range = cell_cols("B:E"), col_names = FALSE,
                                    .name_repair = "minimal"))
  s2 <- data.frame(group = s2[[1]], protein = s2[[2]], fdr = suppressWarnings(as.numeric(s2[[4]])))
  s2 <- s2[s2$group %in% GROUPS & !is.na(s2$fdr), ]
  overlap <- do.call(rbind, lapply(DISEASES, function(d) {
    paper <- unique(s2$protein[s2$group == d & s2$fdr < 0.05])
    ours <- de_all$protein[de_all$comparison == paste(d, "vs rest") & !de_all$adjusted &
                             de_all$fdr < 0.05]
    data.frame(group = d, paper_n = length(paper), ours_unadj_n = length(ours),
               overlap = length(intersect(paper, ours)),
               jaccard = length(intersect(paper, ours)) / max(1, length(union(paper, ours))))
  }))
  write.csv(overlap, out("dep_overlap_with_paper_tableS2.csv"), row.names = FALSE)
  print(overlap, row.names = FALSE)
  md$overlap <- overlap
}

# Discovery vs validation reproducibility of one-vs-rest effects
conc <- do.call(rbind, lapply(DISEASES, function(d) {
  res <- lapply(levels(meta$cohort), function(co) {
    s <- meta$cohort == co
    df <- meta[s, ]
    df$target <- factor(df$group == d, levels = c(FALSE, TRUE))
    run_limma(npx[, s], df, ~ target, "targetTRUE")
  })
  data.frame(disease = d, protein = rownames(npx), logFC_disc = res[[1]]$logFC,
             fdr_disc = res[[1]]$fdr, logFC_val = res[[2]]$logFC, fdr_val = res[[2]]$fdr)
}))
write.csv(conc, out("discovery_vs_validation_logFC.csv"), row.names = FALSE)
conc_stats <- do.call(rbind, lapply(split(conc, conc$disease), function(x) {
  sig <- x$fdr_disc < 0.05
  data.frame(disease = x$disease[1], r_all = cor(x$logFC_disc, x$logFC_val),
             n_sig_disc = sum(sig),
             r_sig_disc = if (sum(sig) > 2) cor(x$logFC_disc[sig], x$logFC_val[sig]) else NA,
             sign_agree_sig = if (any(sig)) mean(sign(x$logFC_disc[sig]) == sign(x$logFC_val[sig])) else NA)
}))
write.csv(conc_stats, out("discovery_vs_validation_concordance.csv"), row.names = FALSE)
print(conc_stats, row.names = FALSE)
md$conc <- conc_stats
conc$sig <- ifelse(conc$fdr_disc < 0.05, "FDR < 0.05 in discovery", "other")
p_conc <- ggplot(conc[order(conc$sig == "other", decreasing = TRUE), ],
                 aes(logFC_disc, logFC_val, colour = sig)) +
  geom_hline(yintercept = 0, colour = "grey70") + geom_vline(xintercept = 0, colour = "grey70") +
  geom_point(size = 0.6, alpha = 0.6) +
  geom_abline(linetype = 2, colour = "grey40") +
  geom_text(data = conc_stats, aes(x = -Inf, y = Inf, label = sprintf("r = %.2f", r_all)),
            hjust = -0.1, vjust = 1.5, size = 3, inherit.aes = FALSE) +
  facet_wrap(~ disease, nrow = 1) +
  scale_colour_manual(values = c("FDR < 0.05 in discovery" = "#eb6834", other = "grey75")) +
  labs(title = "One-vs-rest effect sizes: discovery vs validation cohort",
       x = "log2 FC, discovery", y = "log2 FC, validation", colour = NULL) +
  theme(legend.position = "bottom")
save_plot(p_conc, "05_discovery_vs_validation_concordance.png", 15, 4.5)
say("Pathway enrichment not run: clusterProfiler/fgsea are not installed. The paper's GO results are in Table S8 (sdc8).")

# ------------------------------------------------------------------------------
section("6. Raw counts vs NPX")

if (!is.null(raw_counts)) {
  prot_counts <- raw_counts[rownames(npx), ]
  ext <- raw_counts[grepl("^Extension_control", rownames(raw_counts)), ]
  rq <- data.frame(meta[, c("gsm", "group", "batch")],
                   total_reads = colSums(prot_counts),
                   ext_ctrl_median = apply(ext, 2, median),
                   frac_low = colMeans(prot_counts <= 10))
  write.csv(rq, out("raw_count_sample_metrics.csv"), row.names = FALSE)
  low_frac <- rowMeans(prot_counts <= 10)
  rho_raw <- vapply(rownames(npx), function(g) suppressWarnings(
    cor(log2(prot_counts[g, ] + 1), npx[g, ], method = "spearman")), numeric(1))
  rp <- data.frame(protein = rownames(npx), median_count = apply(prot_counts, 1, median),
                   frac_samples_count_le10 = low_frac, spearman_rawcount_vs_npx = rho_raw)
  write.csv(rp, out("raw_count_protein_metrics.csv"), row.names = FALSE)
  md$raw <- c(low50 = sum(low_frac > 0.5), med_rho = median(rho_raw, na.rm = TRUE))
  say("Proteins with raw count <= 10 in >50%% of samples (likely near detection limit): %d",
      md$raw["low50"])
  say("Median per-protein Spearman(log2 raw count, NPX): %.2f", md$raw["med_rho"])
  p_raw1 <- ggplot(rq, aes(group, total_reads / 1e6, colour = batch)) +
    geom_boxplot(outlier.shape = NA, position = position_dodge(0.8), width = 0.6) +
    geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8), size = 0.8) +
    scale_colour_manual(values = c(batch1 = "#2a78d6", batch2 = "#eb6834")) +
    labs(title = "Total protein reads per sample", x = NULL, y = "Reads (millions)", colour = "Batch")
  p_raw2 <- ggplot(rp, aes(log10(median_count + 1), spearman_rawcount_vs_npx)) +
    geom_point(size = 0.5, alpha = 0.4, colour = "#2a78d6") +
    labs(title = "Per-protein agreement of raw counts with NPX",
         x = "log10(median raw count + 1)", y = "Spearman rho, log2 count vs NPX")
  save_plot(p_raw1 + p_raw2, "06_raw_counts_vs_npx.png", 12, 4.5)
}

# ------------------------------------------------------------------------------
section("7. Published protein panel (Table S3A, model without clinical variables)")

s3 <- suppressMessages(read_excel(file.path(data_dir, "jsn_2026_03_02_sehoon_1_sdc3.xlsx"),
                                  sheet = "Without Clinical", range = cell_cols("B:G"),
                                  col_names = FALSE, .name_repair = "minimal"))
s3 <- as.data.frame(s3)
s3 <- s3[!is.na(suppressWarnings(as.numeric(s3[[2]]))), ]
coefs <- sapply(s3[, 2:6], as.numeric)
rownames(coefs) <- s3[[1]]
colnames(coefs) <- GROUPS
panel <- rownames(coefs)
stopifnot(all(panel %in% rownames(npx)))
say("Panel: %d proteins, all found in the NPX matrix", length(panel))
write.csv(data.frame(protein = panel, coefs, check.names = FALSE), out("panel_coefficients_tableS3A.csv"),
          row.names = FALSE)
md$panel_n <- length(panel)

# Standardise with discovery-cohort mean and SD, as a model trained on
# discovery would; validation is then scored without peeking at its own scale.
disc <- meta$cohort == "discovery"
mu <- rowMeans(npx[panel, disc])
sdv <- apply(npx[panel, disc], 1, sd)
Zp <- t((npx[panel, ] - mu) / sdv)            # samples x panel proteins

# 7a. Heatmap of the panel across all samples, ordered by group then cohort
col_ord <- order(meta$group, meta$cohort)
zh <- t(Zp)[, col_ord]
zh[zh > 3] <- 3; zh[zh < -3] <- -3
ann_row <- data.frame(`Strongest class` = factor(GROUPS[apply(abs(coefs), 1, which.max)], levels = GROUPS),
                      check.names = FALSE, row.names = panel)
gaps <- cumsum(table(meta$group))[-length(GROUPS)]
pheatmap(zh, cluster_cols = FALSE, gaps_col = gaps, cluster_rows = TRUE,
         clustering_method = "ward.D2",
         annotation_col = ann_col[col_ord, c("Group", "Cohort")], annotation_row = ann_row,
         annotation_colors = list(Group = GROUP_COLS, Cohort = COHORT_COLS,
                                  `Strongest class` = GROUP_COLS),
         show_colnames = FALSE, fontsize_row = 5.5,
         color = colorRampPalette(c("#2a78d6", "#f2f2f0", "#e34948"))(101),
         breaks = seq(-3, 3, length.out = 102),
         main = sprintf("%d-protein panel (z-score vs discovery), samples grouped by disease", length(panel)),
         filename = out("07a_panel_heatmap_all_samples.png"), width = 12, height = 11)

# 7b. Group separation: PCA and silhouette, panel vs all proteins vs random panels
pca_on <- function(Z, fit_rows) {
  p <- prcomp(Z[fit_rows, ], center = FALSE, scale. = FALSE)
  list(x = Z %*% p$rotation[, 1:2], ve = 100 * p$sdev^2 / sum(p$sdev^2))
}
Z_all_disc <- t((npx - rowMeans(npx[, disc])) / apply(npx[, disc], 1, sd))
rand_panel <- sample(setdiff(rownames(npx), panel), length(panel))
sets <- list(`All 5,414 proteins` = Z_all_disc,
             `Published panel` = Zp,
             `Random proteins (same size)` = Z_all_disc[, rand_panel])
pca_df <- do.call(rbind, lapply(names(sets), function(nm) {
  p <- pca_on(sets[[nm]], disc)
  data.frame(set = sprintf("%s\nPC1 %.1f%%, PC2 %.1f%%", nm, p$ve[1], p$ve[2]),
             PC1 = p$x[, 1], PC2 = p$x[, 2], group = meta$group, cohort = meta$cohort)
}))
pca_df$set <- factor(pca_df$set, levels = unique(pca_df$set))
p_pca_panel <- ggplot(pca_df, aes(PC1, PC2, colour = group, shape = group)) +
  geom_point(size = 1.5, alpha = 0.85) +
  stat_ellipse(aes(group = group), level = 0.68, linewidth = 0.4, show.legend = FALSE) +
  facet_wrap(cohort ~ set, scales = "free", ncol = 3) +
  scale_colour_manual(values = GROUP_COLS) + scale_shape_manual(values = GROUP_SHAPES) +
  labs(title = "PCA fitted on the discovery cohort; validation samples projected onto the same axes",
       subtitle = "Ellipses: 68% normal contour per group. The panel was selected on discovery, so the validation row is the fair test.",
       colour = "Group", shape = "Group")
save_plot(p_pca_panel, "07b_panel_pca_vs_all_vs_random.png", 14, 8)

sil_mean <- function(Z, rows) {
  s <- silhouette(as.integer(meta$group[rows]), dist(Z[rows, ]))
  tapply(s[, "sil_width"], meta$group[rows], mean)
}
sil <- do.call(rbind, lapply(c("discovery", "validation"), function(co) {
  rows <- meta$cohort == co
  rand <- replicate(200, sil_mean(Z_all_disc[, sample(colnames(Z_all_disc), length(panel))], rows))
  pan <- sil_mean(Zp, rows)
  allp <- sil_mean(Z_all_disc, rows)
  data.frame(cohort = co, group = GROUPS, panel = pan, all_proteins = allp,
             random_mean = rowMeans(rand),
             random_q95 = apply(rand, 1, quantile, 0.95),
             panel_pct_rank = sapply(seq_along(GROUPS), function(i) mean(rand[i, ] < pan[i])))
}))
write.csv(sil, out("panel_silhouette_by_group.csv"), row.names = FALSE)
print(sil, row.names = FALSE, digits = 3)
md$sil <- sil
sil_long <- rbind(data.frame(sil[, 1:2], set = "Published panel", value = sil$panel),
                  data.frame(sil[, 1:2], set = "All proteins", value = sil$all_proteins),
                  data.frame(sil[, 1:2], set = "Random panels (mean of 200)", value = sil$random_mean))
sil_long$set <- factor(sil_long$set, levels = c("Published panel", "All proteins", "Random panels (mean of 200)"))
sil_long$group <- factor(sil_long$group, levels = GROUPS)
p_sil <- ggplot(sil_long, aes(group, value, fill = set)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  facet_wrap(~ cohort) +
  scale_fill_manual(values = c("Published panel" = "#2a78d6", "All proteins" = "#eb6834",
                               "Random panels (mean of 200)" = "#1baf7a")) +
  labs(title = "How tightly each disease group clusters (mean silhouette width)",
       subtitle = "Higher = samples closer to their own group than to the nearest other group; < 0 = overlaps another group",
       x = NULL, y = "Mean silhouette width", fill = NULL) +
  theme(legend.position = "bottom")
save_plot(p_sil, "07c_panel_silhouette_by_group.png", 10, 5)

# 7c. Apply the published coefficients. The paper's intercepts are not given,
# so we fit 5 class intercepts plus one shared scale on discovery with the
# coefficients held fixed (multinomial likelihood), then score validation.
lin <- Zp %*% coefs                          # samples x classes, linear scores
y <- as.integer(meta$group)
nll <- function(par) {
  b <- c(0, par[1:4]); s <- exp(par[5])
  eta <- sweep(s * lin[disc, ], 2, b, "+")
  lse <- log(rowSums(exp(eta - apply(eta, 1, max)))) + apply(eta, 1, max)
  -sum(eta[cbind(seq_along(y[disc]), y[disc])] - lse)
}
opt <- optim(rep(0, 5), nll, method = "BFGS")
b <- c(0, opt$par[1:4]); s_hat <- exp(opt$par[5])
eta <- sweep(s_hat * lin, 2, b, "+")
prob <- exp(eta - apply(eta, 1, max)); prob <- prob / rowSums(prob)
colnames(prob) <- GROUPS
meta$panel_pred <- factor(GROUPS[max.col(prob)], levels = GROUPS)
pred_out <- data.frame(meta[, c("gsm", "cohort", "group", "panel_pred")], round(prob, 4),
                       setNames(as.data.frame(lin), paste0("score_", GROUPS)))
write.csv(pred_out, out("panel_predictions_all_samples.csv"), row.names = FALSE)

perf <- do.call(rbind, lapply(levels(meta$cohort), function(co) {
  r <- meta$cohort == co
  do.call(rbind, lapply(GROUPS, function(g) {
    pos <- meta$group[r] == g
    data.frame(cohort = co, group = g, n = sum(pos),
               auroc_score = auroc(lin[r, g], pos),
               sensitivity = mean(meta$panel_pred[r][pos] == g),
               ppv = if (any(meta$panel_pred[r] == g)) mean(meta$group[r][meta$panel_pred[r] == g] == g) else NA)
  }))
}))
acc <- tapply(meta$panel_pred == meta$group, meta$cohort, mean)
bal_acc <- tapply(perf$sensitivity, perf$cohort, mean)
write.csv(perf, out("panel_performance_by_group.csv"), row.names = FALSE)
print(perf, row.names = FALSE, digits = 3)
say("Panel classifier accuracy: discovery %.3f (in-sample), validation %.3f; balanced accuracy: discovery %.3f, validation %.3f",
    acc["discovery"], acc["validation"], bal_acc["discovery"], bal_acc["validation"])
cm <- table(true = meta$group[!disc], predicted = meta$panel_pred[!disc])
write.csv(as.data.frame.matrix(cm), out("panel_validation_confusion_matrix.csv"))
print(cm)
md$perf <- perf; md$acc <- acc; md$bal_acc <- bal_acc; md$cm <- cm

score_long <- do.call(rbind, lapply(GROUPS, function(g)
  data.frame(score_for = paste(g, "score"), group = meta$group, cohort = meta$cohort, score = lin[, g])))
score_long$score_for <- factor(score_long$score_for, levels = paste(GROUPS, "score"))
auc_lab <- perf
auc_lab$score_for <- factor(paste(auc_lab$group, "score"), levels = levels(score_long$score_for))
auc_lab$label <- sprintf("%s AUROC %.2f", substr(auc_lab$cohort, 1, 4), auc_lab$auroc_score)
auc_lab <- aggregate(label ~ score_for, auc_lab, paste, collapse = "\n")
p_scores <- ggplot(score_long, aes(group, score, fill = cohort)) +
  geom_boxplot(outlier.size = 0.4, linewidth = 0.3, position = position_dodge(0.8), width = 0.7) +
  geom_text(data = auc_lab, aes(x = 0.5, y = Inf, label = label), inherit.aes = FALSE,
            hjust = 0, vjust = 1.2, size = 2.6) +
  facet_wrap(~ score_for, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = c(discovery = "#9ec5f0", validation = "#f4b393")) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.35))) +
  labs(title = "Panel signature score for each class, by true disease group",
       subtitle = "Score = sum(coefficient x z-scored NPX) using Table S3A. Each class's score should be highest in its own group; AUROC = one-vs-rest.",
       x = "True group", y = "Linear score", fill = "Cohort") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
save_plot(p_scores, "07d_panel_scores_by_group.png", 15, 5)

prob_long <- data.frame(gsm = rep(meta$gsm, length(GROUPS)), true = rep(meta$group, length(GROUPS)),
                        cohort = rep(meta$cohort, length(GROUPS)),
                        class = factor(rep(GROUPS, each = nrow(meta)), levels = rev(GROUPS)),
                        prob = as.vector(prob))
own <- prob[cbind(seq_len(nrow(meta)), as.integer(meta$group))]
prob_long$gsm <- factor(prob_long$gsm, levels = meta$gsm[order(meta$group, -own)])
# One strip per cohort so each row only has that cohort's samples on its axis
prob_strip <- function(co, subtitle) {
  ggplot(prob_long[prob_long$cohort == co, ], aes(gsm, prob, fill = class)) +
    geom_col(width = 1) +
    facet_grid(. ~ true, scales = "free_x", space = "free_x") +
    scale_fill_manual(values = GROUP_COLS, breaks = GROUPS) +
    scale_y_continuous(expand = c(0, 0), labels = scales::percent) +
    labs(subtitle = subtitle, x = NULL, y = "Predicted probability", fill = "Predicted class") +
    theme(axis.text.x = element_blank(), panel.grid = element_blank(), legend.position = "bottom")
}
p_prob <- prob_strip("discovery", "Discovery (in-sample: the panel was selected and fitted on these samples)") /
  prob_strip("validation", "Validation (held-out centers, batch 2)") +
  plot_layout(guides = "collect") +
  plot_annotation(title = "Panel-predicted class probabilities for every sample",
                  subtitle = "Columns = samples, grouped by true diagnosis; a sample is correct when its own colour fills most of the bar") &
  theme(legend.position = "bottom")
cm_df <- as.data.frame(prop.table(cm, 1))
cm_df$n <- as.vector(cm)
p_cm <- ggplot(cm_df, aes(predicted, true, fill = Freq)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%d\n(%.0f%%)", n, 100 * Freq)), size = 2.8,
            colour = ifelse(cm_df$Freq > 0.5, "white", "black")) +
  scale_fill_gradient(low = "#f7fbff", high = "#08306b", limits = c(0, 1), guide = "none") +
  scale_y_discrete(limits = rev(GROUPS)) +
  labs(title = sprintf("Validation confusion matrix (accuracy %.2f)", acc["validation"]),
       x = "Predicted", y = "True")
save_plot(p_prob, "07e_panel_probabilities_all_samples.png", 14, 8)
save_plot(p_cm, "07f_panel_validation_confusion_matrix.png", 5.5, 4.5)

# Panel proteins' dependence on kidney function: are they disease or eGFR markers?
panel_clin <- merge(data.frame(protein = panel), vp_out[, c("protein", "all_group", "all_egfr", "all_batch")])
panel_clin$egfr_rho <- clin$egfr_rho[match(panel_clin$protein, clin$protein)]
write.csv(panel_clin, out("panel_variance_partition.csv"), row.names = FALSE)
md$panel_vp <- c(group_med = median(panel_clin$all_group), egfr_med = median(panel_clin$all_egfr),
                 batch_med = median(panel_clin$all_batch),
                 n_batch_gt_group = sum(panel_clin$all_batch > panel_clin$all_group))
say("Panel proteins: median partial R² group %.3f, eGFR %.3f, batch %.3f; batch > group for %d proteins",
    md$panel_vp["group_med"], md$panel_vp["egfr_med"], md$panel_vp["batch_med"], md$panel_vp["n_batch_gt_group"])

# ------------------------------------------------------------------------------
section("Writing RESULTS.md")

fmt_df <- function(d, digits = 3) {
  d[] <- lapply(d, function(x) if (is.numeric(x)) formatC(x, digits = digits, format = "fg") else as.character(x))
  c(paste("|", paste(names(d), collapse = " | "), "|"),
    paste("|", paste(rep("---", ncol(d)), collapse = " | "), "|"),
    apply(d, 1, function(r) paste("|", paste(r, collapse = " | "), "|")))
}
perf_val <- perf[perf$cohort == "validation", c("group", "n", "auroc_score", "sensitivity", "ppv")]
sil_val <- sil[sil$cohort == "validation", c("group", "panel", "all_proteins", "random_mean", "panel_pct_rank")]

lines <- c(
  "# Exploratory analysis of GSE308560 (Oh et al., JASN 2026)",
  "",
  sprintf("Generated %s by `OLINK_Oh_JASN_2026.R`. Data: %d plasma samples x %d Olink Explore HT proteins (bridge-normalised NPX from the GEO series matrix).",
          format(Sys.time(), "%Y-%m-%d %H:%M"), md$n$samples, md$n$proteins),
  "",
  "## 1. Study design and metadata problems",
  "",
  "Counts per group are in `table1_by_group.csv`; the center/cohort/batch layout is in `design_cohort_center_batch_group.csv` and `01_metadata_overview.png`.",
  "",
  paste("-", md$flags),
  "",
  "Consequence: control-vs-disease differences cannot be separated from AJH-vs-other-center differences, and validation-cohort differences cannot be separated from batch 2. Comparisons between disease groups (all patients) are the most trustworthy.",
  "",
  "## 2. Sample QC",
  "",
  sprintf("Samples flagged as possible outliers (robust |z| > 3 on median NPX, mean correlation or distance in PC1-10): **%d**%s. See `qc_sample_metrics.csv`, `02_qc_sample_distributions.png`, `02_qc_sample_correlation_heatmap.png`.",
          nrow(md$outliers),
          if (nrow(md$outliers)) paste0(" (", paste(sprintf("%s %s %s", md$outliers$gsm, md$outliers$group, md$outliers$batch), collapse = "; "), ")") else ""),
  "",
  sprintf("Sex check: a score from %s (higher in men) and %s (higher in women) flags **%d** sample(s) whose recorded sex disagrees with the proteins (`04_sex_check.png`).",
          paste(md$sex$up, collapse = ", "), paste(md$sex$dn, collapse = ", "), nrow(md$sex$mismatch)),
  "",
  "## 3. What drives variation",
  "",
  "`03_pca_all_proteins_by_covariate.png` colours the global PCA by every covariate; `03_pca_covariate_r2_heatmap.png` gives the R² of each covariate with PCs 1-10.",
  "",
  sprintf("Median per-protein partial R² (all samples, `03_variance_partition.png`): %s.",
          paste(sprintf("%s %.3f", names(md$vp_median), md$vp_median), collapse = ", ")),
  "",
  "## 4. Clinical associations",
  "",
  sprintf("Proteins associated (Spearman, FDR < 0.05) with eGFR: **%d**; with log10 UPCR in patients: **%d**; with age: **%d**. Kidney function and proteinuria shape a large share of the plasma proteome, so they must be considered when interpreting disease signatures. See `04_clinical_associations.png`.",
          md$clin["egfr"], md$clin["upcr"], md$clin["age"]),
  "",
  "## 5. Differential abundance",
  "",
  "limma; one-vs-rest unadjusted and adjusted (batch, age, sex, eGFR), and each disease vs Control (adjusted for age, sex, eGFR). Number of proteins at FDR < 0.05:",
  "",
  fmt_df(md$de_summary),
  ""
)
if (!is.null(md$overlap)) lines <- c(lines,
  "Overlap with the paper's one-vs-rest DEPs (Table S2, FDR < 0.05) using our unadjusted model:", "",
  fmt_df(md$overlap), "")
lines <- c(lines,
  "Discovery vs validation agreement of one-vs-rest log fold changes (`05_discovery_vs_validation_concordance.png`):", "",
  fmt_df(md$conc), "",
  "Pathway enrichment was not run (clusterProfiler/fgsea not installed); the paper's GO results are in Table S8.", "")
if (!is.null(md$raw)) lines <- c(lines,
  "## 6. Raw counts", "",
  sprintf("%d proteins have raw count <= 10 in more than half the samples (likely near the detection limit). Median per-protein Spearman correlation between log2 raw count and NPX: %.2f. See `06_raw_counts_vs_npx.png`, `raw_count_protein_metrics.csv`.",
          md$raw["low50"], md$raw["med_rho"]), "")
lines <- c(lines,
  sprintf("## 7. How well does the published %d-protein panel separate the groups?", md$panel_n), "",
  sprintf("The panel is Supplemental Table 3A (elastic-net coefficients, model without clinical variables): **%d proteins** (the paper describes it as roughly 90). Proteins were z-scored using the discovery mean and SD.", md$panel_n), "",
  "**Visual checks**", "",
  "- `07a_panel_heatmap_all_samples.png`: panel proteins across all 232 samples, grouped by disease.",
  "- `07b_panel_pca_vs_all_vs_random.png`: PCA fitted on discovery with validation projected, for the panel, all proteins, and a random panel of the same size.",
  "- `07d_panel_scores_by_group.png`: each class's signature score by true group, with one-vs-rest AUROC.",
  "- `07c_panel_silhouette_by_group.png`: per-group cluster tightness for the panel vs all proteins vs random panels.",
  "- `07e_panel_probabilities_all_samples.png`: predicted class probabilities for every sample; `07f_panel_validation_confusion_matrix.png`.",
  "",
  "**Group separation (mean silhouette width, validation cohort).** `panel_pct_rank` = fraction of 200 random same-size panels that the published panel beats:", "",
  fmt_df(sil_val), "",
  sprintf("**Classification with the published coefficients.** Accuracy: discovery %.2f (in-sample, optimistic), validation **%.2f**; balanced accuracy: discovery %.2f, validation **%.2f**. Validation, per group:",
          md$acc["discovery"], md$acc["validation"], md$bal_acc["discovery"], md$bal_acc["validation"]), "",
  fmt_df(perf_val), "",
  "Validation confusion matrix (rows = true, columns = predicted):", "",
  fmt_df(cbind(true = rownames(md$cm), as.data.frame.matrix(md$cm))), "",
  sprintf("Panel proteins: median partial R² for disease group %.3f, eGFR %.3f, batch %.3f; batch explains more than disease for %d of %d panel proteins (`panel_variance_partition.csv`).",
          md$panel_vp["group_med"], md$panel_vp["egfr_med"], md$panel_vp["batch_med"],
          md$panel_vp["n_batch_gt_group"], md$panel_n), "",
  "**Caveats.** The paper does not publish intercepts or its exact feature scaling. Here the coefficients are applied to discovery-standardised NPX, with class intercepts and one global scale fitted on discovery (coefficients fixed). AUROCs of the raw scores do not depend on the intercepts. The panel was chosen on the discovery cohort, so discovery numbers are optimistic; validation is also batch 2, so lower validation performance mixes generalisation error with batch effects.",
  "",
  "## Files",
  "",
  paste0("- `", sort(list.files(out_dir)), "`")
)
writeLines(lines, out("RESULTS.md"))
say("Done. Results in %s", normalizePath(out_dir))
