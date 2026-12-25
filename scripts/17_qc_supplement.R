#!/usr/bin/env Rscript

# ==============================================================================
# 17_qc_supplement.R
# Supplemental QC figures showing data quality
# Per-sample QC supplement (quality metrics)
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})

SCRIPTS <- dirname(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]))
source(file.path(SCRIPTS, "00_theme.R"))

BASE <- Sys.getenv("EOS_ATLAS_BASE", ".")
fig_dir <- file.path(BASE, "figures", "supplement")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# ── Sample metadata ──────────────────────────────────────────────────────────
sample_info <- data.frame(
  sample_id = 1:16,
  condition = c("WT_Male_HFD_1",       "WT_Female_HFD_1",
                "KO_Male_HFD_1",       "KO_Female_HFD_1",
                "WT_Female_HFDInfected_1", "WT_Female_HFDInfected_2",
                "KO_Female_HFDInfected_1", "KO_Female_HFDInfected_2",
                "WT_Male_HFD_2",       "WT_Male_HFD_3",
                "WT_Female_HFD_2",     "WT_Female_HFD_3",
                "KO_Male_HFD_2",       "KO_Male_HFD_3",
                "KO_Female_HFD_2",     "KO_Female_HFD_3"),
  gem_reaction = c(rep("GEM1", 4), rep("GEM2", 4),
                   rep("GEM3", 4), rep("GEM4", 4)),
  stringsAsFactors = FALSE
)

# ── Load eos subclustered object (C0-C5, C6 removed) ──────────────────────
cat("Loading eos_subclustered.rds (C0-C5, C6 removed)...\n")
sobj <- readRDS(file.path(BASE, "eos_subclustered.rds"))
if (inherits(sobj[["RNA"]], "Assay5")) sobj[["RNA"]] <- JoinLayers(sobj[["RNA"]])
# Remove C6 if still present
if ("eos_cluster" %in% colnames(sobj@meta.data) && "C6" %in% sobj$eos_cluster) {
  sobj <- subset(sobj, eos_cluster != "C6")
  cat("  Removed C6\n")
} else if ("C6" %in% levels(Idents(sobj))) {
  sobj <- subset(sobj, idents = "C6", invert = TRUE)
  cat("  Removed C6\n")
}
cat(sprintf("  %d genes x %d cells\n", nrow(sobj), ncol(sobj)))

# ── Load DecontX contamination scores ────────────────────────────────────────
cat("Loading DecontX scores...\n")
decontx_scores <- read.csv(file.path(BASE, "decontx", "decontx_all_scores.csv"),
                           stringsAsFactors = FALSE)
cat(sprintf("  %d entries\n", nrow(decontx_scores)))

# ── Prepare metadata ─────────────────────────────────────────────────────────
meta <- sobj@meta.data
meta$cell_barcode <- rownames(meta)

# Order samples consistently
sample_order <- sample_info$condition
meta$orig.ident <- factor(meta$orig.ident, levels = sample_order)

# ── Figure 1: Violin plot — nFeature_RNA per sample ─────────────────────────
cat("Plotting nFeature_RNA violin...\n")
p_nfeat <- ggplot(meta, aes(x = orig.ident, y = nFeature_RNA, fill = orig.ident)) +
  geom_violin(scale = "width", trim = TRUE, show.legend = FALSE) +
  geom_boxplot(width = 0.1, outlier.size = 0.3, show.legend = FALSE) +
  labs(x = "Sample", y = "nFeature_RNA",
       title = "Genes Detected per Cell (post-QC)") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))

# ── Figure 2: Violin plot — nCount_RNA per sample ───────────────────────────
cat("Plotting nCount_RNA violin...\n")
p_ncount <- ggplot(meta, aes(x = orig.ident, y = nCount_RNA, fill = orig.ident)) +
  geom_violin(scale = "width", trim = TRUE, show.legend = FALSE) +
  geom_boxplot(width = 0.1, outlier.size = 0.3, show.legend = FALSE) +
  scale_y_log10() +
  labs(x = "Sample", y = "nCount_RNA (log10)",
       title = "UMI Counts per Cell (post-QC)") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))

# ── Figure 3: Violin plot — percent.mt per sample ───────────────────────────
cat("Plotting percent.mt violin...\n")
p_mt <- ggplot(meta, aes(x = orig.ident, y = percent.mt, fill = orig.ident)) +
  geom_violin(scale = "width", trim = TRUE, show.legend = FALSE) +
  geom_boxplot(width = 0.1, outlier.size = 0.3, show.legend = FALSE) +
  geom_hline(yintercept = 10, linetype = "dashed", color = "red") +
  labs(x = "Sample", y = "Percent Mitochondrial",
       title = "Mitochondrial Content per Cell (post-QC)") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))

# ── Figure 4: Scatter — nCount vs nFeature colored by percent.mt ────────────
cat("Plotting nCount vs nFeature scatter...\n")
p_scatter <- ggplot(meta, aes(x = nCount_RNA, y = nFeature_RNA, color = percent.mt)) +
  geom_point(size = 0.2, alpha = 0.5) +
  scale_color_viridis_c(name = "% mt") +
  scale_x_log10() +
  facet_wrap(~ orig.ident, ncol = 4, scales = "free") +
  labs(x = "nCount_RNA (log10)", y = "nFeature_RNA",
       title = "UMI Count vs Gene Count (colored by % mito)") +
  theme_pub() +
  theme(strip.text = element_text(size = 6),
        axis.text = element_text(size = 5),
        legend.position = "right")

# ── Figure 5: DecontX contamination histogram — retained cells only ──────────
cat("Plotting DecontX contamination histograms (retained cells only)...\n")

# Filter DecontX scores to only cells in the final eos dataset (C0-C5)
retained_barcodes <- rownames(meta)
# Match barcodes: decontx may have raw barcodes, meta may have prefixed ones
decontx_scores$match_bc <- decontx_scores$barcode
if (sum(decontx_scores$match_bc %in% retained_barcodes) < 100) {
  # Try stripping sample prefix from meta barcodes
  stripped_retained <- sub("^.*_([ACGT]+-\\d+)$", "\\1", retained_barcodes)
  stripped_decontx  <- sub("^.*_([ACGT]+-\\d+)$", "\\1", decontx_scores$barcode)
  # Match by condition + barcode suffix
  meta_key <- paste0(meta$orig.ident, "_", stripped_retained)
  decontx_key <- paste0(decontx_scores$condition, "_", stripped_decontx)
  decontx_retained <- decontx_scores[decontx_key %in% meta_key, ]
} else {
  decontx_retained <- decontx_scores[decontx_scores$match_bc %in% retained_barcodes, ]
}
cat(sprintf("  Retained cells matched in DecontX: %d / %d\n",
            nrow(decontx_retained), length(retained_barcodes)))

decontx_retained$condition <- factor(decontx_retained$condition, levels = sample_order)

p_decontx <- ggplot(decontx_retained, aes(x = contamination)) +
  geom_histogram(bins = 30, fill = "steelblue", color = "grey30", linewidth = 0.2) +
  geom_vline(xintercept = 0.2, linetype = "dashed", color = "red", linewidth = 0.5) +
  facet_wrap(~ condition, ncol = 4, scales = "free_y") +
  labs(x = "DecontX Contamination Score", y = "Count",
       title = "DecontX Scores of Retained Eosinophils (C0-C5, threshold = 0.2)") +
  theme_pub() +
  theme(strip.text = element_text(size = 6),
        axis.text = element_text(size = 6))

# ── Figure 6: Cell count bar plot across filtering stages ────────────────────
cat("Computing cell counts at each filtering stage...\n")

# Post-Scrublet singlets entering DecontX (all cell types)
after_scrublet <- decontx_scores %>%
  group_by(condition) %>%
  summarise(n_after_scrublet = n(), .groups = "drop")

# Optional: true raw Cell Ranger counts from scrublet_summary.csv
scrublet_summary_path <- file.path(BASE, "doublets", "scrublet_summary.csv")
raw_counts <- NULL
if (file.exists(scrublet_summary_path)) {
  scrub_df <- read.csv(scrublet_summary_path, stringsAsFactors = FALSE)
  if (all(c("condition", "n_cells") %in% colnames(scrub_df))) {
    raw_counts <- scrub_df %>%
      select(condition, n_raw = n_cells)
  }
}

# After DecontX filtering (contamination <= 0.2, all cell types)
after_decontx <- decontx_scores %>%
  filter(contamination <= 0.2) %>%
  group_by(condition) %>%
  summarise(n_after_decontx = n(), .groups = "drop")

# All-cells post-QC counts from seurat_qc_filtered.rds (same all-cell denominator!)
qc_all_rds <- file.path(BASE, "seurat_qc_filtered.rds")
after_qc_all <- NULL
if (file.exists(qc_all_rds)) {
  qc_obj <- readRDS(qc_all_rds)
  after_qc_all <- qc_obj@meta.data %>%
    group_by(orig.ident) %>%
    summarise(n_after_qc_all_cells = n(), .groups = "drop") %>%
    rename(condition = orig.ident)
  after_qc_all$condition <- as.character(after_qc_all$condition)
  rm(qc_obj); gc(verbose = FALSE)
} else {
  warning("seurat_qc_filtered.rds not found; all-cell post-QC counts unavailable.")
}

# Final eosinophil subset counts (C0-C5 only, tracked separately from all-cell QC)
eos_final <- meta %>%
  group_by(orig.ident) %>%
  summarise(n_eos_c0_c5 = n(), .groups = "drop") %>%
  rename(condition = orig.ident)
eos_final$condition <- as.character(eos_final$condition)

# Merge all stages transparently (never conflating all-cell QC with eosinophil subsetting)
count_stages <- after_scrublet %>%
  left_join(after_decontx, by = "condition") %>%
  left_join(eos_final, by = "condition") %>%
  replace_na(list(n_after_decontx = 0L, n_eos_c0_c5 = 0L))

if (!is.null(raw_counts)) {
  count_stages <- raw_counts %>%
    left_join(count_stages, by = "condition")
}
if (!is.null(after_qc_all)) {
  count_stages <- count_stages %>%
    left_join(after_qc_all, by = "condition") %>%
    replace_na(list(n_after_qc_all_cells = 0L))
}

stage_cols <- intersect(
  c("n_raw", "n_after_scrublet", "n_after_decontx", "n_after_qc_all_cells", "n_eos_c0_c5"),
  colnames(count_stages)
)
stage_labels <- c(
  n_raw                = "Cell Ranger Filtered (All Cells)",
  n_after_scrublet     = "After Scrublet (All Cells)",
  n_after_decontx      = "After DecontX <= 0.2 (All Cells)",
  n_after_qc_all_cells = "After QC (All Cells)",
  n_eos_c0_c5          = "Eosinophils Retained (C0-C5)"
)
stage_palette <- c(
  "Cell Ranger Filtered (All Cells)" = "#2166AC",
  "After Scrublet (All Cells)"       = "#4393C3",
  "After DecontX <= 0.2 (All Cells)" = "#FDAE61",
  "After QC (All Cells)"             = "#F46D43",
  "Eosinophils Retained (C0-C5)"     = "#D73027"
)

count_long <- count_stages %>%
  pivot_longer(cols = all_of(stage_cols),
               names_to = "stage", values_to = "n_cells") %>%
  mutate(stage = factor(stage, levels = stage_cols, labels = stage_labels[stage_cols]),
         condition = factor(condition, levels = sample_order))

p_barplot <- ggplot(count_long, aes(x = condition, y = n_cells, fill = stage)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  scale_fill_manual(values = stage_palette[stage_labels[stage_cols]]) +
  labs(x = "Sample", y = "Number of Cells", fill = "Stage",
       title = "Cell Counts Across Filtering Stages (All Cells vs. Eosinophil Subset)") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))

# ── Combined multi-panel figure ──────────────────────────────────────────────
cat("Assembling combined supplement figure...\n")

pdf(file.path(fig_dir, "fig_qc_supplement.pdf"), width = 16, height = 24)
print(
  (p_nfeat / p_ncount / p_mt / p_barplot) +
    plot_annotation(
      title = "Supplementary Figure: Quality Control Metrics",
      tag_levels = "A"
    )
)
dev.off()

# Save the scatter and decontx panels separately (they need more space)
pdf(file.path(fig_dir, "fig_qc_scatter_per_sample.pdf"), width = 14, height = 14)
print(p_scatter)
dev.off()

pdf(file.path(fig_dir, "fig_qc_decontx_histograms.pdf"), width = 14, height = 10)
print(p_decontx)
dev.off()

# ── Figure 7: Summary CSV ────────────────────────────────────────────────────
cat("Computing per-sample summary table...\n")

# Per-sample medians from post-QC object
qc_summary <- meta %>%
  group_by(orig.ident) %>%
  summarise(
    median_nFeature = median(nFeature_RNA),
    median_nCount   = median(nCount_RNA),
    median_pct_mt   = median(percent.mt),
    .groups = "drop"
  ) %>%
  rename(condition = orig.ident)
qc_summary$condition <- as.character(qc_summary$condition)

# Median contamination from DecontX scores (pre-filter, all cells)
contam_summary <- decontx_scores %>%
  group_by(condition) %>%
  summarise(median_contamination = median(contamination), .groups = "drop")

# Merge everything
summary_table <- count_stages %>%
  left_join(qc_summary, by = "condition") %>%
  left_join(contam_summary, by = "condition") %>%
  left_join(sample_info[, c("condition", "gem_reaction")], by = "condition")

ordered_cols <- intersect(
  c("condition", "gem_reaction", "n_raw", "n_after_scrublet", "n_after_decontx",
    "n_after_qc_all_cells", "n_eos_c0_c5", "median_nFeature", "median_nCount",
    "median_pct_mt", "median_contamination"),
  colnames(summary_table)
)
summary_table <- summary_table %>% select(all_of(ordered_cols))

csv_out <- file.path(fig_dir, "qc_summary_table.csv")
write.csv(summary_table, csv_out, row.names = FALSE)
cat(sprintf("Saved summary table: %s\n", csv_out))

cat("\n========================================\n")
cat("QC Summary Table\n")
cat("========================================\n")
print(as.data.frame(summary_table))

cat("\n========================================\n")
cat("Overall totals:\n")
for (col in intersect(c("n_raw", "n_after_scrublet", "n_after_decontx", "n_after_qc_all_cells", "n_eos_c0_c5"), colnames(summary_table))) {
  cat(sprintf("  %-24s %d\n", paste0(col, ":"), sum(summary_table[[col]], na.rm = TRUE)))
}
cat("========================================\n")

cat("\nDone! 17_qc_supplement.R completed successfully.\n")
sessionInfo()
