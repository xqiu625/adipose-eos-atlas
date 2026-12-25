#!/usr/bin/env Rscript
# ==============================================================================
# 07_c_deg_pseudobulk.R
# Pseudobulk DESeq2 DEG analysis for eosinophils (Fig. 1D-G, 4 comparisons)
# Aggregates counts per biological replicate (mouse) and runs DESeq2.
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(DESeq2)
  library(ggplot2)
  library(dplyr)
  library(ggrepel)
})

SCRIPTS <- dirname(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]))
source(file.path(SCRIPTS, "00_theme.R"))

BASE <- Sys.getenv("EOS_ATLAS_BASE", ".")
deg_dir <- file.path(BASE, "deg")
fig_dir <- file.path(BASE, "figures")
dir.create(deg_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

MIN_CELLS_PER_SAMPLE <- 50L

# --- Helper: pseudobulk DESeq2 ------------------------------------------------
run_pseudobulk_deseq2 <- function(seu, group_col, test_level, ref_level,
                                   sample_col = "orig.ident",
                                   adjust_gem = FALSE) {
  # Subset to the two groups
  cells_use <- colnames(seu)[seu@meta.data[[group_col]] %in% c(test_level, ref_level)]
  seu_sub <- subset(seu, cells = cells_use)

  cat(sprintf("    Cells: %d test (%s), %d ref (%s)\n",
              sum(seu_sub@meta.data[[group_col]] == test_level), test_level,
              sum(seu_sub@meta.data[[group_col]] == ref_level), ref_level))

  # Aggregate the stored counts layer per sample (DecontX-adjusted counts).
  counts_mat <- GetAssayData(seu_sub, layer = "counts")
  meta <- seu_sub@meta.data
  if (!identical(rownames(meta), colnames(counts_mat))) {
    stop("Cell metadata and count columns are not identically aligned")
  }
  meta$group <- meta[[group_col]]
  meta$sample <- meta[[sample_col]]
  if (anyNA(meta$sample) || any(!nzchar(as.character(meta$sample)))) {
    stop("Missing sample identifiers: cannot define biological replication")
  }
  groups_per_sample <- tapply(as.character(meta$group), meta$sample,
                             function(x) length(unique(x)))
  if (any(groups_per_sample != 1L)) {
    stop("Each sample must map to a single comparison group.")
  }

  samples <- unique(meta$sample)
  cells_per_sample <- vapply(samples, function(s) sum(meta$sample == s), integer(1))
  low_cell_samples <- names(cells_per_sample)[cells_per_sample < MIN_CELLS_PER_SAMPLE]
  if (length(low_cell_samples) > 0) {
    warning(sprintf("Sample(s) with < %d cells: %s",
                    MIN_CELLS_PER_SAMPLE,
                    paste(sprintf("%s (%d)", low_cell_samples,
                                  cells_per_sample[low_cell_samples]), collapse = ", ")))
  }

  pb_list <- lapply(samples, function(s) {
    cells <- which(meta$sample == s)
    Matrix::rowSums(counts_mat[, cells, drop = FALSE])
  })
  pb_counts <- do.call(cbind, pb_list)
  colnames(pb_counts) <- samples

  # Sample-level metadata
  sample_meta_cols <- intersect(c("sample", "group", "gem_reaction"), colnames(meta))
  sample_group <- meta %>%
    select(all_of(sample_meta_cols)) %>%
    distinct()
  col_data <- data.frame(
    sample = samples,
    group  = sample_group$group[match(samples, sample_group$sample)],
    row.names = samples,
    stringsAsFactors = FALSE
  )
  if ("gem_reaction" %in% colnames(sample_group)) {
    col_data$gem_reaction <- factor(sample_group$gem_reaction[match(samples, sample_group$sample)])
  }
  col_data$group <- factor(col_data$group, levels = c(ref_level, test_level))
  if (any(table(col_data$group) < 2L)) {
    stop("Each comparison group requires at least two sample IDs; confirm biological independence")
  }

  cat(sprintf("    Samples: %d test, %d ref\n",
              sum(col_data$group == test_level),
              sum(col_data$group == ref_level)))

  # Filter lowly expressed genes (keep genes with >= 10 counts total)
  pb_counts <- pb_counts[rowSums(pb_counts) >= 10, , drop = FALSE]
  cat(sprintf("    Genes tested: %d\n", nrow(pb_counts)))

  # Check whether gem_reaction is estimable (both groups present across >=2 GEMs)
  design_formula <- ~ group
  if (isTRUE(adjust_gem) && "gem_reaction" %in% colnames(col_data) &&
      nlevels(col_data$gem_reaction) >= 2L) {
    gem_tab <- table(col_data$gem_reaction, col_data$group)
    if (all(rowSums(gem_tab > 0) >= 2L)) {
      design_formula <- ~ gem_reaction + group
      cat("    Design: ~ gem_reaction + group (batch-adjusted)\n")
    } else {
      cat("    Design: ~ group\n")
    }
  } else {
    cat("    Design: ~ group\n")
  }

  cat("    Running DESeq2...\n")
  dds <- DESeqDataSetFromMatrix(countData = round(pb_counts),
                                colData   = col_data,
                                design    = design_formula)
  dds <- DESeq(dds)

  res <- results(dds, contrast = c("group", test_level, ref_level))
  res_df <- as.data.frame(res) %>%
    tibble::rownames_to_column("gene") %>%
    rename(log2FC = log2FoldChange, pval = pvalue, padj = padj) %>%
    arrange(padj)

  cat(sprintf("    Total genes with results: %d\n", sum(!is.na(res_df$padj))))
  return(res_df)
}

# --- Helper: volcano plot -----------------------------------------------------
plot_volcano <- function(deg_df, title, filename, label_up, label_down,
                         fc_cutoff = 0.25, padj_cutoff = 0.05, top_n = 10) {
  deg_df <- deg_df %>%
    filter(!is.na(padj)) %>%
    mutate(
      sig = case_when(
        padj < padj_cutoff & log2FC >  fc_cutoff ~ "Up",
        padj < padj_cutoff & log2FC < -fc_cutoff ~ "Down",
        TRUE                                      ~ "NS"
      )
    )

  # Always label top N genes in each direction by log2FC (regardless of sig)
  top_up <- deg_df %>% arrange(desc(log2FC)) %>% head(top_n)
  top_down <- deg_df %>% arrange(log2FC) %>% head(top_n)
  top_genes <- bind_rows(top_up, top_down) %>% distinct(gene, .keep_all = TRUE)

  # Use adjusted p-values for both the y-axis and significance cutoff.
  x_range <- range(deg_df$log2FC, na.rm = TRUE)
  y_min <- min(-log10(deg_df$padj), na.rm = TRUE)

  p <- ggplot(deg_df, aes(x = log2FC, y = -log10(padj), color = sig)) +
    geom_point(size = 0.8, alpha = 0.7) +
    geom_text_repel(data = top_genes,
                    aes(label = gene), size = 2.5, max.overlaps = 30,
                    fontface = "italic", color = "black") +
    scale_color_manual(values = vol_colors) +
    geom_vline(xintercept = c(-fc_cutoff, fc_cutoff), linetype = "dashed", color = "grey40") +
    geom_hline(yintercept = -log10(padj_cutoff), linetype = "dashed", color = "grey40") +
    annotate("text", x = x_range[2] * 0.7, y = y_min, label = paste0("Up in ", label_up, " \u2192"),
             size = 3.5, fontface = "bold", color = "#E84A5F", hjust = 0.5) +
    annotate("text", x = x_range[1] * 0.7, y = y_min, label = paste0("\u2190 Up in ", label_down),
             size = 3.5, fontface = "bold", color = "#2166AC", hjust = 0.5) +
    labs(x = "log2 Fold Change",
         y = expression(-log[10](italic(adj.p)-value)),
         title = title, color = "Significance") +
    theme_pub()

  cairo_pdf(file.path(fig_dir, filename), width = 8, height = 7)
  print(p)
  dev.off()
}

# --- Load eosinophil object ---------------------------------------------------
cat("Loading eos_subclustered.rds (decontX-cleaned, clustered)...\n")
eos <- readRDS(file.path(BASE, "eos_subclustered.rds"))
cat(sprintf("  %d eosinophils, clusters: %s\n", ncol(eos),
            paste(sort(unique(Idents(eos))), collapse = ", ")))

# Remove C6 — too few cells (n=14)
n_c6 <- sum(Idents(eos) == "C6")
eos <- subset(eos, idents = "C6", invert = TRUE)
cat(sprintf("  Removed C6: %d cells. Remaining: %d eos (C0-C5)\n", n_c6, ncol(eos)))

# --- Define comparisons -------------------------------------------------------
comparisons <- list(
  sex_effect = list(
    name      = "sex_effect",
    desc      = "WT_Female_HFD vs WT_Male_HFD (sex effect)",
    subset_conditions = c("WT_Female_HFD", "WT_Male_HFD"),
    group_col = "condition",
    test      = "WT_Female_HFD",
    ref       = "WT_Male_HFD",
    label_up  = "Female",
    label_down = "Male",
    adjust_gem = TRUE
  ),
  genotype_female = list(
    name      = "genotype_female",
    desc      = "KO_Female_HFD vs WT_Female_HFD (genotype effect, female)",
    subset_conditions = c("KO_Female_HFD", "WT_Female_HFD"),
    group_col = "condition",
    test      = "KO_Female_HFD",
    ref       = "WT_Female_HFD",
    label_up  = "KO",
    label_down = "WT",
    adjust_gem = FALSE
  ),
  genotype_male = list(
    name      = "genotype_male",
    desc      = "KO_Male_HFD vs WT_Male_HFD (genotype effect, male)",
    subset_conditions = c("KO_Male_HFD", "WT_Male_HFD"),
    group_col = "condition",
    test      = "KO_Male_HFD",
    ref       = "WT_Male_HFD",
    label_up  = "KO",
    label_down = "WT",
    adjust_gem = FALSE
  ),
  infection_female = list(
    name      = "infection_female",
    desc      = "Infected vs non-infected females",
    subset_conditions = c("WT_Female_HFDInfected", "KO_Female_HFDInfected",
                          "WT_Female_HFD", "KO_Female_HFD"),
    group_col = "infection_status",
    test      = "Infected",
    ref       = "NonInfected",
    label_up  = "Infected",
    label_down = "Non-infected",
    adjust_gem = FALSE
  )
)

# --- Run pseudobulk DESeq2 for each comparison --------------------------------
cat("\n============================================================\n")
cat("Pseudobulk DESeq2 DEG Analysis\n")
cat("============================================================\n")

# Stop downstream comparisons if any required contrast fails.
comparison_failures <- character()

for (comp in comparisons) {
  cat(sprintf("\n=== Comparison: %s ===\n", comp$desc))

  # Subset to relevant conditions
  eos_sub <- subset(eos, condition %in% comp$subset_conditions)

  # For infection comparison, create a binary group variable
  if (comp$name == "infection_female") {
    eos_sub$infection_status <- ifelse(
      grepl("Infected", eos_sub$condition), "Infected", "NonInfected"
    )
  }

  cat(sprintf("  Total cells in comparison: %d\n", ncol(eos_sub)))

  tryCatch({
    deg_res <- run_pseudobulk_deseq2(eos_sub,
                                      group_col  = comp$group_col,
                                      test_level = comp$test,
                                      ref_level  = comp$ref,
                                      adjust_gem = isTRUE(comp$adjust_gem))

    # Report at multiple thresholds
    for (fc in c(0.5, 0.25)) {
      for (pcut in c(0.05, 0.1)) {
        sig_res <- deg_res %>%
          filter(!is.na(padj), padj < pcut, abs(log2FC) > fc)
        cat(sprintf("  DEGs (padj < %.2f, |log2FC| > %.2f): %d (Up: %d, Down: %d)\n",
                    pcut, fc, nrow(sig_res),
                    sum(sig_res$log2FC > 0), sum(sig_res$log2FC < 0)))
      }
    }

    # Save full results
    out_file <- file.path(deg_dir, sprintf("deg_pseudobulk_%s.csv", comp$name))
    write.csv(deg_res, out_file, row.names = FALSE)
    cat(sprintf("  Saved: %s\n", out_file))

    # Volcano plots at standard threshold
    plot_volcano(deg_res,
                 title      = comp$desc,
                 filename   = sprintf("07c_volcano_pb_%s.pdf", comp$name),
                 label_up   = comp$label_up,
                 label_down = comp$label_down)
    cat("  Volcano plot saved.\n")

  }, error = function(e) {
    cat(sprintf("  ERROR in comparison %s: %s\n", comp$name, e$message))
    comparison_failures <<- c(comparison_failures,
                              sprintf("%s: %s", comp$name, e$message))
  })
}

if (length(comparison_failures) > 0) {
  cat("\n============================================================\n")
  cat(sprintf("FAILED: %d/%d comparisons did not complete:\n",
              length(comparison_failures), length(comparisons)))
  for (f in comparison_failures) cat(sprintf("  - %s\n", f))
  cat("============================================================\n")
  stop(sprintf(
    "%d pseudobulk DEG comparison(s) failed; aborting.",
    length(comparison_failures)))
}

cat("\nDone! 07_c_deg_pseudobulk.R completed successfully.\n")
sessionInfo()
