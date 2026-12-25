#!/usr/bin/env Rscript

# ==============================================================================
# 14_scenic_export.R
# Export eosinophil cell metadata (for 16_e, 38_) and macrophage raw counts
# (for AUCell scoring in 16_b). Per-cluster eosinophil looms are exported by
# 14_c_export_per_cluster_loom.R + 14_d_create_looms.py.
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(reticulate)
})

SCRIPTS <- dirname(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]))
source(file.path(SCRIPTS, "00_theme.R"))

CONDA_ENV <- Sys.getenv("EOS_CONDA_ENV", "")
if (nzchar(CONDA_ENV)) use_condaenv(CONDA_ENV)
anndata <- import("anndata")
np      <- import("numpy")
scipy   <- import("scipy.sparse")
pd      <- import("pandas")

BASE <- Sys.getenv("EOS_ATLAS_BASE", ".")

out_dir <- file.path(BASE, "scenic")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("========================================\n")
cat("14_scenic_export.R\n")
cat("Export eosinophil metadata & macrophage counts for pySCENIC\n")
cat("========================================\n\n")

cat("Loading eos_subclustered.rds...\n")
eos <- readRDS(file.path(BASE, "eos_subclustered.rds"))
if ("C6" %in% levels(Idents(eos))) {
  eos <- subset(eos, idents = "C6", invert = TRUE)
  Idents(eos) <- droplevels(Idents(eos))
  cat(sprintf("  Removed C6. Remaining: %d eos (C0-C5)\n", ncol(eos)))
}
cat(sprintf("  %d genes x %d cells\n", nrow(eos), ncol(eos)))

# -- Export eosinophil cell metadata CSV (used by 16_e and 38_) ----------------
meta_cols <- c("eos_cluster", "condition", "sex", "genotype", "infection", "orig.ident")
available <- meta_cols[meta_cols %in% colnames(eos@meta.data)]
obs_df <- eos@meta.data[, available, drop = FALSE]
if ("orig.ident" %in% colnames(obs_df)) colnames(obs_df)[colnames(obs_df) == "orig.ident"] <- "sample"
if ("eos_cluster" %in% colnames(obs_df)) colnames(obs_df)[colnames(obs_df) == "eos_cluster"] <- "cluster"

umap_coords <- Embeddings(eos, reduction = "umap")
csv_path <- file.path(out_dir, "eos_cell_metadata.csv")
obs_out <- obs_df
obs_out$barcode <- colnames(eos)
obs_out$UMAP_1  <- umap_coords[, 1]
obs_out$UMAP_2  <- umap_coords[, 2]
write.csv(obs_out, csv_path, row.names = FALSE)
cat(sprintf("Saved eosinophil metadata CSV: %s (%d cells)\n", csv_path, nrow(obs_out)))
print(table(obs_df$cluster))
rm(eos); gc(verbose = FALSE)

# -- Export macrophage raw counts for pySCENIC AUCell scoring (script 16_b) ----
mac_rds <- file.path(BASE, "mac_subtyped.rds")
if (!file.exists(mac_rds)) {
  stop("Missing mac_subtyped.rds (run 06_mac_subtype.R first): ", mac_rds)
}
cat("\nExporting macrophage raw counts for AUCell scoring...\n")
mac <- readRDS(mac_rds)
if (inherits(mac[["RNA"]], "Assay5")) mac[["RNA"]] <- JoinLayers(mac[["RNA"]])

mac_meta <- data.frame(
  barcode = colnames(mac),
  mac_subtype = as.character(mac$mac_subtype),
  row.names = colnames(mac),
  stringsAsFactors = FALSE
)
write.csv(mac_meta, file.path(BASE, "mac_subtyped_metadata.csv"))
cat(sprintf("  Saved mac_subtyped_metadata.csv (%d cells)\n", nrow(mac_meta)))

# Export counts layer (same scale as eosinophil per-cluster looms for AUCell)
mac_counts <- GetAssayData(mac, layer = "counts")
mac_t <- t(mac_counts)
mac_scipy <- scipy$csc_matrix(
  tuple(np$array(mac_t@x), np$array(as.integer(mac_t@i)), np$array(as.integer(mac_t@p))),
  shape = tuple(as.integer(nrow(mac_t)), as.integer(ncol(mac_t)))
)

mac_obs <- pd$DataFrame(mac_meta)
mac_obs$index <- colnames(mac)
mac_var <- pd$DataFrame(index = rownames(mac))

mac_adata <- anndata$AnnData(X = mac_scipy, obs = mac_obs, var = mac_var)
mac_h5ad <- file.path(out_dir, "mac_for_scenic_scoring.h5ad")
mac_adata$write_h5ad(mac_h5ad)
cat(sprintf("  Saved mac h5ad (counts): %s (%d cells)\n", mac_h5ad, ncol(mac)))
rm(mac); gc(verbose = FALSE)

cat("\nDone! 14_scenic_export.R completed successfully.\n")
sessionInfo()
