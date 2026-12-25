#!/usr/bin/env Rscript
# ==============================================================================
# 27_deg_excel_export.R
# Bundle cluster markers + all DEG CSVs into a single Excel workbook
# Input:  $BASE/eos_cluster_markers.csv, $BASE/deg/*.csv
# Output: $BASE/deg/eos_deg_results.xlsx
# ==============================================================================

if (!requireNamespace("openxlsx", quietly = TRUE)) {
  stop("Package 'openxlsx' is required. Please install it in your R environment before running this script.")
}
library(openxlsx)

BASE <- Sys.getenv("EOS_ATLAS_BASE", ".")
deg_dir <- file.path(BASE, "deg")
out_file <- file.path(deg_dir, "eos_deg_results.xlsx")

wb <- createWorkbook()

# --- Sheet 1: Cluster markers (FindAllMarkers, from 04_eos_subcluster.R) ------
markers_file <- file.path(BASE, "eos_cluster_markers.csv")
if (file.exists(markers_file)) {
  markers <- read.csv(markers_file)
  addWorksheet(wb, "Cluster_Markers")
  writeData(wb, "Cluster_Markers", markers)
  cat("  Added Cluster_Markers:", nrow(markers), "genes\n")
} else {
  cat("  WARNING: eos_cluster_markers.csv not found\n")
}

# --- Remaining sheets: DEG CSVs from /deg/ ------------------------------------
csv_files <- list.files(deg_dir, pattern = "\\.csv$", full.names = TRUE)
# Sort for consistent ordering
csv_files <- sort(csv_files)

used_names <- names(wb)
for (f in csv_files) {
  fname <- tools::file_path_sans_ext(basename(f))
  # Truncate sheet name to 31 chars (Excel limit) while preventing collisions
  base_sheet <- substr(gsub("^deg_", "", fname), 1, 31)
  sheet_name <- base_sheet
  suffix_idx <- 1L
  while (sheet_name %in% used_names) {
    sfx <- paste0("_", suffix_idx)
    sheet_name <- paste0(substr(base_sheet, 1, 31L - nchar(sfx)), sfx)
    suffix_idx <- suffix_idx + 1L
  }
  used_names <- c(used_names, sheet_name)
  df <- read.csv(f)
  addWorksheet(wb, sheet_name)
  writeData(wb, sheet_name, df)
  cat(sprintf("  Added %s: %d rows\n", sheet_name, nrow(df)))
}

saveWorkbook(wb, out_file, overwrite = TRUE)
cat("\nSaved:", out_file, "\n")
cat("Sheets:", paste(names(wb), collapse = ", "), "\n")
