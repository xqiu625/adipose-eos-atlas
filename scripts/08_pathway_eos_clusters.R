#!/usr/bin/env Rscript
## Per-cluster GO:BP enrichment on eosinophil cluster markers (Fig. 2C)

suppressPackageStartupMessages({
  library(Seurat)
  library(clusterProfiler)
  library(org.Mm.eg.db)
  library(ggplot2)
  library(dplyr)
  library(pheatmap)
})

SCRIPTS <- dirname(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]))
source(file.path(SCRIPTS, "00_theme.R"))

BASE <- Sys.getenv("EOS_ATLAS_BASE", ".")
enrich_dir <- file.path(BASE, "enrichment")
fig_dir <- file.path(BASE, "figures")
dir.create(enrich_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# ── Expressed gene universe from eosinophil object ───────────────────────────
universe_entrez <- NULL
eos_rds <- file.path(BASE, "eos_subclustered.rds")
if (file.exists(eos_rds)) {
  cat("Loading expressed gene universe from eos_subclustered.rds...\n")
  eos_tmp <- readRDS(eos_rds)
  if (inherits(eos_tmp[["RNA"]], "Assay5")) eos_tmp[["RNA"]] <- JoinLayers(eos_tmp[["RNA"]])
  counts_tmp <- GetAssayData(eos_tmp, layer = "counts")
  expressed_genes <- rownames(counts_tmp)[Matrix::rowSums(counts_tmp > 0) >= 10]
  rm(eos_tmp, counts_tmp); gc(verbose = FALSE)
  u_map <- bitr(expressed_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)
  universe_entrez <- unique(u_map$ENTREZID)
  cat(sprintf("  Universe: %d expressed genes mapped to %d Entrez IDs\n",
              length(expressed_genes), length(universe_entrez)))
} else {
  warning("eos_subclustered.rds not found; running enrichGO without an expressed-gene universe.")
}

# ── Load cluster markers from step 04 ────────────────────────────────────────
cat("Loading eos_cluster_markers.csv...\n")
markers <- read.csv(file.path(BASE, "eos_cluster_markers.csv"), stringsAsFactors = FALSE)
cat(sprintf("  %d marker genes across %d clusters\n",
            nrow(markers), length(unique(markers$cluster))))

clusters <- sort(unique(markers$cluster))
cat(sprintf("  Clusters: %s\n", paste(clusters, collapse = ", ")))

# ── Per-cluster GO:BP enrichment ─────────────────────────────────────────────
all_go_full <- list()
all_go_top10 <- list()

for (clust in clusters) {
  cat(sprintf("\n=== Cluster %s ===\n", clust))

  deg_sub <- markers %>%
    filter(cluster == clust, p_val_adj < 0.05, avg_log2FC > 0.25) %>%
    arrange(desc(avg_log2FC))
  cat(sprintf("  Significant markers: %d\n", nrow(deg_sub)))

  if (nrow(deg_sub) < 5) {
    cat("  Too few markers, skipping.\n")
    next
  }

  mapping <- bitr(deg_sub$gene, fromType = "SYMBOL", toType = "ENTREZID",
                  OrgDb = org.Mm.eg.db)
  cat(sprintf("  Mapped %d / %d genes to Entrez IDs\n",
              nrow(mapping), nrow(deg_sub)))

  if (nrow(mapping) < 5) next
  gene_entrez <- unique(mapping$ENTREZID)

  cat("  Running GO:BP enrichment...\n")
  ego <- enrichGO(gene = gene_entrez,
                  universe = universe_entrez,
                  OrgDb = org.Mm.eg.db,
                  keyType = "ENTREZID",
                  ont = "BP",
                  pAdjustMethod = "BH",
                  pvalueCutoff = 0.05,
                  qvalueCutoff = 0.2,
                  readable = TRUE)

  if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
    ego_df <- as.data.frame(ego)
    cat(sprintf("  GO:BP terms enriched: %d\n", nrow(ego_df)))
    write.csv(ego_df,
              file.path(enrich_dir, sprintf("go_bp_%s.csv", clust)),
              row.names = FALSE)
    all_go_full[[clust]] <- ego_df %>% mutate(cluster = clust)
    all_go_top10[[clust]] <- ego_df %>% mutate(cluster = clust) %>% head(10)
  } else {
    cat("  No significant GO:BP terms.\n")
  }
}

# ── Combined GO heatmap (top 6 terms per cluster, populated from full tables) ─
cat("\n=== Generating combined GO heatmap (Fig. 2C) ===\n")

if (length(all_go_full) > 0) {
  full_go <- bind_rows(all_go_full)
  combined_go <- bind_rows(all_go_top10)

  # Select top 6 terms per cluster to display as rows
  top_terms <- full_go %>%
    group_by(cluster) %>%
    slice_min(order_by = p.adjust, n = 6, with_ties = FALSE) %>%
    ungroup()

  unique_terms <- unique(top_terms$Description)
  unique_clusters <- sort(unique(full_go$cluster))

  # Populate matrix from FULL enrichment results (avoiding artificial zeros for terms ranked >6)
  heatmap_mat <- matrix(0, nrow = length(unique_terms), ncol = length(unique_clusters),
                        dimnames = list(unique_terms, unique_clusters))
  full_sub <- full_go %>% filter(Description %in% unique_terms)
  for (i in seq_len(nrow(full_sub))) {
    term <- full_sub$Description[i]
    clust <- full_sub$cluster[i]
    val <- -log10(full_sub$p.adjust[i])
    if (val > heatmap_mat[term, clust]) {
      heatmap_mat[term, clust] <- val
    }
  }
  heatmap_mat[heatmap_mat > 20] <- 20

  # Assign each displayed term to its strongest cluster, then sort strictly by cluster block
  term_cluster <- full_sub %>%
    group_by(Description) %>%
    slice_min(order_by = p.adjust, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    mutate(cluster = factor(cluster, levels = unique_clusters)) %>%
    arrange(cluster, p.adjust)

  row_order <- term_cluster$Description
  heatmap_mat <- heatmap_mat[row_order, , drop = FALSE]

  row_anno <- data.frame(
    Cluster = as.character(term_cluster$cluster),
    row.names = row_order,
    stringsAsFactors = FALSE
  )
  anno_colors <- list(Cluster = eos_colors[unique_clusters])

  cluster_counts <- table(factor(row_anno$Cluster, levels = unique_clusters))
  cluster_counts <- cluster_counts[cluster_counts > 0]
  gap_positions <- cumsum(cluster_counts)
  gap_positions <- gap_positions[-length(gap_positions)]

  pdf(file.path(fig_dir, "08_go_heatmap_clusters.pdf"),
      width = 10, height = max(8, nrow(heatmap_mat) * 0.3))
  pheatmap(heatmap_mat,
           color = colorRampPalette(c("white", "#FDDBC7", "#D6604D", "#B2182B"))(50),
           cluster_rows = FALSE, cluster_cols = FALSE,
           annotation_row = row_anno,
           annotation_colors = anno_colors,
           gaps_row = gap_positions,
           fontsize_row = 8, fontsize_col = 11,
           main = "GO:BP Enrichment by Eosinophil Cluster",
           angle_col = 0,
           border_color = "grey90")
  dev.off()
  cat("  Saved: 08_go_heatmap_clusters.pdf\n")

  write.csv(combined_go,
            file.path(enrich_dir, "go_bp_all_clusters_top10.csv"),
            row.names = FALSE)
}

cat("\nDone! 08_pathway_eos_clusters.R\n")
sessionInfo()
