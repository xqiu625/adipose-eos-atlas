#!/usr/bin/env Rscript

# Macrophage subtype assignment (M1, M2 Surface, M2 Functional) for Fig. S8 and Figs. 3-4.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

set.seed(42)

SCRIPTS <- dirname(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]))
source(file.path(SCRIPTS, "00_theme.R"))

BASE <- Sys.getenv("EOS_ATLAS_BASE", ".")
fig_dir <- file.path(BASE, "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# Module score gene sets (Mgl2 is the official MGI/Ensembl symbol for CD301b)
m1_genes      <- c("Itgax", "Cd80", "Tnf", "Il6", "Ccl2")
m2_surf_genes <- c("Mrc1", "Lyve1", "Mgl2", "Cd163")
m2_func_genes <- c("Chil3", "Il10", "Arg1", "Tgfb1", "Clec10a")

# --- Load annotated object and subset macrophages ----------------------------
cat("Loading annotated object...\n")
obj <- readRDS(file.path(BASE, "all_cells_annotated.rds"))
if (inherits(obj[["RNA"]], "Assay5")) obj[["RNA"]] <- JoinLayers(obj[["RNA"]])

cat("Subsetting macrophages...\n")
mac <- subset(obj, celltype == "Macrophages")
cat(sprintf("  %d macrophages extracted\n", ncol(mac)))

# --- Normalize and compute module scores -------------------------------------
cat("Normalizing data...\n")
mac <- NormalizeData(mac, verbose = FALSE)

cat("Computing module scores...\n")
for (set_name in c("m1_genes", "m2_surf_genes", "m2_func_genes")) {
  genes_check <- get(set_name)
  missing_g <- setdiff(genes_check, rownames(mac))
  if (length(missing_g) > 0) {
    warning(sprintf("%s: missing gene(s) in expression matrix: %s",
                    set_name, paste(missing_g, collapse = ", ")))
  }
}
mac <- AddModuleScore(mac, features = list(m1_genes),      name = "M1_score",
                      ctrl = 50, verbose = FALSE)
mac <- AddModuleScore(mac, features = list(m2_surf_genes), name = "M2_Surf_score",
                      ctrl = 50, verbose = FALSE)
mac <- AddModuleScore(mac, features = list(m2_func_genes), name = "M2_Func_score",
                      ctrl = 50, verbose = FALSE)

# Seurat appends "1" to module score names
mac$M1_score      <- mac$M1_score1
mac$M2_Surf_score <- mac$M2_Surf_score1
mac$M2_Func_score <- mac$M2_Func_score1

# --- Assign each cell to the highest-scoring subtype -------------------------
cat("Assigning macrophage subtypes...\n")
score_mat <- data.frame(
  M1      = mac$M1_score,
  M2_Surf = mac$M2_Surf_score,
  M2_Func = mac$M2_Func_score
)
max_idx <- apply(score_mat, 1, which.max)
subtype_labels <- c("Mac_M1", "Mac_M2_Surf", "Mac_M2_Func")
mac$mac_subtype <- subtype_labels[max_idx]

cat("  Subtype distribution:\n")
print(table(mac$mac_subtype))

# --- Figures ------------------------------------------------------------------

# UMAP colored by subtype
cat("Plotting UMAP by subtype...\n")
pdf(file.path(fig_dir, "06_mac_umap_subtype.pdf"), width = 7, height = 6)
print(DimPlot(mac, group.by = "mac_subtype", cols = mac_colors, pt.size = 0.5) +
        ggtitle("Macrophage Subtypes") + theme_umap())
dev.off()

# Violin plot of module scores
cat("Plotting module score violins...\n")
violin_df <- mac@meta.data %>%
  select(mac_subtype, M1_score, M2_Surf_score, M2_Func_score) %>%
  pivot_longer(cols = c(M1_score, M2_Surf_score, M2_Func_score),
               names_to = "module", values_to = "score") %>%
  mutate(module = gsub("_score", "", module))

pdf(file.path(fig_dir, "06_mac_module_violins.pdf"), width = 10, height = 5)
print(
  ggplot(violin_df, aes(x = mac_subtype, y = score, fill = mac_subtype)) +
    geom_violin(scale = "width", trim = TRUE) +
    geom_boxplot(width = 0.1, outlier.size = 0.3, fill = "white") +
    facet_wrap(~ module, scales = "free_y") +
    scale_fill_manual(values = mac_colors) +
    labs(x = "Subtype", y = "Module Score",
         title = "Macrophage Module Scores by Subtype") +
    theme_pub() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "none")
)
dev.off()

# Composition by condition
cat("Plotting composition by condition...\n")
comp_df <- mac@meta.data %>%
  group_by(condition, mac_subtype) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(condition) %>%
  mutate(frac = n / sum(n))

pdf(file.path(fig_dir, "06_mac_composition_condition.pdf"), width = 8, height = 6)
print(
  ggplot(comp_df, aes(x = condition, y = frac, fill = mac_subtype)) +
    geom_bar(stat = "identity", position = "stack") +
    scale_fill_manual(values = mac_colors) +
    labs(x = "Condition", y = "Fraction", fill = "Subtype",
         title = "Macrophage Subtype Composition by Condition") +
    theme_pub() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
)
dev.off()

# --- Save mac object ----------------------------------------------------------
cat("Saving mac_subtyped.rds...\n")
saveRDS(mac, file.path(BASE, "mac_subtyped.rds"))

# Per-sample subtype composition summary (biological-replicate level)
sample_comp <- mac@meta.data %>%
  group_by(orig.ident, condition, genotype, sex, infection, mac_subtype) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(orig.ident) %>%
  mutate(frac = n / sum(n))
write.csv(sample_comp, file.path(fig_dir, "06_mac_composition_per_sample.csv"),
          row.names = FALSE)

# =============================================================================
# Macrophage subtypes highlighted on the all-cells UMAP (Fig. S8)
# =============================================================================
cat("\n=== Macrophage subtypes on all-cells UMAP ===\n")

obj$mac_subtype <- NA_character_
obj$mac_subtype[colnames(obj) %in% colnames(mac)] <-
  mac$mac_subtype[match(
    colnames(obj)[colnames(obj) %in% colnames(mac)],
    colnames(mac)
  )]

obj$mac_highlight <- ifelse(is.na(obj$mac_subtype), "Other", obj$mac_subtype)
highlight_colors <- c(mac_colors, "Other" = "grey90")

p_mac_on_all <- DimPlot(obj, group.by = "mac_highlight",
                         cols = highlight_colors, pt.size = 0.3,
                         order = c("Mac_M1", "Mac_M2_Func", "Mac_M2_Surf")) +
  ggtitle("Macrophage subtypes on all-cells UMAP") + theme_umap()
save_pdf(p_mac_on_all, file.path(fig_dir, "06_mac_subtypes_on_allcells_umap.pdf"), 10, 8)

p_mac_split <- DimPlot(obj, group.by = "mac_highlight",
                        cols = highlight_colors, pt.size = 0.2,
                        split.by = "condition", ncol = 3,
                        order = c("Mac_M1", "Mac_M2_Func", "Mac_M2_Surf")) +
  ggtitle("Mac subtypes by condition") + theme_umap() +
  theme(strip.text = element_text(size = 9))
save_pdf(p_mac_split, file.path(fig_dir, "06_mac_subtypes_on_allcells_split.pdf"), 18, 10)

rm(obj); gc()

cat("\nDone! 06_mac_subtype.R completed successfully.\n")
sessionInfo()
