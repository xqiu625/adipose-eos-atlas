# Adipose Eosinophil Atlas

[![PNAS Nexus](https://img.shields.io/badge/PNAS%20Nexus-2026%20%7C%20pgag365-0D3D35.svg)](https://doi.org/10.1093/pnasnexus/pgag365)
[![GEO](https://img.shields.io/badge/GEO-GSE311941-1D4ED8.svg)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE311941)
[![Stack](https://img.shields.io/badge/Stack-R%20%7C%20Python%20%7C%20SLURM-6D28D9.svg)](#software-stack)
[![License: MIT](https://img.shields.io/badge/License-MIT-15803D.svg)](LICENSE)

Analysis code accompanying the *PNAS Nexus* study of adipose eosinophil heterogeneity, biological sex, RELMα, and macrophage communication networks in diet-induced obesity.

> **Paper:** Ruggiero-Ruff RE\*, **Qiu X\***, Vance L, He Y, Coss D, Godzik A, Nair MG. **Single-cell heterogeneity of adipose eosinophils is shaped by sex and RELMα and linked to macrophage communication networks in obesity.** *PNAS Nexus*. 2026;5(11):pgag365.
> [Read the article](https://academic.oup.com/pnasnexus/article/5/11/pgag365/8995448) · [DOI: 10.1093/pnasnexus/pgag365](https://doi.org/10.1093/pnasnexus/pgag365) · \*Equal contribution (co-first authors).

---

## Study overview

The study profiles adipose immune cells from high-fat-diet-fed (HFD) mice to examine how eosinophil states vary with biological sex, RELMα deficiency, and helminth infection. It combines single-cell transcriptomics with spectral flow cytometry and RNAscope in situ hybridization; this repository contains the computational analysis and plotting scripts.

| Published dataset | Scope |
|---|---|
| Immune-cell atlas | **37,334 cells** spanning seven immune cell types |
| Eosinophil subcluster analysis | **7,461 eosinophils** resolved into six clusters (`C0–C5`) |
| Experimental comparisons | Male vs. female; wild type vs. RELMα-deficient mice; uninfected vs. helminth-infected females under HFD |
| Sequencing accession | [GSE311941](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE311941), as reported in the paper's Data Availability statement |

*These counts summarize the dataset reported in the published article; raw sequencing data are available under [GSE311941](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE311941).*

## Main findings reported in the paper

- **Eosinophil heterogeneity:** Six transcriptional clusters (`C0–C5`) differ in abundance across sex, RELMα status, and infection. Females and infected mice are enriched for type 2/homeostatic-associated programs, whereas males and RELMα-deficient mice show greater representation of inflammatory/MHCII-associated programs.
- **Macrophage communication:** CellChat highlights candidate eosinophil–macrophage networks, including CCL6-associated interactions and a prominent role for eosinophil cluster `C3`.
- **Regulatory programs:** Per-cluster pySCENIC identifies cluster-associated, sex-dependent, and HFD-enriched regulon activity, providing candidates for functional follow-up.

---

## From paper figures to analysis scripts

Every script in this repository maps directly to the published figures, supplementary figures, or required upstream processing stages.

| Paper section | Related analysis | Entry points in this repository |
|---|---|---|
| **Upstream & Preprocessing** | Cell Ranger `multi` (v8.0.1), Scrublet doublets, DecontX, QC | [upstream_cellranger/](scripts/upstream_cellranger), [Scrublet](scripts/00_a_doublet_detection_per_sample.py), [DecontX](scripts/00_decontx_per_sample.R), [QC & merge](scripts/01_qc_doublet_filter.R) |
| **Figure 1** | Immune-cell UMAP (1B), marker dot plot (1C), sample-level pseudobulk DESeq2 & volcano plots (1D–G), GSEA GO:BP (1D–G) | [All-cell UMAP](scripts/02_all_cells_umap.R), [annotation](scripts/03_annotate_celltypes.R), [pseudobulk DESeq2](scripts/07_c_deg_pseudobulk.R), [Figure 1 plots & GSEA](scripts/25_fig1_revision_v3.R) |
| **Figure 2** | Eosinophil subclusters (2A, 2D), marker dot plot (2B), GO:BP heatmap (2C), sccomp composition (2D/text), three-way integration, Monocle 3 trajectory & pseudotime (2G–H), cross-dataset similarity dendrogram (2I), pseudotime heatmap (2J) | [Subclustering](scripts/04_eos_subcluster.R), [marker dot plot](scripts/31_fig2B_dotplot.R), [GO:BP heatmap](scripts/08_pathway_eos_clusters.R), [sccomp composition](scripts/20_compositional_analysis.R), [three-way integration](scripts/24_integrate_qiu_hu_gurtner.R), [Monocle 3](scripts/11_b_monocle3_integrated.R), [similarity dendrogram](scripts/30_cross_dataset_similarity.R), [pseudotime heatmap](scripts/32_fig2J_pseudotime_heatmap.R) |
| **Figure 3** | Macrophage subtypes, combined object, CellChat, chord diagram (3A), difference heatmaps (3B), CCL roles (3C), CCL sender/receiver (3D), Eos↔Mac CCL heatmaps (3E–F) | [Macrophage annotation](scripts/06_mac_subtype.R), [combined object](scripts/09_eos_mac_combined_umap.R), [CellChat](scripts/10_cellchat.R), [chord diagram (3A)](scripts/44_fig3A_chord_revised.R), [diff heatmaps & CCL roles (3B–C)](scripts/10_b_cellchat_manuscript_figures.R), [CCL sender/receiver (3D)](scripts/10_c_cellchat_fig3d.R), [CCL heatmaps (3E–F)](scripts/33_fig3EF_cellchat_ccl_heatmap.R) |
| **Figure 4** | Condition-specific top-10 CCL interaction dot plots (4A–B) | [CCL dot plots (4A–B)](scripts/34_fig4AB_ccl_dotplot.R) |
| **Figure 5** | Per-cluster pySCENIC, Eos+Mac AUCell heatmap (5A), GRN coactivity network (5B), sex-differential regulons (5C), Hu reference pySCENIC, AUCell dendrogram (5D), merged regulon dot plot (5E) | [Metadata & Mac export](scripts/14_scenic_export.R), [per-cluster loom export](scripts/14_c_export_per_cluster_loom.R), [loom builder](scripts/14_d_create_looms.py), [per-cluster pySCENIC](scripts/15_c_scenic_per_cluster.sh), [Eos/Mac heatmap (5A)](scripts/16_b_scenic_eos_mac_heatmap.py), [GRN network (5B)](scripts/16_d_grn_network.py), [sex regulons (5C)](scripts/16_e_sex_diff_regulons.py), [Hu per-depot pySCENIC](scripts/42_scenic_hu.sh), [AUCell dendrogram (5D)](scripts/42_b_regulon_compare_aucell.py), [merged dot plot (5E)](scripts/42_h_regulon_merged_dotplot.py) |
| **Supplementary Figures & Table S1** | Per-sample QC & DecontX histograms (Figs. S3–S4), resolution selection (Fig. S5), Gurtner intestinal comparison (Fig. S7), macrophage subsets (Fig. S8), regulon AUC violins by condition/replicate (Fig. S9), marker/DEG workbook (Table S1) | [QC supplement (S3–S4)](scripts/17_qc_supplement.R), [resolution assessment (S5)](scripts/04_eos_subcluster.R), [Gurtner integration](scripts/13_integrate_gurtner.R), [intestinal comparison (S7)](scripts/39_gurtner_intestinal_comparison.R), [macrophage subsets (S8)](scripts/06_mac_subtype.R), [regulon violins (S9)](scripts/38_scenic_auc_violin.py), [Excel export (Table S1)](scripts/27_deg_excel_export.R) |

*Spectral flow cytometry (Fig. 2E–F, Fig. S6) and RNAscope in situ hybridization (Fig. 4C–I) provide experimental validation in the paper. Plot styling is shared through [00_theme.R](scripts/00_theme.R).*

---

## Computational workflow

```mermaid
flowchart TD
    A[Cell Ranger multi count matrices] --> B[Per-sample Scrublet and DecontX]
    B --> C[QC, clustering, and cell annotation]
    C --> D[Eosinophil subclusters C0-C5]
    C --> E[Macrophage annotation]
    D --> F[Pseudobulk DESeq2, GO:BP, GSEA, sccomp]
    D --> G[Harmony reference integration and Monocle 3]
    D --> H[CellChat communication inference]
    E --> H
    D --> I[Per-cluster pySCENIC and Hu reference AUCell]
    E --> I
```

## Software stack

| Stage | Primary tools & packages |
|---|---|
| Upstream & QC | Cell Ranger (`multi` v8.0.1), FastQC, Scrublet (Python), DecontX (`celda`), `clustree` |
| Atlas, Integration & Statistics | Seurat (v5.1.0), Harmony, DESeq2 (sample-level pseudobulk), `clusterProfiler`, `sccomp` |
| Trajectory, Communication & GRNs | Monocle 3, CellChat, pySCENIC / AUCell (Python + SLURM) |

## Data, configuration, and reuse

- Obtain the study sequencing data through [GEO (`GSE311941`)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE311941). Raw data, processed Seurat/AnnData objects, and generated figures are not bundled in this repository.
- Reference-integration and cross-dataset scripts expect prepared Hu healthy-adipose (`hu_adipose_eos.rds`) and Gurtner eosinophil (`GSE182001`) Seurat objects; see the paper's Supplementary Methods for preparation details.

## Citation

```bibtex
@article{ruggieroruff2026adipose,
  title   = {Single-cell heterogeneity of adipose eosinophils is shaped by sex and RELM{$\alpha$} and linked to macrophage communication networks in obesity},
  author  = {Ruggiero-Ruff, Rebecca E. and Qiu, Xinru and Vance, L. and He, Y. and Coss, D. and Godzik, A. and Nair, M. G.},
  journal = {PNAS Nexus},
  volume  = {5},
  number  = {11},
  pages   = {pgag365},
  year    = {2026},
  doi     = {10.1093/pnasnexus/pgag365}
}
```

For study design, experimental validation, and interpretation, refer to the [article and supplementary material](https://academic.oup.com/pnasnexus/article/5/11/pgag365/8995448). Code is distributed under the [MIT license](LICENSE).
