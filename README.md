# Keratoconus transcriptomic analyses

These 20 R scripts cover gene-set scoring, differential expression, feature selection, expression and receiver operating characteristic analyses, pseudotime and cell–cell communication. They use objects in the current R session. The archive contains code only.

## Running the analyses

Start a fresh interactive R session, prepare the objects below and run the scripts in the same workspace. Run **01 → 02 → 04 → 03 → 05–20**. Script 03 uses the training expression matrix produced by 04. Run code interactively to display figures and inspect named plot objects before later scripts reuse their names.

| Scripts | Analysis and results |
| --- | --- |
| 01–02 | Score the target genes and split cells at the median AUCell score. Retain `sc_grouped`, `inter_genes`, `group_de`, `group_up`, `group_down` and the CSC results. |
| 04 | Map GeneID to Symbol and average duplicate symbols. Retain `train_tpm`, `test_tpm` and `model_data`. |
| 03 | Intersect single-cell and bulk results and examine enrichment, correlations and group expression. |
| 05–09 | Fit LASSO, random forest, XGBoost and support vector machine recursive feature elimination. Script 09 intersects the first three gene lists in `model_genes`. Script 08 reports `svm_genes` separately. |
| 10–12 | Compare expression, plot receiver operating characteristic curves and assess Pearson correlations. Keep `dds` from 10 for 11 and `final_genes` from 11 for 12. |
| 13–15 | Plot single-cell expression and infer CSC trajectories using Monocle 2. Script 15 uses `cds` from 14. |
| 16–20 | Infer and visualize signaling. Keep the annotated Seurat object and both CellChat objects from 16. Script 19 computes centrality for 20. |

## Required objects

| Object | Structure |
| --- | --- |
| `single_cell` | Processed human Seurat object with RNA counts, normalized data, UMAP coordinates and metadata fields `celltype`, `diseasetype` and `leiden_res_0.30`. The scripts use CSC, CEC and IMC labels and the disease groups KC and CON. |
| `target_set` | Data frame with gene symbols in `Genes`. |
| `bulk_de` | Training differential expression table with gene symbols in `X` and direction in `change`, including the label `up`. |
| `down_targets` | Data frame with the study's downregulated target gene symbols in `genes` for the last comparison in 03. |
| `train_expression`, `test_expression` | GSE112155 and GSE151631 transcript per million (TPM) tables, respectively. Each has a `GeneID` column and numeric sample columns. |
| `annotation` | Human GRCh38.p13 gene annotation with `GeneID` and `Symbol`. |
| `train_counts` | GSE112155 gene-by-sample count matrix with symbols as row names and sample IDs as column names. Match the column order to the training TPM table before running 04. |
| `train_metadata` | Data frame in count-matrix column order. Column 2 contains sample IDs and column 4 is `Group` with labels Control and KC. |
| `test_metadata` | GSE151631 data frame with sample IDs as row names and fields `Group` and `Accession`. Use Control and KC labels. Match both metadata rows and TPM columns to the 26-sample order specified in 10 and 11. |

## Software

Install the packages listed below before running the scripts. Use Monocle 2 with a compatible igraph release and a GSVA release supporting `ssgseaParam`. The original package versions were not recorded in the scripts.

AUCell, caret, CellChat, circlize, clusterProfiler, colorspace, ComplexHeatmap, corrplot, cowplot, DESeq2, dplyr, enrichplot, future, ggalluvial, ggExtra, ggnewscale, ggplot2, ggpubr, ggrepel, ggsci, glmnet, GOplot, grid, gridExtra, GSVA, igraph, kernlab, magrittr, Matrix, mlbench, monocle, msigdbr, Nebulosa, NMF, org.Hs.eg.db, patchwork, pheatmap, pROC, PRROC, randomForest, RColorBrewer, readr, regplot, reshape2, rms, scales, scatterpie, Seurat, singscore, stringr, survival, tibble, tidyr, tidyverse, topGO, UCell, VennDiagram, xgboost.

R 4.5.1 parsed all scripts. Reproducing the numerical results requires the study inputs listed above.
