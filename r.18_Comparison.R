signal_heatmap<-function(gene ,signal ,cellchat){

  plot<-netVisual_heatmap(cellchat, signaling = signal, color.heatmap = "Reds")

  print(plot)
}

signal_heatmap("PARP4","COLLAGEN",cellchat_PARP4)
signal_heatmap("PARP4","CD99",cellchat_PARP4)
signal_heatmap("HSPA4L","COLLAGEN",cellchat_HSPA4L)
signal_heatmap("HSPA4L","CD99",cellchat_HSPA4L)

LR_contribution<-function(gene,signal,cellchat){

  nc<-netAnalysis_contribution(cellchat, signaling = signal)
  print(nc)
}
LR_contribution("PARP4","COLLAGEN",cellchat_PARP4)
LR_contribution("PARP4","CD99",cellchat_PARP4)
LR_contribution("HSPA4L","COLLAGEN",cellchat_HSPA4L)
LR_contribution("HSPA4L","CD99",cellchat_HSPA4L)

library(CellChat)

plot_hierarchy_LR <- function(gene, signal, cellchat) {
  contrib_plot <- netAnalysis_contribution(cellchat, signaling = signal)
  if(is.null(contrib_plot)) {
    message(paste("在", signal, "通路中没有找到显著的配体-受体对。跳过绘制。"))
    return(invisible(NULL))
  }
  contrib_data <- contrib_plot$data
  contrib_data_sorted <- contrib_data[order(contrib_data$contribution, decreasing = TRUE), ]
  top1_lr_name <- as.character(contrib_data_sorted$name[1])

  top1_lr_name_format <- gsub(" - ", "_", top1_lr_name)
  message(paste("通路", signal, "中贡献最大的 L-R 对是:", top1_lr_name_format))

  pairLR_all <- extractEnrichedLR(cellchat, signaling = signal, geneLR.return = FALSE)
  LR_show <- pairLR_all[pairLR_all$interaction_name == top1_lr_name_format, , drop = FALSE]

  par(xpd = TRUE, col.main = "black", font.main = 2)
  netVisual_individual(cellchat,
                       signaling = signal,
                       pairLR.use = LR_show,
                       layout = "hierarchy",
                       vertex.receiver = c(3, 4))

}

plot_hierarchy_LR("PARP4", "COLLAGEN", cellchat_PARP4)
plot_hierarchy_LR("PARP4", "CD99", cellchat_PARP4)

plot_hierarchy_LR("HSPA4L", "COLLAGEN", cellchat_HSPA4L)
plot_hierarchy_LR("HSPA4L", "CD99", cellchat_HSPA4L)

library(Seurat)
library(ggplot2)
library(CellChat)

plot_pathway_genes_violin <- function(signal, cellchat_obj, seurat_obj, group_col) {

  db <- CellChatDB.human
  pathway_interactions <- db$interaction[db$interaction$pathway_name == signal, ]

  genes_ligand <- unique(pathway_interactions$ligand)

  genes_receptor_raw <- unique(pathway_interactions$receptor)
  genes_receptor <- unique(unlist(strsplit(genes_receptor_raw, "_")))

  all_pathway_genes <- unique(c(genes_ligand, genes_receptor))

  genes_to_plot <- intersect(all_pathway_genes, rownames(seurat_obj))
  if(length(genes_to_plot) == 0) {
    message("在数据中未找到该通路相关的基因，跳过绘图。")
    return(invisible(NULL))
  }
  message(paste("即将绘制", length(genes_to_plot), "个", signal, "通路相关基因的小提琴图。"))

  Idents(seurat_obj) <- group_col

  p <- VlnPlot(seurat_obj,
               features = genes_to_plot,
               pt.size = 0,
               raster = FALSE,
               ncol = min(length(genes_to_plot), 4)) +
    theme(legend.position = "right")
  print(p)
  genes<-c("COL6A2","CD44")
  p_gene<-VlnPlot(seurat_obj,
                  features = genes,
                  pt.size = 0,
                  raster = FALSE,
                  ncol = min(length(genes), 2))
  print(p_gene)
  message("绘制完成")
}

Idents(data) <- "group_PARP4"

plot_pathway_genes_violin(signal = "COLLAGEN",
                          cellchat_obj = cellchat_PARP4,
                          seurat_obj = data,
                          group_col = "group_PARP4")
