library(Seurat)
data <- single_cell
geneset <- target_set
Idents(data) <- "celltype"
table(Idents(data))
head(Idents(data))

data@meta.data[1,]
geneset$Genes[1:5]

library(dplyr)
library(ggplot2)
library(pheatmap)
library(RColorBrewer)

library(AUCell)
library(UCell)
library(singscore)
library(GSVA)

target_genes <- unique(geneset$Genes)

inter_genes <- intersect(target_genes, rownames(data))
inter_genes<-data.frame(genes=inter_genes)

message(paste0("原始基因数: ", length(target_genes),
               " | 匹配到数据的基因数: ", length(inter_genes$genes)))

gene_list <- list(TRGs = inter_genes$genes)

data <- AddModuleScore(object = data, features = gene_list, name = "AddModuleScore_raw", ctrl = 80)
data$Add <- data$AddModuleScore_raw1
data$AddModuleScore_raw1<- NULL

my_maxRank <- max(2000, length(gene_list[[1]]) + 100)
message(paste0("正在使用 maxRank: ", my_maxRank))
data <- AddModuleScore_UCell(data,
                             features = gene_list,
                             name = "_UCell",
                             maxRank = my_maxRank)

colnames(data@meta.data)[colnames(data@meta.data) == "TRGs_UCell"] <- "UCell"

exprMatrix <- GetAssayData(data, slot = "counts")
cells_rankings <- AUCell_buildRankings(exprMatrix, plotStats=FALSE, verbose=FALSE)
cells_AUC <- AUCell_calcAUC(gene_list, cells_rankings)

auc_scores <- t(getAUC(cells_AUC))
data$AUCell <- auc_scores[,1]

expr_norm <- as.matrix(GetAssayData(data, slot = "data"))
ssgsea_params <- ssgseaParam(exprData = expr_norm,
                             geneSets = gene_list)

ssgsea_res <- gsva(ssgsea_params, verbose = FALSE)

data$ssgsea <- ssgsea_res[1, ]

rankData <- rankGenes(expr_norm)

score_res <- simpleScore(rankData, upSet = inter_genes$genes)
data$singscore <- score_res$TotalScore

data$Scoring <- colMeans(expr_norm[inter_genes$genes, ])

scores_df <- FetchData(data, vars = c("celltype",
                                      "Add", "UCell", "AUCell",
                                      "ssgsea", "singscore", "Scoring"))

plot_data <- scores_df %>%
  group_by(celltype) %>%
  summarise(
    Add = mean(Add),
    UCell = mean(UCell),
    AUCell = mean(AUCell),
    ssgsea = mean(ssgsea),
    singscore = mean(singscore),
    Scoring = mean(Scoring)
  ) %>%
  as.data.frame()

rownames(plot_data) <- plot_data$celltype
plot_data <- plot_data[, -1]

cal_z_score <- scale(plot_data)

star_matrix <- matrix("", nrow = nrow(plot_data), ncol = ncol(plot_data))
rownames(star_matrix) <- rownames(plot_data)
colnames(star_matrix) <- colnames(plot_data)

star_matrix[cal_z_score > 1.05] <- "*"
star_matrix[cal_z_score > 1.1] <- "**"
star_matrix[cal_z_score > 1.15] <- "***"

color_palette <- colorRampPalette(brewer.pal(9, "OrRd"))(100)

p<-pheatmap::pheatmap(plot_data,
                      color = color_palette,
                      scale = "column",
                      cluster_rows = TRUE,
                      cluster_cols = FALSE,
                      border_color = FALSE,

                      display_numbers = star_matrix,
                      fontsize_number = 15,
                      number_color = "white",

                      angle_col = 45,
                      fontsize = 8,

                      fontsize_main = 10,
                      treeheight_row = 0,

                      main = "TRGs Scores",
                      cellwidth = 30,
                      cellheight = 30
)

library(colorspace)

p_AUCell <- Nebulosa::plot_density(data, "AUCell", size = 0.1) +
  scale_color_continuous_sequential(palette = "RedOr")+
  theme_classic() +
  ggtitle("Distribution") +
  theme(plot.title = element_text(hjust = 0.5))+
  xlab("UMAP_1") +
  ylab("UMAP_2")

label_data <- as.data.frame(data@reductions$umap@cell.embeddings)
label_data$celltype <- data$celltype

centers <- label_data %>%
  group_by(celltype) %>%
  summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2))

library(ggrepel)
AUCell_plot <- p_AUCell +
  ggrepel::geom_text_repel(
    data = centers,
    aes(x = UMAP_1, y = UMAP_2, label = celltype),
    size = 3.3,
    fontface = "bold",
    color = "black",
    bg.color = "white",

    box.padding = 0.6,
    point.padding = 0.6,
    segment.color = 'black',
    segment.size = 0.3,
    max.overlaps = Inf
  )+theme(aspect.ratio = 1)
print(AUCell_plot)

AUCell_median <- median(data$AUCell)
message(paste("AUCell得分中位数:", round(AUCell_median, 4)))
data$TRGs_group <- ifelse(data$AUCell >= AUCell_median, "high", "low")
table(data$TRGs_group)

data@meta.data$TRGs_group <- data$TRGs_group
sc_grouped <- data

p_group <- DimPlot(data,
                   group.by = "TRGs_group",
                   cols = c("low" = "#2A74A6", "high" = "#EE7A33"),
                   pt.size = 0.5,
                   order =FALSE) +

  theme_classic() +
  ggtitle("Groups") +
  theme(plot.title = element_text(hjust = 0.5),aspect.ratio = 1) +
  xlab("UMAP_1") +
  ylab("UMAP_2") +
  theme(
    panel.border = element_rect(colour = "black", fill = NA, size = 0.5),
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black"),
    legend.position = c(0.01, 0.01),
    legend.justification = c(0, 0)
  )
print(p_group)
