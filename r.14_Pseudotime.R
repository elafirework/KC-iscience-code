library(igraph)

print(packageVersion("igraph"))

library(Seurat)

data <- sc_grouped
csc_data <- subset(data, subset = celltype == "CSC")
set.seed(123)

if (ncol(csc_data) > 15000) {
  csc_data <- subset(csc_data, cells = sample(Cells(csc_data), 15000))
  message("已对 CSC 细胞进行下采样至 15,000 个以进行轨迹分析")
}
csc_data <- FindVariableFeatures(csc_data, selection.method = "vst", nfeatures = 2000)

library(dplyr)
library(ggplot2)
library(msigdbr)

library(monocle)
matrix_count <- GetAssayData(csc_data, assay = "RNA", slot = "counts")
pd_data <- csc_data@meta.data
var_genes <- VariableFeatures(csc_data)

pd <- new("AnnotatedDataFrame", data = pd_data)
fData <- data.frame(gene_short_name = rownames(matrix_count), row.names = rownames(matrix_count))
fd <- new("AnnotatedDataFrame", data = fData)
cds <- newCellDataSet(matrix_count,
                      phenoData = pd,
                      featureData = fd,
                      lowerDetectionLimit = 0.5,
                      expressionFamily = negbinomial.size())

cds <- estimateSizeFactors(cds)
cds <- estimateDispersions(cds)

cds <- setOrderingFilter(cds, var_genes)

cds <- reduceDimension(cds, max_components = 2, method = 'DDRTree', verbose = TRUE)
cds <- orderCells(cds)

library(scatterpie)
library(igraph)

plot_traj<- function(cds, gene_name,
                     pie_scale = 0.05,
                     pie_offset = 0.15) {

  reduced_coords <- as.data.frame(t(reducedDimS(cds)))
  colnames(reduced_coords) <- c("Component1", "Component2")

  plot_df <- cbind(reduced_coords, pData(cds))

  gene_id <- row.names(subset(fData(cds), gene_short_name == gene_name))

  expr_val <- exprs(cds)[gene_id, ]

  mean_val <- mean(expr_val)
  plot_df$Gene_Group <- ifelse(expr_val >= mean_val, "Pos", "Neg")

  pie_data <- plot_df %>%
    group_by(State) %>%
    summarise(
      x_center = mean(Component1),
      y_center = mean(Component2),
      Pos = sum(Gene_Group == "Pos"),
      Neg = sum(Gene_Group == "Neg"),
      Total = n()
    ) %>%
    mutate(radius = diff(range(plot_df$Component1)) * pie_scale)

  y_midpoint <- mean(range(plot_df$Component2))
  y_span <- diff(range(plot_df$Component2))

  pie_data$x_pie <- pie_data$x_center
  pie_data$y_pie <- ifelse(pie_data$y_center > y_midpoint,
                           pie_data$y_center + (y_span * pie_offset),
                           pie_data$y_center - (y_span * pie_offset))

  mst <- cds@minSpanningTree
  edge_list <- as_edgelist(mst)

  Z <- t(reducedDimK(cds))

  edge_df <- data.frame(
    x = Z[edge_list[,1], 1],
    y = Z[edge_list[,1], 2],
    xend = Z[edge_list[,2], 1],
    yend = Z[edge_list[,2], 2]
  )

  pseudotime_colors <- c("#7e62a3", "#46bac2", "#FFCC33")

  pie_fill_colors <- c("Pos" = "#FBB463", "Neg" = "#8DD1C6")

  x_range <- range(plot_df$Component1)
  y_range <- range(plot_df$Component2)
  x_origin <- x_range[1] - diff(x_range)*0.05
  y_origin <- y_range[1] - diff(y_range)*0.05

  p <- ggplot() +

    geom_point(data = plot_df, aes(x = Component1, y = Component2, color = Pseudotime),
               size = 0.8, alpha = 0.6) +
    scale_color_gradientn(colors = pseudotime_colors, name = "Pseudotime") +

    geom_segment(data = edge_df, aes(x=x, y=y, xend=xend, yend=yend),
                 color="black", size=0.5, alpha=0.5) +

    geom_scatterpie(data = pie_data, aes(x=x_pie, y=y_pie, r=radius),
                    cols = c("Pos", "Neg"), color = "black", size=0.1) +
    scale_fill_manual(values = pie_fill_colors, name = "Group") +

    theme_void() +
    labs(title = paste(gene_name, " Expression")) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 16),
      legend.position = "right",
      aspect.ratio = 1
    ) +

    annotate("segment", x = x_origin, xend = x_origin + diff(x_range)*0.2,
             y = y_origin, yend = y_origin, size = 0.7) +
    annotate("segment", x = x_origin, xend = x_origin,
             y = y_origin, yend = y_origin + diff(y_range)*0.2, size = 0.7) +
    annotate("text", x = x_origin + diff(x_range)*0.1, y = y_origin - diff(y_range)*0.05,
             label = "Component 1", size = 3.5) +
    annotate("text", x = x_origin - diff(x_range)*0.05, y = y_origin + diff(y_range)*0.1,
             label = "Component 2", size = 3.5, angle = 90)

  return(p)
}

p_parp4 <- plot_traj(cds, "PARP4", pie_scale = 0.03, pie_offset = 0.18)
p_hspa4l <- plot_traj(cds, "HSPA4L", pie_scale = 0.03, pie_offset = 0.18)

pseudo_time_diff<- differentialGeneTest(cds, cores =6, fullModelFormulaStr ="~sm.ns(Pseudotime)")
pseudo_time_diff<- arrange(pseudo_time_diff, qval)
pseudo_time_diff<- pseudo_time_diff[pseudo_time_diff$qval <0.01,]
top_gene<- rownames(pseudo_time_diff)[1:50]
p<- plot_pseudotime_heatmap(cds[top_gene, ], num_clusters =3, show_rownames = T, return_heatmap = T)

library(monocle)
library(dplyr)
library(ggplot2)

expressed_genes <- var_genes

message("开始计算随时间变化的基因 (几小时)...")
pseudo_time_diff <- differentialGeneTest(cds[expressed_genes, ],
                                         cores = 4,
                                         fullModelFormulaStr = "~sm.ns(Pseudotime)")

pseudo_time_diff_sig <- pseudo_time_diff %>%
  filter(qval < 0.01) %>%
  arrange(qval)

top_genes <- rownames(pseudo_time_diff_sig)[1:100]

target_genes <- c("PARP4", "HSPA4L")
for (g in target_genes) {

  if (!(g %in% top_genes) && (g %in% rownames(cds))) {
    top_genes <- c(g, top_genes)
  }
}
top_genes <- unique(top_genes)

p_heat <- plot_pseudotime_heatmap(cds[top_genes, ],
                                  num_clusters = 4,
                                  cores = 1,
                                  show_rownames = TRUE,
                                  return_heatmap = TRUE)
