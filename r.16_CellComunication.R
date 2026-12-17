library(CellChat)
library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)

options(future.globals.maxSize = 10 * 1024^3)

options(stringsAsFactors = FALSE)
future::plan("multisession", workers = 4)

data <- sc_grouped
Idents(data) <- "celltype"

csc_cells <- WhichCells(data, idents = "CSC")
expr_matrix <- GetAssayData(data, slot = "data", assay = "RNA")

parp4_vals <- expr_matrix["PARP4", csc_cells]
hspa4l_vals <- expr_matrix["HSPA4L", csc_cells]

parp4_cutoff <- mean(parp4_vals)
hspa4l_cutoff <- mean(hspa4l_vals)

data$group_PARP4 <- as.character(data$celltype)

is_parp4_pos <- parp4_vals > parp4_cutoff
data$group_PARP4[csc_cells[is_parp4_pos]] <- "PARP4+ CSC"
data$group_PARP4[csc_cells[!is_parp4_pos]] <- "PARP4- CSC"

data$group_HSPA4L <- as.character(data$celltype)
is_hspa4l_pos <- hspa4l_vals > hspa4l_cutoff
data$group_HSPA4L[csc_cells[is_hspa4l_pos]] <- "HSPA4L+ CSC"
data$group_HSPA4L[csc_cells[!is_hspa4l_pos]] <- "HSPA4L- CSC"

table(data$group_PARP4)
table(data$group_HSPA4L)

run_cellchat_analysis <- function(seurat_obj, group_col_name) {
  data.input <- GetAssayData(seurat_obj, assay = "RNA", slot = "data")
  meta <- seurat_obj@meta.data

  all_groups <- unique(meta[[group_col_name]])
  csc_groups <- grep("CSC", all_groups, value = TRUE)
  other_groups <- setdiff(all_groups, csc_groups)
  csc_sorted <- sort(csc_groups, decreasing = TRUE)
  meta[[group_col_name]] <- factor(meta[[group_col_name]], levels = c(csc_sorted, other_groups))

  cellchat <- createCellChat(object = data.input, meta = meta, group.by = group_col_name)

  CellChatDB <- CellChatDB.human
  cellchat@DB <- CellChatDB

  cellchat <- subsetData(cellchat)
  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)

  cellchat <- computeCommunProb(cellchat, raw.use = TRUE, type = "triMean")
  cellchat <- filterCommunication(cellchat, min.cells = 10)

  cellchat <- computeCommunProbPathway(cellchat)
  cellchat <- aggregateNet(cellchat)
  return(cellchat)
}

message("正在运行 PARP4 分组的 CellChat 分析...")
cellchat_PARP4 <- run_cellchat_analysis(data, "group_PARP4")
message("正在运行 HSPA4L 分组的 CellChat 分析...")
cellchat_HSPA4L <- run_cellchat_analysis(data, "group_HSPA4L")

num_others1 <- length(unique(cellchat_PARP4@idents)) - 2
my_colors_parp4 <- c("#E41A1C", "#377EB8", "#BC9DCC","#1C9E77")

num_others2 <- length(unique(cellchat_HSPA4L@idents)) - 2
my_colors_hspa4l <- c("#E41A1C", "#377EB8","#BC9DCC","#1C9E77")

groupSize_parp4 <- as.numeric(table(cellchat_PARP4@idents))

par(col.main = "black", xpd = TRUE,font.main = 2)
netVisual_circle(cellchat_PARP4@net$count, vertex.weight = groupSize_parp4, weight.scale = T,
                 label.edge= F, title.name = "Number of interactions (PARP4)",
                 color.use = my_colors_parp4)

par(col.main = "black", xpd = TRUE,font.main = 2)
netVisual_circle(cellchat_PARP4@net$weight, vertex.weight = groupSize_parp4, weight.scale = T,
                 label.edge= F, title.name = "Interaction Strength (PARP4)",
                 color.use = my_colors_parp4)

groupSize_hspa <- as.numeric(table(cellchat_HSPA4L@idents))
par(col.main = "black", xpd = TRUE,font.main = 2)
netVisual_circle(cellchat_HSPA4L@net$count, vertex.weight = groupSize_hspa, weight.scale = T,
                 label.edge= F, title.name = "Number of interactions (HSPA4L)",
                 color.use = my_colors_hspa4l)

par(col.main = "black", xpd = TRUE,font.main = 2)
netVisual_circle(cellchat_HSPA4L@net$weight, vertex.weight = groupSize_hspa, weight.scale = T,
                 label.edge= F, title.name = "Interaction Strength (HSPA4L)",
                 color.use = my_colors_hspa4l)

mat <- cellchat_PARP4@net$weight
par(mfrow = c(2,2), xpd=TRUE)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2,color.use = my_colors_parp4, vertex.weight = groupSize_parp4, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
}

mat <- cellchat_HSPA4L@net$weight
par(mfrow = c(2,2), xpd=TRUE)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, color.use = my_colors_hspa4l, vertex.weight = groupSize_hspa, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
}
