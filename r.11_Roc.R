library(pROC)
library(ggplot2)
library(RColorBrewer)
library(ggpubr)
library(cowplot)

genes <- model_genes
normalized_counts <- counts(dds, normalized = TRUE)
genes_roc <- c("PARP4", "HSPA4L")
exprSet_roc <- as.data.frame(t(log2(normalized_counts[genes_roc, ] + 1)))

exprSet_roc$Group <- colData(dds)$group
library(pROC)

selected_genes<-as.character(genes$gene)

my_colors <- c("#FBB463", "#8DD1C6")
for (i in 1:length(selected_genes)) {
  gene <- selected_genes[i]
  this_color <- my_colors[i]

  formula <- as.formula(paste("Group ~", gene))

  dfroc1 <- roc(formula, data = exprSet_roc)

  plot(dfroc1,
       col = this_color,
       legacy.axes = TRUE,
       print.auc = TRUE,
       print.thres = TRUE,
       print.thres.col = this_color,
       print.thres.cex = 1,
       print.thres.pch = 19,
       grid = c(0.2, 0.2),
       grid.col = c("grey", "grey"),
       main = paste(gene, "Train ROC curve"))
}

library(pROC)
library(ggplot2)

exp2 <- test_tpm
info_filtered <- test_metadata
range(exp2)
colnames(exp2)<-c("LE2C","LE4C","LE6C","DN5487","DN5511","DN76411","DN76507","KC276","KC366","KC369","KC388","KC395","KC400","KC406","KJ04","KJ05","KJ06","KJ09","KJ10","KJ11","KJ12","KJ13","KJ14","KJ17","KJ22","KJ25")

exp_subset2 <- exp2[rownames(exp2) %in% selected_genes, ]
exprSet2 <- as.data.frame(t(log2(exp_subset2+1)))

exprSet2$Group <- factor(ifelse(info_filtered$Group == "KC", "KC",
                                ifelse(info_filtered$Group == "Control", "Control", NA)),
                         levels = c("Control", "KC")
)
table(exprSet2$Group)

group2 <- levels(exprSet2$Group)

for (i in 1:length(selected_genes)) {
  gene <- selected_genes[i]
  this_color <- my_colors[i]
  if(!gene %in% colnames(exprSet2)) next

  formula <- as.formula(paste("Group ~", gene))

  dfroc2 <- roc(formula, data = exprSet2)

  plot(dfroc2,
       col = this_color,
       legacy.axes = TRUE,
       print.auc = TRUE,
       print.thres = TRUE,
       print.thres.col = this_color,
       print.thres.cex = 1,
       print.thres.pch = 19,
       grid = c(0.2, 0.2),
       grid.col = c("grey", "grey"),
       main = paste(gene, "Test ROC curve"))
}

genes_list2<-c ("PARP4","HSPA4L")
final_genes <- genes_list2
