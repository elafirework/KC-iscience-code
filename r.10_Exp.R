library(RColorBrewer)
library(ggpubr)
library(ggplot2)
library(cowplot)

library(DESeq2)
exp_brca <- train_counts
info <- train_metadata
group <- factor(ifelse(info$Group == "KC", "KC",
                       ifelse(info$Group == "Control", "Control", NA)),
                levels = c("Control", "KC"))
table(group)
colData <- data.frame(row.names = colnames(exp_brca),
                      group = group)
colData$group <- factor(colData$group, levels = c("Control", "KC"))
exp_brca_int <- exp_brca
exp_brca_int <- round(exp_brca_int)
dds <- DESeqDataSetFromMatrix(countData = exp_brca_int,
                              colData = colData,
                              design = ~ group)
dds <- estimateSizeFactors(dds)

normalized_counts <- counts(dds, normalized=TRUE)
gene_list <- c("PARP4", "HSPA4L")

for (gene in gene_list) {

  plot_data <- data.frame(
    Expression = log2(normalized_counts[gene, ] + 1),
    Group = colData$group
  )

    p <- ggboxplot(plot_data, x = "Group", y = "Expression",
                 color = "Group",
                 palette = c( "#B3E2CD","#FDCDAC"),
                 add = "jitter",
                 xlab = gene,
                 ylab = "Gene Expression") +
    stat_compare_means(method = "t.test")

  print(p)
}

genes <- model_genes
selected_genes<-as.character(genes$gene)
exp2 <- test_tpm
colnames(exp2)<-c("LE2C","LE4C","LE6C","DN5487","DN5511","DN76411","DN76507","KC276","KC366","KC369","KC388","KC395","KC400","KC406","KJ04","KJ05","KJ06","KJ09","KJ10","KJ11","KJ12","KJ13","KJ14","KJ17","KJ22","KJ25")

info <- test_metadata
head(exp2)
range(exp2)

match_index2 <- match(colnames(exp2), rownames(info))
info_sorted <- info[match_index2, ]

exp_subset2 <- exp2[rownames(exp2) %in% selected_genes, ]
exprSet2 <- as.data.frame(t(exp_subset2))
range(exp_subset2)

genes_list2<-selected_genes
info_filtered <- info_sorted
selected_samples <- info_filtered$Accession

exprSet2$Group <- factor(ifelse(info_filtered$Group == "KC", "high",
                                ifelse(info_filtered$Group == "Control", "low", NA)),
                         levels = c("low", "high"))
plots_test <- list()
table(exprSet2$Group)

group2 <- levels(exprSet2$Group)
comp2 <- combn(group2, 2)

my_comparisons2 <- list()
plots_test <- list()
for (i in 1:ncol(comp2)) {
  my_comparisons2[[i]] <- comp2[, i]
}

for (gene in selected_genes) {
  print(gene)
  if (gene %in% colnames(exprSet2)) {
    dt2 <- exprSet2[, c(gene, "Group")]
    colnames(dt2)[1] <- "Expression"
    dt2$Group <- factor(dt2$Group, levels = c("low", "high"))

    boxplot2 <- ggboxplot(dt2,
                          x = "Group",
                          y = "Expression",
                          color = "Group",
                          xlab = gene,
                          ylab = "Gene Expression",
                          palette = c( "#B3E2CD","#FDCDAC"),
                          add = "jitter") +
      stat_compare_means(comparisons = my_comparisons2, method = "wilcox.test")
    print(boxplot2)
  } else {
    message(paste("Missing gene", gene))
    next
  }
  plot_test <- ggboxplot(dt2,
                         x = "Group",
                         y = "Expression",
                         color = "Group",
                         xlab = gene,
                         ylab = "Gene Expression",
                         palette = c("#B3E2CD", "#FDCDAC"),
                         add = "jitter") +
    stat_compare_means(comparisons = my_comparisons2, method = "wilcox.test")

  plots_test[[gene]] <- plot_test
}
