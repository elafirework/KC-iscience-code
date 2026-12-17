library(rms)
library(grid)
library(regplot)
library(survival)
library(ggplot2)
library(tidyr)
library(dplyr)
library(corrplot)
library(ggExtra)

selected_genes <- final_genes
mixed_expr <- train_tpm
expr <- mixed_expr[selected_genes, ]
gene1 <- "PARP4"
gene2 <- "HSPA4L"
if(!gene1 %in% row.names(mixed_expr) || !gene2 %in% row.names(mixed_expr)){
  stop("指定的基因不存在于数据集中，请检查基因名称")
}
data1 <- as.numeric(mixed_expr[gene1, ])
data2 <- as.numeric(mixed_expr[gene2, ])
plot_data <- data.frame(gene1 = data1, gene2 = data2)
cor_test <- cor.test(plot_data$gene1, plot_data$gene2, method = "pearson")
r_value <- round(cor_test$estimate, 3)
p_value <- ifelse(cor_test$p.value < 0.001, "< 0.001",
                  paste0("= ", round(cor_test$p.value, 3)))

p1<-ggplot(plot_data, aes(x = gene1, y = gene2)) +
  geom_point(color = "#7ABBDB", size = 3, alpha = 0.7) +
  geom_smooth(method = "lm", color = "#E79A90", formula = y ~ x,fill="#FFD7C2") +
  labs(x = paste(gene1, "Expression"),
       y = paste(gene2, "Expression"),
       title = paste("Correlation between", gene1, "and", gene2)) +
  annotate("text",
           x = min(plot_data$gene1),
           y = max(plot_data$gene2),
           label = paste0("r = ", r_value, "\nP ", p_value),
           hjust = 0, vjust = 1, size = 5,
           color = "black") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5, size = 14),
        axis.title = element_text(size = 12),
        panel.grid = element_blank(),
        aspect.ratio = 1)
p1
p2=ggMarginal(p1, type = "density", xparams = list(fill = "#FBB463"),yparams = list(fill = "#8DD1C6"))
p2

mixed_expr2 <- test_tpm
expr2 <- mixed_expr2[selected_genes, ]
gene1 <- "PARP4"
gene2 <- "HSPA4L"
if(!gene1 %in% row.names(mixed_expr2) || !gene2 %in% row.names(mixed_expr2)){
  stop("指定的基因不存在于数据集中，请检查基因名称")
}
data1 <- as.numeric(mixed_expr2[gene1, ])
data2 <- as.numeric(mixed_expr2[gene2, ])
plot_data2 <- data.frame(gene1 = data1, gene2 = data2)
cor_test <- cor.test(plot_data2$gene1, plot_data2$gene2, method = "pearson")
r_value <- round(cor_test$estimate, 3)
p_value <- ifelse(cor_test$p.value < 0.001, "< 0.001",
                  paste0("= ", round(cor_test$p.value, 3)))

p11<-ggplot(plot_data2, aes(x = gene1, y = gene2)) +
  geom_point(color = "#7ABBDB", size = 3, alpha = 0.7) +
  geom_smooth(method = "lm", color = "#E79A90", formula = y ~ x,fill="#FFD7C2") +
  labs(x = paste(gene1, "Expression"),
       y = paste(gene2, "Expression"),
       title = paste("Correlation between", gene1, "and", gene2)) +
  annotate("text",
           x = min(plot_data2$gene1),
           y = max(plot_data2$gene2),
           label = paste0("r = ", r_value, "\nP ", p_value),
           hjust = 0, vjust = 1, size = 5,
           color = "black") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5, size = 14),
        axis.title = element_text(size = 12),
        panel.grid = element_blank(),
        aspect.ratio = 1)
p11
p22=ggMarginal(p11, type = "density", xparams = list(fill = "#FBB463"),yparams = list(fill = "#8DD1C6"))
p22
