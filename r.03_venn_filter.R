library(VennDiagram)
library(grid)
data <- sc_grouped
geneset <- inter_genes
up_regulated <- group_up
down_regulated <- group_down

train <- bulk_de
train_up<-train[train$change=="up",]

intergene<-Reduce(intersect,list(geneset$genes,up_regulated$gene,train_up$X))
genes<-list("Inter TRGs"=geneset$genes,"sc_up"=up_regulated$gene,"train_up"=train_up$X)
overlap <- data.frame(genes = intergene)

thvenn=venn.diagram(disable.logging = TRUE,
  x = genes,
  scaled = F,
  euler.d = FALSE,
  filename = NULL,
  col = "transparent",
  fill = c("#FCB2AF", "#9BDFDF","#F5D18B"),
  cat.col = "black",

  fontface = "plain",
  fontfamily = "serif",

  cex = 1,
  cat.cex = 1,
  cat.pos = c(-20, 20, 180),
  cat.dist = 0.05,
  margin = 0.10,
  alpha = 0.3
)

for(i in 1:length(thvenn)){

  if(inherits(thvenn[[i]], "text")){

    label_text <- thvenn[[i]]$label

    if(length(label_text) == 1 && grepl("^[0-9]+$", label_text)){
      if(label_text == "0"){

        thvenn[[i]]$label <- ""
      } else {

        thvenn[[i]]$gp$col <- "black"
      }
    }
  }
}

grid.newpage()
grid.draw(thvenn)

library(ggplot2)
library(dplyr)
library(ggrepel)
plot_data <- group_de
sc_data<-plot_data[plot_data$gene %in% c("PARP4", "HSPA4L", "NR2C2", "PAICS", "GBE1", "SLC7A11", "TTBK2") ,c("gene","avg_log2FC","pct.1")]

sc_data <- sc_data %>%
  mutate(

    Status = ifelse(gene %in% c("PARP4", "HSPA4L", "NR2C2","TTBK2"),
                    "Low-abundance Core Drivers (Retained)",
                    "Pan-expressed Metabolic Noise (Discarded)"),
    pct_percent = pct.1 * 100
  )

p_abundance <- ggplot(sc_data, aes(x = avg_log2FC, y = pct_percent, fill = Status)) +

  annotate("rect", xmin = 0, xmax = 1.5, ymin = 0, ymax = 30,
           alpha = 0.1, fill = "#F66F69") +
  annotate("text", x = 0.75, y = 32, label = "Target Zone: Specific Regulators",
           color = "#F66F69", fontface = "italic", size = 3.5) +

  geom_point(size = 5, shape = 21, color = "black", stroke = 0.5, alpha = 0.8) +

  geom_text_repel(aes(label = gene), color = "black", size = 3, fontface = "italic",
                  box.padding = 0.5, point.padding = 0.5, max.overlaps = 10) +
  scale_fill_manual(values = c("Low-abundance Core Drivers (Retained)" = "#F66F69",
                               "Pan-expressed Metabolic Noise (Discarded)" = "#9C9C9C")) +

  geom_hline(yintercept = 35, linetype = "dashed", color = "grey50") +

  labs(
    title = "Single-cell Feature Stratification (Log2FC vs. Abundance)",
    subtitle = "Purifying rare core regulatory hubs from pan-expressed secondary noise",
    x = "Differential Expression Magnitude",
    y = "Expression Abundance in Pathogenic Cells"
  ) +

  theme_classic() +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 12),
    plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
    axis.text = element_text( size = 10, color = "black"),
    axis.title = element_text( size = 11),
    legend.position = "bottom",
    legend.direction = "vertical",
    legend.title = element_blank(),
    legend.text = element_text(size = 9),
    aspect.ratio = 1
  )
print(p_abundance)

library(org.Hs.eg.db)
library(ggplot2)
library(stringr)
library(enrichplot)
library(clusterProfiler)
library(GOplot)
library(ggnewscale)
library(topGO)
library(circlize)
library(ComplexHeatmap)
intersect_genes<-c("PARP4", "HSPA4L", "NR2C2","TTBK2")
enrich.go <- enrichGO(gene = intersect_genes,
                      OrgDb = org.Hs.eg.db,
                      keyType = 'SYMBOL',
                      ont = 'ALL',
                      pAdjustMethod = "BH",
                      pvalueCutoff = 1,
                      qvalueCutoff = 1,
                      readable = TRUE
)
go<-enrich.go@result
go.res<-go[go$pvalue<0.05,]
GOBP<-go.res %>%
  filter(ONTOLOGY=="BP") %>%
  arrange(pvalue) %>%
  head(10)
GOCC<-go.res %>%
  filter(ONTOLOGY=="CC") %>%
  arrange(pvalue) %>%
  head(10)
GOMF<-go.res %>%
  filter(ONTOLOGY=="MF") %>%
  arrange(pvalue) %>%
  head(10)

plot_df <- rbind(GOBP, GOCC, GOMF)
plot_df <- plot_df %>%
  mutate(GeneRatio_num = as.numeric(sapply(strsplit(GeneRatio, "/"), `[`, 1)) /
           as.numeric(sapply(strsplit(GeneRatio, "/"), `[`, 2)))
plot_df$Description <- factor(plot_df$Description, levels = rev(plot_df$Description))

p_dot <- ggplot(plot_df, aes(x = GeneRatio_num, y = Description)) +
  geom_point(aes(size = Count, color = -log10(pvalue))) +
  scale_color_gradient(low = "blue", high = "red") +
  facet_grid(ONTOLOGY ~ ., scales = "free_y", space = "free_y") +
  theme_bw() +
  labs(title = "GO Enrichment Analysis",
       x = "Gene Ratio",
       y = "",
       color = "-log10(P-value)",
       size = "Gene Count") +
  theme(axis.text.y = element_text(size = 10, color = "black"),
        strip.text.y = element_text(size = 12, face = "bold", angle = 0),
        strip.background = element_rect(fill = "grey90", color = "black"))
print(p_dot)

go <- go.res
go$term <- paste(go$ID, go$Description, sep = ': ')
go$term <- factor(go$term, levels = go$term)

gene_symbol <- bitr(geneID = intersect_genes,
                    fromType="SYMBOL",
                    toType=c("ENSEMBL", "ENTREZID"),
                    OrgDb="org.Hs.eg.db")

genes <- gene_symbol[,3]
barplot(enrich.go, showCategory=10)

library(corrplot)
library(dplyr)
useexpr <- train_tpm
use_log<-log2(useexpr+1)
genes <- overlap
target_expr <- t(use_log[genes$genes, ])

cor_matrix <- cor(target_expr, method = "pearson")

cor.mtest <- function(mat, conf.level = 0.95) {
  mat <- as.matrix(mat)
  n <- ncol(mat)
  p.mat <- lowCI.mat <- uppCI.mat <- matrix(NA, n, n)
  diag(p.mat) <- 0
  diag(lowCI.mat) <- diag(uppCI.mat) <- 1
  for (i in 1:(n - 1)) {
    for (j in (i + 1):n) {
      tmp <- cor.test(mat[, i], mat[, j], conf.level = conf.level)
      p.mat[i, j] <- p.mat[j, i] <- tmp$p.value
      lowCI.mat[i, j] <- lowCI.mat[j, i] <- tmp$conf.int[1]
      uppCI.mat[i, j] <- uppCI.mat[j, i] <- tmp$conf.int[2]
    }
  }
  return(list(p.mat = p.mat, lowCI = lowCI.mat, uppCI = uppCI.mat))
}
res1 <- cor.mtest(target_expr, conf.level = 0.95)
rownames(res1$p.mat) <- rownames(cor_matrix)
colnames(res1$p.mat) <- colnames(cor_matrix)

my_color_pal <- colorRampPalette(c("#7ABBDB", "white", "#F66F69"))(200)
corrplot(cor_matrix,
         method = "color",
         type = "upper",
         col = my_color_pal,

         tl.col = "black",
         tl.srt = 45,
         tl.cex = 0.65,
         tl.pos = "d",

         p.mat = res1$p.mat,
         sig.level = c(0.001, 0.01, 0.05),
         insig = "label_sig",
         pch.cex = 1,
         pch.col = "black",

         diag = T,
         outline = "white",

         mar = c(0,0,1,0),
         title = "Co-expression of Candidate Genes"
)
corrplot(cor_matrix,
         method = "number", type = "lower", col = my_color_pal,
         add = TRUE,
         tl.pos = "n",
         diag = FALSE, cl.pos = "n",
         number.cex = 0.8)

library(VennDiagram)
library(grid)
library(gridExtra)
library(ggplot2)
venn.plot1 <-venn.diagram(disable.logging = TRUE, x = list("Inter TRGs" = geneset$genes,"Up Regulated" = up_regulated$gene),
                          scaled = F,
                          alpha= 0.4,
                          lwd=1,lty=1,col=c("black","black"),
                          label.col ='black' ,
                          cex = 0.95,
                          fontface = "bold",
                          fill=c('#7ABBDB','#FBB463'),
                          category.names = c("Inter TRGs", "Up Regulated") ,
                          cat.dist = 0.03,
                          cat.pos = c(-170,170),
                          cat.cex = 0.85,
                          cat.fontface = "bold",
                          cat.col='black' ,
                          cat.default.pos = "text",
                          fontfamily = 'serif',
                          cat.fontfamily = 'serif',

                          filename=NULL

)
grid.newpage()
grid.draw(venn.plot1)

venn.plot2 <-venn.diagram(disable.logging = TRUE, x = list("Inter TRGs" = geneset$genes,"Down Regulated" = down_regulated$gene),
                          scaled = F,
                          alpha= 0.4,
                          lwd=1,lty=1,col=c("black","black"),
                          label.col ='black' ,
                          cex = 0.95,
                          fontface = "bold",
                          fill=c('#7ABBDB','#FBB463'),
                          category.names = c("Inter TRGs", "Down Regulated") ,
                          cat.dist = 0.03,
                          cat.pos = c(-170,170),
                          cat.cex = 0.85,
                          cat.fontface = "bold",
                          cat.col='black' ,
                          cat.default.pos = "text",
                          fontfamily = 'serif',
                          cat.fontfamily = 'serif',

                          filename=NULL

)
grid.newpage()
grid.draw(venn.plot2)

library(Seurat)
library(dplyr)
library(ggplot2)
library(tibble)

geneset2 <- overlap

avg_data <- AverageExpression(data,
                              features = geneset2$genes,
                              group.by = "diseasetype",
                              slot = "data")$RNA %>%
  as.data.frame() %>%
  log1p() %>%
  rownames_to_column("Gene")

print(colnames(avg_data))
plot_data <- avg_data %>%
  transmute(
    Gene = Gene,

    KC = if("KC" %in% names(.)) KC else 0,

    CON = if("CON" %in% names(.)) -CON else 0
  ) %>%
  tidyr::pivot_longer(cols = c("KC", "CON"),
                      names_to = "Group",
                      values_to = "Expression")
plot_data$Group <- factor(plot_data$Group, levels = c("CON", "KC"))

order_genes <- plot_data %>%
  filter(Group == "KC") %>%
  arrange(Expression) %>%
  pull(Gene)
plot_data$Gene <- factor(plot_data$Gene, levels = order_genes)

pex <- ggplot(plot_data, aes(x = Gene, y = Expression, fill = Group)) +
  geom_bar(stat = "identity", width = 0.8) +

  coord_flip() +
  scale_fill_manual(values = c("CON" = "#F5D18B", "KC" = "#7ABBDB")) +

  scale_y_continuous(labels = function(x) abs(x)) +
  theme_classic() +
  labs(y = "Average Expression", x = NULL, fill = "") +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_text(size = 10, color = "black"),
    axis.title.x = element_text(size = 12),
    axis.text.x = element_text(size = 10, color = "black"),
    legend.position = "top"
  )
print(pex)

geneset2 <- down_targets

avg_data <- AverageExpression(data,
                              features = geneset2$genes,
                              group.by = "diseasetype",
                              slot = "data")$RNA %>%
  as.data.frame() %>%
  log1p() %>%
  rownames_to_column("Gene")

print(colnames(avg_data))
plot_data <- avg_data %>%
  transmute(
    Gene = Gene,

    KC = if("KC" %in% names(.)) KC else 0,

    CON = if("CON" %in% names(.)) -CON else 0
  ) %>%
  tidyr::pivot_longer(cols = c("KC", "CON"),
                      names_to = "Group",
                      values_to = "Expression")

plot_data$Group <- factor(plot_data$Group, levels = c("CON", "KC"))
order_genes <- plot_data %>%
  filter(Group == "KC") %>%
  arrange(Expression) %>%
  pull(Gene)
plot_data$Gene <- factor(plot_data$Gene, levels = order_genes)

pex2 <- ggplot(plot_data, aes(x = Gene, y = Expression, fill = Group)) +
  geom_bar(stat = "identity", width = 0.8,position = "identity") +
  coord_flip() +

  scale_fill_manual(values = c("CON" = "#F5D18B", "KC" = "#7ABBDB")) +
  scale_y_continuous(labels = function(x) abs(x),limits = c(-4,4)) +
  theme_classic() +
  labs(y = "Average Expression", x = NULL, fill = "") +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_text(size = 10, color = "black"),
    axis.title.x = element_text(size = 12),
    axis.text.x = element_text(size = 10, color = "black"),
    legend.position = "top"
  )
print(pex2)
