cellchat_HSPA4L@netP$pathways
cellchat_PARP4@netP$pathways

library(CellChat)
library(dplyr)

all_clusters <- levels(cellchat_PARP4@idents)
other_cells <- all_clusters[!grepl("CSC", all_clusters)]

netVisual_bubble(cellchat_PARP4, sources.use = c("PARP4+ CSC", "PARP4- CSC"), targets.use = c("CEC","IMC"),
                 sort.by.target = T,
                remove.isolate = FALSE,
                title.name = "PARP4+ vs PARP4- Signaling") +
      theme(axis.text.x = element_text(angle = 45, hjust =0.4))

netVisual_bubble(cellchat_HSPA4L, sources.use = c("HSPA4L+ CSC", "HSPA4L- CSC"), targets.use = c("CEC","IMC"),
                 sort.by.target = T,
                 remove.isolate = FALSE,
                 title.name = "HSPA4L+ vs HSPA4L- Signaling") +
  theme(axis.text.x = element_text(angle = 45, hjust =0.4))

pairLR.use1 <- extractEnrichedLR(cellchat_PARP4, signaling = c("COLLAGEN","CD99"))
netVisual_bubble(cellchat_PARP4, sources.use = c("PARP4+ CSC", "PARP4- CSC"), targets.use = c("CEC", "IMC"),sort.by.target = T, pairLR.use = pairLR.use1, remove.isolate = TRUE)+
  theme(axis.text.x = element_text(angle = 45, hjust =0.4))

pairLR.use2 <- extractEnrichedLR(cellchat_HSPA4L, signaling = c("COLLAGEN","CD99"))
netVisual_bubble(cellchat_HSPA4L, sources.use = c("HSPA4L+ CSC", "HSPA4L- CSC"), targets.use = c("CEC", "IMC"),sort.by.target = T, pairLR.use = pairLR.use2, remove.isolate = TRUE)+
  theme(axis.text.x = element_text(angle = 45, hjust =0.4))

star_LRs <- c("COL4A4_SDC4", "COL4A4_SDC1", "COL4A4_CD44",
              "COL4A4_ITGAV_ITGB8", "COL4A4_ITGA2_ITGB1", "COL4A4_ITGA1_ITGB1",
              "COL1A1_SDC4", "COL1A1_SDC1", "COL1A1_CD44",
              "COL1A1_ITGA2_ITGB1", "COL1A1_ITGAV_ITGB8", "COL1A1_ITGA1_ITGB1",
              "CD99_CD99")

pairLR_custom <- extractEnrichedLR(cellchat_PARP4, signaling = c("COLLAGEN", "CD99"), geneLR.return = FALSE)

pairLR_custom_use <- pairLR_custom[pairLR_custom$interaction_name %in% star_LRs, , drop = FALSE]

p_exclusive <- netVisual_bubble(cellchat_PARP4,
                                sources.use = c("PARP4+ CSC", "PARP4- CSC"),
                                targets.use = c("CEC", "IMC"),
                                pairLR.use = pairLR_custom_use,
                                sort.by.target = TRUE,
                                remove.isolate = FALSE,
                                title.name = "Exclusive Signaling (PARP4)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 0.4, color = "black"),
        axis.text.y = element_text(color = "black"))
print(p_exclusive)

pairLR_custom <- extractEnrichedLR(cellchat_HSPA4L, signaling = c("COLLAGEN", "CD99"), geneLR.return = FALSE)

pairLR_custom_use <- pairLR_custom[pairLR_custom$interaction_name %in% star_LRs, , drop = FALSE]

p_exclusive <- netVisual_bubble(cellchat_HSPA4L,
                                sources.use = c("HSPA4L+ CSC", "HSPA4L- CSC"),
                                targets.use = c("CEC", "IMC"),
                                pairLR.use = pairLR_custom_use,
                                sort.by.target = TRUE,
                                remove.isolate = FALSE,
                                title.name = "Exclusive Signaling (HSPA4L)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 0.4, color = "black"),
        axis.text.y = element_text(color = "black"))
print(p_exclusive)

library(CellChat)

pairLR_collagen <- extractEnrichedLR(cellchat_PARP4, signaling = "COLLAGEN", geneLR.return = FALSE)

target_ligands <- "COL1A1|COL4A4"
pairLR_pathogenic <- pairLR_collagen[grepl(target_ligands, pairLR_collagen$interaction_name), , drop = FALSE]
print("即将绘制以下致病性分子对的网络:")
print(pairLR_pathogenic$interaction_name)

par(mfrow=c(1,1), xpd=TRUE, col.main="black", font.main=2, mar = c(1,1,2,1))

if(nrow(pairLR_pathogenic) > 0) {
  netVisual_chord_gene(cellchat_PARP4,
                       sources.use = c("PARP4+ CSC", "PARP4- CSC"),
                       targets.use = c("CEC", "IMC"),
                       slot.name = "net",
                       pairLR.use = pairLR_pathogenic,
                       color.use = my_colors,
                       directional = 1,
                       title.name = "Pathogenic Collagen Remodeling (PARP4+ Driven)")
} else {
  message("警告：没有找到包含 COL1A1 或 COL4A4 的显著配受体对！")
}

pairLR_collagen <- extractEnrichedLR(cellchat_HSPA4L, signaling = "COLLAGEN", geneLR.return = FALSE)

target_ligands <- "COL1A1|COL4A4"
pairLR_pathogenic <- pairLR_collagen[grepl(target_ligands, pairLR_collagen$interaction_name), , drop = FALSE]
print("即将绘制以下致病性分子对的网络:")
print(pairLR_pathogenic$interaction_name)

par(mfrow=c(1,1), xpd=TRUE, col.main="black", font.main=2, mar = c(1,1,2,1))

if(nrow(pairLR_pathogenic) > 0) {
  netVisual_chord_gene(cellchat_HSPA4L,
                       sources.use = c("HSPA4L+ CSC", "HSPA4L- CSC"),
                       targets.use = c("CEC", "IMC"),
                       slot.name = "net",
                       pairLR.use = pairLR_pathogenic,
                       color.use = my_colors,
                       directional = 1,
                       title.name = "Pathogenic Collagen Remodeling (HSPA4L+ Driven)")
} else {
  message("警告：没有找到包含 COL1A1 或 COL4A4 的显著配受体对！")
}

library(CellChat)

my_colors<-c("#E41A1C", "#377EB8","#BC9DCC","#1C9E77")

netVisual_aggregate(cellchat_PARP4, signaling = "COLLAGEN", layout = "chord",color.use = my_colors)

netVisual_aggregate(cellchat_PARP4, signaling = "CD99", layout = "chord",color.use = my_colors)

pairLR.use <- extractEnrichedLR(cellchat_PARP4, signaling = "COLLAGEN", geneLR.return = FALSE)

pairLR.target <- pairLR.use[grepl("COL6A2", pairLR.use$interaction_name), , drop=FALSE]
if(nrow(pairLR.target) > 0) {
  netVisual_chord_gene(cellchat_PARP4,
                       sources.use = c(1,2), targets.use = c(3,4),
                       slot.name = "net", pairLR.use = pairLR.target,
                       color.use = my_colors,directional = 1,
                       title.name = "COLLAGEN LR Signaling(COL6A2)")
}

pairLR.use <- extractEnrichedLR(cellchat_PARP4, signaling = "CD99", geneLR.return = FALSE)

pairLR.target <- pairLR.use[grepl("CD99", pairLR.use$interaction_name), , drop=FALSE]
if(nrow(pairLR.target) > 0) {
  netVisual_chord_gene(cellchat_PARP4,
                       sources.use = c(1,2), targets.use = c(3,4),
                       slot.name = "net", pairLR.use = pairLR.target,
                       color.use = my_colors,directional = 1,
                       title.name = "CD99 LR Signaling(CD99)")
}

netVisual_aggregate(cellchat_HSPA4L, signaling = "COLLAGEN", layout = "chord",color.use = my_colors)

netVisual_aggregate(cellchat_HSPA4L, signaling = "CD99", layout = "chord",color.use = my_colors)

pairLR.use <- extractEnrichedLR(cellchat_HSPA4L, signaling = "COLLAGEN", geneLR.return = FALSE)
pairLR.target <- pairLR.use[grepl("COL6A2", pairLR.use$interaction_name), , drop=FALSE]
if(nrow(pairLR.target) > 0) {
  netVisual_chord_gene(cellchat_HSPA4L,
                       sources.use = c(1,2), targets.use = c(3,4),
                       slot.name = "net", pairLR.use = pairLR.target,
                       color.use = my_colors,
                       title.name = "COLLAGEN LR Signaling(COL6A2)")
}

pairLR.use <- extractEnrichedLR(cellchat_HSPA4L, signaling = "CD99", geneLR.return = FALSE)
pairLR.target <- pairLR.use[grepl("CD99", pairLR.use$interaction_name), , drop=FALSE]
if(nrow(pairLR.target) > 0) {
  netVisual_chord_gene(cellchat_HSPA4L,
                       sources.use = c(1,2), targets.use = c(3,4),
                       slot.name = "net", pairLR.use = pairLR.target,
                       color.use = my_colors,
                       title.name = "CD99 LR Signaling(CD99)")
}

netVisual_chord_gene(cellchat_PARP4, sources.use = c(1,2), targets.use = c(3,4), slot.name = "netP", legend.pos.x = 10)

netVisual_chord_gene(cellchat_HSPA4L, sources.use = c(1,2), targets.use = c(3,4), slot.name = "netP", legend.pos.x = 10)

cells_in_plot <- c("PARP4+ CSC", "PARP4- CSC", "CEC", "IMC")
my_palette <- c("#E41A1C", "#377EB8", "#BC9DCC", "#1C9E77")
color_mapping <- my_palette
names(color_mapping) <- cells_in_plot
par(mfrow=c(1,1), xpd=TRUE, col.main="black", font.main=2)
netVisual_chord_gene(cellchat_PARP4,
                     sources.use = c(1,2),
                     targets.use = c(3,4),
                     slot.name = "net",
                     pairLR.use = pairLR_custom_use,
                     color.use = color_mapping,
                     directional = 1,
                     title.name = "Divergent Matrix & Adhesion Signaling")

par(mfrow=c(1,1), xpd=TRUE, col.main="black", font.main=2)
netVisual_chord_gene(cellchat_HSPA4L,
                     sources.use = c(1,2),
                     targets.use = c(3,4),
                     slot.name = "net",
                     pairLR.use = pairLR_custom_use,
                     color.use = c("#E41A1C", "#377EB8", "#BC9DCC", "#1C9E77"),
                     directional = 1,
                     title.name = "Divergent Matrix & Adhesion Signaling")

library(CellChat)
library(ggplot2)
library(dplyr)
library(tidyr)

prob_pathway <- cellchat_PARP4@netP$prob
pathways <- dimnames(prob_pathway)[[3]]

pathway_diff <- data.frame(Pathway = pathways, Pos_Score = 0, Neg_Score = 0)

for (i in 1:length(pathways)) {
  mat_p <- prob_pathway[, , i]
  pathway_diff$Pos_Score[i] <- sum(mat_p["PARP4+ CSC", ])
  pathway_diff$Neg_Score[i] <- sum(mat_p["PARP4- CSC", ])
}

pathway_diff <- pathway_diff %>%
  filter(Pos_Score > 0 | Neg_Score > 0) %>%
  mutate(Total_Score = Pos_Score + Neg_Score,
         Pos_Ratio = Pos_Score / Total_Score) %>%
  arrange(Pos_Ratio)

pathway_diff$Pathway <- factor(pathway_diff$Pathway, levels = pathway_diff$Pathway)

pathway_long <- pathway_diff %>%
  dplyr::select(Pathway, Pos_Score, Neg_Score) %>%
  pivot_longer(cols = c(Pos_Score, Neg_Score),
               names_to = "Group",
               values_to = "Score")

pathway_long$Group <- factor(pathway_long$Group, levels = c("Pos_Score", "Neg_Score"))

p_stacked <- ggplot(pathway_long, aes(x = Pathway, y = Score, fill = Group)) +

  geom_bar(stat = "identity", position = position_fill(reverse = TRUE), width = 0.7) +
  coord_flip() +

  scale_fill_manual(values = c("Pos_Score" = "#E41A1C", "Neg_Score" = "#377EB8"),
                    labels = c("PARP4+ ", "PARP4- ")) +

  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey97", size = 0.5) +

  scale_y_continuous(labels = scales::percent_format()) +

  theme_minimal() +
  labs(title = "Relative Contribution of Signaling Pathways",
       x = "Signaling Pathway",
       y = "Relative Contribution") +
  theme(plot.title = element_text(hjust = 0.5, size = 14),
        axis.text.y = element_text(size = 10, color = "black"),
        axis.text.x = element_text(size = 10, color = "black"),
        legend.position = "top",
        legend.title = element_blank(),
        panel.grid.major.y = element_blank())

print(p_stacked)

prob_pathway <- cellchat_HSPA4L@netP$prob
pathways <- dimnames(prob_pathway)[[3]]

pathway_diff <- data.frame(Pathway = pathways, Pos_Score = 0, Neg_Score = 0)

for (i in 1:length(pathways)) {
  mat_p <- prob_pathway[, , i]
  pathway_diff$Pos_Score[i] <- sum(mat_p["HSPA4L+ CSC", ])
  pathway_diff$Neg_Score[i] <- sum(mat_p["HSPA4L- CSC", ])
}

pathway_diff <- pathway_diff %>%
  filter(Pos_Score > 0 | Neg_Score > 0) %>%
  mutate(Total_Score = Pos_Score + Neg_Score,
         Pos_Ratio = Pos_Score / Total_Score) %>%
  arrange(Pos_Ratio)

pathway_diff$Pathway <- factor(pathway_diff$Pathway, levels = pathway_diff$Pathway)

pathway_long <- pathway_diff %>%
  dplyr::select(Pathway, Pos_Score, Neg_Score) %>%
  pivot_longer(cols = c(Pos_Score, Neg_Score),
               names_to = "Group",
               values_to = "Score")

pathway_long$Group <- factor(pathway_long$Group, levels = c("Pos_Score", "Neg_Score"))

p_stacked <- ggplot(pathway_long, aes(x = Pathway, y = Score, fill = Group)) +

  geom_bar(stat = "identity", position = position_fill(reverse = TRUE), width = 0.7) +
  coord_flip() +

  scale_fill_manual(values = c("Pos_Score" = "#E41A1C", "Neg_Score" = "#377EB8"),
                    labels = c("HSPA4L+ ", "HSPA4L- ")) +

  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey97", size = 0.5) +

  scale_y_continuous(labels = scales::percent_format()) +

  theme_minimal() +
  labs(title = "Relative Contribution of Signaling Pathways",
       x = "Signaling Pathway",
       y = "Relative Contribution") +
  theme(plot.title = element_text(hjust = 0.5, size = 14),
        axis.text.y = element_text(size = 10, color = "black"),
        axis.text.x = element_text(size = 10, color = "black"),
        legend.position = "top",
        legend.title = element_blank(),
        panel.grid.major.y = element_blank())

print(p_stacked)
