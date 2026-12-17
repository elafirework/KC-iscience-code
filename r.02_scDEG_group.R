data <- sc_grouped
library(ggplot2)
library(ggrepel)

seurat_obj <- data

Idents(seurat_obj) <- "TRGs_group"
head(Idents(seurat_obj))

avg.exp <- AverageExpression(seurat_obj, group.by = "TRGs_group", slot = "data")$RNA
avg.exp <- as.data.frame(log1p(avg.exp))
avg.exp$gene <- rownames(avg.exp)

range(GetAssayData(seurat_obj, slot = "data"))

deg.markers <- FindMarkers(seurat_obj, ident.1 = "high", ident.2 = "low",
                           logfc.threshold = 0, min.pct = 0.1,base=2,slot = "data")
deg.markers$gene <- rownames(deg.markers)

plot_data <- merge(avg.exp, deg.markers, by = "gene")

head(plot_data)
range(plot_data$avg_log2FC)

fc_cutoff <- 0
pval_cutoff <- 0.05

plot_data$group <- "None"
plot_data$group[plot_data$p_val < pval_cutoff & plot_data$avg_log2FC > fc_cutoff] <- "Up"
plot_data$group[plot_data$p_val < pval_cutoff & plot_data$avg_log2FC < -fc_cutoff] <- "Down"
table(plot_data$group)
group_de <- plot_data

plot_data$group <- factor(plot_data$group, levels = c("Up", "Down", "None"))

top_Up <- plot_data %>%
  filter(group == "Up") %>%
  arrange(desc(avg_log2FC)) %>%
  head(10)
up_regulated <- plot_data %>%
  filter(group == "Up") %>%
  arrange
down_regulated<-plot_data %>%
  filter(group=="Down") %>%
  arrange
group_up <- up_regulated
group_down <- down_regulated

top_labels <- top_Up
print(paste("X轴范围:", range(plot_data$low)))
print(paste("Y轴范围:", range(plot_data$high)))

x_range <- range(plot_data$low)
y_range <- range(plot_data$high)
x_span <- diff(x_range)
y_span <- diff(y_range)

x_lim_min <- 0
x_lim_max <- 6
y_lim_min <- 0
y_lim_max <- 6

none_points <- subset(plot_data, group == "None")

none_points$low[none_points$low > x_lim_max] <- x_lim_max * 0.95
none_points$low[none_points$low < x_lim_min] <- x_lim_min + 0.05

none_points$high[none_points$high > y_lim_max] <- y_lim_max * 0.95
none_points$high[none_points$high < y_lim_min] <- y_lim_min + 0.05

my_colors <- c("Up" = "#F66F69", "Down" = "#7ABBDB", "None" = "#9C9C9C")
p <- ggplot(plot_data, aes(x = low, y = high)) +

  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey80",linewidth=0.8) +
  geom_point(data = subset(plot_data, group == "None"),
             color = "#9C9C9C",
             size = 1,
             alpha = 0.6,
             shape = 16) +
  geom_point(data = subset(plot_data, group == "Up"),
             color = "#F66F69",
             size = 1.5,
             alpha = 0.8,
             shape = 18) +
  geom_point(data = subset(plot_data, group == "Down"),
             color = "#7ABBDB",
             size = 1.5,
             alpha = 0.8,
             shape = 18) +

  geom_text_repel(data = top_labels, aes(label = gene),
                  size = 2,
                  color = "black",
                  fontface = "italic",

                  nudge_x = 0.03,
                  nudge_y = y_span * 0.02,

                  segment.size = 0.2,
                  segment.alpha = 0.5,

                  box.padding = 0.3,
                  point.padding = 0.15,

                  max.overlaps = 30,

                  min.segment.length = 0.1,
                  force = 0.4,
                  force_pull = 0.4,

                  direction = "both",

                  segment.color = "black",

                  hjust = 0.5,
                  vjust = 0,
                  show.legend = FALSE) +

  labs(x = "Low",
       y = "High",
       title = "DEG Groups",

       color = "Regulation"
  ) +

  theme_bw() +
  theme(
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8),
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold",size = 11),

    axis.text = element_text(color = "black", size = 10),
    axis.title = element_text(color = "black", size = 10),
    legend.position = "none",
    aspect.ratio = 1
  )
print(p)

data <- sc_grouped
library(ggplot2)
library(ggrepel)

seurat_csc <- subset(data, subset = celltype == "CSC")

Idents(seurat_csc) <- "TRGs_group"
table(seurat_csc$celltype)
table(Idents(seurat_csc))
head(Idents(seurat_csc))

avg.exp <- AverageExpression(seurat_csc, group.by = "TRGs_group", slot = "data")$RNA
avg.exp <- as.data.frame(log1p(avg.exp))
avg.exp$gene <- rownames(avg.exp)
max(GetAssayData(seurat_csc, slot = "data"))
range(GetAssayData(seurat_csc, slot = "data"))

deg.markers <- FindMarkers(seurat_csc, ident.1 = "high", ident.2 = "low",
                           logfc.threshold = 0, min.pct = 0.1,base=2,slot = "data")
deg.markers$gene <- rownames(deg.markers)
any(is.na(deg.markers$avg_log2FC))

plot_data <- merge(avg.exp, deg.markers, by = "gene")

head(plot_data)
range(plot_data$avg_log2FC)

fc_cutoff <- 0
pval_cutoff <- 0.05

plot_data$group <- "None"
plot_data$group[plot_data$p_val < pval_cutoff & plot_data$avg_log2FC > fc_cutoff] <- "Up"
plot_data$group[plot_data$p_val < pval_cutoff & plot_data$avg_log2FC < -fc_cutoff] <- "Down"
table(plot_data$group)
csc_de <- plot_data

plot_data$group <- factor(plot_data$group, levels = c("Up", "Down", "None"))

up_regulated <- plot_data %>%
  filter(group == "Up") %>%
  arrange
down_regulated<-plot_data %>%
  filter(group=="Down") %>%
  arrange
csc_up <- up_regulated
csc_down <- down_regulated
