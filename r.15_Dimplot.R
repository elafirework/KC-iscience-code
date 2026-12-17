library(monocle)
library(ggplot2)
library(dplyr)
data <- sc_grouped

plot_gene_pseudotime_trend <- function(cds_obj, gene_name, group_col = "diseasetype") {

  gene_id <- row.names(subset(fData(cds_obj), gene_short_name == gene_name))

  expr_val <- exprs(cds_obj)[gene_id, ]

  plot_df <- pData(cds_obj)
  plot_df$Expression <- expr_val

  plot_df[[group_col]] <- as.factor(plot_df[[group_col]])

  groups <- levels(plot_df[[group_col]])
  custom_colors <- c("#A6AFC4", "#A5E1D4")

  p <- ggplot(plot_df, aes_string(x = "Pseudotime", y = "Expression",
                                  color = group_col, fill = group_col)) +

    geom_smooth(method = "loess", se = TRUE, size = 1.5, alpha = 0.4) +
    scale_color_manual(values = custom_colors) +
    scale_fill_manual(values = custom_colors) +
    labs(title = gene_name,
         x = "pseudotime",
         y = "Relative expression") +

    theme(

      panel.background = element_rect(fill = "grey95", color = NA),

      panel.grid.major = element_line(color = "white", size = 0.5),
      panel.grid.minor = element_line(color = "white", size = 0.25),

      axis.line = element_line(color = "black"),

      plot.title = element_text(hjust = 0.5, size = 16),
      axis.title = element_text(size = 14),
      axis.text = element_text(size = 12, color = "black"),

      legend.position = "right",
      legend.title = element_blank(),

      panel.grid = element_blank(),
      aspect.ratio = 0.8
    )
  return(p)
}

p1 <- plot_gene_pseudotime_trend(cds, "PARP4", group_col = "diseasetype")

p2 <- plot_gene_pseudotime_trend(cds, "HSPA4L", group_col = "diseasetype")

plot_data <- pData(cds)

plot_data_subset <- pData(cds) %>%
  filter(leiden_res_0.30 %in% c("0", "1", "7","8"))
gg<-ggplot(plot_data_subset, aes(x = Pseudotime, fill = as.factor(leiden_res_0.30))) +
  geom_density(alpha = 0.5) +
  scale_fill_manual(values = c("0" = "#CCCCCC", "1" = "#E41A1C", "7" = "#377EB8","8"="#7e62a3"),
                    name = "Cluster") +
  theme_classic() +
  theme(aspect.ratio = 1)+
  labs(title = "Cell Composition Changes along Pseudotime")
print(gg)
