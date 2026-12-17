library(Seurat)
library(ggplot2)

library(patchwork)
data <- sc_grouped
data@meta.data[1,]
head(Idents(data))

Idents(data) <- "celltype"
dot<-DotPlot(data, features = c("PARP4", "HSPA4L"),
             cols = c("lightgrey", "red"),

             col.min = 0,
             col.max = 2.5,
             dot.scale = 5) +
  geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.5) +
  scale_color_gradientn(colours = c("#7e62a3", "#46bac2", "#FFCC33")) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        axis.title = element_blank()) +
  labs(title = "Expression")

library(Seurat)
library(ggplot2)
my_colors <- c("#FFCC33", "#46bac2","#7e62a3" )
Idents(data) <- "celltype"

p <- VlnPlot(object = data,
             features = c("PARP4", "HSPA4L"),
             group.by = "celltype",

             pt.size = 0.1,
             raster=FALSE,
             ncol = 2) +
       scale_fill_manual(values = my_colors) +
               theme(legend.position = "right",axis.title.x = element_blank(),
               plot.title = element_text(hjust = 0.5, face = "bold"))

gradient_colors <- c("grey90", "#FBB463")
pu<-FeaturePlot(object = data,
            features = c("PARP4", "HSPA4L"),
            ncol = 2,
            raster = FALSE,

            order = TRUE,
            pt.size = 0.1,
            min.cutoff = "q1",
            max.cutoff = "q99"
            ) &
   scale_color_gradientn(colors = gradient_colors) &
   theme(aspect.ratio = 1)
