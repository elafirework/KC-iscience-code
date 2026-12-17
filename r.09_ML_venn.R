library(VennDiagram)
library(grid)
library(gridExtra)
library(ggplot2)
L_gene <- lasso_genes
R_gene <- rf_genes
X_gene <- boost_genes
geneset <- list(
  "LASSO" = L_gene$symbol,
  "RandomForest" = R_gene$Feature,
  "XGBoost" = X_gene$symbol
)
vd=venn.diagram(disable.logging = TRUE,
  x = geneset,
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

for(i in 1:length(vd)){

  if(inherits(vd[[i]], "text")){

    label_text <- vd[[i]]$label

    if(length(label_text) == 1 && grepl("^[0-9]+$", label_text)){
      if(label_text == "0"){

        vd[[i]]$label <- ""
      } else {

        vd[[i]]$gp$col <- "black"
      }
    }
  }
}
grid.newpage()
grid.draw(vd)

common_ids <- Reduce(intersect, list(L_gene$symbol,R_gene$Feature,X_gene$symbol))
genes<-data.frame("gene"=common_ids)
model_genes <- genes
