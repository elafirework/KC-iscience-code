dat <- model_data

library(tidyverse)
library(randomForest)
library(magrittr)
library(xgboost)
library(Matrix)
range(dat)
dat$type<-factor(ifelse(dat$type == 0, "Control",
                        ifelse(dat$type == 1, "KC", NA)),
                 levels = c("Control", "KC"))
str(dat)
colnames(dat) <- make.names(colnames(dat), unique = TRUE)

set.seed(2)
cv_error <- c()
ntree_range <- seq(10, 100, by = 2)
for (ntree in ntree_range) {
  rf_model <- randomForest(type ~ ., data = dat, ntree = ntree, mtry=5,
                           importance = TRUE)
  oob_error <- rf_model$err.rate[ntree, "OOB"]
  cv_error <- c(cv_error, oob_error)
}
cv_results <- data.frame(ntree = ntree_range, error = cv_error)
optimal_ntree <- cv_results$ntree[which.min(cv_results$error)]
cat("Optimal number of trees:", optimal_ntree, "\n")
p <- ggplot(cv_results, aes(x = ntree, y = error)) +
  geom_line(color = "#F66F69", size = 0.8) +
  geom_point(color = "#FD763F", size = 2, shape = 21, fill = "white") +
  labs(title = "Random Forest",
       x = "Number of Trees",
       y = "OOB Error Rate",size = 12) +
  geom_vline(xintercept = optimal_ntree, size = 0.8, color = '#FD763F', linetype = 2) +
  theme_bw() +
  theme(panel.border = element_rect(color = "grey", linewidth = 0.5)) +
  annotate("text", x = optimal_ntree, y = 0.1,
           label = paste("ntree =", optimal_ntree),
           colour = "#FD763F", size = 3.5, fontface = "bold") +
  theme(
    text = element_text(size = 12),
    plot.title = element_text(hjust = 0.5),
    axis.title.x = element_text(size = 11),
    axis.title.y = element_text(size = 11),
    axis.text = element_text(size = 10),
    panel.grid.major = element_line(color = "#e0e0e0", linetype = "dashed"),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "#f9f9f9")
  )
p

final_rf_model <- randomForest(type ~ ., data = dat, ntree = optimal_ntree, importance = TRUE)
print(final_rf_model)

importance_scores <- importance(final_rf_model)
importance_df <- data.frame(Feature = rownames(importance_scores),
                            Importance = importance_scores[, "MeanDecreaseGini"])
importance_df[order(importance_df$Importance),]
importance_df_selected <- importance_df[order(-importance_df$Importance), ][1:4, ]
importance_df_selected
library(ggplot2)
p1 <- ggplot(importance_df_selected, aes(x = reorder(Feature, Importance), y = Importance, fill = Importance)) +
  geom_bar(stat = "identity", width = 0.4) +
  coord_flip() +
  scale_fill_gradient(low = "#92C5DE", high = "#F66F69") +
  labs( x="Gene",y = "Importance", title = "Feature Importance") +
  theme_bw() +
  theme(panel.border = element_rect(color = "grey", linewidth = 0.5)) +
  theme(
    axis.text.x = element_text(size = 9, color = "black"),
    axis.text.y = element_text(size = 9, color = "black"),
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    plot.title = element_text(hjust = 0.5, size = 13, ),
    panel.grid.major = element_line(color = "#e0e0e0", linetype = "dashed"),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "#f9f9f9"),
    aspect.ratio = 1
  )
p1
rf_genes <- importance_df_selected[1:4, ]
