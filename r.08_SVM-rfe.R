dat <- model_data

library(magrittr)
library(tibble)

library(mlbench)

library(caret)

library(kernlab)
set.seed(2)
dat1 <- dat

dat1$type<-factor(ifelse(dat1$type == 0, "Control",
                         ifelse(dat1$type == 1, "KC", NA)),
                  levels = c("Control", "KC"))

num <- ncol(dat1)-1

control <- rfeControl(functions = caretFuncs,method = "cv", number = 5)

results <- rfe(dat1[,1:num],
               as.factor(dat1[,num+1]),
               sizes = c(1:num),
               rfeControl = control,
               method = "svmRadial"
)

svmrfe_result <- predictors(results)
svmrfe_result
length(svmrfe_result)
svm_genes <- data.frame(symbol = svmrfe_result)

results_df <- as.data.frame(results$results)

results_df$Error_Rate <- 1 - results_df$Accuracy

max_accuracy_point <- results_df[which.max(results_df$Accuracy), ]
min_error_point <- results_df[which.min(results_df$Error_Rate), ]

p_accuracy <- ggplot(results_df, aes(x = Variables, y = Accuracy)) +
  geom_line(color = "#F66F69", size = 0.7) +

  geom_point(data = max_accuracy_point,
             aes(x = Variables, y = Accuracy),
             color = "#F66F69", size = 2, shape = 19) +
  labs(x = "Number of Features", y = "Accuracy (CV)",
       title = "SVM-RFE Feature Selection - Accuracy") +

  theme_bw() +
  theme(

    panel.border = element_rect(color = "grey", linewidth = 0.5),

    panel.background = element_rect(fill = "grey95"),

    panel.grid.major = element_line(color = "grey80", linetype = "dashed", linewidth = 0.3),
    panel.grid.minor = element_line(color = "grey85", linetype = "dashed", linewidth = 0.2),

    plot.title = element_text(hjust = 0.5, size = 13),
    axis.title.x = element_text(size = 12, color = "black"),
    axis.title.y = element_text(size = 12, color = "black"),
    axis.text.x = element_text(size = 10, color = "black"),
    axis.text.y = element_text(size = 10, color = "black")
  ) +

  annotate("text",
           x = max_accuracy_point$Variables,
           y = max_accuracy_point$Accuracy + 0.005,
           label = paste0(max_accuracy_point$Variables," - ", round(max_accuracy_point$Accuracy, 3)),
           color = "#F66F69", size = 3.5, fontface = "bold") +

  scale_y_continuous(
    limits = c(0.70, 0.80),
    breaks = seq(0.70, 0.80, by = 0.02)
  )
p_accuracy

p_error <- ggplot(results_df, aes(x = Variables, y = Error_Rate)) +
  geom_line(color = "#1597A5", size = 0.7) +

  geom_point(data = min_error_point,
             aes(x = Variables, y = Error_Rate),
             color = "#1597A5", size = 2, shape = 19) +
  labs(x = "Number of Features", y = "Error Rate (CV)",
       title = "SVM-RFE Feature Selection - Error Rate") +

  theme_bw() +
  theme(

    panel.border = element_rect(color = "grey", size = 0.5),

    panel.background = element_rect(fill = "grey95"),

    panel.grid.major = element_line(color = "grey80", linetype = "dashed", linewidth = 0.3),
    panel.grid.minor = element_line(color = "grey85", linetype = "dashed", linewidth = 0.2),

    plot.title = element_text(hjust = 0.5, size = 13),
    axis.title.x = element_text(size = 12, color = "black"),
    axis.title.y = element_text(size = 12, color = "black"),
    axis.text.x = element_text(size = 10, color = "black"),
    axis.text.y = element_text(size = 10, color = "black")
  ) +

  annotate("text",
           x = min_error_point$Variables,
           y = min_error_point$Error_Rate - 0.005,
           label = paste0(min_error_point$Variables," - ", round(min_error_point$Error_Rate, 3)),
           color = "#1597A5", size = 3.5, fontface = "bold") +

  scale_y_continuous(
    limits = c(0.20, 0.30),
    breaks = seq(0.20, 0.30, by = 0.02)
  )
p_error
