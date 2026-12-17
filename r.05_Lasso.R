dat <- model_data

library(glmnet)
set.seed(1)
cv_fit <- cv.glmnet(as.matrix(dat[-ncol(dat)]),
                    dat$type,
                    family = "binomial",
                    type.measure = "deviance",
                    alpha=1,
                    nfolds = 5)

coef.min <- coef(cv_fit, s = "lambda.min")
active.min <- which(coef.min@i != 0)

lasso_geneids <- coef.min@Dimnames[[1]][coef.min@i + 1]
lasso_geneids <- lasso_geneids[-1]
lasso_geneids
lasso_genes <- data.frame(symbol = lasso_geneids)

bright_morandi <- c("#E2867E", "#90A7D4", "#8BB1A8","#D9C795")
get_morandi_colors <- colorRampPalette(bright_morandi)

cv_model  <- cv_fit
best_lambda <- cv_model$lambda.min
lambda_lse <- cv_model$lambda.1se
lambda_values <- cv_model$lambda
coef_list <- lapply(lambda_values, function(lambda) coef(cv_model, s = lambda))
coef_matrices <- lapply(coef_list, function(coef) as.matrix(coef))
coef_df_list <- lapply(coef_matrices, function(matrix) as.data.frame(t(matrix)))
coef_df <- do.call(rbind, coef_df_list)
coef_df$lambda <- rep(lambda_values, each = nrow(coef_df_list[[1]]))
coef_df <- coef_df[, -1]
coef_df <- coef_df[!rownames(coef_df) %in% "(Intercept)", ]
colnames(coef_df) <- c(colnames(coef_df)[-ncol(coef_df)], "lambda")
library(reshape2)
coef_long <- melt(coef_df, id.vars = "lambda", variable.name = "Variable", value.name = "Coefficient")
coef_long$log_lambda <- log(coef_long$lambda)

library(ggplot2)
library(ggsci)

n_vars_p1 <- length(unique(coef_long$Variable))
table(coef_long$Variable)
pla <- ggplot(coef_long, aes(x = log_lambda, y = Coefficient, color = Variable)) +
  geom_vline(xintercept = log(best_lambda), size = 0.8, color = 'grey60', alpha = 0.8, linetype = 2) +

  geom_line(size = 0.6,alpha = 0.8) +
  xlab("Log Lambda") +
  ylab("Coefficients") +
  theme_bw(base_rect_size = 0.7) +
  scale_color_manual(values = get_morandi_colors(n_vars_p1)) +
  scale_x_continuous(expand = c(0.01, 0.01)) +
  scale_y_continuous(expand = c(0.01, 0.01)) +
  theme(panel.grid = element_blank(),
        axis.title = element_text(size = 13, color = 'black'),
        axis.text = element_text(size = 10, color = 'black'),
        legend.title = element_blank(),
        legend.text = element_text(size = 10, color = 'black'),
        legend.position = 'right',
        aspect.ratio = 1 ) +
  annotate('text', x = log(best_lambda)-0.5,
           y = 1,
           label = paste0('\n\nlog(lambda.min)\n', round(log(best_lambda), 4)),
           color = 'black', size = 4, family = 'serif') +

  guides(col = guide_legend(ncol = 1))
pla

xx <- data.frame(
  lambda = cv_fit$lambda,
  cvm = cv_fit$cvm,
  cvsd = cv_fit$cvsd,
  cvup = cv_fit$cvup,
  cvlo = cv_fit$cvlo,
  nozezo = cv_fit$nzero
)
xx$ll <- log(xx$lambda)
xx$NZERO <- paste0(xx$nozezo, ' vars')
xx$NZERO <- factor(xx$NZERO, levels = paste0(sort(unique(xx$nozezo)), ' vars'))
my_custom_colors <- c("#1597A5", "#8DD1C6", "#FBB463", "#F66F69")
get_custom_gradient <- colorRampPalette(my_custom_colors)
n_vars_p2 <- length(unique(xx$NZERO))

pcv <- ggplot(xx, aes(ll, cvm, color = NZERO)) +
  geom_errorbar(aes(ymin = cvlo, ymax = cvup), width = 0.05, size = 0.8) +
  geom_vline(xintercept = log(best_lambda), size = 0.7, color = 'grey60', alpha = 0.8, linetype = 2) +

  geom_point(size = 1.3) +
  xlab("Log Lambda") +
  ylab('Partial Likelihood Deviance') +
  theme_bw(base_rect_size = 0.7) +
  scale_color_manual(values = get_custom_gradient(n_vars_p2)) +
  scale_x_continuous(expand = c(0.02, 0.02)) +
  scale_y_continuous(expand = c(0.02, 0.02)) +
  theme(
    panel.grid = element_blank(),
    axis.title = element_text(size = 11, color = 'black'),
    axis.text = element_text(size = 10, color = 'black'),
    legend.title = element_blank(),
    legend.text = element_text(size = 9, color = 'black'),
    legend.position = 'bottom',
    aspect.ratio = 1
  ) +
  annotate('text', x = log(best_lambda), y = 1.6,
           label = paste0('log(lambda.min)\n', round(log(best_lambda), 4)),
           color = 'black', size = 4, family = 'serif') +

  guides(col = guide_legend(ncol = 4))
print(pcv)
