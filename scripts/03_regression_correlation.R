# 03 — Multivariate regression, multiple correlation and partial correlation
source("scripts/00_setup.R")

# Response and predictors: eleven physicochemical variables plus red-wine indicator.
model_df <- wine
model_df$wine_type_red <- as.integer(model_df$wine_type == "red")
predictor_cols <- c(feature_cols, "wine_type_red")
model_df <- model_df[complete.cases(model_df[, c("quality", predictor_cols)]), ]
y <- model_df$quality
X_df <- model_df[, predictor_cols]
model_formula <- reformulate(predictor_cols, response = "quality")
ols_model <- lm(model_formula, data = model_df)
capture.output(summary(ols_model), file = "Results/Tables/ols_model_summary.txt")

# Correlation matrix
corr <- cor(model_df[, c("quality", predictor_cols)])
write.csv(corr, "Results/Tables/regression_correlation_matrix.csv")

# Multiple correlation, R2, adjusted R2 and F-test
fitted_y <- fitted(ols_model)
R_multiple <- cor(y, fitted_y)
model_sum <- summary(ols_model)
model_metrics <- data.frame(
  n = nrow(model_df), multiple_R = R_multiple, R_squared = model_sum$r.squared,
  adjusted_R_squared = model_sum$adj.r.squared,
  F_statistic = unname(model_sum$fstatistic[1]),
  F_df1 = unname(model_sum$fstatistic[2]), F_df2 = unname(model_sum$fstatistic[3]),
  F_p_value = pf(model_sum$fstatistic[1], model_sum$fstatistic[2],
                 model_sum$fstatistic[3], lower.tail = FALSE)
)
write.csv(model_metrics, "Results/Tables/regression_model_metrics.csv", row.names = FALSE)

# Standardized coefficients
std_df <- as.data.frame(scale(model_df[, c("quality", predictor_cols)]))
std_model <- lm(reformulate(predictor_cols, response = "quality"), data = std_df)
std_coef <- data.frame(predictor = names(coef(std_model))[-1],
                       standardized_beta = unname(coef(std_model)[-1]))
write.csv(std_coef, "Results/Tables/standardized_coefficients.csv", row.names = FALSE)

# Partial correlations via residualisation
partial_corr <- function(data, x, y, controls) {
  rx <- residuals(lm(reformulate(controls, response = x), data = data))
  ry <- residuals(lm(reformulate(controls, response = y), data = data))
  cor(rx, ry)
}
partial_rows <- lapply(predictor_cols, function(v) {
  controls <- setdiff(predictor_cols, v)
  data.frame(predictor = v, pairwise_correlation = cor(model_df[[v]], y),
             partial_correlation = partial_corr(model_df, v, "quality", controls))
})
partial_table <- do.call(rbind, partial_rows)
write.csv(partial_table, "Results/Tables/pairwise_vs_partial_correlations.csv", row.names = FALSE)

# VIF
vif_values <- car::vif(ols_model)
if (is.matrix(vif_values)) {
  vif_table <- data.frame(predictor = rownames(vif_values), vif = vif_values[, "GVIF"]^(1/(2*vif_values[, "Df"])))
} else {
  vif_table <- data.frame(predictor = names(vif_values), vif = as.numeric(vif_values))
}
write.csv(vif_table, "Results/Tables/vif.csv", row.names = FALSE)

# Diagnostics and tests
bp <- lmtest::bptest(ols_model)
jb <- if (requireNamespace("tseries", quietly = TRUE)) tseries::jarque.bera.test(residuals(ols_model)) else NULL
diag_table <- data.frame(
  test = c("Breusch-Pagan", if (!is.null(jb)) "Jarque-Bera"),
  statistic = c(unname(bp$statistic), if (!is.null(jb)) unname(jb$statistic)),
  p_value = c(bp$p.value, if (!is.null(jb)) jb$p.value)
)
write.csv(diag_table, "Results/Tables/regression_diagnostics_tests.csv", row.names = FALSE)
hc3 <- lmtest::coeftest(ols_model, vcov. = sandwich::vcovHC(ols_model, type = "HC3"))
capture.output(hc3, file = "Results/Tables/ols_hc3_robust_coefficients.txt")

png("Results/Figures/03_regression_diagnostics.png", width = 1400, height = 1000, res = 140)
par(mfrow = c(2, 2)); plot(ols_model)
dev.off()

# Reproducible 80/20 train-test split.
set.seed(42)
train_id <- sample(seq_len(nrow(model_df)), size = floor(.8 * nrow(model_df)))
train_df <- model_df[train_id, ]; test_df <- model_df[-train_id, ]
train_model <- lm(model_formula, data = train_df)
pred <- predict(train_model, newdata = test_df)
test_r2 <- 1 - sum((test_df$quality - pred)^2) /
  sum((test_df$quality - mean(test_df$quality))^2)
test_rmse <- sqrt(mean((test_df$quality - pred)^2))
test_mae <- mean(abs(test_df$quality - pred))
write.csv(data.frame(test_n = nrow(test_df), test_R2 = test_r2,
                     test_RMSE = test_rmse, test_MAE = test_mae),
          "Results/Tables/train_test_metrics.csv", row.names = FALSE)

cat("Notebook 03 equivalent completed. R2 =", round(model_sum$r.squared, 4),
    "| Test R2 =", round(test_r2, 4), "\n")
