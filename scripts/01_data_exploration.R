# 01 — Data distribution, preprocessing and exploratory statistics
source("scripts/00_setup.R")

# Missing values
missing_table <- data.frame(
  variable = names(wine),
  missing_n = vapply(wine, function(x) sum(is.na(x)), numeric(1))
)
missing_table$missing_percent <- 100 * missing_table$missing_n / nrow(wine)
write.csv(missing_table, "Results/Tables/missing_values.csv", row.names = FALSE)

# Exact duplicate profiles are reported, not automatically deleted.
duplicate_n <- sum(duplicated(wine))
duplicate_summary <- data.frame(
  exact_duplicate_rows = duplicate_n,
  percentage = 100 * duplicate_n / nrow(wine),
  treatment = "Retained in primary analysis; identical measurements do not prove same physical sample"
)
write.csv(duplicate_summary, "Results/Tables/duplicate_summary.csv", row.names = FALSE)

# Univariate IQR flags
iqr_rows <- lapply(feature_cols, function(v) {
  x <- wine[[v]]
  q <- quantile(x, c(.25, .75), na.rm = TRUE)
  iqr <- q[2] - q[1]
  lo <- q[1] - 1.5 * iqr
  hi <- q[2] + 1.5 * iqr
  data.frame(variable = v, lower_fence = lo, upper_fence = hi,
             flagged_n = sum(x < lo | x > hi, na.rm = TRUE))
})
iqr_table <- do.call(rbind, iqr_rows)
write.csv(iqr_table, "Results/Tables/iqr_outliers.csv", row.names = FALSE)

# Mahalanobis distance on the 11 physicochemical variables only.
# Shrinkage covariance improves numerical stability for correlated features.
S_shrink <- corpcor::cov.shrink(X)
mu <- colMeans(X)
centered <- sweep(X, 2, mu, "-")
mahal_d2 <- mahalanobis(X, center = mu, cov = S_shrink)
mahal_cutoff <- qchisq(.99, df = length(feature_cols))
mahal_table <- data.frame(
  row_id = seq_len(nrow(wine)),
  mahalanobis_squared = mahal_d2,
  cutoff_99_percent = mahal_cutoff,
  flagged = mahal_d2 > mahal_cutoff
)
write.csv(mahal_table, "Results/Tables/mahalanobis_flags.csv", row.names = FALSE)

# Descriptive statistics and moments
desc_one <- function(x) {
  x <- x[is.finite(x)]
  m <- mean(x); s <- sd(x)
  skew <- mean((x - m)^3) / (mean((x - m)^2)^(3/2))
  kurt_excess <- mean((x - m)^4) / (mean((x - m)^2)^2) - 3
  c(n = length(x), mean = m, median = median(x), variance = var(x),
    sd = s, min = min(x), max = max(x), skewness_moment = skew,
    excess_kurtosis_moment = kurt_excess)
}
desc <- as.data.frame(do.call(rbind, lapply(wine[, c(feature_cols, "quality")], desc_one)))
desc$variable <- rownames(desc); rownames(desc) <- NULL
write.csv(desc, "Results/Tables/descriptive_statistics.csv", row.names = FALSE)

group_stats <- wine |>
  dplyr::group_by(wine_type) |>
  dplyr::summarise(dplyr::across(dplyr::all_of(c(feature_cols, "quality")),
    list(mean = ~mean(.x), sd = ~sd(.x), median = ~median(.x))), .groups = "drop")
write.csv(group_stats, "Results/Tables/group_descriptive_statistics.csv", row.names = FALSE)

cov_mat <- cov(wine[, c(feature_cols, "quality")])
pearson_mat <- cor(wine[, c(feature_cols, "quality")], method = "pearson")
spearman_mat <- cor(wine[, c(feature_cols, "quality")], method = "spearman")
write.csv(cov_mat, "Results/Tables/covariance_matrix.csv")
write.csv(pearson_mat, "Results/Tables/pearson_correlation.csv")
write.csv(spearman_mat, "Results/Tables/spearman_correlation.csv")

# Figures
png("Results/Figures/01_distributions.png", width = 1500, height = 1000, res = 150)
par(mfrow = c(3, 4), mar = c(4, 3, 2, 1))
for (v in feature_cols) hist(wine[[v]], main = v, xlab = v, col = "grey85", border = "white")
dev.off()

png("Results/Figures/01_boxplots_by_type.png", width = 1600, height = 1100, res = 150)
par(mfrow = c(3, 4), mar = c(4, 3, 2, 1))
for (v in feature_cols) boxplot(wine[[v]] ~ wine$wine_type, main = v,
  xlab = "Wine type", ylab = v, col = c("mistyrose", "lightblue"))
dev.off()

png("Results/Figures/01_correlation_heatmap.png", width = 1200, height = 1000, res = 150)
corrplot_ok <- requireNamespace("corrplot", quietly = TRUE)
if (corrplot_ok) {
  corrplot::corrplot(pearson_mat, method = "color", type = "upper",
                     tl.col = "black", tl.cex = .7, addCoef.col = "black", number.cex = .5)
} else {
  image(seq_len(ncol(pearson_mat)), seq_len(ncol(pearson_mat)),
        pearson_mat[nrow(pearson_mat):1, ], axes = FALSE,
        col = colorRampPalette(c("blue", "white", "red"))(100),
        main = "Pearson correlation matrix")
  axis(1, at = seq_len(ncol(pearson_mat)), labels = colnames(pearson_mat), las = 2, cex.axis = .6)
  axis(2, at = seq_len(ncol(pearson_mat)), labels = rev(rownames(pearson_mat)), las = 2, cex.axis = .6)
}
dev.off()

cat("Notebook 01 equivalent completed. Exact duplicate rows:", duplicate_n,
    "| Mahalanobis flags:", sum(mahal_table$flagged), "\n")
