# 06 — Hotelling's T-squared, MANOVA, Welch follow-ups and Box's M
source("scripts/00_setup.R")

red <- wine[wine$wine_type == "red", feature_cols, drop = FALSE]
white <- wine[wine$wine_type == "white", feature_cols, drop = FALSE]
n1 <- nrow(red); n2 <- nrow(white); p <- length(feature_cols)
m1 <- colMeans(red); m2 <- colMeans(white)
S1 <- cov(red); S2 <- cov(white)
Sp <- ((n1 - 1) * S1 + (n2 - 1) * S2) / (n1 + n2 - 2)
delta <- m1 - m2

# Descriptive group means, SDs and standardised differences
group_means <- data.frame(
  variable = feature_cols, red_mean = m1, white_mean = m2,
  red_sd = apply(red, 2, sd), white_sd = apply(white, 2, sd),
  red_minus_white = delta
)
group_means$pooled_sd <- sqrt(((n1 - 1) * group_means$red_sd^2 +
  (n2 - 1) * group_means$white_sd^2) / (n1 + n2 - 2))
group_means$standardized_difference <- delta / group_means$pooled_sd
write.csv(group_means, "Results/Tables/group_mean_differences.csv", row.names = FALSE)

# Two-sample Hotelling T-squared (pooled covariance).
T2 <- as.numeric((n1 * n2 / (n1 + n2)) * t(delta) %*% solve(Sp) %*% delta)
F_stat <- ((n1 + n2 - p - 1) / (p * (n1 + n2 - 2))) * T2
df1 <- p; df2 <- n1 + n2 - p - 1
hotelling_p <- pf(F_stat, df1, df2, lower.tail = FALSE)
hotelling_result <- data.frame(T2 = T2, F = F_stat, df1 = df1, df2 = df2, p_value = hotelling_p)
write.csv(hotelling_result, "Results/Tables/hotelling_T2_result.csv", row.names = FALSE)

# One-factor MANOVA. Base R provides Pillai, Wilks, Hotelling-Lawley and Roy.
manova_fit <- manova(as.matrix(wine[, feature_cols]) ~ wine_type, data = wine)
manova_summary <- summary(manova_fit, test = "Pillai")
capture.output(summary(manova_fit, test = "Pillai"),
               file = "Results/Tables/manova_pillai_summary.txt")
capture.output(summary(manova_fit, test = "Wilks"),
               file = "Results/Tables/manova_wilks_summary.txt")
capture.output(summary(manova_fit, test = "Hotelling-Lawley"),
               file = "Results/Tables/manova_hotelling_lawley_summary.txt")
capture.output(summary(manova_fit, test = "Roy"),
               file = "Results/Tables/manova_roy_summary.txt")

# Welch two-sample tests and BH adjustment.
welch_rows <- lapply(feature_cols, function(v) {
  tt <- t.test(red[[v]], white[[v]], var.equal = FALSE)
  data.frame(variable = v, red_mean = mean(red[[v]]), white_mean = mean(white[[v]]),
    mean_difference = mean(red[[v]]) - mean(white[[v]]),
    statistic = unname(tt$statistic), df = unname(tt$parameter),
    p_value = tt$p.value, ci_lower = tt$conf.int[1], ci_upper = tt$conf.int[2])
})
welch_table <- do.call(rbind, welch_rows)
welch_table$p_adjust_BH <- p.adjust(welch_table$p_value, method = "BH")
write.csv(welch_table, "Results/Tables/welch_followup_BH.csv", row.names = FALSE)

# Box's M test for equality of covariance matrices.
# M = (N-g)log|Sp| - sum((ni-1)log|Si|); chi-square correction follows
# the standard Box approximation for g groups and p variables.
logdet_spd <- function(A) {
  determinant(A, logarithm = TRUE)$modulus[1]
}
g <- 2; N <- n1 + n2
M_stat <- (N - g) * logdet_spd(Sp) -
  ((n1 - 1) * logdet_spd(S1) + (n2 - 1) * logdet_spd(S2))
c1 <- ((2 * p^2 + 3 * p - 1) / (6 * (p + 1) * (g - 1))) *
  (1 / (n1 - 1) + 1 / (n2 - 1) - 1 / (N - g))
chi_box <- (1 - c1) * M_stat
box_df <- (g - 1) * p * (p + 1) / 2
box_p <- pchisq(chi_box, df = box_df, lower.tail = FALSE)
box_result <- data.frame(Box_M = M_stat, corrected_chisq = chi_box,
                         df = box_df, p_value = box_p)
write.csv(box_result, "Results/Tables/box_M_test.csv", row.names = FALSE)

cat("Notebook 06 equivalent completed. Hotelling T2 =", round(T2, 3),
    "| p =", format.pval(hotelling_p), "| Box M p =", format.pval(box_p), "\n")
