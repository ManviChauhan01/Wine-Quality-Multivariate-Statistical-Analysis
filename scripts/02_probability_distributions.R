# 02 — Probability distributions and multivariate Normal theory
source("scripts/00_setup.R")

analysis <- wine[, c(feature_cols, "quality", "wine_type")]
analysis$higher_quality <- as.integer(analysis$quality >= 6)

# Empirical PMF and Bernoulli estimate
quality_pmf <- as.data.frame(prop.table(table(analysis$quality)))
names(quality_pmf) <- c("quality", "probability")
write.csv(quality_pmf, "Results/Tables/quality_empirical_pmf.csv", row.names = FALSE)
p_hat <- mean(analysis$higher_quality)
bernoulli_summary <- data.frame(p_hat = p_hat, mean = p_hat, variance = p_hat * (1 - p_hat))
write.csv(bernoulli_summary, "Results/Tables/bernoulli_summary.csv", row.names = FALSE)

# Binomial illustration: 10 independent Bernoulli trials.
binom_table <- data.frame(x = 0:10, probability = dbinom(0:10, size = 10, prob = p_hat))
write.csv(binom_table, "Results/Tables/binomial_demo.csv", row.names = FALSE)

# Poisson illustration only; lambda = 3 is not estimated from wine data.
pois_table <- data.frame(x = 0:12, probability = dpois(0:12, lambda = 3))
write.csv(pois_table, "Results/Tables/poisson_demo.csv", row.names = FALSE)

# Candidate continuous distribution fits.
# fitdistrplus uses MLE for these fits; fit summaries are compared by AIC.
fit_vars <- c("alcohol", "residual sugar", "chlorides")
fit_rows <- list()
for (v in fit_vars) {
  x <- analysis[[v]]
  x <- x[is.finite(x) & x > 0]
  fits <- list(
    normal = fitdistrplus::fitdist(x, "norm"),
    exponential = fitdistrplus::fitdist(x, "exp"),
    gamma = fitdistrplus::fitdist(x, "gamma"),
    lognormal = fitdistrplus::fitdist(x, "lnorm")
  )
  for (nm in names(fits)) {
    fit <- fits[[nm]]
    fit_rows[[length(fit_rows) + 1]] <- data.frame(
      variable = v, distribution = nm,
      estimates = paste(names(fit$estimate), round(fit$estimate, 6), collapse = "; "),
      logLik = as.numeric(logLik(fit)), AIC = AIC(fit), BIC = BIC(fit)
    )
  }
}
fit_table <- do.call(rbind, fit_rows)
write.csv(fit_table, "Results/Tables/distribution_fit_comparison.csv", row.names = FALSE)

# Method of Moments vs MLE for Exponential and Gamma.
mom_mle <- list()
for (v in fit_vars) {
  x <- analysis[[v]]
  x <- x[is.finite(x) & x > 0]
  m <- mean(x); vv <- mean((x - m)^2)
  exp_rate_mom <- 1 / m
  exp_fit <- fitdistrplus::fitdist(x, "exp")
  gam_shape_mom <- m^2 / vv
  gam_rate_mom <- m / vv
  gam_fit <- fitdistrplus::fitdist(x, "gamma")
  mom_mle[[length(mom_mle) + 1]] <- data.frame(
    variable = v,
    exponential_rate_MoM = exp_rate_mom,
    exponential_rate_MLE = unname(exp_fit$estimate["rate"]),
    gamma_shape_MoM = gam_shape_mom,
    gamma_rate_MoM = gam_rate_mom,
    gamma_shape_MLE = unname(gam_fit$estimate["shape"]),
    gamma_rate_MLE = unname(gam_fit$estimate["rate"])
  )
}
write.csv(do.call(rbind, mom_mle), "Results/Tables/mom_mle_comparison.csv", row.names = FALSE)

# Empirical joint distribution: alcohol and density
png("Results/Figures/02_empirical_joint_alcohol_density.png", width = 1100, height = 850, res = 140)
plot(analysis$alcohol, analysis$density, pch = 16, cex = .35,
     col = ifelse(analysis$wine_type == "red", "#B44A4A66", "#3A78A866"),
     xlab = "Alcohol", ylab = "Density", main = "Empirical joint distribution: alcohol and density")
legend("topright", legend = c("Red", "White"), col = c("#B44A4A", "#3A78A8"), pch = 16)
dev.off()

# Controlled bivariate Normal simulation.
mu <- c(5, 10)
Sigma <- matrix(c(4, 2, 2, 9), nrow = 2, byrow = TRUE)
set.seed(42)
sim <- MASS::mvrnorm(n = 5000, mu = mu, Sigma = Sigma)
sim_summary <- data.frame(
  variable = c("X1", "X2"),
  theoretical_mean = mu,
  empirical_mean = colMeans(sim),
  theoretical_variance = diag(Sigma),
  empirical_variance = apply(sim, 2, var)
)
write.csv(sim_summary, "Results/Tables/bivariate_normal_simulation_summary.csv", row.names = FALSE)
write.csv(cov(sim), "Results/Tables/bivariate_normal_empirical_covariance.csv")

# Conditional X1 | X2 = 12
x2_value <- 12
conditional_mean <- mu[1] + Sigma[1, 2] / Sigma[2, 2] * (x2_value - mu[2])
conditional_variance <- Sigma[1, 1] - Sigma[1, 2]^2 / Sigma[2, 2]
conditional_summary <- data.frame(x2 = x2_value, mean = conditional_mean,
                                  variance = conditional_variance,
                                  sd = sqrt(conditional_variance))
write.csv(conditional_summary, "Results/Tables/conditional_normal_summary.csv", row.names = FALSE)

# Characteristic function: theoretical and empirical.
t_vec <- c(.2, -.15)
theory_cf <- exp(1i * sum(t_vec * mu) - .5 * as.numeric(t(t_vec) %*% Sigma %*% t_vec))
empirical_cf <- mean(exp(1i * (sim %*% t_vec)))
cf_summary <- data.frame(
  theoretical_real = Re(theory_cf), theoretical_imag = Im(theory_cf),
  empirical_real = Re(empirical_cf), empirical_imag = Im(empirical_cf)
)
write.csv(cf_summary, "Results/Tables/characteristic_function_comparison.csv", row.names = FALSE)

# Bernoulli exponential-family representation check.
p_demo <- p_hat
eta <- log(p_demo / (1 - p_demo))
A_eta <- log(1 + exp(eta))
x_binary <- 0:1
direct_p <- ifelse(x_binary == 1, p_demo, 1 - p_demo)
expfam_p <- exp(eta * x_binary - A_eta)
write.csv(data.frame(x = x_binary, direct_probability = direct_p,
                     exponential_family_probability = expfam_p),
          "Results/Tables/bernoulli_exponential_family.csv", row.names = FALSE)

# Entropy: discrete quality and differential entropy of simulated bivariate Normal.
discrete_entropy_nats <- -sum(quality_pmf$probability * log(quality_pmf$probability))
normal_diff_entropy <- .5 * log((2 * pi * exp(1))^2 * det(Sigma))
write.csv(data.frame(measure = c("Quality discrete Shannon entropy", "Bivariate Normal differential entropy"),
                     value_nats = c(discrete_entropy_nats, normal_diff_entropy)),
          "Results/Tables/entropy_summary.csv", row.names = FALSE)

cat("Notebook 02 equivalent completed. P(Q >= 6) =", round(p_hat, 4), "\n")
