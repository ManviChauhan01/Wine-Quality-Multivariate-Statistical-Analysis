# 04 — Principal component analysis
source("scripts/00_setup.R")

# PCA on standardized physicochemical variables only.
pca_fit <- prcomp(wine[, feature_cols], center = TRUE, scale. = TRUE)
eigenvalues <- pca_fit$sdev^2
explained <- eigenvalues / sum(eigenvalues)
cumulative <- cumsum(explained)
pca_variance <- data.frame(
  component = paste0("PC", seq_along(eigenvalues)),
  eigenvalue = eigenvalues,
  explained_variance = explained,
  cumulative_variance = cumulative
)
write.csv(pca_variance, "Results/Tables/pca_explained_variance.csv", row.names = FALSE)

n80 <- which(cumulative >= .80)[1]
n90 <- which(cumulative >= .90)[1]
write.csv(data.frame(threshold = c(.80, .90), components_required = c(n80, n90)),
          "Results/Tables/pca_component_thresholds.csv", row.names = FALSE)

loadings <- as.data.frame(pca_fit$rotation)
loadings$variable <- rownames(loadings)
write.csv(loadings, "Results/Tables/pca_loadings.csv", row.names = FALSE)

scores <- as.data.frame(pca_fit$x[, 1:5, drop = FALSE])
scores$quality <- wine$quality
scores$wine_type <- wine$wine_type
write.csv(scores, "Results/Tables/pca_scores_first_five.csv", row.names = FALSE)

pc_quality <- data.frame(
  component = colnames(pca_fit$x),
  correlation_with_quality = vapply(seq_len(ncol(pca_fit$x)),
    function(i) cor(pca_fit$x[, i], wine$quality), numeric(1))
)
write.csv(pc_quality, "Results/Tables/pca_quality_correlations.csv", row.names = FALSE)

# Scree and cumulative variance
png("Results/Figures/04_pca_scree.png", width = 1200, height = 800, res = 140)
par(mfrow = c(1, 2))
plot(seq_along(eigenvalues), eigenvalues, type = "b", pch = 19,
     xlab = "Principal component", ylab = "Eigenvalue", main = "PCA scree plot")
plot(seq_along(cumulative), cumulative, type = "b", pch = 19,
     ylim = c(0, 1), xlab = "Number of components", ylab = "Cumulative variance",
     main = "Cumulative explained variance")
abline(h = c(.80, .90), lty = 2, col = c("blue", "red"))
dev.off()

# PC1-PC2 scores by type and quality
png("Results/Figures/04_pca_scores_by_type.png", width = 1100, height = 850, res = 140)
cols <- ifelse(wine$wine_type == "red", "#B44A4A55", "#3A78A855")
plot(pca_fit$x[, 1], pca_fit$x[, 2], col = cols, pch = 16, cex = .55,
     xlab = "PC1", ylab = "PC2", main = "PCA scores by wine type")
legend("topright", legend = c("Red", "White"), col = c("#B44A4A", "#3A78A8"), pch = 16)
dev.off()

png("Results/Figures/04_pca_scores_by_quality.png", width = 1100, height = 850, res = 140)
plot(pca_fit$x[, 1], pca_fit$x[, 2], col = hcl.colors(7, "YlOrRd")[wine$quality - min(wine$quality) + 1],
     pch = 16, cex = .55, xlab = "PC1", ylab = "PC2", main = "PCA scores by quality")
dev.off()

# Biplot: observations plus variable vectors
png("Results/Figures/04_pca_biplot.png", width = 1100, height = 850, res = 140)
biplot(pca_fit, choices = 1:2, cex = .45, main = "PCA biplot: first two components")
dev.off()

# Reconstruction MSE for k components.
Z0 <- scale(wine[, feature_cols])
recon_rows <- lapply(seq_len(ncol(Z0)), function(k) {
  scores_k <- pca_fit$x[, seq_len(k), drop = FALSE]
  load_k <- pca_fit$rotation[, seq_len(k), drop = FALSE]
  reconstructed <- scores_k %*% t(load_k)
  data.frame(k = k, reconstruction_MSE = mean((Z0 - reconstructed)^2))
})
write.csv(do.call(rbind, recon_rows), "Results/Tables/pca_reconstruction_error.csv", row.names = FALSE)

cat("Notebook 04 equivalent completed. 80%:", n80, "components; 90%:", n90, "components.\n")
