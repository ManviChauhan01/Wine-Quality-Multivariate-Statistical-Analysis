# 05 — K-means, hierarchical clustering and DBSCAN
source("scripts/00_setup.R")
Z <- scale(wine[, feature_cols])

# Select k using inertia and mean silhouette for k = 2,...,10.
k_values <- 2:10
inertias <- numeric(length(k_values))
silhouettes <- numeric(length(k_values))
# The pairwise distance matrix is reused for silhouette calculations.
distance_matrix <- dist(Z)
for (i in seq_along(k_values)) {
  k <- k_values[i]
  set.seed(42)
  km <- kmeans(Z, centers = k, nstart = 20, iter.max = 100)
  inertias[i] <- km$tot.withinss
  sil <- cluster::silhouette(km$cluster, distance_matrix)
  silhouettes[i] <- mean(sil[, 3])
}
k_selection <- data.frame(k = k_values, inertia = inertias, silhouette = silhouettes)
write.csv(k_selection, "Results/Tables/kmeans_k_selection.csv", row.names = FALSE)
best_k <- k_values[which.max(silhouettes)]

png("Results/Figures/05_elbow_silhouette.png", width = 1200, height = 800, res = 140)
par(mfrow = c(1, 2))
plot(k_values, inertias, type = "b", pch = 19, xlab = "k", ylab = "Within-cluster sum of squares",
     main = "K-means elbow")
plot(k_values, silhouettes, type = "b", pch = 19, xlab = "k", ylab = "Mean silhouette",
     main = "Silhouette selection")
abline(v = best_k, lty = 2, col = "red")
dev.off()

# Final K-means
set.seed(42)
km_final <- kmeans(Z, centers = best_k, nstart = 20, iter.max = 100)
wine$kmeans_cluster <- factor(km_final$cluster)
sil_final <- cluster::silhouette(km_final$cluster, distance_matrix)

# Davies-Bouldin and Calinski-Harabasz indices calculated directly.
db_index <- function(x, labels) {
  labs <- sort(unique(labels))
  centers <- lapply(labs, function(g) colMeans(x[labels == g, , drop = FALSE]))
  scatters <- vapply(seq_along(labs), function(i) {
    xi <- x[labels == labs[i], , drop = FALSE]
    mean(sqrt(rowSums((xi - matrix(centers[[i]], nrow(xi), ncol(xi), byrow = TRUE))^2)))
  }, numeric(1))
  center_dist <- as.matrix(dist(do.call(rbind, centers)))
  ratios <- matrix(0, length(labs), length(labs))
  for (i in seq_along(labs)) for (j in seq_along(labs)) {
    if (i != j) ratios[i, j] <- (scatters[i] + scatters[j]) / center_dist[i, j]
  }
  mean(apply(ratios, 1, max))
}
ch_index <- function(x, labels) {
  labs <- unique(labels); n <- nrow(x); k <- length(labs)
  grand <- colMeans(x)
  bss <- sum(vapply(labs, function(g) {
    ng <- sum(labels == g); cg <- colMeans(x[labels == g, , drop = FALSE])
    ng * sum((cg - grand)^2)
  }, numeric(1)))
  wss <- sum(vapply(labs, function(g) {
    xi <- x[labels == g, , drop = FALSE]; cg <- colMeans(xi)
    sum(rowSums((xi - matrix(cg, nrow(xi), ncol(xi), byrow = TRUE))^2))
  }, numeric(1)))
  (bss / (k - 1)) / (wss / (n - k))
}
kmeans_metrics <- data.frame(
  metric = c("Silhouette", "Davies-Bouldin", "Calinski-Harabasz"),
  value = c(mean(sil_final[, 3]), db_index(Z, km_final$cluster),
            ch_index(Z, km_final$cluster))
)
write.csv(kmeans_metrics, "Results/Tables/kmeans_validation_metrics.csv", row.names = FALSE)

cluster_profile <- wine |>
  dplyr::group_by(kmeans_cluster) |>
  dplyr::summarise(dplyr::across(dplyr::all_of(feature_cols),
    list(mean = ~mean(.x), median = ~median(.x))), .groups = "drop")
write.csv(cluster_profile, "Results/Tables/kmeans_cluster_profiles.csv", row.names = FALSE)

cluster_interpretation <- wine |>
  dplyr::group_by(kmeans_cluster) |>
  dplyr::summarise(n = dplyr::n(), mean_quality = mean(quality),
    red_fraction = mean(wine_type == "red"), white_fraction = mean(wine_type == "white"),
    .groups = "drop")
write.csv(cluster_interpretation, "Results/Tables/kmeans_cluster_interpretation.csv", row.names = FALSE)

# PCA projection only for visualising clusters; clustering used all 11 variables.
pca_vis <- prcomp(Z, center = FALSE, scale. = FALSE)
png("Results/Figures/05_kmeans_pca_visualization.png", width = 1100, height = 850, res = 140)
plot(pca_vis$x[, 1], pca_vis$x[, 2], col = as.integer(wine$kmeans_cluster),
     pch = 16, cex = .55, xlab = "PC1", ylab = "PC2",
     main = "K-means clusters projected onto first two PCs")
legend("topright", legend = levels(wine$kmeans_cluster),
       col = seq_along(levels(wine$kmeans_cluster)), pch = 16, title = "Cluster")
dev.off()

# Ward hierarchical clustering on a reproducible sample for dendrogram and silhouette.
set.seed(42)
sample_n <- min(500, nrow(Z))
sample_id <- sample(seq_len(nrow(Z)), sample_n)
Z_sample <- Z[sample_id, , drop = FALSE]
d_sample <- dist(Z_sample)
hc <- hclust(d_sample, method = "ward.D2")
hc_labels <- cutree(hc, k = best_k)
hc_sil <- cluster::silhouette(hc_labels, d_sample)
png("Results/Figures/05_hierarchical_dendrogram.png", width = 1400, height = 850, res = 140)
plot(hc, labels = FALSE, hang = -1, main = "Ward hierarchical clustering (sample)",
     xlab = "Sampled observations", sub = "")
rect.hclust(hc, k = best_k, border = 2:6)
dev.off()
write.csv(data.frame(sample_row = sample_id, ward_cluster = hc_labels),
          "Results/Tables/ward_sample_cluster_labels.csv", row.names = FALSE)

# DBSCAN on all standardised observations.
db <- dbscan::dbscan(Z, eps = 1.5, minPts = 10)
wine$dbscan_cluster <- db$cluster
db_cluster_count <- length(setdiff(unique(db$cluster), 0))
db_noise_n <- sum(db$cluster == 0)
db_sil <- NA_real_
non_noise <- db$cluster != 0
if (length(unique(db$cluster[non_noise])) >= 2) {
  db_sil <- mean(cluster::silhouette(db$cluster[non_noise],
    dist(Z[non_noise, , drop = FALSE]))[, 3])
}
db_summary <- data.frame(
  non_noise_clusters = db_cluster_count, noise_n = db_noise_n,
  noise_fraction = db_noise_n / nrow(wine), non_noise_silhouette = db_sil
)
write.csv(db_summary, "Results/Tables/dbscan_summary.csv", row.names = FALSE)

# Compare K-means and Ward clustering on the same sampled rows.
comparison <- data.frame(
  method = c("K-means", "Agglomerative Ward"),
  k = c(best_k, best_k),
  silhouette = c(mean(sil_final[, 3]), mean(hc_sil[, 3]))
)
write.csv(comparison, "Results/Tables/clustering_method_comparison.csv", row.names = FALSE)

write.csv(data.frame(row_id = seq_len(nrow(wine)),
  wine_type = wine$wine_type, quality = wine$quality,
  kmeans_cluster = wine$kmeans_cluster, dbscan_cluster = wine$dbscan_cluster),
  "Results/Tables/all_cluster_labels.csv", row.names = FALSE)

cat("Notebook 05 equivalent completed. K-means k =", best_k,
    "| silhouette =", round(mean(sil_final[, 3]), 4), "\n")
