# Project setup and shared utilities
options(stringsAsFactors = FALSE)
set.seed(42)

project_root <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
dir.create("data", showWarnings = FALSE)
dir.create("Results/Tables", recursive = TRUE, showWarnings = FALSE)
dir.create("Results/Figures", recursive = TRUE, showWarnings = FALSE)

required_packages <- c(
  "MASS", "ggplot2", "dplyr", "tidyr", "readr", "purrr",
  "cluster", "dbscan", "corpcor", "car", "lmtest", "sandwich",
  "fitdistrplus", "mvtnorm", "tseries"
)
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  install.packages(missing_packages, repos = "https://cloud.r-project.org")
}

red_file <- file.path("data", "winequality-red.csv")
white_file <- file.path("data", "winequality-white.csv")
if (!file.exists(red_file) || !file.exists(white_file)) {
  zip_file <- file.path("data", "winequality.zip")
  source_url <- "https://archive.ics.uci.edu/static/public/186/wine+quality.zip"
  download.file(source_url, zip_file, mode = "wb", quiet = TRUE)
  unzip(zip_file, exdir = "data")
}
if (!file.exists(red_file) || !file.exists(white_file)) {
  stop("Wine CSV files were not found after extraction. Check the UCI download and data/ folder.")
}

red <- read.csv(red_file, sep = ";", check.names = FALSE)
white <- read.csv(white_file, sep = ";", check.names = FALSE)
red$wine_type <- "red"
white$wine_type <- "white"
wine <- dplyr::bind_rows(red, white)
wine$wine_type <- factor(wine$wine_type, levels = c("red", "white"))

feature_cols <- c(
  "fixed acidity", "volatile acidity", "citric acid", "residual sugar",
  "chlorides", "free sulfur dioxide", "total sulfur dioxide",
  "density", "pH", "sulphates", "alcohol"
)
stopifnot(all(feature_cols %in% names(wine)))
write.csv(data.frame(
  item = c("observations", "red_wines", "white_wines", "physicochemical_variables"),
  value = c(nrow(wine), sum(wine$wine_type == "red"),
            sum(wine$wine_type == "white"), length(feature_cols))
), "Results/Tables/dataset_overview.csv", row.names = FALSE)

# Save shared objects for scripts sourced in the same R session.
X <- as.matrix(wine[, feature_cols])
Z <- scale(X)
