# Run all six analysis modules in order from the project root.
# Execute: source("run_all.R")
source("scripts/01_data_exploration.R")
source("scripts/02_probability_distributions.R")
source("scripts/03_regression_correlation.R")
source("scripts/04_pca.R")
source("scripts/05_clustering.R")
source("scripts/06_multivariate_hypothesis_testing.R")
cat("\nAll six R analysis modules have completed. See Results/Tables and Results/Figures.\n")
