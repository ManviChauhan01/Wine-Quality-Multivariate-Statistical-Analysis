# Wine Quality — Multivariate Statistical Analysis in R

**Project title:** A Comprehensive Multivariate Statistical Investigation of Wine Quality  
**Dataset:** UCI Wine Quality (red and white Vinho Verde wines)  
**Language:** R

## Project structure

```text
Wine_Quality_MVS_R_Project/
├── run_all.R
├── scripts/
│   ├── 00_setup.R
│   ├── 01_data_exploration.R
│   ├── 02_probability_distributions.R
│   ├── 03_regression_correlation.R
│   ├── 04_pca.R
│   ├── 05_clustering.R
│   └── 06_multivariate_hypothesis_testing.R
├── data/                 # UCI CSV files are downloaded here
└── Results/
    ├── Tables/
    └── Figures/
```

## Requirements

- R 4.2 or later recommended
- Internet connection for the first run (to download the UCI data and install packages)

## How to run

1. Extract the ZIP file.
2. Open the `Wine_Quality_MVS_R_Project.Rproj` file in RStudio (or open the folder as an RStudio project).
3. In the RStudio Console, run:

```r
source("run_all.R")
```

The setup script installs any missing R packages, downloads the UCI red/white CSV files, combines them and creates the results folders. The six modules then run in sequence.

You can also run an individual module, for example:

```r
source("scripts/01_data_exploration.R")
```

Each module sources `00_setup.R`, so it can be run independently from the project root.

## Six analysis modules

1. **Data distribution and exploratory analysis:** missingness, duplicate profiles, IQR outliers, Mahalanobis distance, descriptive moments, group summaries, covariance and correlation matrices.
2. **Probability distributions:** empirical quality PMF, Bernoulli and Binomial, Poisson demonstration, Normal/Exponential/Gamma/Lognormal fits, Method of Moments and MLE, bivariate Normal simulation, conditional distribution, characteristic function, exponential family and entropy.
3. **Regression and correlation:** OLS, multiple correlation, R-squared, standardised coefficients, partial correlations, VIF, diagnostics, HC3 robust standard errors and train/test evaluation.
4. **PCA:** eigenvalues, explained variance, loadings, scores, scree plot, biplot, quality correlations and reconstruction error.
5. **Clustering:** K-means, elbow and silhouette selection, internal validation, cluster profiles, Ward hierarchical clustering and DBSCAN.
6. **Multivariate hypothesis testing:** group mean vectors, Hotelling's T-squared, MANOVA, Welch follow-up tests with Benjamini–Hochberg correction and Box's M test.

## Important methodological notes

- The 11 physicochemical variables are used as features for PCA and clustering. Quality and wine type are excluded from unsupervised fitting and used for interpretation afterward.
- Exact repeated profiles are reported and retained in the primary analysis; identical recorded measurements do not prove duplicate physical samples.
- Mahalanobis distance uses the 11 physicochemical variables and a shrinkage covariance estimate (`corpcor::cov.shrink`).
- The simulated bivariate Normal distribution is a controlled theoretical demonstration, not a claim that the empirical wine measurements are exactly multivariate Normal.
- OLS is used as an interpretable baseline even though the quality response is ordinal. Ordinal regression is a possible extension.
- Classical pooled-covariance Hotelling T-squared assumes equal covariance matrices. The Box's M test is reported to assess this assumption; significant Box's M should qualify interpretation.
- K-means and DBSCAN results depend on scaling and parameter choices. Cluster labels are not official wine categories.
- Numerical results may differ slightly from the Python notebooks because R and Python packages can use different defaults, estimators and random-number generators. Treat the R execution as a fresh analysis and report its own outputs rather than copying old Python results.

## Source

Cortez, P., Cerdeira, A., Almeida, F., Matos, T., & Reis, J. (2009). Modeling wine preferences by data mining from physicochemical properties. *Decision Support Systems*, 47(4), 547–553. https://doi.org/10.1016/j.dss.2009.05.016

UCI Machine Learning Repository: https://archive.ics.uci.edu/dataset/186/wine+quality
