# STARX

Modified R and C++ functions adapted from the `bigtime` package, implementing the row-wise `LagFused` penalty for sparse vector autoregressive (VAR) models along with cross-validation and regularization path visualization tools.

## Prerequisites

Install the required R packages:

```r
install.packages(c("Rcpp", "RcppArmadillo", "ggplot2", "devtools"))
```

## Loading the Functions

Load all R and C++ functions directly from GitHub:

```r
library(Rcpp)
library(devtools)

source_url("https://raw.githubusercontent.com/RouvenM/STARX/main/R/load_all.R")
```

## Reproducible Example (`LagFused` on a Simulated VAR(4))

The script below simulates a stationary 3-dimensional `VAR(4)` process where Row 1 (`RegionA`) has identical coefficients across all four lags, runs cross-validation, verifies row fusion across the penalty grid, and visualizes the results.

```r
k <- 3
p <- 4

# Define lag matrices (Row 1 is identical across all lags)
row1_fused <- c(0.15, 0.05, 0.00)

Phi1 <- matrix(c(
  row1_fused,
  0.20, -0.10,  0.10,
  0.00,  0.10,  0.20
), nrow = k, byrow = TRUE)

Phi2 <- matrix(c(
  row1_fused,
 -0.10,  0.10,  0.00,
  0.10,  0.00, -0.10
), nrow = k, byrow = TRUE)

Phi3 <- matrix(c(
  row1_fused,
  0.00, -0.15,  0.10,
 -0.10,  0.10,  0.00
), nrow = k, byrow = TRUE)

Phi4 <- matrix(c(
  row1_fused,
  0.10,  0.00, -0.10,
  0.00,  0.00,  0.10
), nrow = k, byrow = TRUE)

# Construct companion matrix and check stationarity
top_block <- cbind(Phi1, Phi2, Phi3, Phi4)
bottom_block <- cbind(diag((p - 1) * k), matrix(0, nrow = (p - 1) * k, ncol = k))
coef_mat_companion <- rbind(top_block, bottom_block)
stopifnot(max(abs(eigen(coef_mat_companion, only.values = TRUE)$values)) < 1)

# Simulate and standardize data
sim_res <- simVAR(
  periods = 500,
  k = k,
  p = p,
  coef_mat = coef_mat_companion,
  seed = 123
)
Y <- scale(sim_res$Y)
colnames(Y) <- c("RegionA", "RegionB", "RegionC")

# Fit VAR(4) with LagFused penalty and time-series cross-validation
fit_cv <- sparseVAR(Y = Y, p = p, VARpen = "LagFused", selection = "cv")

cat(sprintf("Optimal lambda (Min MSFE) : %.4f\n", fit_cv$lambda_opt))
cat(sprintf("Optimal lambda (1-SE)     : %.4f\n", fit_cv$lambda_SEopt))

# Helper for maximum absolute difference across adjacent lags
max_adj_lag_diff <- function(Phi_mat, k, p) {
  if (length(dim(Phi_mat)) == 3) Phi_mat <- Phi_mat[, , 1]
  max_diff <- matrix(0, nrow = k, ncol = k)
  for (l in 2:p) {
    prev_cols <- ((l - 2) * k + 1):((l - 1) * k)
    curr_cols <- ((l - 1) * k + 1):(l * k)
    max_diff <- pmax(max_diff, abs(Phi_mat[, curr_cols] - Phi_mat[, prev_cols]))
  }
  max_diff
}

# Compare weak vs. strong penalty to verify exact row fusion
fit_weak <- sparseVAR(
  Y = Y, p = p, VARpen = "LagFused", selection = "none",
  VARlseq = min(fit_cv$lambdas), eps = 1e-6
)
fit_strong <- sparseVAR(
  Y = Y, p = p, VARpen = "LagFused", selection = "none",
  VARlseq = max(fit_cv$lambdas) * 20, eps = 1e-6
)

diffs_weak   <- max_adj_lag_diff(fit_weak$Phihat, k, p)
diffs_strong <- max_adj_lag_diff(fit_strong$Phihat, k, p)

stopifnot(all(diffs_strong <= diffs_weak + 1e-8))
stopifnot(all(diffs_strong < 1e-5))
message("Success: All rows are completely fused under strong penalty.")

# Visualizations
plot_cv(fit_cv)
plot_cv_gg2(fit_cv)
plot_frobenius_path(fit_cv)
plot_row_frobenius_path(fit_cv)
plot_coefficient_path(fit_cv)
```