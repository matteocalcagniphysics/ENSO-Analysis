# ============================================================
# REAL DATASET - ERA5 AND ONI
# ============================================================

library(reticulate)
library(glmnet)

np <- import("numpy")

data <- np$load(".datasets/reanalysis-era5.npz")

# ============================================================
# 1. HYPERPARAMETERS
# ============================================================

lag <- 6
k <- 3

# ============================================================
# 2. LOAD PREDICTORS
# ============================================================

year <- py_to_r(data$f[["year"]])
month <- py_to_r(data$f[["month"]])
sst <- py_to_r(data$f[["sst"]])

dim(sst)

# Dataset dimensions

n_months <- dim(sst)[1]
n_lat <- dim(sst)[2]
n_lon <- dim(sst)[3]
n_variables <- 1
n_timesteps <- k

stopifnot(length(dim(sst)) == 3)
stopifnot(length(year) == n_months)
stopifnot(length(month) == n_months)

# ============================================================
# 3. ANOMALY COMPUTATION & CONSTRUCTION OF TEMPORAL WINDOWS
# ============================================================

# Remove seasonal cycle and linear trend (anomaly computation)
compute_sst_anomalies <- function(X, months) {
  stopifnot(length(dim(X)) == 3)
  stopifnot(dim(X)[1] == length(months))

  n_t <- dim(X)[1]
  n_r <- dim(X)[2]
  n_c <- dim(X)[3]

  # Mask zeros as NA so land/missing values do not bias climatology or trend
  is_zero <- (X == 0)
  X_clean <- X
  X_clean[is_zero] <- NA_real_

  # 1. Remove seasonal cycle (monthly climatology)
  clim <- array(NA_real_, dim = c(12, n_r, n_c))
  for (m in 1:12) {
    clim[m, , ] <- colMeans(X_clean[months == m, , , drop = FALSE], dims = 1, na.rm = TRUE)
  }

  X_no_clim <- X_clean
  for (m in 1:12) {
    idx <- which(months == m)
    if (length(idx) > 0) {
      X_no_clim[idx, , ] <- sweep(X_clean[idx, , , drop = FALSE], c(2, 3), clim[m, , ], "-")
    }
  }

  # 2. Remove linear trend per grid cell (OLS)
  t_vec <- seq_len(n_t)
  X_anom <- array(NA_real_, dim = dim(X_no_clim))
  for (i in seq_len(n_r)) {
    for (j in seq_len(n_c)) {
      y_ij <- X_no_clim[, i, j]
      valid <- is.finite(y_ij)
      if (sum(valid) >= 2) {
        t_v <- t_vec[valid]
        y_v <- y_ij[valid]
        t_bar <- mean(t_v)
        y_bar <- mean(y_v)
        denom <- sum((t_v - t_bar)^2)
        if (denom > 0) {
          slope <- sum((t_v - t_bar) * (y_v - y_bar)) / denom
          intercept <- y_bar - slope * t_bar
          X_anom[valid, i, j] <- y_v - (intercept + slope * t_v)
        } else {
          X_anom[valid, i, j] <- y_v - y_bar
        }
      }
    }
  }

  # Restore masked zeros so downstream checks expecting finite values still pass
  X_anom[is_zero] <- 0

  return(X_anom)
}

sst <- compute_sst_anomalies(sst, month)

make_windows <- function(X, window = 3) {
  
  T <- dim(X)[1]
  
  n <- T - window + 1
  
  d <- dim(X)[-1]
  
  out <- array(
    NA_real_,
    dim = c(n, window, d)
  )
  
  for (j in seq_len(window)) {
    
    out[, j, , ] <-
      X[(window-j+1):(T-j+1), , , drop = FALSE]
  }
  
  return(out)
}

window_sst <- make_windows(sst, window = k)

dim(window_sst)

# Add the climate variable dimension

window_sst <- array(
  window_sst,
  dim = c(
    dim(window_sst)[1],
    n_variables,
    k,
    n_lat,
    n_lon
  )
)

dim(window_sst)

# Expected dimensions: (920, 1, 3, 24, 72)

# ============================================================
# 4. LOAD TARGET VARIABLE
# ============================================================

oni <- read.csv(
  ".downloads/oni.csv"
)

head(oni)
tail(oni)

# Assumes SST and ONI start in the same month
# and contain consecutive monthly observations

N <- min(n_months, length(oni$oni))

# ============================================================
# 5. TEMPORAL ALIGNMENT
# ============================================================

# Forecast origin: t

time_index <- k:(N-lag)

# Forecast target: t + lag

target_time <- time_index + lag

# Corresponding SST window indices

window_index <- time_index - k + 1

# Number of observations

n <- length(time_index)

# ============================================================
# 6. DATASET CONSTRUCTION
# ============================================================

dataset <- list(
  
  id = seq_len(n),
  
  year = year[time_index],
  
  month = month[time_index],
  
  sst = window_sst[
    window_index, , , , , drop = FALSE
  ],
  
  oni = oni$oni[target_time]
  
)

# Check dataset dimensions

dim(dataset$sst)

length(dataset$oni)

str(dataset, max.level = 1)

# ============================================================
# 7. FLATTEN INPUTS
# ============================================================

flatten_inputs <- function(data) {
  
  stopifnot(length(dim(data)) == 5)
  
  matrix(data, nrow = dim(data)[1])
  
}

# Design matrix

X <- flatten_inputs(dataset$sst)

# Response variable

y <- as.numeric(dataset$oni)

# Number of observations and predictors

n <- nrow(X)
p <- ncol(X)

colnames(X) <- paste0("X", 1:p)

# ============================================================
# 8. DATASET VALIDATION
# ============================================================

dim(X)

length(y)

cat("Number of observations:", n, "\n")

cat("Number of predictors:", p, "\n")

cat("p/n ratio:", p/n, "\n")

# Missing values

cat("Missing values in X:", sum(is.na(X)), "\n")

cat("Missing values in y:", sum(is.na(y)), "\n")

# Check dimensions and values

stopifnot(n == length(y))
stopifnot(all(is.finite(X)))
stopifnot(all(is.finite(y)))

# ============================================================
# DATASET READY FOR LASSO REGRESSION
# ============================================================
# Repeat steps 5-11, 14 and 15 with real data.
# Skip steps 12 and 13 because beta_true is unknown.

# 5. TRAINING AND TEST SETS

# Chronological split: approximately 80% training, 20% test

test_start <- floor(0.8 * n) + 1

# Introduce a temporal gap to prevent data leakage

train_index <- 1:(test_start - lag - 1)
test_index <- test_start:n

X_train <- X[train_index, , drop = FALSE]
y_train <- y[train_index]

X_test <- X[test_index, , drop = FALSE]
y_test <- y[test_index]

n_train <- nrow(X_train)
n_test <- nrow(X_test)

cat("Training observations:", n_train, "\n")
cat("Test observations:", n_test, "\n")

dim(X_train)
dim(X_test)

# Check temporal separation

stopifnot(
  max(target_time[train_index]) <
    min(time_index[test_index])
)


# 6. LASSO MODEL ESTIMATION
# Reference: Laboratory 2
# alpha = 1 corresponds to LASSO regression

fit <- glmnet(
  X_train,
  y_train,
  family = "gaussian",
  alpha = 1,
  standardize = TRUE,
  intercept = TRUE,
  nlambda = 100
)

# Coefficient path vs penalty parameter

plot(fit, xvar = "lambda",
     main = "LASSO coefficient path")

# Coefficient path vs explained deviance

plot(fit, xvar = "dev",
     main = "Fraction of deviance explained")

# Coefficient path vs L1 norm

plot(fit, xvar = "norm",
     main = "Coefficient path vs L1 norm")


# 7. TIME-SERIES CROSS-VALIDATION
# Adaptation of Laboratory 2 to temporal data

# Number of validation folds

K <- 3

# Define chronological boundaries

cuts <- floor(
  seq(0.5 * n_train, n_train, length.out = K + 1)
)

# Define the lambda sequence using only the initial window

initial_index <- 1:(cuts[1] - lag)

initial_fit <- glmnet(
  X_train[initial_index, , drop = FALSE],
  y_train[initial_index],
  family = "gaussian",
  alpha = 1,
  standardize = TRUE,
  nlambda = 100
)

lambda_grid <- initial_fit$lambda

# Matrix for cross-validation errors

cv_errors <- matrix(
  NA,
  nrow = K,
  ncol = length(lambda_grid)
)

# Expanding window cross-validation

for (k in 1:K) {
  
  # Training and validation indices
  
  train_cv <- 1:(cuts[k] - lag)
  val_cv <- (cuts[k] + 1):cuts[k + 1]
  
  # Fit LASSO on the current training window
  
  cv_fit <- glmnet(
    X_train[train_cv, , drop = FALSE],
    y_train[train_cv],
    family = "gaussian",
    alpha = 1,
    lambda = lambda_grid,
    standardize = TRUE
  )
  
  # Predictions on the validation set
  
  pred_cv <- predict(
    cv_fit,
    newx = X_train[val_cv, , drop = FALSE],
    s = lambda_grid
  )
  
  # Mean squared error for each lambda
  
  cv_errors[k, ] <- apply(
    (pred_cv - y_train[val_cv])^2,
    2,
    mean
  )
}

# Average cross-validation error

cvm <- colMeans(cv_errors)

# Lambda corresponding to minimum CV error

lambda.min <- lambda_grid[which.min(cvm)]

cat("Optimal lambda:", lambda.min, "\n")
cat("Minimum CV MSE:", min(cvm), "\n")

# Cross-validation error plot

plot(-log(lambda_grid),
     cvm,
     type = "b",
     pch = 19,
     col = "red",
     xlab = expression(-log(lambda)),
     ylab = "Mean Squared Error",
     main = "Time-series cross-validation")

abline(v = -log(lambda.min),
       col = "blue",
       lty = 2,
       lwd = 2)

legend("topright",
       legend = c("CV error", "Optimal lambda"),
       col = c("red", "blue"),
       lty = c(1, 2),
       bty = "n")


# 8. FINAL LASSO MODEL

lasso.best <- glmnet(
  X_train,
  y_train,
  family = "gaussian",
  alpha = 1,
  lambda = lambda_grid,
  standardize = TRUE
)

# Predictions on the test data

tpred <- predict(
  lasso.best,
  newx = X_test,
  s = lambda.min
)

y_pred <- as.numeric(tpred)

head(y_pred)


# ============================================================
# 9. PREDICTIVE PERFORMANCE
# ============================================================

# Mean Squared Error
# Reference: Laboratory 2

MSE <- mean((y_test - y_pred)^2)

# Root Mean Squared Error

RMSE <- sqrt(MSE)

# Mean Absolute Error

MAE <- mean(abs(y_test - y_pred))

# Pearson correlation

COR <- cor(y_test, y_pred)

# Out-of-sample R-squared

R2 <- 1 - sum((y_test - y_pred)^2) /
  sum((y_test - mean(y_test))^2)

# Baseline model: training mean

y_baseline <- rep(mean(y_train), length(y_test))

baseline_MSE <- mean((y_test - y_baseline)^2)

baseline_RMSE <- sqrt(baseline_MSE)

# Model comparison

results <- data.frame(
  Model = c("LASSO", "Mean baseline"),
  MSE = c(MSE, baseline_MSE),
  RMSE = c(RMSE, baseline_RMSE),
  MAE = c(MAE, mean(abs(y_test - y_baseline)))
)

print(results)

cat("Pearson correlation:", COR, "\n")
cat("Test R-squared:", R2, "\n")


# 10. ACTUAL VS PREDICTED VALUES

# Time-series plot

plot(target_time[test_index],
     y_test,
     type = "l",
     col = "black",
     lwd = 2,
     ylim = range(c(y_test, y_pred)),
     xlab = "Target month",
     ylab = "Synthetic ENSO index",
     main = "Actual vs predicted ENSO index")

lines(target_time[test_index],
      y_pred,
      col = "red",
      lwd = 2)

legend("topright",
       legend = c("Actual", "Predicted"),
       col = c("black", "red"),
       lty = 1,
       lwd = 2,
       bty = "n")

# Scatter plot

plot(y_test,
     y_pred,
     pch = 19,
     col = "steelblue",
     xlab = "Actual values",
     ylab = "Predicted values",
     main = "Actual vs predicted values")

abline(a = 0, b = 1,
       col = "red",
       lwd = 2,
       lty = 2)


# 11. COEFFICIENT ESTIMATION AND VARIABLE SELECTION
# Reference: Laboratory 2

# Extract estimated coefficients

b <- coef(lasso.best, s = lambda.min)

# Display non-zero coefficients

b[which(b != 0), , drop = FALSE]

# Remove the intercept

beta_hat <- as.numeric(b)[-1]

# Selected predictors

selected_features <- which(beta_hat != 0)

# Number of non-zero and zero coefficients

n_selected <- length(selected_features)

n_excluded <- p - n_selected

# Percentage of zero coefficients

sparsity <- 100 * n_excluded/p

cat("Original predictors:", p, "\n")
cat("Selected predictors:", n_selected, "\n")
cat("Excluded predictors:", n_excluded, "\n")
cat("Sparsity:", sparsity, "%\n")

# Selected coefficients

selected_coefficients <- data.frame(
  Feature = selected_features,
  Coefficient = beta_hat[selected_features]
)

print(selected_coefficients)
