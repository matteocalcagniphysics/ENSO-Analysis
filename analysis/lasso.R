# ============================================================
# LASSO REGRESSION ON PREPARED ERA5 + ONI DATASET
# ============================================================

library(glmnet)

# ============================================================
# 1. LOAD PREPARED DATASET
# ============================================================

dataset_path <- ".datasets/lasso_dataset.rds"

if (!file.exists(dataset_path)) {
  stop(
    sprintf(
      "Prepared dataset not found at '%s'. Run analysis/prepare_data.R first.",
      dataset_path
    )
  )
}

lasso_dataset <- readRDS(dataset_path)

X <- lasso_dataset$X
y <- lasso_dataset$y
time_index <- lasso_dataset$time_index
target_time <- lasso_dataset$target_time
lag <- lasso_dataset$lag
k <- lasso_dataset$k
n_variables <- lasso_dataset$n_variables
n_timesteps <- lasso_dataset$n_timesteps
n_lat <- lasso_dataset$n_lat
n_lon <- lasso_dataset$n_lon

n <- nrow(X)
p <- ncol(X)

cat("Loaded dataset:", dataset_path, "\n")
cat("Number of observations:", n, "\n")
cat("Number of predictors:", p, "\n")
cat("p/n ratio:", p / n, "\n")

stopifnot(n == length(y))
stopifnot(all(is.finite(X)))
stopifnot(all(is.finite(y)))

# ============================================================
# 2. TRAINING AND TEST SETS
# ============================================================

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

# ============================================================
# 3. LASSO MODEL ESTIMATION
# ============================================================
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

# ============================================================
# 4. TIME-SERIES CROSS-VALIDATION
# ============================================================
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

for (fold in 1:K) {

  # Training and validation indices

  train_cv <- 1:(cuts[fold] - lag)
  val_cv <- (cuts[fold] + 1):cuts[fold + 1]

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

  cv_errors[fold, ] <- apply(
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

# ============================================================
# 5. FINAL LASSO MODEL
# ============================================================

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
# 6. PREDICTIVE PERFORMANCE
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

# ============================================================
# 7. ACTUAL VS PREDICTED VALUES
# ============================================================

# Time-series plot

plot(target_time[test_index],
     y_test,
     type = "l",
     col = "black",
     lwd = 2,
     ylim = range(c(y_test, y_pred)),
     xlab = "Target month",
     ylab = "ONI index",
     main = "Actual vs predicted ONI index")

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

# ============================================================
# 8. COEFFICIENT ESTIMATION AND VARIABLE SELECTION
# ============================================================
# Reference: Laboratory 2

# Extract estimated coefficients

b <- coef(lasso.best, s = lambda.min)

# Display non-zero coefficients

b[which(b != 0), , drop = FALSE]

# Remove the intercept

beta_hat <- as.numeric(b)[-1]

# Reshape coefficients for spatial plotting (e.g., analysis/coef_map.R)

beta_4d <- array(
  beta_hat,
  dim = c(n_variables, n_timesteps, n_lat, n_lon)
)

# Selected predictors

selected_features <- which(beta_hat != 0)

# Number of non-zero and zero coefficients

n_selected <- length(selected_features)

n_excluded <- p - n_selected

# Percentage of zero coefficients

sparsity <- 100 * n_excluded / p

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
