
rm(list = ls())
install.packages("glmnet")
library(glmnet)

set.seed(123)


# 1. DATASET DIMENSIONS

n_months <- 922
n_variables <- 1
n_timesteps <- 3
n_lat <- 24
n_lon <- 72

lag <- 6

# Number of observations and predictors
n <- n_months - lag - n_timesteps
p <- n_variables * n_timesteps * n_lat * n_lon

cat("Number of observations:", n, "\n")
cat("Number of predictors:", p, "\n")
cat("p/n ratio:", p/n, "\n")

# 2. SYNTHETIC DATA GENERATION

# Generate random monthly SST grids

SST <- array(
  rnorm(n_months * n_lat * n_lon),
  dim = c(n_months, n_lat, n_lon)
)

dim(SST)

# Forecast origin for each observation

time_index <- seq_len(n) + n_timesteps - 1

# Initialize the input array

X_array <- array(
  0,
  dim = c(n, n_variables, n_timesteps, n_lat, n_lon)
)

# Construct temporal windows:
# SST(t), SST(t-1), SST(t-2)

for (i in 1:n) {
  
  for (k in 1:n_timesteps) {
    
    X_array[i, 1, k, , ] <-
      SST[time_index[i] - k + 1, , ]
  }
}

dim(X_array)

# 3. CONSTRUCTION OF THE DESIGN MATRIX

# Convert the multidimensional array into a matrix

flatten_inputs <- function(data) {
  
  stopifnot(length(dim(data)) == 5)
  
  matrix(data, nrow = dim(data)[1])
}

X <- flatten_inputs(X_array)

colnames(X) <- paste0("X", 1:p)

dim(X)


# 4. GENERATION OF THE RESPONSE VARIABLE

# Assume a sparse underlying regression model:
# y = X * beta + epsilon

# True regression coefficients

beta_true <- rep(0, p)

# Number of relevant predictors

s <- 15

# Random selection of relevant predictors

active_features <- sample(1:p, s)

# Generate non-zero coefficients

beta_true[active_features] <- runif(s, 0.5, 2) *
  sample(c(-1, 1), s, replace = TRUE)

# Generate the signal

signal <- as.numeric(X %*% beta_true)

# Signal-to-noise ratio equal to 3
# Reference: Statistical Learning with Sparsity, Section 5.5

sigma <- sd(signal)/3

# Gaussian noise

epsilon <- rnorm(n, mean = 0, sd = sigma)

# Synthetic future ENSO response

y <- signal + epsilon

# Target month associated with each observation

target_time <- time_index + lag

# Check dimensions

dim(X)
length(y)

stopifnot(nrow(X) == length(y))

# Plot true regression coefficients

plot(beta_true,
     type = "h",
     col = "blue",
     xlab = "Predictor index",
     ylab = expression(beta),
     main = "True regression coefficients")

# Distribution of the response variable

hist(y,
     breaks = 30,
     col = "lightblue",
     main = "Synthetic ENSO index",
     xlab = "ENSO index")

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


# 12. SUPPORT RECOVERY
# Only available for synthetic data

# True positives

TP <- length(
  intersect(active_features, selected_features)
)

# False positives

FP <- length(
  setdiff(selected_features, active_features)
)

# False negatives

FN <- length(
  setdiff(active_features, selected_features)
)

# True negatives

TN <- p - TP - FP - FN

# Precision

precision <- if (TP + FP > 0) {
  TP/(TP + FP)
} else {
  NA
}

# Recall

recall <- TP/(TP + FN)

# Coefficient estimation error

estimation_error <- sqrt(
  sum((beta_hat - beta_true)^2)
)

# Variable selection results

selection_results <- data.frame(
  True_Positives = TP,
  False_Positives = FP,
  False_Negatives = FN,
  True_Negatives = TN,
  Precision = precision,
  Recall = recall,
  Estimation_Error = estimation_error
)

print(selection_results)

# Comparison between true and selected predictors

cat("True relevant predictors:\n")
print(sort(active_features))

cat("Selected predictors:\n")
print(selected_features)

cat("Correctly identified predictors:\n")
print(intersect(active_features, selected_features))


# 13. TRUE VS ESTIMATED COEFFICIENTS

par(mfrow = c(2, 1))

coef_range <- range(c(beta_true, beta_hat))

plot(beta_true,
     type = "h",
     col = "black",
     ylim = coef_range,
     xlab = "Predictor index",
     ylab = expression(beta),
     main = "True regression coefficients")

plot(beta_hat,
     type = "h",
     col = "blue",
     ylim = coef_range,
     xlab = "Predictor index",
     ylab = expression(hat(beta)),
     main = "Estimated LASSO coefficients")

par(mfrow = c(1, 1))


# 14. SPATIAL AND TEMPORAL COEFFICIENT MAPS

# Reshape the estimated coefficients

beta_array <- array(
  beta_hat,
  dim = c(
    n_variables,
    n_timesteps,
    n_lat,
    n_lon
  )
)

dim(beta_array)

# Common symmetric color scale

max_beta <- max(abs(beta_hat))

if (max_beta == 0) {
  max_beta <- 1
}

colors <- colorRampPalette(
  c("blue", "white", "red")
)(100)

# Spatial distribution of the coefficients
# associated with t, t-1 and t-2

par(mfrow = c(3, 1))

for (k in 1:n_timesteps) {
  
  image(
    x = 1:n_lon,
    y = 1:n_lat,
    z = t(beta_array[1, k, , ]),
    col = colors,
    zlim = c(-max_beta, max_beta),
    xlab = "Longitude index",
    ylab = "Latitude index",
    main = paste("LASSO coefficients at t -", k - 1)
  )
}

par(mfrow = c(1, 1))

# 15. SAVE THE TRAINED MODEL

saveRDS(
  list(
    model = lasso.best,
    lambda = lambda.min,
    coefficients = beta_hat,
    input_shape = c(
      n_variables,
      n_timesteps,
      n_lat,
      n_lon
    ),
    lag = lag
  ),
  file = "lasso_synthetic_model.rds"
)


# 16. FUTURE IMPLEMENTATION WITH REAL ERA5 DATA

# Once the real dataset is available, replace the synthetic
# data generation with the real input and response.

# X_real must have dimensions:
# (n, 1, 3, 24, 72)

# y_real must contain the corresponding future ENSO index.

# X <- flatten_inputs(X_real)
# y <- as.numeric(y_real)

# n <- nrow(X)
# p <- ncol(X)

# time_index and target_time must also be updated.

# stopifnot(n == length(y))
# stopifnot(all(is.finite(X)))
# stopifnot(all(is.finite(y)))

# Repeat steps 5-11, 14 and 15 with real data.
# Skip steps 12 and 13 because beta_true is unknown.


