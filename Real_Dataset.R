# ============================================================
# REAL ENSO FORECASTING
# LASSO, ELASTIC NET AND RIDGE REGRESSION
# References: Laboratory 2 and Laboratory 6
# ============================================================

rm(list = ls())

# Install packages only if necessary
# install.packages(c("reticulate", "glmnet"))

library(reticulate)
library(glmnet)


# ============================================================
# 1. CONFIGURATION AND HYPERPARAMETERS
# ============================================================

root <- "/Users/danielecarla/Desktop/Data science/ENSO-Analysis"

sst_file <- file.path(
  root,
  ".datasets",
  "reanalysis-era5.npz"
)

oni_file <- file.path(
  root,
  ".downloads",
  "oni.csv"
)

# Forecast horizon
lag <- 6L

# Number of historical months
k <- 3L

# Number of cross-validation folds
K <- 3L

# Mixing parameter grid
alpha_grid <- c(0, 0.25, 0.5, 0.75, 1)

# Number of lambda values
n_lambda <- 200L

# Conservative assumption for centered three-month ONI
# Verify the actual ONI availability with the dataset author
oni_availability_delay <- 1L

# Temporal gap
gap <- lag + oni_availability_delay

# Set TRUE only if the original monthly calendars
# have been checked and have the same starting month
assume_same_start_month <- FALSE

# Check file availability
stopifnot(
  file.exists(sst_file),
  file.exists(oni_file)
)


# ============================================================
# 2. LOAD REAL SST DATA
# ============================================================

np <- import("numpy", convert = FALSE)

data <- np$load(sst_file)

year <- as.integer(py_to_r(data$f[["year"]]))
month <- as.integer(py_to_r(data$f[["month"]]))
sst <- py_to_r(data$f[["sst"]])

data$close()

dim(sst)

# Dataset dimensions

n_months <- dim(sst)[1]
n_lat <- dim(sst)[2]
n_lon <- dim(sst)[3]

n_variables <- 1L
n_timesteps <- k

# Check dimensions

stopifnot(
  length(dim(sst)) == 3,
  length(year) == n_months,
  length(month) == n_months,
  all(is.finite(year)),
  all(month %in% 1:12)
)

cat("Number of months:", n_months, "\n")
cat("Latitude dimension:", n_lat, "\n")
cat("Longitude dimension:", n_lon, "\n")

# Construct monthly calendar identifiers

sst_key <- 12L * year + month - 1L

# Check that monthly observations are consecutive

stopifnot(
  all(diff(sst_key) == 1L)
)


# ============================================================
# 3. LOAD REAL ONI DATA
# ============================================================

oni <- read.csv(
  oni_file,
  stringsAsFactors = FALSE
)

names(oni) <- tolower(trimws(names(oni)))

head(oni)
tail(oni)

print(names(oni))

# Extract the ONI variable

stopifnot("oni" %in% names(oni))

oni_values <- as.numeric(oni$oni)


# ============================================================
# 4. TEMPORAL ALIGNMENT BETWEEN SST AND ONI
# ============================================================

# Convert numerical or character months into integers

month_number <- function(x) {
  
  x <- trimws(as.character(x))
  
  out <- suppressWarnings(as.integer(x))
  
  missing <- is.na(out)
  
  out[missing] <- match(
    tolower(substr(x[missing], 1, 3)),
    tolower(month.abb)
  )
  
  return(out)
}

# Construct ONI monthly calendar

if (all(c("year", "month") %in% names(oni))) {
  
  oni_year <- as.integer(oni$year)
  
  oni_month <- month_number(oni$month)
  
  stopifnot(
    all(is.finite(oni_year)),
    all(oni_month %in% 1:12)
  )
  
  oni_key <- 12L * oni_year + oni_month - 1L
  
} else if ("date" %in% names(oni)) {
  
  dates <- trimws(as.character(oni$date))
  
  stopifnot(
    all(
      grepl(
        "^[0-9]{4}-[0-9]{2}(-[0-9]{2})?$",
        dates
      )
    )
  )
  
  oni_year <- as.integer(substr(dates, 1, 4))
  oni_month <- as.integer(substr(dates, 6, 7))
  
  stopifnot(all(oni_month %in% 1:12))
  
  oni_key <- 12L * oni_year + oni_month - 1L
  
} else if (assume_same_start_month) {
  
  # Use only after verifying the original calendars
  
  oni_key <- sst_key[1] +
    seq_along(oni_values) - 1L
  
} else {
  
  stop(
    "ONI calendar not recognized. Inspect names(oni)
     and head(oni) before continuing."
  )
}

stopifnot(
  length(oni_key) == length(oni_values),
  !anyDuplicated(oni_key)
)


# ============================================================
# 5. CONSTRUCTION OF TEMPORAL WINDOWS
# Adapted from the original dataset preparation
# ============================================================

make_windows <- function(X, window = 3L) {
  
  T <- dim(X)[1]
  
  n_out <- T - window + 1L
  
  d <- dim(X)[-1]
  
  out <- array(
    NA_real_,
    dim = c(n_out, window, d)
  )
  
  for (j in seq_len(window)) {
    
    out[, j, , ] <-
      X[
        (window - j + 1L):(T - j + 1L),
        , ,
        drop = FALSE
      ]
  }
  
  return(out)
}

# Construct SST(t), SST(t-1), SST(t-2)

window_sst <- make_windows(
  sst,
  window = k
)

dim(window_sst)

# Add climate variable dimension

window_sst <- array(
  window_sst,
  dim = c(
    dim(window_sst)[1],
    n_variables,
    n_timesteps,
    n_lat,
    n_lon
  )
)

dim(window_sst)


# ============================================================
# 6. CONSTRUCTION OF THE REAL FORECASTING DATASET
# ============================================================

stopifnot(n_months >= k + lag)

# Possible forecast origins

origins <- seq.int(
  k,
  n_months - lag
)

# Retain observations with available ONI targets

origins <- origins[
  sst_key[origins] + lag >= min(oni_key) &
    sst_key[origins] + lag <= max(oni_key)
]

stopifnot(
  length(origins) > 0,
  all(diff(origins) == 1L)
)

# Forecast origin: t

time_index <- origins

# Forecast target: t + lag

target_time <- time_index + lag

# Match ONI targets by calendar month

oni_index <- match(
  sst_key[time_index] + lag,
  oni_key
)

stopifnot(!anyNA(oni_index))

# Corresponding SST windows

window_index <- time_index - k + 1L

# Number of observations

n <- length(time_index)

# Construct final dataset

dataset <- list(
  
  id = seq_len(n),
  
  year = year[time_index],
  
  month = month[time_index],
  
  sst = window_sst[
    window_index, , , , ,
    drop = FALSE
  ],
  
  oni = oni_values[oni_index]
)

dim(dataset$sst)

length(dataset$oni)

str(dataset, max.level = 1)


# ============================================================
# 7. CONSTRUCTION OF THE DESIGN MATRIX
# ============================================================

flatten_inputs <- function(data) {
  
  stopifnot(length(dim(data)) == 5)
  
  matrix(
    data,
    nrow = dim(data)[1]
  )
}

# Real design matrix

X <- flatten_inputs(dataset$sst)

# Real response variable

y <- as.numeric(dataset$oni)

# Dataset dimensions

n <- nrow(X)
p <- ncol(X)

colnames(X) <- paste0(
  "X",
  seq_len(p)
)

dim(X)
length(y)

cat("Number of observations:", n, "\n")
cat("Number of predictors:", p, "\n")
cat("p/n ratio:", p/n, "\n")

#####

# Check the SST calendar

head(data.frame(year, month))
tail(data.frame(year, month))

# Verify alignment and missing values

all(oni_key[oni_index] == sst_key[time_index] + lag)

sum(is.na(X))
sum(is.na(y))
# ============================================================
# 8. DATASET VALIDATION
# ============================================================

cat(
  "Missing values in X:",
  sum(is.na(X)),
  "\n"
)

cat(
  "Missing values in y:",
  sum(is.na(y)),
  "\n"
)

stopifnot(
  nrow(X) == length(y),
  all(is.finite(X)),
  all(is.finite(y))
)

# Construct calendar dates

month_dates <- as.Date(
  sprintf(
    "%04d-%02d-01",
    year,
    month
  )
)

target_dates <- month_dates[target_time]

# Check temporal alignment

head(data.frame(
  Origin = month_dates[time_index],
  Target = target_dates,
  ONI = y
))

tail(data.frame(
  Origin = month_dates[time_index],
  Target = target_dates,
  ONI = y
))


cat(
  "First forecast origin:",
  format(month_dates[time_index[1]]),
  "\n"
)

cat(
  "First forecast target:",
  format(target_dates[1]),
  "\n"
)

cat(
  "Last forecast origin:",
  format(month_dates[tail(time_index, 1)]),
  "\n"
)

cat(
  "Last forecast target:",
  format(tail(target_dates, 1)),
  "\n"
)

# Plot real ONI

plot(
  target_dates,
  y,
  type = "l",
  col = "blue",
  lwd = 2,
  xlab = "Target month",
  ylab = "ONI",
  main = "Real Oceanic Nino Index"
)


# ============================================================
# 9. CHRONOLOGICAL TRAINING AND TEST SETS
# ============================================================

# Approximately 80% training and 20% test

test_start <- floor(0.8 * n) + 1L

stopifnot(
  test_start > gap + 1L,
  test_start <= n
)

# Exclude observations whose target is not yet available

train_index <- seq_len(
  test_start - gap - 1L
)

test_index <- seq.int(
  test_start,
  n
)

# Training set

X_train <- X[
  train_index, ,
  drop = FALSE
]

y_train <- y[train_index]

# Test set

X_test <- X[
  test_index, ,
  drop = FALSE
]

y_test <- y[test_index]

n_train <- nrow(X_train)
n_test <- nrow(X_test)

cat("Training observations:", n_train, "\n")
cat("Test observations:", n_test, "\n")
cat("Temporal gap:", gap, "\n")

dim(X_train)
dim(X_test)

# Check temporal separation

stopifnot(
  max(
    target_time[train_index] +
      oni_availability_delay
  ) <
    min(time_index[test_index])
)


# ============================================================
# 10. COMMON EXPANDING WINDOW CROSS-VALIDATION
# Reference: Laboratory 6
# ============================================================

cuts <- floor(
  seq(
    0.5 * n_train,
    n_train,
    length.out = K + 1
  )
)

stopifnot(
  cuts[1] > gap,
  all(diff(cuts) > 0)
)

# Common folds for all models

folds <- vector("list", K)

for (f in seq_len(K)) {
  
  folds[[f]] <- list(
    
    train = seq_len(
      cuts[f] - gap
    ),
    
    validation = seq.int(
      cuts[f] + 1L,
      cuts[f + 1L]
    )
  )
  
  # Check temporal separation
  
  stopifnot(
    
    max(
      target_time[
        train_index[folds[[f]]$train]
      ] + oni_availability_delay
    ) <
      
      min(
        time_index[
          train_index[folds[[f]]$validation]
        ]
      )
  )
}


# ============================================================
# 11. COMMON GLMNET ESTIMATION FUNCTION
# ============================================================

fit_path <- function(
    x,
    y,
    alpha,
    lambda = NULL
) {
  
  if (is.null(lambda)) {
    
    fit <- glmnet(
      x = x,
      y = y,
      family = "gaussian",
      alpha = alpha,
      standardize = TRUE,
      intercept = TRUE,
      nlambda = n_lambda,
      lambda.min.ratio = 1e-4
    )
    
  } else {
    
    fit <- glmnet(
      x = x,
      y = y,
      family = "gaussian",
      alpha = alpha,
      lambda = lambda,
      standardize = TRUE,
      intercept = TRUE
    )
    
    # Check that the entire requested lambda path
    # has been estimated
    
    if (
      length(fit$lambda) != length(lambda) ||
      
      !isTRUE(
        all.equal(
          as.numeric(fit$lambda),
          as.numeric(lambda),
          tolerance = 1e-7
        )
      )
    ) {
      
      stop(
        "Incomplete glmnet path. Check convergence ",
        "and lambda grid for alpha = ",
        alpha
      )
    }
  }
  
  return(fit)
}


# ============================================================
# 12. HYPERPARAMETER TUNING
# LASSO, ELASTIC NET AND RIDGE
# References: Laboratory 2 and Laboratory 6
# ============================================================

cv.results <- vector(
  "list",
  length(alpha_grid)
)

for (a in seq_along(alpha_grid)) {
  
  alpha <- alpha_grid[a]
  
  cat("Evaluating alpha:", alpha, "\n")
  
  # Define lambda using the first training window
  
  idx_first <- folds[[1]]$train
  
  initial_fit <- fit_path(
    
    x = X_train[
      idx_first, ,
      drop = FALSE
    ],
    
    y = y_train[idx_first],
    
    alpha = alpha
  )
  
  lambda_grid <- initial_fit$lambda
  
  # Extend the lambda grid for Ridge regression
  
  if (alpha == 0) {
    
    lambda_grid <- exp(
      seq(
        log(max(lambda_grid)),
        log(min(0.001, min(lambda_grid))),
        length.out = n_lambda
      )
    )
  }
  
  # Matrix containing validation MSE
  
  cv.error <- matrix(
    NA_real_,
    nrow = K,
    ncol = length(lambda_grid)
  )
  
  # Expanding window cross-validation
  
  for (f in seq_len(K)) {
    
    idx_train <- folds[[f]]$train
    
    idx_val <- folds[[f]]$validation
    
    # Training window
    
    x.tr <- X_train[
      idx_train, ,
      drop = FALSE
    ]
    
    y.tr <- y_train[idx_train]
    
    # Validation window
    
    x.val <- X_train[
      idx_val, ,
      drop = FALSE
    ]
    
    y.val <- y_train[idx_val]
    
    # Regularized regression estimation
    
    fit.cv <- fit_path(
      x = x.tr,
      y = y.tr,
      alpha = alpha,
      lambda = lambda_grid
    )
    
    # Validation predictions
    
    y.pred <- predict(
      fit.cv,
      newx = x.val,
      s = lambda_grid
    )
    
    # Validation MSE
    
    cv.error[f, ] <- colMeans(
      (y.pred - y.val)^2
    )
  }
  
  stopifnot(all(is.finite(cv.error)))
  
  # Mean cross-validation error
  
  cvm <- colMeans(cv.error)
  
  # Approximate standard error
  # Heuristic because temporal folds are dependent
  
  cvse <- apply(
    cv.error,
    2,
    sd
  ) / sqrt(K)
  
  # Lambda minimizing the CV error
  
  index.min <- which.min(cvm)
  
  lambda.min <- lambda_grid[index.min]
  
  # One-standard-error threshold
  
  threshold <- cvm[index.min] +
    cvse[index.min]
  
  # Largest lambda within the threshold
  
  lambda.1se <- max(
    lambda_grid[cvm <= threshold]
  )
  
  # Check lambda grid boundaries
  
  if (
    index.min == 1 ||
    index.min == length(lambda_grid)
  ) {
    
    warning(
      paste(
        "Optimal lambda at grid boundary.",
        "Alpha =", alpha
      )
    )
  }
  
  # Store results
  
  cv.results[[a]] <- list(
    
    alpha = alpha,
    
    lambda = lambda_grid,
    
    cvm = cvm,
    
    cvse = cvse,
    
    lambda.min = lambda.min,
    
    lambda.1se = lambda.1se,
    
    mse.min = cvm[index.min]
  )
}


# ============================================================
# 13. CROSS-VALIDATION RESULTS
# ============================================================

cv_results_table <- data.frame(
  
  alpha = alpha_grid,
  
  lambda.min = sapply(
    cv.results,
    function(x) x$lambda.min
  ),
  
  lambda.1se = sapply(
    cv.results,
    function(x) x$lambda.1se
  ),
  
  MSE = sapply(
    cv.results,
    function(x) x$mse.min
  )
)

print(cv_results_table)

# Overall best model

best_overall_index <- which.min(
  cv_results_table$MSE
)

best_overall_model <- cv_results_table[
  best_overall_index, ,
  drop = FALSE
]

cat("Overall best model:\n")

print(best_overall_model)


# ============================================================
# 14. SELECT THE BEST MODEL FOR EACH FAMILY
# ============================================================

# LASSO

lasso.index <- which(
  alpha_grid == 1
)

lambda_lasso <- cv.results[[lasso.index]]$lambda.min

# Elastic Net

enet.index <- which(
  alpha_grid > 0 &
    alpha_grid < 1
)

best.index <- enet.index[
  which.min(
    cv_results_table$MSE[enet.index]
  )
]

alpha_min <- alpha_grid[best.index]

lambda_min <- cv.results[[best.index]]$lambda.min

# Ridge

ridge.index <- which(
  alpha_grid == 0
)

lambda_ridge <- cv.results[[ridge.index]]$lambda.min

cat("LASSO lambda:", lambda_lasso, "\n")

cat("Elastic Net alpha:", alpha_min, "\n")

cat("Elastic Net lambda:", lambda_min, "\n")

cat("Ridge lambda:", lambda_ridge, "\n")


# ============================================================
# 15. FINAL MODEL ESTIMATION
# ============================================================

fit_final <- function(idx) {
  
  cv <- cv.results[[idx]]
  
  # Refit on the entire training set
  
  model <- fit_path(
    x = X_train,
    y = y_train,
    alpha = cv$alpha,
    lambda = cv$lambda
  )
  
  # Test predictions
  
  predictions <- as.numeric(
    predict(
      model,
      newx = X_test,
      s = cv$lambda.min
    )
  )
  
  # Extract estimated coefficients
  
  coefficients <- as.numeric(
    coef(
      model,
      s = cv$lambda.min
    )
  )[-1]
  
  return(
    
    list(
      model = model,
      alpha = cv$alpha,
      lambda = cv$lambda.min,
      lambda.1se = cv$lambda.1se,
      predictions = predictions,
      coefficients = coefficients
    )
  )
}

# Fit the three models

models <- list(
  
  LASSO = fit_final(lasso.index),
  
  "Elastic Net" = fit_final(best.index),
  
  Ridge = fit_final(ridge.index)
)

# Final models

lasso.best <- models$LASSO$model

fit.enet.final <- models[["Elastic Net"]]$model

fit.ridge <- models$Ridge$model

# Predictions

y_pred <- models$LASSO$predictions

y_pred_enet <- models[["Elastic Net"]]$predictions

y_pred_ridge <- models$Ridge$predictions

# Estimated coefficients

beta_hat <- models$LASSO$coefficients

beta_enet <- models[["Elastic Net"]]$coefficients

beta_ridge <- models$Ridge$coefficients

# Mean baseline

y_baseline <- rep(
  mean(y_train),
  length(y_test)
)


# ============================================================
# 16. PREDICTIVE PERFORMANCE
# ============================================================

evaluate_model <- function(
    y_true,
    y_pred,
    model_name
) {
  
  mse <- mean(
    (y_true - y_pred)^2
  )
  
  total_ss <- sum(
    (y_true - mean(y_true))^2
  )
  
  data.frame(
    
    Model = model_name,
    
    MSE = mse,
    
    RMSE = sqrt(mse),
    
    MAE = mean(
      abs(y_true - y_pred)
    ),
    
    R2 = if (total_ss > 0) {
      
      1 - sum(
        (y_true - y_pred)^2
      ) / total_ss
      
    } else {
      
      NA_real_
    },
    
    Correlation = if (
      sd(y_true) > 0 &&
      sd(y_pred) > 0
    ) {
      
      cor(y_true, y_pred)
      
    } else {
      
      NA_real_
    }
  )
}

performance_results <- rbind(
  
  evaluate_model(
    y_test,
    y_pred,
    "LASSO"
  ),
  
  evaluate_model(
    y_test,
    y_pred_enet,
    "Elastic Net"
  ),
  
  evaluate_model(
    y_test,
    y_pred_ridge,
    "Ridge"
  ),
  
  evaluate_model(
    y_test,
    y_baseline,
    "Mean baseline"
  )
)

print(performance_results)


# ============================================================
# 17. VARIABLE SELECTION AND SPARSITY
# ============================================================

# True regression coefficients are unknown
# for the real dataset.

evaluate_sparsity <- function(
    beta,
    model_name
) {
  
  data.frame(
    
    Model = model_name,
    
    Predictors = length(beta),
    
    Nonzero = sum(beta != 0),
    
    Zero = sum(beta == 0),
    
    Sparsity = mean(beta == 0) * 100
  )
}

selection_results <- rbind(
  
  evaluate_sparsity(
    beta_hat,
    "LASSO"
  ),
  
  evaluate_sparsity(
    beta_enet,
    "Elastic Net"
  ),
  
  evaluate_sparsity(
    beta_ridge,
    "Ridge"
  )
)

print(selection_results)

# Identify constant predictors

predictor_sd <- apply(X_train, 2, sd)

constant_features <- which(predictor_sd == 0)

nonconstant_features <- which(predictor_sd > 0)

p_effective <- length(nonconstant_features)

# Effective sparsity

selection_results$Effective_Predictors <- p_effective

selection_results$Effective_Sparsity <- c(
  mean(beta_hat[nonconstant_features] == 0) * 100,
  mean(beta_enet[nonconstant_features] == 0) * 100,
  mean(beta_ridge[nonconstant_features] == 0) * 100
)

print(selection_results)

# Selected LASSO variables

selected_lasso <- which(
  beta_hat != 0
)

# Selected Elastic Net variables

selected_enet <- which(
  beta_enet != 0
)

# Selected coefficients

lasso_coefficients <- data.frame(
  
  Feature = selected_lasso,
  
  Coefficient = beta_hat[selected_lasso]
)

enet_coefficients <- data.frame(
  
  Feature = selected_enet,
  
  Coefficient = beta_enet[selected_enet]
)

print(lasso_coefficients)

print(enet_coefficients)

# ============================================================
# 17.1 COMPARISON OF LAMBDA.MIN AND LAMBDA.1SE
# Reference: Laboratory 2
# ============================================================

lambda_comparison <- do.call(
  rbind,
  lapply(names(models), function(name) {
    
    obj <- models[[name]]
    
    # Coefficients using lambda.min
    beta_min <- as.numeric(
      coef(obj$model, s = obj$lambda)
    )[-1]
    
    # Coefficients using lambda.1se
    beta_1se <- as.numeric(
      coef(obj$model, s = obj$lambda.1se)
    )[-1]
    
    # Corresponding cross-validation results
    cv <- cv.results[[which(alpha_grid == obj$alpha)]]
    
    # Compare the two selection rules
    data.frame(
      Model = name,
      Alpha = obj$alpha,
      Rule = c("Lambda min", "Lambda 1se"),
      
      Lambda = c(obj$lambda, obj$lambda.1se),
      
      CV_MSE = cv$cvm[
        match(
          c(obj$lambda, obj$lambda.1se),
          cv$lambda
        )
      ],
      
      Nonzero = c(
        sum(beta_min != 0),
        sum(beta_1se != 0)
      ),
      
      Effective_Sparsity = c(
        mean(beta_min[nonconstant_features] == 0) * 100,
        mean(beta_1se[nonconstant_features] == 0) * 100
      )
    )
  })
)

print(lambda_comparison)

# ============================================================
# 18. INDIVIDUAL CROSS-VALIDATION CURVES
# ============================================================

old_par <- par(mfrow = c(2, 3))

for (a in seq_along(alpha_grid)) {
  
  cv <- cv.results[[a]]
  
  plot(
    -log(cv$lambda),
    cv$cvm,
    type = "b",
    pch = 19,
    cex = 0.5,
    col = "red",
    ylim = range(
      cv$cvm - cv$cvse,
      cv$cvm + cv$cvse
    ),
    xlab = "-log(lambda)",
    ylab = "CV MSE",
    main = paste("Alpha =", cv$alpha)
  )
  
  # Standard error curves
  
  lines(
    -log(cv$lambda),
    cv$cvm + cv$cvse,
    col = "grey",
    lty = 3
  )
  
  lines(
    -log(cv$lambda),
    cv$cvm - cv$cvse,
    col = "grey",
    lty = 3
  )
  
  # Lambda min
  
  abline(
    v = -log(cv$lambda.min),
    col = "blue",
    lty = 2
  )
  
  # Lambda one standard error
  
  abline(
    v = -log(cv$lambda.1se),
    col = "darkgreen",
    lty = 2
  )
}

par(old_par)


# ============================================================
# 19. COMPARISON OF CROSS-VALIDATION CURVES
# Reference: Laboratory 6
# ============================================================

colors <- c(
  "blue",
  "green4",
  "grey40",
  "orange",
  "red"
)

x.range <- range(
  
  unlist(
    
    lapply(
      cv.results,
      function(x) log(x$lambda)
    )
  )
)

y.range <- range(
  
  unlist(
    
    lapply(
      cv.results,
      function(x) x$cvm
    )
  )
)

plot(
  NA_real_,
  NA_real_,
  xlim = x.range,
  ylim = y.range,
  xlab = "log(lambda)",
  ylab = "Cross-validation MSE",
  main = "Comparison of alpha values"
)

for (a in seq_along(alpha_grid)) {
  
  cv <- cv.results[[a]]
  
  lines(
    log(cv$lambda),
    cv$cvm,
    col = colors[a],
    lwd = 2
  )
  
  abline(
    v = log(cv$lambda.min),
    col = colors[a],
    lty = 2
  )
}

legend(
  "topright",
  legend = paste("Alpha =", alpha_grid),
  col = colors,
  lwd = 2,
  bty = "n"
)


# ============================================================
# 20. COEFFICIENT PATHS
# ============================================================

plot(
  lasso.best,
  xvar = "lambda",
  main = "LASSO coefficient path"
)

plot(
  fit.enet.final,
  xvar = "lambda",
  main = "Elastic Net coefficient path"
)

plot(
  fit.ridge,
  xvar = "lambda",
  main = "Ridge coefficient path"
)

# Coefficient paths vs explained deviance
# Reference: Laboratory 2

plot(
  lasso.best,
  xvar = "dev",
  main = "LASSO - Explained Deviance"
)

plot(
  fit.enet.final,
  xvar = "dev",
  main = "Elastic Net - Explained Deviance"
)

plot(
  fit.ridge,
  xvar = "dev",
  main = "Ridge - Explained Deviance"
)

# ============================================================
# 21. REAL ONI: OBSERVED VS PREDICTED
# ============================================================

plot(
  target_dates[test_index],
  y_test,
  type = "l",
  col = "black",
  lwd = 2,
  ylim = range(
    y_test,
    y_pred,
    y_pred_enet,
    y_pred_ridge,
    y_baseline
  ),
  xlab = "Target month",
  ylab = "ONI",
  main = "Real ONI: Observed vs Predicted"
)

# LASSO predictions

lines(
  target_dates[test_index],
  y_pred,
  col = "red",
  lwd = 2
)

# Elastic Net predictions

lines(
  target_dates[test_index],
  y_pred_enet,
  col = "blue",
  lwd = 2
)

# Ridge predictions

lines(
  target_dates[test_index],
  y_pred_ridge,
  col = "darkgreen",
  lwd = 2
)

# Baseline predictions

lines(
  target_dates[test_index],
  y_baseline,
  col = "grey50",
  lty = 2
)

legend(
  "topright",
  
  legend = c(
    "Observed",
    "LASSO",
    "Elastic Net",
    "Ridge",
    "Mean baseline"
  ),
  
  col = c(
    "black",
    "red",
    "blue",
    "darkgreen",
    "grey50"
  ),
  
  lty = c(1, 1, 1, 1, 2),
  
  lwd = 2,
  
  bty = "n"
)


# ============================================================
# 22. SCATTER PLOTS: OBSERVED VS PREDICTED
# ============================================================

old_par <- par(mfrow = c(1, 3))

common_range <- range(
  y_test,
  y_pred,
  y_pred_enet,
  y_pred_ridge
)

for (name in names(models)) {
  
  plot(
    
    y_test,
    
    models[[name]]$predictions,
    
    pch = 19,
    
    col = "steelblue",
    
    xlim = common_range,
    
    ylim = common_range,
    
    xlab = "Observed ONI",
    
    ylab = "Predicted ONI",
    
    main = name
  )
  
  abline(
    a = 0,
    b = 1,
    col = "red",
    lwd = 2,
    lty = 2
  )
}

par(old_par)


# ============================================================
# 23. SPATIAL AND TEMPORAL COEFFICIENT MAPS
# ============================================================

plot_coefficient_maps <- function(
    beta,
    model_name,
    max_beta
) {
  
  beta_array <- array(
    
    beta,
    
    dim = c(
      n_variables,
      n_timesteps,
      n_lat,
      n_lon
    )
  )
  
  colors <- colorRampPalette(
    c("blue", "white", "red")
  )(101)
  
  old_par <- par(
    mfrow = c(n_timesteps, 1),
    mar = c(3, 3, 2, 1),
    oma = c(0, 0, 0, 0),
    cex = 0.8
  )
  
  on.exit(par(old_par))
  
  for (j in seq_len(n_timesteps)) {
    
    image(
      
      x = seq_len(n_lon),
      
      y = seq_len(n_lat),
      
      z = t(beta_array[1, j, , ]),
      
      col = colors,
      
      zlim = c(-max_beta, max_beta),
      
      xlab = "Longitude index",
      
      ylab = "Latitude index",
      
      main = paste(
        model_name,
        "- t minus",
        j - 1L
      )
    )
  }
}

# Common coefficient scale

max_beta <- max(
  
  abs(
    c(
      beta_hat,
      beta_enet,
      beta_ridge
    )
  )
)

if (max_beta == 0) {
  
  max_beta <- 1
}

# LASSO maps

plot_coefficient_maps(
  beta_hat,
  "LASSO",
  max_beta
)

# Elastic Net maps

plot_coefficient_maps(
  beta_enet,
  "Elastic Net",
  max_beta
)

# Ridge maps

plot_coefficient_maps(
  beta_ridge,
  "Ridge",
  max_beta
)


# ============================================================
# 24. SAVE TRAINED MODELS AND RESULTS
# ============================================================

output_dir <- file.path(
  root,
  "real_model_results"
)

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

input_shape <- c(
  n_variables,
  n_timesteps,
  n_lat,
  n_lon
)

# Save the three trained models

for (name in names(models)) {
  
  model <- models[[name]]
  
  model$predictions <- NULL
  
  model$input_shape <- input_shape
  
  model$lag <- lag
  
  model$oni_availability_delay <-
    oni_availability_delay
  
  model$feature_names <- colnames(X)
  
  model$training_end_origin <-
    month_dates[
      time_index[tail(train_index, 1)]
    ]
  
  filename <- paste0(
    
    gsub(
      " ",
      "_",
      tolower(name)
    ),
    
    "_real_model.rds"
  )
  
  saveRDS(
    model,
    file.path(output_dir, filename)
  )
}

# Save cross-validation results

write.csv(
  cv_results_table,
  file.path(output_dir, "cv_results.csv"),
  row.names = FALSE
)

# Save predictive performance

write.csv(
  performance_results,
  file.path(output_dir, "performance_results.csv"),
  row.names = FALSE
)

# Save variable selection results

write.csv(
  selection_results,
  file.path(output_dir, "selection_results.csv"),
  row.names = FALSE
)

# Save lambda comparison results

write.csv(
  lambda_comparison,
  file.path(output_dir, "lambda_comparison.csv"),
  row.names = FALSE
)

# Save predictions

predictions_results <- data.frame(
  
  Target_Date = target_dates[test_index],
  
  Observed = y_test,
  
  LASSO = y_pred,
  
  Elastic_Net = y_pred_enet,
  
  Ridge = y_pred_ridge,
  
  Mean_Baseline = y_baseline
)

write.csv(
  predictions_results,
  file.path(output_dir, "test_predictions.csv"),
  row.names = FALSE
)

# Save selected coefficients

write.csv(
  lasso_coefficients,
  file.path(output_dir, "lasso_coefficients.csv"),
  row.names = FALSE
)

write.csv(
  enet_coefficients,
  file.path(output_dir, "enet_coefficients.csv"),
  row.names = FALSE
)

# Final results

print(cv_results_table)

print(best_overall_model)

print(performance_results)

print(selection_results)

cat("Real data analysis completed.\n")
