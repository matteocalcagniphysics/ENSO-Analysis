library(Matrix)
library(genlasso)

# ============================================================
# 0. SET PATHS
# ============================================================

dataset_path <- ".datasets/lasso_dataset.rds"
final_coef_path <- ".results/fusedlasso_beta_4d.rds"
final_results_path <- ".results/fusedlasso_results.rds"

# ============================================================
# 1. LOAD PREPARED DATASET
# ============================================================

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

n_lat_orig <- n_lat
n_lon_orig <- n_lon

# ============================================================
# 2. SPATIAL COARSE-GRAINING
# ============================================================

# Spatially coarse-grain (5° x 5° -> (5*f)° x (5*f)°) while preserving all K lags
coarse_factor <- 2L  # 2 -> 10°x10° (12x36), 3 -> 15°x15° (8x24), 1 -> 5°x5° (24x72)

coarse_grain_X <- function(X_mat, n_timesteps, n_lat, n_lon, factor) {
  stopifnot(factor >= 1L, n_lat %% factor == 0L, n_lon %% factor == 0L)
  n_obs <- nrow(X_mat)
  X_4d <- array(X_mat, dim = c(n_obs, n_timesteps, n_lat, n_lon))
  ocean_mask_fine <- apply(X_4d != 0, c(3, 4), any)

  if (factor == 1L) {
    return(list(
      X = X_mat,
      n_lat = n_lat,
      n_lon = n_lon,
      ocean_mask_fine = ocean_mask_fine
    ))
  }

  # Mask land zeros as NA so coastal blocks average only ocean cells
  X_4d[X_4d == 0] <- NA_real_

  n_lat_c <- n_lat %/% factor
  n_lon_c <- n_lon %/% factor
  X_coarse <- array(0, dim = c(n_obs, n_timesteps, n_lat_c, n_lon_c))

  for (r in seq_len(n_lat_c)) {
    r_idx <- ((r - 1L) * factor + 1L):(r * factor)
    for (c in seq_len(n_lon_c)) {
      c_idx <- ((c - 1L) * factor + 1L):(c * factor)
      blk <- X_4d[, , r_idx, c_idx, drop = FALSE]
      avg <- rowMeans(blk, dims = 2, na.rm = TRUE)
      avg[!is.finite(avg)] <- 0  # restore all-land blocks to 0
      X_coarse[, , r, c] <- avg
    }
  }

  list(
    X = matrix(X_coarse, nrow = n_obs),
    n_lat = n_lat_c,
    n_lon = n_lon_c,
    ocean_mask_fine = ocean_mask_fine
  )
}

stopifnot(n_variables == 1)

cg <- coarse_grain_X(X, n_timesteps, n_lat, n_lon, coarse_factor)
X <- cg$X
n_lat <- cg$n_lat
n_lon <- cg$n_lon
ocean_mask_fine <- cg$ocean_mask_fine
p <- ncol(X)

cat("Loaded dataset:", dataset_path, "\n")
cat(sprintf("Coarse-grained grid: %dx%d (%d°x%d°, factor=%d)\n",
            n_lat, n_lon, 5L * coarse_factor, 5L * coarse_factor, coarse_factor))
cat("Number of observations:", n, "\n")
cat("Number of predictors:", p, "\n")
cat("p/n ratio:", p / n, "\n")

stopifnot(n == length(y))
stopifnot(all(is.finite(X)))
stopifnot(all(is.finite(y)))

# ============================================================
# 3. TRAINING AND TEST SETS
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
# 4. FUSED LASSO DEFINITION
# ============================================================

# Stadardization of the data for fused lasso
ocean_cols <- which(apply(X_train, 2, sd) > 0)

X_train_o <- X_train[, ocean_cols, drop = FALSE]
X_test_o <- X_test[, ocean_cols, drop = FALSE]

x_mean <- colMeans(X_train_o)
x_sd <- apply(X_train_o, 2, sd)

X_train_s <- scale(X_train_o, center = x_mean, scale = x_sd)
X_test_s <- scale(X_test_o, center = x_mean, scale = x_sd)

y_mean <- mean(y_train)
y_train_s <- y_train - y_mean

# Build sparse 8-neighbor spatial difference matrix D 
# This considers both ocean and land cells
build_spatial_D_8 <- function(K = 3, nlat = 24, nlon = 72, wrap_lon = TRUE) {
    p <- K * nlat * nlon
    grid <- expand.grid(k = seq_len(K), i = seq_len(nlat), j = seq_len(nlon))
    idx_3d <- function(k, i, j) k + K * ((i - 1L) + nlat * (j - 1L))

    # 4 forward offsets cover all 8 neighbors around every pixel exactly once
    offsets <- list(
        c( 1L, 0L),  # South
        c( 0L, 1L)  # East

        # I removed these because the algorithm failed due to memory issues
        #c( 1L, 1L),  # South-East
        #c(-1L, 1L)   # North-East
    )

    u_list <- list()
    v_list <- list()

    for (off in offsets) {
        i2 <- grid$i + off[1]
        j2 <- grid$j + off[2]

        if (wrap_lon) {
            j2 <- ((j2 - 1L) %% nlon) + 1L
        }

        valid <- (i2 >= 1L & i2 <= nlat) & (j2 >= 1L & j2 <= nlon)
        u_list[[length(u_list) + 1L]] <- idx_3d(grid$k[valid], grid$i[valid], grid$j[valid])
        v_list[[length(v_list) + 1L]] <- idx_3d(grid$k[valid], i2[valid], j2[valid])
    }

    u <- unlist(u_list, use.names = FALSE)
    v <- unlist(v_list, use.names = FALSE)
    n_edges <- length(u)

    sparseMatrix(
        i    = c(seq_len(n_edges), seq_len(n_edges)),
        j    = c(u, v),
        x    = c(rep(1, n_edges), rep(-1, n_edges)),
        dims = c(n_edges, p)
    )
}

stopifnot(n_variables == 1)

D <- build_spatial_D_8(K = n_timesteps, nlat = n_lat, nlon = n_lon, wrap_lon = TRUE)

stopifnot(ncol(D) == p)

# Remove non ocean entries from D (no parameters needed there)
D_good_cols <- D[, ocean_cols, drop = FALSE]
D_o <- D_good_cols[rowSums(abs(D_good_cols)) == 2, , drop = FALSE] # Removed lines with uncomplete penalties

# ============================================================
# 5. 3-FOLD CROSS VALIDATION 
# ============================================================

K_cv <- 3 # Number of folds

# Folds indeces
cuts <- floor(
    seq(
        from = 0.5 * n_train, 
        to = n_train, 
        length.out = K_cv + 1
    )
)

fold_fits <- vector(mode = "list", length = K_cv) # genlasso fits
fold_val_idx <- vector(mode = "list", length = K_cv) # validation row indeces 
fold_val_X <- vector(mode = "list", length = K_cv) # standardized validation X
fold_y_mean <- numeric(length = K_cv) # each fold target mean

# CV loop
for (fold in 1:K_cv){
    
    train_cv <- 1:(cuts[fold] - lag) # Otherwise I have data leakage
    val_cv <- (cuts[fold] + 1):cuts[fold + 1] 

    x_mean_cv <- colMeans(X_train_o[train_cv,]) # predictors mean 
    x_sd_cv <- apply(X_train_o[train_cv,], 2, sd) # predictors sd  
    y_mean_cv <- mean(y_train[train_cv]) # targets mean

    X_train_cv <- scale(X_train_o[train_cv,], center = x_mean_cv, scale = x_sd_cv)
    y_train_cv <- y_train[train_cv] - y_mean_cv

    # Normalize by sqrt(n_fold) so the objective is 1/(2n) * ||y - Xb||^2 + lambda * ||Db||_1
    s_cv <- sqrt(length(train_cv))
    fit_cv <- genlasso(
        y = y_train_cv / s_cv,
        X = X_train_cv / s_cv, 
        D = D_o, 
        maxsteps = 3000, 
        eps = 1e-4, 
        verbose = TRUE
    )
    cat(sprintf("Fold %d lambda range: [%.4f, %.4f] (%d steps)\n",
                fold, min(fit_cv$lambda), max(fit_cv$lambda), length(fit_cv$lambda)))

    fold_fits[[fold]] <- fit_cv
    fold_val_idx[[fold]] <- val_cv
    fold_val_X[[fold]] <- scale(X_train_o[val_cv,], center = x_mean_cv, scale = x_sd_cv)
    fold_y_mean[fold] <- y_mean_cv 

}

lam_hi <- min( sapply(fold_fits, function(f) max(f$lambda)) ) # Upper bound lambda
lam_lo <- max( sapply(fold_fits, function(f) min(f$lambda)) ) # Lower bound lambda

stopifnot(lam_hi > lam_lo)

# I already create the sequence of lambda that will be used in the prediction process
lambda_grid <- exp(
    seq(
        from = log(lam_hi), 
        to = log(lam_lo), 
        length.out = 50
    )
)

cv_errors <- matrix(NA_real_, nrow = K_cv, ncol = length(lambda_grid))

for (fold in 1:K_cv){

    # Calculate the new predictions
    pred_cv <- predict(
        object = fold_fits[[fold]], 
        lambda = lambda_grid, 
        Xnew = fold_val_X[[fold]]
    )$fit
    pred_cv <- pred_cv + fold_y_mean[fold] # Add back the fold average

    y_va <- y_train[ fold_val_idx[[fold]] ] # Validation targets

    cv_errors[fold,] <- colMeans((pred_cv - y_va)^2)

}

cvm <- colMeans(cv_errors)

lambda.min <- lambda_grid[which.min(cvm)]

# ============================================================
# 6. GLOBAL FIT 
# ============================================================

# Normalize by sqrt(n_train) to match the CV lambda scale
s_full <- sqrt(n_train)
final_fit <- genlasso(
    y = y_train_s / s_full, 
    X = X_train_s / s_full, 
    D = D_o,
    maxsteps = 4000, 
    eps = 1e-4,
    verbose = TRUE
)
cat(sprintf("Final fit lambda range: [%.4f, %.4f] (%d steps), lambda.min = %.4f\n",
            min(final_fit$lambda), max(final_fit$lambda), length(final_fit$lambda), lambda.min))

stopifnot(
    lambda.min >= min(final_fit$lambda),
    lambda.min <= max(final_fit$lambda)
)

final_pred <- predict(
    object = final_fit, 
    lambda = lambda.min, 
    Xnew = X_test_s
)

final_pred_fit <- as.numeric(final_pred$fit)
final_pred_fit <- final_pred_fit + y_mean

final_mse <- mean((y_test - final_pred_fit)^2)
final_rmse <- sqrt(final_mse)
final_mae <- mean(abs(y_test - final_pred_fit))
correlation <- cor(y_test, final_pred_fit)
r2 <- 1 - sum((y_test - final_pred_fit)^2) / sum((y_test - mean(y_test))^2)

# Baseline model: training mean
y_baseline <- rep(y_mean, length(y_test))
baseline_mse <- mean((y_test - y_baseline)^2)
baseline_rmse <- sqrt(baseline_mse)
baseline_mae <- mean(abs(y_test - y_baseline))

results <- data.frame(
    Model = c("GENLASSO", "Mean baseline"),
    MSE = c(final_mse, baseline_mse),
    RMSE = c(final_rmse, baseline_rmse),
    MAE = c(final_mae, baseline_mae)
)

print(results)
cat("Pearson correlation:", correlation, "\n")
cat("Test R-squared:", r2, "\n")

# Extract the coefficients estimated
beta_ocean <- as.numeric(coef(final_fit, lambda = lambda.min)$beta)

# Define the full beta coefficient vector on the coarse grid
betas <- rep(0, times = p)
betas[ocean_cols] <- beta_ocean
beta_coarse_4d <- array(
    data = betas,
    dim = c(n_variables, n_timesteps, n_lat, n_lon)
)

# Expand back to the original 24x72 grid (0 on land) for analysis/coef_map.R
beta_4d <- array(0, dim = c(n_variables, n_timesteps, n_lat_orig, n_lon_orig))
row_map <- rep(seq_len(n_lat), each = coarse_factor)
col_map <- rep(seq_len(n_lon), each = coarse_factor)
for (t_idx in seq_len(n_timesteps)) {
    fine_slice <- beta_coarse_4d[1, t_idx, row_map, col_map, drop = FALSE][1, 1, , ]
    fine_slice[!ocean_mask_fine] <- 0
    beta_4d[1, t_idx, , ] <- fine_slice
}

# Ensure output directory exists before saving
dir.create(dirname(final_coef_path), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(final_results_path), recursive = TRUE, showWarnings = FALSE)

# Save the final betas
saveRDS(
    object = beta_4d, 
    file = final_coef_path
)

# Save metrics, CV curve, and test predictions 
saveRDS(
    object = list(
        results = results,
        correlation = correlation,
        r2 = r2,
        lambda_grid = lambda_grid,
        cvm = cvm,
        lambda_min = lambda.min,
        target_time = target_time[test_index],
        y_test = y_test,
        y_pred = final_pred_fit,
        y_baseline = y_baseline
    ),
    file = final_results_path
)

cat("Saved beta_4d to:", final_coef_path, "\n")
cat("Saved results to:", final_results_path, "\n")