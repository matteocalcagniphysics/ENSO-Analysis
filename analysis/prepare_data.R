# ============================================================
# PREPARE REAL DATASET (ERA5 SST + ONI) FOR LASSO REGRESSION
# ============================================================

library(reticulate)

np <- import("numpy")

data_path <- ".datasets/reanalysis-era5.npz"
oni_path <- ".downloads/oni.csv"
output_path <- ".datasets/lasso_dataset.rds"

stopifnot(file.exists(data_path))
stopifnot(file.exists(oni_path))

data <- np$load(data_path)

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
      X[(window - j + 1):(T - j + 1), , , drop = FALSE]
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

oni <- read.csv(oni_path)

head(oni)
tail(oni)

# Assumes SST and ONI start in the same month
# and contain consecutive monthly observations

N <- min(n_months, length(oni$oni))

# ============================================================
# 5. TEMPORAL ALIGNMENT
# ============================================================

# Forecast origin: t

time_index <- k:(N - lag)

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

cat("p/n ratio:", p / n, "\n")

# Missing values

cat("Missing values in X:", sum(is.na(X)), "\n")

cat("Missing values in y:", sum(is.na(y)), "\n")

# Check dimensions and values

stopifnot(n == length(y))
stopifnot(all(is.finite(X)))
stopifnot(all(is.finite(y)))

# ============================================================
# 9. SAVE PREPARED DATASET
# ============================================================

lasso_dataset <- list(
  X = X,
  y = y,
  time_index = time_index,
  target_time = target_time,
  year = dataset$year,
  month = dataset$month,
  lag = lag,
  k = k,
  n_variables = n_variables,
  n_timesteps = n_timesteps,
  n_lat = n_lat,
  n_lon = n_lon
)

dir.create(dirname(output_path), showWarnings = FALSE, recursive = TRUE)
saveRDS(lasso_dataset, file = output_path)

cat("Saved prepared dataset to:", output_path, "\n")
