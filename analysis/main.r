library(reticulate)

np <- import("numpy")
data <- np$load(".datasets/reanalysis-era5.npz")

# hyper-parameters
lag <- 6
k <- 3 # history size to consider for each data point

# predictors
year <- py_to_r(data$f[["year"]])
month <- py_to_r(data$f[["month"]])
sst <- py_to_r(data$f[["sst"]])
# TODO: compute anomalies instead of using direct values

make_windows <- function(X, window = 3) {
  T <- dim(X)[1]
  n <- T - window + 1                     # number of output time steps
  d <- dim(X)[-1]                         # grid dims
  out <- array(NA_real_, dim = c(n, window, d))
  for (k in seq_len(window)) {
    out[, k, , ] <- X[(window - k + 1):(T - k + 1), , , drop = FALSE]
  }
  out
}

window_sst = make_windows(sst)

# target
oni <- read.csv(".downloads/oni.csv") # ONI month refers to the center of the computation e.g. 1 <-> DJF 


# Dataset Construction
N <- length(oni$oni) # The number of datapoints will be N-k-lag

dataset <- data.frame(id = 1:913)
dataset$year <- I(year[k:(N-lag)])
dataset$month <- I(month[k:(N-lag)])
dataset$sst <- I(window_sst[k:(N-lag)])
dataset$oni <- I(oni$oni[(k+lag):N])
