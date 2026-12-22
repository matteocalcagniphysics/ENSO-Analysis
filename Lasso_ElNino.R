install.packages("glmnet")
library(glmnet)

set.seed(123)

#Definition of the dimensions of the problem and it is shown the context of high dimensionality
n_month <- 922
n_variables <- 1
n_timesteps <- 3
n_lat <- 24
n_lon <- 72
lag <- 6

n <- n_months - lag - n_timesteps
p <- n_variables * n_timesteps * n_lat * n_lon

cat("Number of observations:", n, "\n")
cat("Number of features:", p, "\n")
cat("p/n ratio:", p/n, "\n")

#simulation of temporal-space dataset where for each month we know the SST in different geographical positions.
#generation of syntetic 922 monthly grid of SST, where we construct the observations 
#using 3 months.

SST <- array(
  rnorm(n_months*n_lat*n_lon),
  dim = c(n_months, n_lat, n_lon)
)

time_index <- seq_len(n) + n_timesteps - 1

X_array <- array(
  0,
  dim=c(n, n_variables, n_timesteps, n_lat, n_lon)
)
dim(X_array)
#in this way we respect the structure of X_array = R^913x1x3x24x72

#now convert the input into a design matrix
flatten_inputs <- function(data) {
  stopifnot(length(dim(data)) == 5)
  matrix(data, nrow = dim(data)[1])
}

X <- flatten_inputs(X_array)
dim(X)

#now generate the vector of the real coefficients, assume that only 15 of 5184 
#features are effective rilevant 

beta_true <- rep(0,p)
s <- 15 
active_features <- sample(1:p, s)
beta_true[active_features] <- runif(s, 0.5, 2) *
  sample(c(-1, 1), s, replace = TRUE)
signal <- as.numeric(X %*% beta_true)
sigma<- rnorm(n, mean = 0, sd = sigma)
y <- signal + epsilon

dim(X)
length(y)


