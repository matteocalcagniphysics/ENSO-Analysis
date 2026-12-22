library(Matrix)

n <- 920
K <- 3
nlat <- 24
nlon <- 72
p <- K * nlat * nlon

train_idx <- floor(0.75 * n)
val_idx <- floor(0.9 * n)

# Original predictors 
X <- array(
    data = rnorm(n * p), 
    dim = c(n, K, nlat, nlon)
)

# Original targets
y <- rnorm(n)

# I flatten the samples tensors: n x 3 x 24 x 72 -> n x 5184
X_mat <- matrix(data = X, nrow = n)

# Build sparse 8-neighbor spatial difference matrix D (one row per undirected edge)
build_spatial_D_8 <- function(K = 3, nlat = 24, nlon = 72, wrap_lon = TRUE) {
    p <- K * nlat * nlon
    grid <- expand.grid(k = seq_len(K), i = seq_len(nlat), j = seq_len(nlon))
    idx_3d <- function(k, i, j) k + K * ((i - 1L) + nlat * (j - 1L))

    # 4 forward offsets cover all 8 neighbors around every pixel exactly once
    offsets <- list(
        c( 1L, 0L),  # South
        c( 0L, 1L),  # East
        c( 1L, 1L),  # South-East
        c(-1L, 1L)   # North-East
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

D <- build_spatial_D_8(K = K, nlat = nlat, nlon = nlon, wrap_lon = TRUE)

# Train, Val, Test split
X_train <- X_mat[1:train_idx, ]
X_val   <- X_mat[(train_idx + 1):val_idx, ]
X_test  <- X_mat[(val_idx + 1):n, ]

y_train <- y[1:train_idx]
y_val   <- y[(train_idx + 1):val_idx]
y_test  <- y[(val_idx + 1):n]

# Standardization
x_mean <- colMeans(X_train)
x_sd   <- apply(X_train, 2, sd)

X_train <- scale(X_train, center = x_mean, scale = x_sd)
X_val   <- scale(X_val,   center = x_mean, scale = x_sd)
X_test  <- scale(X_test,  center = x_mean, scale = x_sd)

y_mean  <- mean(y_train)
y_train <- y_train - y_mean
y_val   <- y_val   - y_mean
y_test  <- y_test  - y_mean