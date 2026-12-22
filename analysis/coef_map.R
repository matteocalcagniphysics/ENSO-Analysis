library(ggplot2)
library(sf)
library(rnaturalearth)

sf::sf_use_s2(FALSE)

# ---------------- Define grid parameters in terms of resolution ----------------
resolution <- 5
lon <- (seq(0, 360 - resolution, by = resolution) + 180) %% 360
lat <- seq(60 - resolution / 2, -60 + resolution / 2, by = -resolution)

# -------------------------------- Define map ----------------------------------
land <- ne_countries(scale = 110, returnclass = "sf") |> st_make_valid()
coast <- ne_coastline(scale = 110, returnclass = "sf")

# Apply shifts to fit the centering around the pacific ocean
land_shifted <- st_sfc(st_geometry(land) + c(360, 0),crs = st_crs(land))
land_p <- rbind(land,st_set_geometry(land, land_shifted))

coast_shifted <- st_sfc(st_geometry(coast) + c(360, 0),crs = st_crs(coast))
coast_p <- rbind(coast,st_set_geometry(coast, coast_shifted))


build_lag_df <- function(beta, lag_label) {
  stopifnot(nrow(beta) == length(lat), ncol(beta) == length(lon))

  grid_df <- expand.grid(lat_idx = seq_along(lat), lon_idx = seq_along(lon))
  grid_df$lat  <- lat[grid_df$lat_idx]
  grid_df$lon  <- lon[grid_df$lon_idx]
  grid_df$beta <- beta[cbind(grid_df$lat_idx, grid_df$lon_idx)]

  # Keep only non-zero, non-NA coefficients so zeroed-out cells stay transparent
  grid_df <- subset(grid_df, !is.na(beta) & beta != 0)
  if (nrow(grid_df) == 0) return(NULL)

  grid_df$xmin <- grid_df$lon - resolution / 2
  grid_df$xmax <- grid_df$lon + resolution / 2
  grid_df$ymin <- grid_df$lat - resolution / 2
  grid_df$ymax <- grid_df$lat + resolution / 2

  # Split any cell that straddles the 0° / 360° seam
  low_idx <- which(grid_df$xmin < 0)
  if (length(low_idx) > 0) {
    part1 <- grid_df[low_idx, ]
    part1$xmin <- part1$xmin + 360
    part1$xmax <- 360
    part2 <- grid_df[low_idx, ]
    part2$xmin <- 0
    grid_df <- rbind(grid_df[-low_idx, ], part1, part2)
  }

  high_idx <- which(grid_df$xmax > 360)
  if (length(high_idx) > 0) {
    part1 <- grid_df[high_idx, ]
    part1$xmax <- 360
    part2 <- grid_df[high_idx, ]
    part2$xmin <- 0
    part2$xmax <- part2$xmax - 360
    grid_df <- rbind(grid_df[-high_idx, ], part1, part2)
  }

  grid_df$lag <- lag_label
  grid_df
}

plot_coefficients <- function(beta_4d, variable_idx = 1) {
  stopifnot(length(dim(beta_4d)) == 4)
  n_lags <- dim(beta_4d)[2]
  lag_levels <- ifelse(seq_len(n_lags) == 1, "t", paste0("t - ", seq_len(n_lags) - 1))

  df_list <- lapply(seq_len(n_lags), function(l) {
    build_lag_df(beta_4d[variable_idx, l, , ], lag_levels[l])
  })
  grid_df <- do.call(rbind, df_list)

  if (is.null(grid_df) || nrow(grid_df) == 0) {
    grid_df <- data.frame(
      xmin = numeric(0), xmax = numeric(0),
      ymin = numeric(0), ymax = numeric(0),
      beta = numeric(0),
      lag = factor(character(0), levels = lag_levels)
    )
  } else {
    grid_df$lag <- factor(grid_df$lag, levels = lag_levels)
  }

  # Single shared color scale across all lags
  vmax <- max(abs(grid_df$beta), na.rm = TRUE)
  if (!is.finite(vmax) || vmax == 0) vmax <- 1

  # -------------------------------- Plot all elements ----------------------------------
  ggplot() +
    geom_sf(data = land_p, fill = "#e6e6e6", color = NA) +
    geom_rect(
      data = grid_df,
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = beta)
    ) +
    geom_sf(data = coast_p, color = "#333333", linewidth = 0.35) +
    scale_fill_gradient2(
      low = "#2166ac", mid = "white", high = "#b2182b",
      midpoint = 0, limits = c(-vmax, vmax), name = expression(hat(beta))
    ) +
    scale_x_continuous(breaks = seq(0, 360, by = 60)) +
    coord_sf(xlim = c(0, 360), ylim = c(-60, 60), expand = FALSE, crs = st_crs(4326)) +
    facet_wrap(~ lag, ncol = 1, drop = FALSE) +
    theme_minimal() +
    labs(x = "Longitude", y = "Latitude")
}

# ---------------------------- Plot -----------------------------
variable_idx <- 1
stopifnot(length(dim(beta_4d)) == 4)
filled_map <- plot_coefficients(beta_4d, variable_idx = variable_idx)
# plot(filled_map)
ggsave("beta_map.pdf", filled_map, width = 10, height = 3.5 * dim(beta_4d)[2])
