library(dplyr)
library(ggplot2)
library(reticulate)

# Point reticulate to the project's virtual environment (if not already active)
use_python("venv/bin/python", required = TRUE)

np <- import("numpy")
data <- np$load(".datasets/reanalysis-era5.npz")

# Retrive data
years <- py_to_r(data$f[["year"]]) # length = 922 (months available)
months <- py_to_r(data$f[["month"]]) # length = 922 
sst <- py_to_r(data$f[["sst"]]) # shape = (922, 72, 24) = (month, lon, lat)

# Remove year 2026
select_idx <- which(years != 2026)

years <- years[select_idx]
months <- months[select_idx]
sst <- sst[select_idx,,]

# Put zero values to NA to avoid wrong estimates issues
sst[sst == 0] <- NA

# -----------------------------------------------------------------------------------
# SPATIAL CORRELATION LENGTH
# -----------------------------------------------------------------------------------

# Remove seasonal cicle effect
clim <- array(NA_real_, dim = c(12, dim(sst)[2], dim(sst)[3]))
for (m in 1:12) {
  clim[m, , ] <- colMeans(sst[months == m, , , drop = FALSE], dims = 1, na.rm = TRUE)
}

sst_no_clim <- sst
for (m in 1:12) {
  idx <- which(months == m)
  sst_no_clim[idx, , ] <- sweep(sst[idx, , , drop = FALSE], c(2, 3), clim[m, , ], "-")
}

# columns are filled by longitude, so the first 24 columns refers to the first column of the 
# sst map, namely having the same longiture j = 1. 
sst_as_dataset <- matrix(data = sst_no_clim, nrow = dim(sst)[1]) # (922, 1728)

cor_cov <- cor(sst_as_dataset, use = "pairwise.complete.obs")

# Correlation is symmetric (excludes diagonal and duplicates)
pairs <- which(lower.tri(cor_cov), arr.ind = TRUE)
a <- pairs[, 1]
b <- pairs[, 2]

# 2D pixel coordinates (i = 1..24, j = 1..72) for each of the 1728 columns
i <- ((1:1728 - 1) %% 24) + 1
j <- ((1:1728 - 1) %/% 24) + 1

di <- abs(i[a] - i[b])
dj <- pmin(abs(j[a] - j[b]), 72 - abs(j[a] - j[b])) # to connect right and left extremes of the globe

# Chebyshev (square) pixel distance
df_len <- data.frame(
  pixel_radius = pmax(di, dj),
  cor          = cor_cov[pairs]
) %>%
  filter(!is.na(cor)) %>%   # ignores continent cells automatically
  group_by(pixel_radius) %>%
  summarize(mean_cor = mean(cor), sd_cor = sd(cor))

# Plot correlation vs. square pixel radius
p <- ggplot(df_len, aes(x = pixel_radius, y = mean_cor)) +
  geom_col(fill = "#2c7fb8") +
  geom_hline(yintercept = 0, linetype = "dashed") +
  theme_minimal() +
  labs(
    x = "Square Radius r (in 5° pixels; square size = 2r + 1)",
    y = "Mean Correlation",
    title = "Spatial Correlation Length in 5° × 5° Pixels"
  )

out_dir <- "pre_analysis/plots"
ggsave(
  filename = file.path(out_dir, "correlation_length.png"),
  plot = p,
  width = 10,
  height = 6,
  dpi = 150,
  bg = "white"   
)