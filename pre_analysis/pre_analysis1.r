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
# GLOBAL MONTHLY MEANS
# -----------------------------------------------------------------------------------

global_means <- rowMeans(x = sst, na.rm = TRUE, dims = 1) # shape = (912, 1)

sst_year_month_avg <- data.frame(
    year = years,
    month = months, 
    sst = global_means
)

# X11(width = 10, height = 6)

p <- ggplot(sst_year_month_avg, aes(x = month, y = sst, color = year)) +
  geom_point(size = 3) +
  scale_x_continuous(breaks = 1:12, labels = month.abb) +
  scale_color_viridis_c(option = "inferno") +
  theme_minimal() +
  labs(x = "Month", y = "Mean SST (K)", color = "Year",
       title = "Monthly Global Mean SST by Year")

#print(p)

# Keep Rscript alive until you press Enter in the terminal
#cat("Press [Enter] to close the plot...\n")
#readLines(con = "stdin", n = 1)

# Create folder (does nothing if it already exists)
out_dir <- "pre_analysis/plots"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Save the ggplot object p
ggsave(
  filename = file.path(out_dir, "sst_year_month_avg.png"),
  plot = p,
  width = 10,
  height = 6,
  dpi = 150,
  bg = "white"   # prevents transparent background with theme_minimal()
)

# -----------------------------------------------------------------------------------
# GLOBAL MONTHLY STANDARD DEVIATION
# -----------------------------------------------------------------------------------

global_sd <- apply(X = sst, MARGIN = 1, FUN = sd, na.rm = TRUE)

sst_year_month_sd <- data.frame(
    year = years, 
    month = months, 
    sst = global_sd    
)

p <- ggplot(sst_year_month_sd, aes(x = month, y = sst, color = year)) +
  geom_point(size = 3) +
  scale_x_continuous(breaks = 1:12, labels = month.abb) +
  scale_color_viridis_c(option = "inferno") +
  theme_minimal() +
  labs(x = "Month", y = "sd SST (K)", color = "Year",
       title = "Monthly Global sd SST by Year")

# Save the ggplot object p
ggsave(
  filename = file.path(out_dir, "sst_year_month_sd.png"),
  plot = p,
  width = 10,
  height = 6,
  dpi = 150,
  bg = "white"   
)



# -----------------------------------------------------------------------------------
# GLOBAL AVERAGE TREND
# -----------------------------------------------------------------------------------

yearly_means <- sst_year_month_avg %>%
    group_by(year) %>%
    summarize(mean_sst = mean(sst, na.rm = TRUE))

p <- ggplot(yearly_means, aes(x = year, y = mean_sst)) +
  geom_point(size = 2) +
  theme_minimal() +
  labs(x = "Year", y = "Annual Mean SST (K)",
       title = "Annual Global Mean SST (1950–2025)")

ggsave(
  filename = file.path(out_dir, "sst_yearly_avg.png"),
  plot = p,
  width = 10,
  height = 6,
  dpi = 150,
  bg = "white"   
)