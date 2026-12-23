library(ggplot2)
library(sf)

# ============================================================
# 0. FILE PATHS 
# ============================================================

# Input 
results_path <- ".results/fusedlasso_results.rds"
beta_path <- ".results/fusedlasso_beta_4d.rds"  

# Checks
stopifnot(file.exists(results_path))
stopifnot(file.exists(beta_path))

# Output
out_dir <- ".results/plots"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# 1. LOAD FILES 
# ============================================================

res <- readRDS(results_path)
beta_4d <- readRDS(beta_path)

# ============================================================
# 2. CV ERROR CURVE
# ============================================================

df_cv <- data.frame(
    neg_log_lam = -log(res$lambda_grid), 
    cvm = res$cvm
)

p_cv <- ggplot(data = df_cv, aes(x = neg_log_lam, y = cvm)) +
    geom_line(color = "#d73027", linewidth = 0.8) +
    geom_point(color = "#d73027", size = 1.8) +
    geom_vline(
        xintercept = -log(res$lambda_min),
        linetype = "dashed",
        color = "#2166ac",
        linewidth = 0.8
    ) +
    labs(
        title = "Time-Series Cross-Validation (GENLASSO)",
        subtitle = sprintf("lambda.min = %.4f  |  Min CV MSE = %.4f", res$lambda_min, min(res$cvm)),
        x = expression(-log(lambda)),
        y = "Mean Squared Error"
    ) +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face = "bold"))

ggsave(
    filename = file.path(out_dir, "fusedlasso_CV_error_curve.png"),
    plot = p_cv,
    width = 8,
    height = 5,
    dpi = 150,
    bg = "white"
)

# ============================================================
# 3. ACTUAL VS PREDICTED TIME SERIES
# ============================================================

df_ts <- data.frame(
    target_time = rep(res$target_time, 3),
    value = c(res$y_test, res$y_pred, res$y_baseline),
    series = factor(
        rep(c("Actual", "Predicted", "Mean baseline"), each = length(res$target_time)),
        levels = c("Actual", "Predicted", "Mean baseline")
    )
)

p_ts <- ggplot(df_ts, aes(x = target_time, y = value, color = series, linetype = series)) +
    geom_hline(yintercept = 0, color = "grey80", linewidth = 0.4) +
    geom_line(linewidth = 0.8) +
    scale_color_manual(values = c(
        "Actual" = "black",
        "Predicted" = "#d73027",
        "Mean baseline" = "grey50"
    )) +
    scale_linetype_manual(values = c(
        "Actual" = "solid",
        "Predicted" = "solid",
        "Mean baseline" = "dashed"
    )) +
    labs(
        title = "Actual vs Predicted ONI Index (GENLASSO)",
        subtitle = sprintf(
            "RMSE = %.3f  |  MAE = %.3f  |  r = %.3f  |  R² = %.3f",
            res$results$RMSE[1], res$results$MAE[1], res$correlation, res$r2
        ),
        x = "Target month index",
        y = "ONI index (°C)",
        color = NULL,
        linetype = NULL
    ) +
    theme_minimal(base_size = 12) +
    theme(
        plot.title = element_text(face = "bold"),
        legend.position = "top"
    )

ggsave(
    filename = file.path(out_dir, "fusedlasso_actual_vs_pred.png"),
    plot = p_ts,
    width = 10,
    height = 5,
    dpi = 150,
    bg = "white"
)

# ============================================================
# 4. ACTUAL VS PREDICTED SCATTER PLOT
# ============================================================

df_scatter <- data.frame(
    actual = res$y_test,
    predicted = res$y_pred
)

axis_lim <- range(c(df_scatter$actual, df_scatter$predicted), na.rm = TRUE)

p_scatter <- ggplot(df_scatter, aes(x = actual, y = predicted)) +
    geom_hline(yintercept = 0, color = "grey85", linewidth = 0.4) +
    geom_vline(xintercept = 0, color = "grey85", linewidth = 0.4) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#d73027", linewidth = 0.8) +
    geom_point(color = "#2166ac", alpha = 0.75, size = 2.2) +
    coord_equal(xlim = axis_lim, ylim = axis_lim) +
    labs(
        title = "Actual vs Predicted ONI Scatter (GENLASSO)",
        subtitle = sprintf(
            "r = %.3f  |  R² = %.3f  |  RMSE = %.3f",
            res$correlation, res$r2, res$results$RMSE[1]
        ),
        x = "Actual ONI (°C)",
        y = "Predicted ONI (°C)"
    ) +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face = "bold"))

ggsave(
    filename = file.path(out_dir, "fusedlasso_scatter.png"),
    plot = p_scatter,
    width = 6.5,
    height = 6.5,
    dpi = 150,
    bg = "white"
)

# ============================================================
# 5. SPATIAL COEFFICIENT MAP
# ============================================================

stopifnot(length(dim(beta_4d)) == 4)

# Reuse plot_coefficients() from analysis/coef_map.R without writing beta_map.pdf to root
coef_lines <- readLines("analysis/coef_map.R")
plot_call_idx <- grep("^# -+ Plot -+", coef_lines)
stopifnot(length(plot_call_idx) >= 1)

coef_env <- new.env(parent = globalenv())
eval(parse(text = coef_lines[seq_len(plot_call_idx[1] - 1L)]), envir = coef_env)

p_map <- coef_env$plot_coefficients(beta_4d, variable_idx = 1)

map_path <- file.path(out_dir, "fusedlasso_beta_map.pdf")
ggsave(
    filename = map_path,
    plot = p_map,
    width = 10,
    height = 3.5 * dim(beta_4d)[2]
)

cat("Metrics summary:\n")
print(res$results)
cat("Pearson correlation:", res$correlation, "\n")
cat("Test R-squared:", res$r2, "\n")
cat("Unique coefficient values (rounded 5dp):", length(unique(round(as.numeric(beta_4d), 5))), "\n")
cat("Saved plots to:", out_dir, "\n")