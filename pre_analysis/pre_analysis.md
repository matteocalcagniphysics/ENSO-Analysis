# Pre-Analysis Guide for `reanalysis-era5.npz`

This guide outlines recommended exploratory checks and statistical pre-analyses on `.datasets/reanalysis-era5.npz` (`922 × 24 × 72`, `sst` in Kelvin) and `.downloads/oni.csv` before building forecasting models in `analysis/main.r`.

---

## 1. Sanity & Mask Checks (Run First)

- **Mask out land cells (`sst == 0` → `NA` / `NaN`):**  
  In `data_extraction/format.py`, masked land/coastal cells (`den <= 0.1`) are stored as `0.0`, while ocean temperatures are `~271–308 K`. Including `0.0` in means, variances, histograms, or correlations will heavily distort every statistic. Also check whether the `0.0` mask is constant across all `922` months or changes at high latitudes (e.g., sea ice).
- **Plot a single spatial slice (`sst[1, , ]`):**  
  Render one `24 × 72` map (with `0` masked out) to verify latitude/longitude orientation (equatorial warm band centered, continents masked).
- **Verify time continuity:**  
  Confirm `diff(year * 12 + month)` equals `1` across all `922` time steps (`1950-01` through `2026-10`).

---

## 2. Adapting Means, Variance, and Histograms

### Mean Values & Variance
- **Per-grid-cell spatial maps (`24 × 72`) rather than a single global scalar:**
  - **Temporal mean map:** Checks the equator-to-pole SST gradient.
  - **Temporal variance / SD map (raw vs. anomalies):** Shows *where* SST fluctuates most (e.g., equatorial Pacific cold tongue and mid-latitudes vs. stable tropical warm pool).
- **Seasonal climatology (12 monthly maps, one per `month`):**  
  Compute per-grid-cell mean and variance separately for each calendar month (`1..12`). Subtracting each cell's monthly climatology gives **SST anomalies** (see `# TODO` in `analysis/main.r`).
- **Global/regional ocean mean time series** *(ideally area-weighted by $\cos(\text{lat})$)*:  
  Plotting the spatial mean over time (`1..922`) reveals the long-term warming trend, helping you decide whether to detrend or use a sliding 30-year baseline (matching NOAA's ONI methodology).

### Histograms
- **Raw ocean SST histogram (`271–308 K`):** Mainly reflects the spatial area distribution of tropical vs. extratropical oceans.
- **SST anomaly histogram (after removing the monthly climatology per grid cell):** Much more informative—check for **positive skewness** (strong El Niño events typically have larger warm anomalies than La Niña cold anomalies in the eastern equatorial Pacific), heavy tails, and any coastal smoothing artifacts.

---

## 3. Correlation Analyses

At a single fixed timestamp $t$, there is only one `24 × 72` snapshot, so temporal correlation isn't defined at one $t$. Instead, run these three complementary correlation analyses:

1. **Spatial autocorrelation at fixed $t$ (variogram / neighbor correlation):**  
   Because `format.py` smoothed the `0.25°` grid with `sigma = 10` before `stride = 20` subsampling, neighboring `5°` grid cells are strongly correlated. Measuring correlation vs. spatial distance estimates your effective spatial degrees of freedom.
2. **Inter-grid temporal correlation & PCA / EOFs (across all `922` months):**  
   Compute the correlation matrix across the `1,436` ocean grid cells—and run **PCA / Empirical Orthogonal Functions (EOFs)**—on **SST anomalies** (not raw SST, where the shared seasonal cycle inflates correlations everywhere to `~0.9+`):
   - Quantifies collinearity among the `1,436` spatial predictors (important to avoid overfitting in regression/statistical models).
   - Leading EOFs directly extract the dominant climate modes (ENSO, Pacific Decadal Oscillation, long-term warming).
3. **Predictor–Target correlation maps (`sst` anomalies vs. `oni`):**
   - **Lag `0` map:** Correlate each cell's SST anomaly with `oni` at the same month as a pipeline validation check (the Niño 3.4 box, `5°N–5°S, 120°–170°W`, should peak near $r \approx 0.9+$).
   - **Lag `6` map (matching `lag <- 6` in `analysis/main.r`):** Correlate SST anomalies at month $t$ with `oni` at $t + 6$ to identify which ocean basins carry real 6-month predictive skill.

---

## 4. Additional ENSO-Specific Checks

- **Temporal autocorrelation (ACF) of `oni` and SST anomalies:**  
  Establishes the persistence baseline at `lag = 6` and tests whether a `k = 3` month history window (`t`, `t - 1`, `t - 2`) adds tendency signal beyond month `t` alone.
- **Season-stratified correlations (Spring Predictability Barrier):**  
  Compute lag-6 correlations stratified by origin or target `month` (`1..12`). ENSO predictability typically drops sharply across boreal spring (`MAM`/`AMJ`), which directly affects model performance and evaluation.
