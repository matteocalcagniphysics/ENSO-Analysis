# ENSO Analysis

## Overview

This project builds a lagged sea surface temperature (SST) dataset from ERA5 monthly reanalysis data to predict the Oceanic Niño Index (ONI), a standard El Niño–Southern Oscillation (ENSO) indicator. The pipeline downloads gridded monthly SST fields from the Copernicus Climate Data Store (CDS) and ONI target values from NOAA CPC, spatially smooths and downsamples the SST grids into a compressed NumPy archive, and constructs lagged sliding-window predictor/target pairs in R for downstream analysis or modeling.

---

## Repository Structure

```text
ENSO-Analysis/
├── .datasets/
│   └── reanalysis-era5.npz   # Preprocessed ERA5 SST grid (922 x 24 x 72) with year and month arrays
├── .downloads/
│   └── oni.csv               # Downloaded NOAA CPC ONI target series (1950-01 to 2026-09, 921 rows)
├── analysis/
│   └── main.r                # Loads ERA5 SST + ONI data in R and builds lagged sliding-window dataset
├── data_extraction/
│   ├── download.py           # Downloads ERA5/climate data via CDS API and ONI index from NOAA CPC
│   └── format.py             # Extracts GRIB archives, downsamples SST grids, and saves .npz dataset
├── .gitignore                # Excludes *venv, .vscode/, and .downloads/
├── README.md                 # Project documentation
└── requirements.txt          # Python package dependencies
```

---

## Pipeline Description

```mermaid
flowchart LR
    A[Copernicus CDS API<br/>ERA5 Monthly SST GRIB/ZIP] -->|data_extraction/download.py<br/>download_data_cds| B[.downloads/reanalysis-era5-single-levels-monthly-means/*.zip]
    C[NOAA CPC<br/>oni.ascii.txt] -->|data_extraction/download.py<br/>download_oni| D[.downloads/oni.csv]
    B -->|data_extraction/format.py<br/>format_era5_data + reduce_spatial_resolution| E[.datasets/reanalysis-era5.npz]
    E -->|analysis/main.r<br/>reticulate + make_windows| F[In-memory R data.frame: dataset<br/>year, month, sst, oni]
    D -->|analysis/main.r<br/>read.csv| F
```

### 1. Data Download (`data_extraction/download.py`)
- **ERA5 SST (`download_data_cds`)**: Queries the Copernicus Climate Data Store via `cdsapi.Client().retrieve(...)` in multi-year chunks (`split_size`) to avoid API request-size limits. Requests all 12 months (`01`–`12`) over a geographic bounding box (`[N, W, S, E]`) and saves zipped GRIB archives to `.downloads/<dataset>/<year_range>.zip`.
- **ONI Target (`download_oni`)**: Downloads `https://www.cpc.ncep.noaa.gov/data/indices/oni.ascii.txt` with `pandas.read_csv`, maps 3-month season codes (`DJF`–`NDJ`) to center months `1`–`12`, renames `YR` → `year`, `ANOM` → `oni`, `TOTAL` → `total`, and writes `.downloads/oni.csv`.

### 2. Preprocessing & Spatial Downsampling (`data_extraction/format.py`)
- **Archive Extraction & GRIB Parsing (`format_era5_data`)**: Unzips all archives in `.downloads/reanalysis-era5-single-levels-monthly-means/` into a temporary directory, sorts extracted files, and loads each GRIB file using `xarray.open_dataset(..., engine="cfgrib")`.
- **Normalized Gaussian Downsampling (`reduce_spatial_resolution`)**: Applies normalized convolution using `scipy.ndimage.gaussian_filter` (`truncate=3.0`, `mode=("nearest", "nearest", "wrap")` so longitudes wrap seamlessly). NaNs (e.g., land masks) are zero-filled and tracked with a validity mask; grid cells where the smoothed mask denominator is `<= 0.1` are set to `0.0`. The smoothed grid is then subsampled with `offset = stride // 2` and step `stride` (default `20`, reducing `0.25°` grids by 20× to `5°`, yielding `24 × 72` over `60°N`–`60°S`, `180°W`–`180°E`).
- **Temporal Alignment & Output**: Concatenates monthly slices along time, parses `year` and `month` integers from the `time` coordinate, and saves `year`, `month`, and `sst` to `.datasets/reanalysis-era5.npz`.

### 3. Lagged Dataset Construction (`analysis/main.r`)
- Loads `.datasets/reanalysis-era5.npz` into R via `reticulate` (`import("numpy")`) and reads `.downloads/oni.csv` with `read.csv`.
- Uses `make_windows(X, window = 3)` to construct a sliding history tensor of shape `(T - window + 1, window, lat, lon)` along the time axis.
- Aligns predictors at time indices `k:(N - lag)` with target `oni$oni` at `(k + lag):N` inside an R `data.frame` (`dataset`) with columns `id`, `year`, `month`, `sst`, and `oni`.
- **Current scope**: No model architecture, train/validation/test split, loss function, evaluation metric, or inference step is implemented yet; `analysis/main.r` currently stops after building `dataset` in memory (and includes `# TODO: compute anomalies instead of using direct values`).

---

## Configuration

All configuration is currently defined directly as module-level variables, dictionaries, or function defaults in the scripts (no external config files):

| File | Symbol / Parameter | Default / Current Value | Purpose |
| :--- | :--- | :--- | :--- |
| `data_extraction/download.py` | `download_path` | `Path(".downloads")` | Output directory for raw CDS archives and `oni.csv` |
| `data_extraction/download.py` | `extra_fields` | Dict for `"oras5"`, `"ist_sst"`, `"reanalysis-era5-single-levels-monthly-means"` | Dataset-specific CDS API request parameters |
| `data_extraction/download.py` | `dataset` (in `__main__`) | `"reanalysis-era5-single-levels-monthly-means"` | CDS dataset identifier |
| `data_extraction/download.py` | `year_range` (in `__main__`) | `(1950, 2026)` | Inclusive start/end year range to download |
| `data_extraction/download.py` | `coordinates` (in `__main__`) | `[60, -180, -60, 180]` | Bounding box `[North, West, South, East]` |
| `data_extraction/download.py` | `variables` (in `__main__`) | `["sea_surface_temperature"]` | CDS variable(s) requested |
| `data_extraction/download.py` | `split_size` (in `__main__`) | `8` (function default: `10`) | Number of years per CDS API batch request |
| `data_extraction/format.py` | `raw_basepath` / `store_basepath` | `Path(".downloads")` / `Path(".datasets")` | Input directory for raw archives and output directory for `.npz` |
| `data_extraction/format.py` | `working_variables` | `["time", "sst"]` | Variables extracted from GRIB files |
| `data_extraction/format.py` | `processing_path` | `raw_basepath / "reanalysis-era5-single-levels-monthly-means"` | Folder containing zipped ERA5 GRIB downloads |
| `data_extraction/format.py` | `storing_name` | `"reanalysis-era5"` | Output filename stem under `.datasets/` |
| `data_extraction/format.py` | `resol_reduction` | `20` | Enables spatial downsampling when truthy (note: `sigma=10` and `stride=20` are used in call/default) |
| `analysis/main.r` | `lag` | `6` | Forecast lead time in months between SST window and target ONI |
| `analysis/main.r` | `k` / `window` | `3` | History window length (months) and start index for dataset alignment |

---

## Installation and Requirements

### Python Environment
`requirements.txt` lists:
- `cdsapi`
- `xarray`
- `netCDF4`
- `pygrib`
- `eccodes`
- `scipy`

Create a virtual environment and install dependencies:

```bash
python3 -m venv venv
source venv/bin/activate
pip install -r requirements.txt
```

Because `download.py` imports `pandas` and `format.py` opens GRIB files via `xarray.open_dataset(..., engine="cfgrib")`, you will also need `pandas`, `cfgrib`, and the system `eccodes` shared library if they are not already installed in your environment:

```bash
pip install pandas cfgrib
```

To download ERA5 data from Copernicus CDS, configure your `cdsapi` credentials (typically in `~/.cdsapirc`) as required by `cdsapi.Client()`.

### R Environment
`analysis/main.r` requires R with the `reticulate` package configured to use a Python environment with `numpy` available:

```r
install.packages("reticulate")
```

---

## Usage

None of the scripts define CLI flags (`argparse`/`optparse`). Parameters are adjusted directly in the source files or by importing/calling the functions. Note that `.datasets/reanalysis-era5.npz` and `.downloads/oni.csv` are already committed in the repository, so you can run `analysis/main.r` directly without re-downloading.

1. **Download ERA5 SST data** (and optionally ONI):
   ```bash
   python data_extraction/download.py
   ```
   To also download `oni.csv`, uncomment `download_oni()` in `data_extraction/download.py` or run:
   ```bash
   python -c "from data_extraction.download import download_oni; download_oni()"
   ```

2. **Format and downsample ERA5 GRIB archives**:
   ```bash
   python data_extraction/format.py
   ```
   This calls `format_era5_data()` with its default arguments and writes `.datasets/reanalysis-era5.npz`.

3. **Construct the lagged dataset in R**:
   ```bash
   Rscript analysis/main.r
   ```
   *(If `reticulate` does not automatically select your virtual environment, set `RETICULATE_PYTHON=venv/bin/python` before running.)*

---

## Inputs and Outputs

| Stage | Inputs | Outputs | Format & Location |
| :--- | :--- | :--- | :--- |
| `download.py` (`download_data_cds`) | CDS API credentials + request parameters | `.downloads/reanalysis-era5-single-levels-monthly-means/<year_range>.zip` | Zipped GRIB archives (not tracked in git; `.downloads/` is in `.gitignore`) |
| `download.py` (`download_oni`) | `https://www.cpc.ncep.noaa.gov/data/indices/oni.ascii.txt` | `.downloads/oni.csv` | CSV with columns `year,month,oni,total` (921 rows, `1950-01` to `2026-09`) |
| `format.py` (`format_era5_data`) | `.downloads/reanalysis-era5-single-levels-monthly-means/*` | `.datasets/reanalysis-era5.npz` | Compressed NumPy archive containing `sst` `(922, 24, 72)` `float64`, `year` `(922,)` `int64`, `month` `(922,)` `int64` (`1950-01` to `2026-10`) |
| `analysis/main.r` | `.datasets/reanalysis-era5.npz`, `.downloads/oni.csv` | `dataset` (in-memory R `data.frame`) | No files, checkpoints, or logs are written to disk yet |

---

## Open Questions / Unclear Points

- **Missing packages in `requirements.txt`**: `pandas` (used in `data_extraction/download.py`) and `cfgrib` (used via `engine="cfgrib"` in `data_extraction/format.py`) are not listed in `requirements.txt`.
- **Commented-out ONI download**: In `data_extraction/download.py`, `download_oni()` is commented out under `if __name__ == "__main__":`, so running the script directly only downloads ERA5 data unless modified.
- **Unused helper & parameter mismatch in `data_extraction/format.py`**:
  - `extract_zipped_monthly_data(data_path, intermidiate_path)` is defined but never called by `format_era5_data` or `__main__` (and treats the `TemporaryDirectory` string `temp_folder` as a `Path` while leaving `intermidiate_path` unused).
  - `format_era5_data` accepts `resol_reduction: int = 20`, uses it only as a boolean flag, and calls `reduce_spatial_resolution(values, 10)` (passing scalar `10` for `sigma: tuple[float, float]` and relying on the default `stride=20`).
- **Unfinished analysis script & indexing details in `analysis/main.r`**:
  - `main.r` builds `dataset` in memory and ends without computing SST anomalies (`# TODO`), fitting a model, evaluating, or saving outputs.
  - `dataset <- data.frame(id = 1:913)` hardcodes `913` rows (matching `N - k - lag + 1` for the current `N = 921` rows in `oni.csv`, `k = 3`, `lag = 6`), which will fail if `oni.csv` grows.
  - `dataset$sst <- I(window_sst[k:(N-lag)])` indexes a 4D R array (`920 × 3 × 24 × 72`) with a single 1D slice rather than `window_sst[k:(N-lag), , , ]`, and `make_windows` already trims the first `window - 1` steps so `window_sst` index `1` corresponds to month index `window`.
- **CDS API setup & Python `reticulate` configuration**: No `.cdsapirc` template or `RETICULATE_PYTHON` configuration is documented in the repository.
