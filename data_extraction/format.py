import tempfile
import zipfile
from pathlib import Path

import numpy as np
import xarray as xr
from scipy.ndimage import gaussian_filter

raw_basepath = Path(".downloads")

store_basepath = Path(".datasets")
store_basepath.mkdir(parents=True, exist_ok=True)

def extract_zipped_monthly_data(data_path: Path, intermidiate_path: Path):
    with tempfile.TemporaryDirectory() as temp_folder:
        for file in data_path.glob("*"):
            with zipfile.ZipFile(file, "r") as zip_ref:
                zip_ref.extractall(temp_folder)

        monthly_data = {}
        for file in temp_folder.glob("*"):
            ds = xr.open_dataset(str(file))
            year, month = file.name[:4], file.name[4:6]
            monthly_data[(int(year), int(month))] = np.mean(ds["analysed_sst"].values)

    return dict(sorted(monthly_data.items()))

def reduce_spatial_resolution(data: np.array, sigma: tuple[float, float], stride: int = 20):
    """Apply a Gaussian Filter to reduce resolution to a 3D Tensor where the first dimension is time.

    Note: stride=20 corresponds to reduce the resolution 20 times, i.e from 0.25 to 5.
    """
    valid_mask = (~np.isnan(data)).astype(float)
    filled_grid = np.nan_to_num(data, nan=0.0)

    num = gaussian_filter(filled_grid, sigma=(.0, sigma, sigma), mode=("nearest", "nearest", "wrap"), truncate=3.0)
    den = gaussian_filter(valid_mask, sigma=(.0, sigma, sigma), mode=("nearest", "nearest", "wrap"), truncate=3.0)

    with np.errstate(invalid="ignore", divide="ignore"):
        smoothed = np.where(den > 0.1, num / den, 0.0) # When the denomintaor is not big, there are too many NaNs

    offset = stride // 2
    return smoothed[:, offset :: stride, offset :: stride]


def format_era5_data(
    working_variables: list[str] = ["time", "sst"],
    processing_path: Path = raw_basepath / "reanalysis-era5-single-levels-monthly-means",
    storing_name: str = "reanalysis-era5",
    resol_reduction: int = 20,
):
    with tempfile.TemporaryDirectory() as temp_folder:
        temp_folder = Path(temp_folder) # If you want to see the files just change this to ".cache"
        for file in processing_path.glob("*"):
            with zipfile.ZipFile(file, "r") as zip_ref:
                zip_ref.extractall(temp_folder / file.stem) # file.stem is to ensure uniqueness
                print(f"Extracted file {file.name}.") 
        
        extracted_data = {variable: [] for variable in  working_variables}
        for item in sorted(list(Path(temp_folder).rglob("*"))):
            if item.is_file():
                print(f"Processsing file {item}.")
                ds = xr.open_dataset(str(item), engine="cfgrib")
                for variable in working_variables:
                    values = ds[variable].values
                    if resol_reduction and variable != "time":
                        values = reduce_spatial_resolution(values, 10)
                    extracted_data[variable].append(values)

        # Stack everything across time dimension    
        for key in extracted_data.keys():
            if key == "time":
                extracted_data[key] = np.concat(extracted_data[key])
            else:
                extracted_data[key] = np.concatenate(extracted_data[key], axis=0)
                
        print("Finished Extraction.")

    extracted_data["time"] = extracted_data["time"].astype(str)
    extracted_data["year"], extracted_data["month"] = np.array([x.split("-")[:2] for x in extracted_data["time"]]).T
    del extracted_data["time"]

    extracted_data["year"] = extracted_data["year"].astype(int)
    extracted_data["month"] = extracted_data["month"].astype(int)

    np.savez(store_basepath / storing_name, **extracted_data)


if __name__ == "__main__":
    formatted_data = format_era5_data()
