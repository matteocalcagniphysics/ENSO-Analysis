from pathlib import Path

import cdsapi
import pandas as pd

download_path = Path(".downloads")

extra_fields = {
    "oras5": {
        "product_type": ["consolidated"],
        "vertical_resolution": "single_level",
    },
    "ist_sst": {
        "temporal_resolution": ["monthly"],
        "climate_data_record_type": ["cdr"],
        "version": "1_0",
    },
    "reanalysis-era5-single-levels-monthly-means": {
        "product_type": ["monthly_averaged_reanalysis"],
        "time": ["00:00"],
        "data_format": "grib",
        "download_format": "zip",
    },
}

def download_oni(filename: str = "oni.csv"):

    url = "https://www.cpc.ncep.noaa.gov/data/indices/oni.ascii.txt"
    oni = pd.read_csv(url, sep=r"\s+")

    season_to_month = {
        "DJF": 1, "JFM": 2, "FMA": 3, "MAM": 4, "AMJ": 5, "MJJ": 6,
        "JJA": 7, "JAS": 8, "ASO": 9, "SON": 10, "OND": 11, "NDJ": 12
    }
    oni["month"] = oni["SEAS"].map(season_to_month)
    oni.rename(columns={})
    oni = oni[["YR", "month", "ANOM", "TOTAL"]].rename(columns={"ANOM": "oni", "YR": "year", "TOTAL": "total"})
    oni.to_csv(download_path/filename, index=False)

def download_data_cds(
    dataset: str,
    year_range: tuple[int,int],
    coordinates: list[int], # [N,W,S,E]
    extra_fields: dict[str,any] = {},
    variables: list[str] | None = None,
    split_size: int = 10, # If the API is giving you exceptions of too large of a query, reduce this
):
    (download_path / dataset).mkdir(parents=True, exist_ok=True)

    # Batch years for the server not to deny the request
    n_ranges = -(-(year_range[1]+1-year_range[0]) // split_size)
    year_ranges =[(year_range[0]+i*split_size, min(year_range[0]+(i+1)*split_size, year_range[1]+1)) for i in range(n_ranges)]
    # year_ranges = [(1991,2000), (2000,2010), (2010,2021)] 
    for year_range in year_ranges:
        request = {
            **extra_fields,
            "year": [str(x) for x in range(*year_range)],
            "month": [f"{i:02d}" for i in range(1,13)], # Full year
            "area": coordinates,
        }

        if variables:
            request["variable"] = variables # This variable should be the only one downloaded, but the API returns everything

        client = cdsapi.Client()
        client.retrieve(dataset, request).download(f".downloads/{dataset}/{year_range}.zip")

if __name__ == "__main__":
    # download_oni()

    dataset = "reanalysis-era5-single-levels-monthly-means"
    download_data_cds(
        dataset,
        (1950, 2026),
        [60,-180,-60,180],
        extra_fields = extra_fields[dataset],
        variables = ["sea_surface_temperature"],
        split_size=8
    )
