# NOAA OISST point download

`download_oisst.py` downloads daily sea surface temperature (SST) for the NOAA
OISST grid cell nearest a requested location. NOAA's NetCDF Subset Service
selects the cell; the script does not interpolate between cells. SST is in
degrees Celsius. The output includes the actual grid-cell latitude and longitude,
which may differ from the requested coordinates.

## Requirements

- Python with `pandas`, `xarray`, and `netCDF4` installed.
- `curl` available on your command line, and an internet connection.

On this Mac, you can use the existing environment by running
`/Users/brandycervantes/Desktop/.venv/bin/python` in place of `python` in the
examples below. Alternatively, activate that environment first:

```bash
source /Users/brandycervantes/Desktop/.venv/bin/activate
```

## Run

From the folder containing the script:

```bash
python download_oisst.py
```

By default this requests the location near Newport, Oregon (44.652° N,
124.295° W), from September 1, 1981 through today, and writes
`oisst_point_timeseries.nc` in the current working directory. Recent dates
may not yet be available from NOAA. The output is updated after each month
and may be incomplete until the script prints `Finished`.

For another location and date range:

```bash
python download_oisst.py \
  --latitude 45.0 \
  --longitude -125.0 \
  --start 2000-01-01 \
  --end 2020-12-31 \
  --request-delay 20 \
  --output oisst_45N_125W.nc
```

Dates are inclusive and use `YYYY-MM-DD`. Use negative latitude for south and
negative longitude for west; longitude also accepts the 0–360° convention.
Use a different output filename for each location to avoid overwriting a
previous result.

For CSV instead of the default NetCDF:

```bash
python download_oisst.py --format csv --output oisst_point_timeseries.csv
```

## Options

| Option | Meaning | Default |
| --- | --- | --- |
| `--latitude` | Requested latitude, -90 to 90 degrees | `44.652` |
| `--longitude` | Requested longitude, -180 to 360 degrees | `-124.295` |
| `--start` | First requested date | `1981-09-01` |
| `--end` | Last requested date; cannot be in the future | Today |
| `--format` | `netcdf` or `csv` | NetCDF, unless inferred from `--output` |
| `--output` | Output path ending in `.nc`, `.netcdf`, or `.csv` | `oisst_point_timeseries.nc` |
| `--cache-dir` | Directory for saved monthly checkpoints | `download_cache_oisst` beside the script |
| `--request-delay` | Seconds to wait before each new request | `10` |
| `--help` | Show the script's help message | |

If both `--format` and `--output` are provided, the format must match the
filename extension. Relative output and cache paths are interpreted from the
current working directory.

NOAA may rate-limit requests (HTTP 429); the script waits and retries. If it
stops, rerun the same command to reuse completed monthly checkpoints. The
latest 14 days are refreshed rather than reused from the cache.

A new run writes to the current working directory unless you specify `--output`.

Source: [NOAA OISST dataset catalog](https://psl.noaa.gov/thredds/catalog/Datasets/noaa.oisst.v2.highres/catalog.html).
