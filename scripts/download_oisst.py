"""Download daily NOAA OISST for one point.

The default coordinates are near Newport, Oregon. Latitude is in degrees north;
longitude may be given from -180 to 360 degrees. SST is reported in degrees C.

Completed requests are saved in download_cache_oisst beside this script. Rerun
the same command after an interruption to resume. The output file is also updated
after each month, so it may be partial until the final "Finished" message.
Requests from the last 14 days are refreshed to pick up newly published data.
Output defaults to NetCDF (.nc). Use --format csv for CSV, or choose the format
with --output filename.nc or --output filename.csv. Existing CSV checkpoints
remain compatible with either output format.
"""

import argparse
from datetime import date, datetime, timedelta, timezone
from email.utils import parsedate_to_datetime
import hashlib
import math
from pathlib import Path
import subprocess
import tempfile
import time

import pandas as pd
import xarray as xr

CATALOG_URL = "https://psl.noaa.gov/thredds/ncss/grid/Datasets/noaa.oisst.v2.highres"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--latitude", type=float, default=44.652)
    parser.add_argument("--longitude", type=float, default=-124.295)
    parser.add_argument("--start", type=date.fromisoformat, default=date(1981, 9, 1))
    parser.add_argument("--end", type=date.fromisoformat, default=date.today())
    parser.add_argument("--format", choices=("netcdf", "csv"), help="Default: NetCDF")
    parser.add_argument(
        "--output", type=Path,
        help="Output .nc/.netcdf or .csv file; defaults to oisst_point_timeseries.nc",
    )
    parser.add_argument(
        "--cache-dir", type=Path,
        default=Path(__file__).resolve().parent / "download_cache_oisst",
        help="Persistent checkpoints; reuse this directory when restarting",
    )
    parser.add_argument(
        "--request-delay", type=float, default=10,
        help="Seconds to wait before each new request (default: 10)",
    )
    args = parser.parse_args()

    if args.output is None:
        suffix = ".csv" if args.format == "csv" else ".nc"
        args.output = Path(f"oisst_point_timeseries{suffix}")
    output_format = {".nc": "netcdf", ".netcdf": "netcdf", ".csv": "csv"}.get(
        args.output.suffix.lower()
    )
    if output_format is None:
        parser.error("--output must end in .nc, .netcdf, or .csv")
    if args.format is not None and args.format != output_format:
        parser.error("--format must match the --output filename extension")

    if not -90 <= args.latitude <= 90:
        parser.error("--latitude must be between -90 and 90")
    if not -180 <= args.longitude <= 360:
        parser.error("--longitude must be between -180 and 360")
    if args.start > args.end:
        parser.error("--start must be on or before --end")
    if args.start < date(1981, 9, 1):
        parser.error("OISST starts on 1981-09-01")
    if args.end > date.today():
        parser.error("--end cannot be in the future")
    if not math.isfinite(args.request_delay) or args.request_delay < 0:
        parser.error("--request-delay must be a finite nonnegative number")
    return args


def month_windows(start: date, end: date):
    window_start = date(start.year, start.month, 1)
    end_exclusive = end + timedelta(days=1)

    while window_start < end_exclusive:
        if window_start.month == 12:
            window_end = date(window_start.year + 1, 1, 1)
        else:
            window_end = date(window_start.year, window_start.month + 1, 1)
        yield max(window_start, start), min(window_end, end_exclusive)
        window_start = window_end


def retry_after_seconds(headers: str) -> float:
    for line in reversed(headers.splitlines()):
        if line.lower().startswith("retry-after:"):
            value = line.split(":", 1)[1].strip()
            if value.isdigit():
                return float(value)
            try:
                retry_at = parsedate_to_datetime(value)
            except (TypeError, ValueError, OverflowError):
                print(f"Unrecognized NOAA Retry-After header: {value!r}", flush=True)
                return 0
            return max(0, (retry_at - datetime.now(timezone.utc)).total_seconds())
    return 0


def save_output(frame: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        dir=path.parent, prefix=f".{path.name}.", suffix=".tmp", delete=False
    ) as handle:
        temporary_path = Path(handle.name)
    try:
        if path.suffix.lower() == ".csv":
            frame.to_csv(temporary_path, index=False)
        else:
            dataset = frame.set_index("time").to_xarray().set_coords(["lat", "lon"])
            dataset.attrs = {
                "Conventions": "CF-1.8",
                "title": "Daily NOAA OISST at the nearest grid cell to the requested point",
                "source": CATALOG_URL,
                "history": "Extracted using NOAA's NetCDF Subset Service",
            }
            dataset["time"].attrs = {"standard_name": "time", "axis": "T"}
            dataset["lat"].attrs = {
                "standard_name": "latitude", "units": "degrees_north",
            }
            dataset["lon"].attrs = {
                "standard_name": "longitude", "units": "degrees_east",
            }
            dataset["sst"].attrs = {
                "long_name": "Daily sea surface temperature", "units": "degree_Celsius",
            }
            try:
                dataset.to_netcdf(temporary_path, engine="netcdf4")
            finally:
                dataset.close()
        temporary_path.replace(path)
    finally:
        temporary_path.unlink(missing_ok=True)


def fetch_window(
    year: int,
    start: date,
    end_exclusive: date,
    latitude: float,
    longitude: float,
    temp_dir: Path,
    cache_dir: Path,
    request_delay: float = 10,
) -> pd.DataFrame:
    url = f"{CATALOG_URL}/sst.day.mean.{year}.nc"
    output_path = temp_dir / f"oisst-{year}-{start.isoformat()}.nc"
    headers_path = temp_dir / "headers.txt"
    identity = f"{url}|{start}|{end_exclusive}|{latitude!r}|{longitude % 360:.6f}"
    cache_path = cache_dir / f"{start}-{hashlib.sha256(identity.encode()).hexdigest()}.csv"
    if cache_path.exists() and end_exclusive <= date.today() - timedelta(days=14):
        print(f"Using checkpoint for {start}", flush=True)
        frame = pd.read_csv(cache_path, parse_dates=["time"])
        frame["time"] = frame["time"].astype("datetime64[ns]")
        return frame

    time.sleep(request_delay)
    command = [
        "curl",
        "--silent",
        "--show-error",
        "--location",
        "--write-out",
        "%{http_code}",
        "--dump-header",
        str(headers_path),
        "--connect-timeout",
        "20",
        "--max-time",
        "90",
        "--get",
        url,
        "--data-urlencode",
        "var=sst",
        "--data-urlencode",
        f"latitude={latitude}",
        "--data-urlencode",
        f"longitude={longitude % 360:.6f}",
        "--data-urlencode",
        f"time_start={start.isoformat()}T00:00:00Z",
        "--data-urlencode",
        f"time_end={end_exclusive.isoformat()}T00:00:00Z",
        "--data-urlencode",
        "accept=netcdf",
        "--output",
        str(output_path),
    ]
    for attempt in range(6):
        headers_path.unlink(missing_ok=True)
        result = subprocess.run(command, capture_output=True, text=True)
        status = result.stdout.strip()
        if result.returncode == 0 and status == "200":
            break
        detail = f"HTTP {status or 'unknown'}; curl status {result.returncode}: {result.stderr.strip()}"
        transient = status in {"429", "500", "502", "503", "504"} or (
            result.returncode in {5, 6, 7, 18, 28, 35, 52, 55, 56}
            and status in {"", "000", "200"}
        )
        if not transient or attempt == 5:
            raise RuntimeError(
                f"NOAA request failed for {start} through {end_exclusive}: {detail}. "
                "Completed months are saved; rerun the same command to resume."
            )
        headers = headers_path.read_text() if headers_path.exists() else ""
        delay = max(min(30 * 2**attempt, 300), retry_after_seconds(headers))
        print(f"{detail}. Retrying in {delay:g}s ({attempt + 1}/5)...", flush=True)
        time.sleep(delay)

    with xr.open_dataset(output_path, engine="netcdf4") as dataset:
        frame = pd.DataFrame(
            {
                "time": dataset["time"].values.reshape(-1),
                "lat": float(dataset["latitude"].values.reshape(-1)[0]),
                "lon": float(dataset["longitude"].values.reshape(-1)[0]),
                "sst": dataset["sst"].values.reshape(-1),
            }
        )
    # NCSS includes the nearest endpoint, which may fall in the next month.
    frame = frame[
        (frame["time"] >= pd.Timestamp(start))
        & (frame["time"] < pd.Timestamp(end_exclusive))
    ].sort_values("time").reset_index(drop=True)
    if frame.empty or frame["time"].duplicated().any():
        raise RuntimeError(f"NOAA returned empty or duplicate daily data for {start}")
    expected = pd.date_range(start, end_exclusive - timedelta(days=1), freq="D")
    if not pd.DatetimeIndex(frame["time"]).equals(expected):
        if end_exclusive <= date.today() - timedelta(days=14):
            raise RuntimeError(f"NOAA returned incomplete historical data for {start}")
        print(f"Warning: NOAA has not supplied every requested date for {start}.", flush=True)
    save_output(frame, cache_path)
    return frame


def main() -> None:
    args = parse_args()
    frames = []

    with tempfile.TemporaryDirectory(prefix="oisst-") as temp_dir:
        for start, end_exclusive in month_windows(args.start, args.end):
            year = start.year
            print(f"Fetching {start} through {end_exclusive} from {year}...", flush=True)
            frames.append(
                fetch_window(
                    year,
                    start,
                    end_exclusive,
                    args.latitude,
                    args.longitude,
                    Path(temp_dir),
                    args.cache_dir,
                    args.request_delay,
                )
            )
            full_ts = pd.concat(frames, ignore_index=True)
            save_output(full_ts, args.output)
            print(
                f"Checkpoint saved: {len(full_ts)} rows through "
                f"{full_ts['time'].max():%Y-%m-%d} in {args.output}",
                flush=True,
            )

    full_ts = pd.concat(frames, ignore_index=True)
    full_ts["time"] = pd.to_datetime(full_ts["time"])
    full_ts = full_ts[
        (full_ts["time"] >= pd.Timestamp(args.start))
        & (full_ts["time"] < pd.Timestamp(args.end + timedelta(days=1)))
    ]
    full_ts = full_ts.drop_duplicates(subset="time").sort_values("time")
    save_output(full_ts, args.output)
    print(
        f"Finished: saved {len(full_ts)} daily records to {args.output} "
        f"({full_ts['time'].min():%Y-%m-%d} through {full_ts['time'].max():%Y-%m-%d})"
    )


if __name__ == "__main__":
    main()
