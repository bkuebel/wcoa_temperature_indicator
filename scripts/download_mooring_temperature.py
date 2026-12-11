"""Download temperature observations and QC flags for M1, DelMar, or chaba.

Examples:
  python download_mooring_temperature.py --mooring M1
  python download_mooring_temperature.py --mooring DelMar --start 2020-01-01 --end 2020-12-31
  python download_mooring_temperature.py --mooring chaba

The output is a NetCDF table with one row per source observation. No QC
filter or temporal/vertical interpolation is applied by this script.
The source vertical coordinate z is altitude in meters, positive up. The
derived depth variable is -z, positive down from the same reference.
For M1, use historical observations through that dataset's last available
timestamp, then real-time observations after it. All reported depths are kept
from the selected source. Observations are ordered by time; repeated timestamps
are expected for different depths. DelMar data are daily means already
interpolated to 5 m vertical spacing by the data provider.
Cha'ba uses NANOOS chaba_hydro: all depths and times reported by that dataset
are included, along with instrument type and the provider's aggregate temperature QC flag.
This dataset is near-real-time and described by its provider as incomplete.
Its depth coordinate is reported directly, positive down from the sea surface.

Monthly NetCDF downloads are cached next to this script. Existing past months
are reused; the last 30 days are refreshed. Use --refresh to refetch all
requested months and pick up revisions to older data.
"""

import argparse
import csv
from datetime import date, datetime, timedelta, timezone
import io
import json
from pathlib import Path
import subprocess
import tempfile
import time
from urllib.parse import quote

import netCDF4
import numpy as np


SOURCES = {
    "M1": [
        ("historical", "https://erddap.sensors.axds.co/erddap", "m1-mooring-historic-data-montere"),
        ("real_time", "https://erddap.sensors.axds.co/erddap", "org_mbari_m1"),
    ],
    "DelMar": [
        ("delmar", "https://erddap.operational.sensors.axds.co/erddap", "del-mar-mooring-1"),
    ],
    "chaba": [
        ("chaba_hydro", "https://erddap.nanoos.org/erddap", "chaba_hydro"),
    ],
}
VARIABLES = (
    "time", "z", "latitude", "longitude", "sea_water_temperature",
    "sea_water_temperature_qc_agg", "sea_water_temperature_qc_tests",
)
CHABA_VARIABLES = (
    "time", "depth", "latitude", "longitude", "instrument_type", "sea_water_temperature",
    "sea_water_temperature_qc_aggregate",
)
TIME_UNITS = "seconds since 1970-01-01T00:00:00Z"
CACHE_DIR = Path(__file__).resolve().parent / "download_cache_moorings"


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--mooring", required=True, choices=SOURCES)
    parser.add_argument("--start", type=date.fromisoformat, help="First date, inclusive (YYYY-MM-DD)")
    parser.add_argument("--end", type=date.fromisoformat, help="Last date, inclusive (YYYY-MM-DD)")
    parser.add_argument("--output", type=Path, help="Output NetCDF path (default: MOORING_temperature.nc)")
    parser.add_argument("--cache-dir", type=Path, default=CACHE_DIR)
    parser.add_argument("--refresh", action="store_true", help="Refetch cached months, including historical data")
    args = parser.parse_args()
    if args.start and args.end and args.start > args.end:
        parser.error("--start must be on or before --end")
    if args.output is None:
        args.output = Path(f"{args.mooring}_temperature.nc")
    if args.output.suffix.lower() not in {".nc", ".netcdf"}:
        parser.error("--output must end in .nc or .netcdf")
    return args


def curl(url, destination):
    """Fetch a URL, returning False only for ERDDAP's no-results response."""
    for attempt in range(4):
        destination.unlink(missing_ok=True)
        result = subprocess.run(
            ["curl", "--silent", "--show-error", "--location", "--connect-timeout", "20",
             "--max-time", "300", "--write-out", "%{http_code}", "--output", str(destination), url],
            capture_output=True, text=True,
        )
        status = result.stdout.strip()
        if result.returncode == 0 and status == "200":
            return True
        body = destination.read_bytes()[:4096].decode("utf-8", "replace") if destination.exists() else ""
        if status == "404" and "no matching results" in body.lower():
            return False
        detail = f"HTTP {status or 'unknown'}, curl status {result.returncode}: {result.stderr.strip()} {body}"
        if attempt == 3 or not (status in {"429", "500", "502", "503", "504", "000", ""}
                                or result.returncode in {5, 6, 7, 18, 28, 35, 52, 55, 56}):
            raise RuntimeError(f"ERDDAP request failed: {url}\n{detail.strip()}")
        delay = 10 * 2**attempt
        print(f"ERDDAP request failed ({detail.strip()}); retrying in {delay}s", flush=True)
        time.sleep(delay)
    raise RuntimeError(f"ERDDAP request failed: {url}")


def source_info(source, temporary_dir, variables=VARIABLES):
    name, server, dataset_id = source
    path = temporary_dir / f"{name}-info.csv"
    url = f"{server}/info/{dataset_id}/index.csv"
    if not curl(url, path):
        raise RuntimeError(f"No metadata returned for {url}")
    rows = list(csv.DictReader(io.StringIO(path.read_text(encoding="utf-8"))))
    available = {row["Variable Name"] for row in rows if row["Row Type"] == "variable"}
    missing = set(variables) - available
    if missing:
        raise RuntimeError(f"{dataset_id} is missing required variables: {', '.join(sorted(missing))}")
    attrs = {row["Attribute Name"]: row["Value"] for row in rows if row["Variable Name"] == "time"}
    if attrs.get("units") != TIME_UNITS:
        raise RuntimeError(f"Unexpected time units for {dataset_id}: {attrs.get('units')!r}")
    bounds = attrs.get("actual_range", "").split(",")
    if len(bounds) != 2:
        raise RuntimeError(f"Missing or invalid time coverage for {dataset_id}")
    start, end = [datetime.fromtimestamp(float(bound.strip()), tz=timezone.utc) for bound in bounds]
    return {"name": name, "server": server, "id": dataset_id, "start": start, "end": end}


def month_windows(start, end):
    current = datetime(start.year, start.month, 1, tzinfo=timezone.utc)
    while current <= end:
        next_month = (current.replace(year=current.year + 1, month=1)
                      if current.month == 12 else current.replace(month=current.month + 1))
        # ERDDAP time constraints have millisecond precision.
        yield max(current, start), min(next_month, end + timedelta(milliseconds=1))
        current = next_month


def download_chunk(info, start, end, cache_dir, refresh, variables=VARIABLES):
    folder = cache_dir / info["id"]
    folder.mkdir(parents=True, exist_ok=True)
    stamp = lambda dt: dt.strftime("%Y%m%dT%H%M%S%f")
    path = folder / f"{stamp(start)}_{stamp(end)}.nc"
    recent = end > datetime.now(timezone.utc) - timedelta(days=30)
    if path.exists() and not refresh and not recent:
        print(f"  Using cached {info['name']} {start:%Y-%m-%d}", flush=True)
        return path
    start_text = start.strftime("%Y-%m-%dT%H:%M:%S.%fZ")
    end_text = end.strftime("%Y-%m-%dT%H:%M:%S.%fZ")
    query = ",".join(variables) + f"&time>={start_text}&time<{end_text}"
    url = f"{info['server']}/tabledap/{info['id']}.nc?{quote(query, safe=',&=')}"
    with tempfile.NamedTemporaryFile(dir=folder, suffix=".part", delete=False) as handle:
        temp = Path(handle.name)
    try:
        print(f"  Downloading {info['name']} {start:%Y-%m-%d} to {end:%Y-%m-%d}", flush=True)
        if not curl(url, temp):
            return None
        with netCDF4.Dataset(temp) as dataset:
            absent = set(variables) - set(dataset.variables)
            if absent:
                raise RuntimeError(f"Invalid response from {info['id']}: missing {sorted(absent)}")
        temp.replace(path)
        return path
    finally:
        temp.unlink(missing_ok=True)


def read_chunk(path):
    with netCDF4.Dataset(path) as dataset:
        dataset.set_auto_maskandscale(False)
        arrays = {name: np.asarray(dataset.variables[name][:]) for name in VARIABLES}
        lengths = {len(array) for array in arrays.values()}
        if len(lengths) != 1 or any(array.ndim != 1 for array in arrays.values()):
            raise RuntimeError(f"Unexpected observation dimensions in {path}")
        metadata = {
            name: {key: dataset.variables[name].getncattr(key)
                   for key in dataset.variables[name].ncattrs()}
            for name in VARIABLES
        }
    return arrays, metadata


def json_default(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError(f"Cannot serialize metadata value {type(value)}")


def initialize_output(path, mooring, infos):
    output = netCDF4.Dataset(path, "w", format="NETCDF4")
    output.createDimension("obs", None)
    output.title = f"{mooring} mooring temperature observations"
    output.history = f"Downloaded {datetime.now(timezone.utc).isoformat()} using {Path(__file__).name}"
    output.source_urls = json.dumps({info["name"]: f"{info['server']}/tabledap/{info['id']}" for info in infos})
    output.processing = "No QC filtering or interpolation applied by this script."
    if mooring == "M1":
        historical_end = next(info["end"] for info in infos if info["name"] == "historical")
        output.historical_end_time = historical_end.isoformat()
        output.processing = (
            "Historical records are used through historical_end_time, and real-time records "
            "strictly after it, at all depths. No QC filtering or interpolation applied by this script."
        )
    if mooring == "DelMar":
        output.provider_processing = (
            "Provider data are daily averaged and vertically interpolated to fixed 5 m spacing; "
            "the dataset combines delayed-mode and real-time observations."
        )
    for name in VARIABLES:
        dtype = "i4" if name == "sea_water_temperature_qc_agg" else "f8"
        fill = -127 if name == "sea_water_temperature_qc_agg" else (
            -9999.0 if name == "sea_water_temperature" else
            0.0 if name == "sea_water_temperature_qc_tests" else np.nan
        )
        variable = output.createVariable(name, dtype, ("obs",), fill_value=fill, zlib=True)
        if name == "time":
            variable.units = TIME_UNITS
            variable.calendar = "standard"
    depth = output.createVariable("depth", "f8", ("obs",), fill_value=np.nan, zlib=True)
    depth.long_name = "Depth derived as negative source altitude z"
    depth.standard_name = "depth"
    depth.positive = "down"
    depth.units = "m"
    source = output.createVariable("source", "i1", ("obs",))
    source.long_name = "Source dataset for each observation"
    source.flag_values = np.arange(1, len(infos) + 1, dtype="i1")
    source.flag_meanings = " ".join(info["name"] for info in infos)
    return output


def append_chunk(output, arrays, metadata, source_code, keep=None):
    if keep is None:
        keep = np.ones(len(arrays["time"]), dtype=bool)
    indices = np.flatnonzero(keep)
    if not np.isfinite(arrays["time"][indices]).all():
        raise RuntimeError("Cannot order observations with missing or invalid timestamps")
    indices = indices[np.argsort(arrays["time"][indices], kind="stable")]
    start = len(output.dimensions["obs"])
    stop = start + len(indices)
    if start and len(indices) and arrays["time"][indices[0]] < output.variables["time"][start - 1]:
        raise RuntimeError("Out-of-order data between source windows; output was not replaced")
    for name, array in arrays.items():
        var = output.variables[name]
        if not getattr(var, "_source_metadata_set", False):
            for key, value in metadata[name].items():
                if key not in {"_FillValue", "missing_value", "_Unsigned", "_ChunkSizes",
                               "actual_range", "units", "calendar", "cf_role", "platform"}:
                    var.setncattr(key, value)
            if name != "time" and "units" in metadata[name]:
                var.units = metadata[name]["units"]
            var._source_metadata_set = "true"
        var[start:stop] = array[indices]
    output.variables["depth"][start:stop] = -arrays["z"][indices]
    output.variables["source"][start:stop] = source_code
    return stop - start


def append_chaba_chunk(output, dataset):
    dataset.set_auto_maskandscale(False)
    arrays = {name: np.asarray(dataset.variables[name][:]) for name in CHABA_VARIABLES}
    instruments = arrays["instrument_type"]
    if instruments.ndim == 2 and instruments.dtype.kind == "S":
        arrays["instrument_type"] = netCDF4.chartostring(instruments)
    lengths = {len(array) for array in arrays.values()}
    if len(lengths) != 1 or any(array.ndim != 1 for array in arrays.values()):
        raise RuntimeError("Unexpected chaba observation dimensions")
    times = arrays["time"]
    if not np.isfinite(times).all():
        raise RuntimeError("Cannot order chaba observations with missing or invalid timestamps")
    indices = np.argsort(times, kind="stable")
    start = len(output.dimensions["obs"])
    stop = start + len(indices)
    if start and len(indices) and times[indices[0]] < output.variables["time"][start - 1]:
        raise RuntimeError("Out-of-order chaba data between windows; output was not replaced")
    for name, array in arrays.items():
        output.variables[name][start:stop] = array[indices]
    output.variables["source"][start:stop] = 1
    return len(indices)


def initialize_chaba_output(path, info, dataset):
    output = netCDF4.Dataset(path, "w", format="NETCDF4")
    try:
        output.createDimension("obs", None)
        output.title = "chaba mooring temperature observations"
        output.history = f"Downloaded {datetime.now(timezone.utc).isoformat()} using {Path(__file__).name}"
        output.source_urls = json.dumps({info["name"]: f"{info['server']}/tabledap/{info['id']}"})
        output.processing = "No QC filtering or interpolation applied by this script."
        output.provider_processing = "NANOOS describes chaba_hydro as near-real-time and incomplete."
        output.observation_order = "Chronological, with stable source order for equal timestamps"
        metadata = {}
        for name in CHABA_VARIABLES:
            original = dataset.variables[name]
            attrs = {key: original.getncattr(key) for key in original.ncattrs()}
            metadata[name] = attrs
            if name == "instrument_type":
                variable = output.createVariable(name, str, ("obs",))
            else:
                options = {"fill_value": attrs["_FillValue"]} if "_FillValue" in attrs else {}
                variable = output.createVariable(name, original.dtype, ("obs",), zlib=True, **options)
                variable.set_auto_maskandscale(False)
            for key, value in attrs.items():
                if key not in {"_FillValue", "_ChunkSizes", "actual_range", "_Encoding"}:
                    variable.setncattr(key, value)
        source = output.createVariable("source", "i1", ("obs",))
        source.long_name = "Source dataset for each observation"
        source.flag_values = np.array([1], dtype="i1")
        source.flag_meanings = info["name"]
        output.source_variable_metadata = json.dumps({info["name"]: metadata}, default=json_default)
        return output
    except Exception:
        output.close()
        raise


def write_chaba(output_path, args, info, start, end):
    output = None
    total = 0
    try:
        for window_start, window_end in month_windows(start, end):
            path = download_chunk(
                info, window_start, window_end, args.cache_dir, args.refresh, CHABA_VARIABLES
            )
            if path is None:
                print("  No chaba records in this window.", flush=True)
                continue
            with netCDF4.Dataset(path) as dataset:
                if output is None:
                    output = initialize_chaba_output(output_path, info, dataset)
                total += append_chaba_chunk(output, dataset)
        if not total:
            raise RuntimeError("No observations returned for the requested period")
    finally:
        if output is not None:
            output.close()
    return total


def main():
    args = parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="mooring-") as temp_dir:
        temp_dir = Path(temp_dir)
        variables = CHABA_VARIABLES if args.mooring == "chaba" else VARIABLES
        infos = [source_info(source, temp_dir, variables) for source in SOURCES[args.mooring]]
        historical_end = next(
            (info["end"] for info in infos if info["name"] == "historical"), None
        )
        first = min(info["start"] for info in infos)
        last = max(info["end"] for info in infos)
        start = datetime.combine(args.start, datetime.min.time(), timezone.utc) if args.start else first
        end = (datetime.combine(args.end + timedelta(days=1), datetime.min.time(), timezone.utc)
               - timedelta(milliseconds=1)) if args.end else last
        start, end = max(start, first), min(end, last)
        if start > end:
            raise RuntimeError("The requested dates do not overlap the dataset's available time coverage")
        with tempfile.NamedTemporaryFile(dir=args.output.parent, suffix=".nc.part", delete=False) as handle:
            output_tmp = Path(handle.name)
        total = 0
        all_metadata = {}
        try:
            if args.mooring == "chaba":
                total = write_chaba(output_tmp, args, infos[0], start, end)
                output_tmp.replace(args.output)
                print(f"Saved {total:,} observations to {args.output}.", flush=True)
                return
            with initialize_output(output_tmp, args.mooring, infos) as output:
                for window_start, window_end in month_windows(start, end):
                    for code, info in enumerate(infos, 1):
                        if window_end <= info["start"] or window_start > info["end"]:
                            continue
                        if info["name"] == "real_time" and historical_end is not None and window_end <= historical_end:
                            continue
                        path = download_chunk(info, window_start, window_end, args.cache_dir, args.refresh)
                        if path is None:
                            print(f"  No {info['name']} records in this window.", flush=True)
                            continue
                        arrays, metadata = read_chunk(path)
                        all_metadata.setdefault(info["name"], metadata)
                        keep = (
                            arrays["time"] > historical_end.timestamp()
                            if info["name"] == "real_time" and historical_end is not None else None
                        )
                        total += append_chunk(output, arrays, metadata, code, keep)
                if not total:
                    raise RuntimeError("No observations returned for the requested period")
                output.source_variable_metadata = json.dumps(all_metadata, default=json_default)
                output.observation_order = "Chronological, with stable source order for equal timestamps"
            output_tmp.replace(args.output)
        finally:
            output_tmp.unlink(missing_ok=True)
    print(f"Saved {total:,} observations to {args.output}.", flush=True)


if __name__ == "__main__":
    main()
