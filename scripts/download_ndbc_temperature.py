"""Download available NDBC standard-meteorological water temperatures.

Examples:
    python download_ndbc_temperature.py --station 46041
    python download_ndbc_temperature.py --station 46041 --format csv
    python download_ndbc_temperature.py --station 46041 --output 46041.csv

The script combines NDBC's listed annual historical and quality-controlled
monthly files with its recent real-time file. At matching timestamps annual
data take precedence over monthly data, which take precedence over real-time.
Missing temperature values are retained as missing; no averaging or additional
QC is applied. Times are UTC and temperatures are degrees Celsius.
"""

import argparse
from datetime import datetime, timezone
import gzip
from html.parser import HTMLParser
import io
from pathlib import Path
import re
import subprocess
import tempfile
import time
from urllib.parse import parse_qs, urlparse

import numpy as np
import pandas as pd
import xarray as xr

BASE = "https://www.ndbc.noaa.gov"
TIME_UNITS = "seconds since 1970-01-01 00:00:00"
SOURCE_NAMES = {1: "historical_annual", 2: "quality_controlled_monthly", 3: "real_time"}


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--station", required=True, help="NDBC station ID, e.g. 46041")
    parser.add_argument("--format", choices=("netcdf", "csv"), help="Default: netcdf")
    parser.add_argument("--output", type=Path, help="Output filename ending in .nc, .netcdf, or .csv")
    args = parser.parse_args()
    if not re.fullmatch(r"[A-Za-z0-9]{4,8}", args.station):
        parser.error("--station must be a 4- to 8-character alphanumeric NDBC station ID")
    args.station = args.station.lower()
    if args.output is None:
        args.output = Path(f"ndbc_{args.station}_temperature.{'csv' if args.format == 'csv' else 'nc'}")
    fmt = {".nc": "netcdf", ".netcdf": "netcdf", ".csv": "csv"}.get(args.output.suffix.lower())
    if fmt is None:
        parser.error("--output must end in .nc, .netcdf, or .csv")
    if args.format and args.format != fmt:
        parser.error("--format must match the --output filename extension")
    return args


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.hrefs = []

    def handle_starttag(self, tag, attrs):
        if tag.lower() == "a":
            href = dict(attrs).get("href")
            if href:
                self.hrefs.append(href)


def discover_files(html, station):
    parser = Links()
    parser.feed(html)
    found = {}
    for href in parser.hrefs:
        parsed = urlparse(href)
        if parsed.scheme or parsed.netloc:
            continue
        if parsed.path == "/download_data.php":
            query = parse_qs(parsed.query)
            directory = query.get("dir", [""])[0]
            filename = query.get("filename", [""])[0]
            if not re.fullmatch(r"[A-Za-z0-9_.-]+", filename):
                continue
            path = "/" + directory.lstrip("/") + filename
        else:
            path = parsed.path
        annual = re.fullmatch(rf"/data/historical/stdmet/{re.escape(station)}h\d{{4}}\.txt\.gz", path, re.I)
        monthly = re.fullmatch(rf"/data/stdmet/[A-Za-z]{{3}}/{re.escape(station)}(?:[0-9a-c]\d{{4}})?\.txt(?:\.gz)?", path, re.I)
        if annual or monthly:
            found[path] = 1 if annual else 2
    return [(BASE + path, found[path]) for path in sorted(found)]


def fetch(url, allow_404=False):
    for attempt in range(4):
        result = subprocess.run(
            ["curl", "--silent", "--show-error", "--location", "--connect-timeout", "20",
             "--max-time", "180", "--write-out", "\n%{http_code}", url],
            capture_output=True,
        )
        body, separator, code = result.stdout.rpartition(b"\n")
        status = code.decode("ascii", "replace") if separator else ""
        if result.returncode == 0 and status == "200":
            return body
        if allow_404 and status == "404":
            return None
        detail = result.stderr.decode("utf-8", "replace").strip()
        transient = status in {"429", "500", "502", "503", "504", "000", ""} or (
            status == "200" and result.returncode in {5, 6, 7, 18, 28, 35, 52, 55, 56}
        )
        if not transient or attempt == 3:
            raise RuntimeError(f"Failed to retrieve {url}: HTTP {status}, curl status {result.returncode}: {detail}")
        delay = 5 * 2**attempt
        print(f"Request failed (HTTP {status}, curl {result.returncode}); retrying in {delay}s", flush=True)
        time.sleep(delay)
    raise RuntimeError(f"Failed to retrieve {url}")


def parse_observations(content, url, source):
    if content.startswith(b"\x1f\x8b"):
        content = gzip.decompress(content)
    lines = content.decode("utf-8-sig").splitlines()
    if not lines:
        raise ValueError(f"Empty NDBC file: {url}")
    header = lines[0].lstrip("#").split()
    year_field = "YYYY" if "YYYY" in header else "YY"
    if not {year_field, "MM", "DD", "hh"}.issubset(header):
        raise ValueError(f"Unrecognized time header in {url}: {lines[0]}")
    if "WTMP" not in header:
        print(f"No water temperature field in {url}; skipping.", flush=True)
        return []
    positions = {name: header.index(name) for name in (year_field, "MM", "DD", "hh", "WTMP")}
    minute = header.index("mm") if "mm" in header else None
    records = []
    for number, line in enumerate(lines[1:], 2):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        fields = line.split()
        try:
            year = int(fields[positions[year_field]])
            if year < 100:
                year += 1900 if year >= 70 else 2000
            timestamp = datetime(year, int(fields[positions["MM"]]), int(fields[positions["DD"]]),
                                 int(fields[positions["hh"]]), int(fields[minute]) if minute is not None else 0,
                                 tzinfo=timezone.utc)
            value = fields[positions["WTMP"]]
            missing = value.upper() in {"MM", "NAN"} or bool(re.fullmatch(r"9{2,}(?:\.0+)?", value))
            temperature = np.nan if missing else float(value)
        except (ValueError, IndexError) as exc:
            raise ValueError(f"Invalid record in {url} at line {number}: {line}") from exc
        records.append((timestamp, temperature, source))
    return records


def combine(records):
    if not records:
        raise RuntimeError("No NDBC water temperature records were returned.")
    df = pd.DataFrame(records, columns=["time", "sea_water_temperature", "source"])
    df = df.sort_values(["time", "source"], kind="stable")
    df = df.drop_duplicates("time", keep="first").reset_index(drop=True)
    if df["sea_water_temperature"].notna().sum() == 0:
        raise RuntimeError("NDBC returned records but no non-missing water temperatures.")
    return df


def save(frame, station, path, urls):
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, prefix=f".{path.name}.", suffix=".part", delete=False) as handle:
        temporary = Path(handle.name)
    try:
        if path.suffix.lower() == ".csv":
            export = frame.copy()
            export["time"] = export["time"].dt.strftime("%Y-%m-%dT%H:%M:%SZ")
            export["source"] = export["source"].map(SOURCE_NAMES)
            export.to_csv(temporary, index=False)
        else:
            ds = xr.Dataset(
                data_vars={
                    "sea_water_temperature": ("time", frame["sea_water_temperature"].to_numpy(dtype="float64")),
                    "source": ("time", frame["source"].to_numpy(dtype="int8")),
                },
                coords={"time": frame["time"].dt.tz_localize(None).to_numpy(dtype="datetime64[ns]")},
                attrs={
                    "title": f"NDBC station {station} water temperature",
                    "station_id": station,
                    "source": f"{BASE}/station_history.php?station={station}",
                    "source_file_urls": "\n".join(urls),
                    "history": f"Downloaded {datetime.now(timezone.utc).isoformat()}",
                    "processing": (
                        "Annual historical preferred over monthly quality-controlled over real-time "
                        "at identical timestamps; missing temperatures retained; no additional QC."
                    ),
                    "sensor_depth": "Not supplied in the NDBC standard meteorological files; "
                                    "see station deployment metadata.",
                },
            )
            ds["time"].attrs.update(standard_name="time", axis="T")
            ds["sea_water_temperature"].attrs.update(
                standard_name="sea_water_temperature", long_name="NDBC water temperature",
                units="degree_Celsius",
            )
            ds["source"].attrs.update(
                long_name="NDBC source for each observation",
                flag_values=np.array(list(SOURCE_NAMES), dtype="int8"),
                flag_meanings=" ".join(SOURCE_NAMES.values()),
            )
            try:
                ds.to_netcdf(temporary, engine="netcdf4", encoding={
                    "time": {"units": TIME_UNITS, "calendar": "standard"},
                    "sea_water_temperature": {"zlib": True},
                    "source": {"zlib": True},
                })
            finally:
                ds.close()
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def main():
    args = parse_args()
    history_url = f"{BASE}/station_history.php?station={args.station}"
    page = fetch(history_url)
    files = discover_files(page.decode("utf-8", "replace"), args.station)
    realtime_url = f"{BASE}/data/realtime2/{args.station}.txt"
    records = []
    used_urls = []
    for url, source in files + [(realtime_url, 3)]:
        print(f"Fetching {url}", flush=True)
        data = fetch(url, allow_404=(source == 3))
        if data is None:
            print("No current real-time file available.", flush=True)
            continue
        records.extend(parse_observations(data, url, source))
        used_urls.append(url)
    frame = combine(records)
    save(frame, args.station, args.output, used_urls)
    count = int(frame["sea_water_temperature"].notna().sum())
    print(f"Saved {len(frame):,} observations ({count:,} with temperature) to {args.output}.")
    print(f"Time coverage: {frame['time'].min()} to {frame['time'].max()} (UTC).")


if __name__ == "__main__":
    main()
