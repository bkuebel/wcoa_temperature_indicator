# NDBC water temperature download

`download_ndbc_temperature.py` downloads the available water temperature
(`WTMP`) observations in NDBC's standard meteorological files for a station.
It requires Python with `pandas`, `numpy`, `xarray`, and `netCDF4`, plus
`curl` and an internet connection.

Run from the directory containing the script:

```bash
python download_ndbc_temperature.py --station 46041
```

By default this writes `ndbc_46041_temperature.nc` in the current working
directory. Choose another filename or save CSV instead:

```bash
python download_ndbc_temperature.py --station 46041 --output ../data/ndbc_46041.nc
python download_ndbc_temperature.py --station 46041 --format csv
python download_ndbc_temperature.py --station 46041 --output ../data/ndbc_46041.csv
```

`--station` accepts another NDBC station ID. The `--format` choices are
`netcdf` and `csv`; if both `--format` and `--output` are given, the format
must match the filename extension. Use `--help` to see the options.

The script uses the files listed on the station's NDBC history page: annual
historical files and available monthly quality-controlled files, plus the
recent real-time file. At matching timestamps it prefers annual data, then
monthly data, then real-time. The output's `source` field records which was
used. Missing temperatures are retained as missing, not filled from a lower
priority source; observations are sorted by UTC time.

Temperature is in degrees Celsius. The files do not provide per-observation
temperature QC flags or sensor depth, and the script does not add either.
NDBC describes real-time observations as automatically quality checked and
historical observations as post-processed. Check the station's deployment
metadata for sensor depth and changes over time.

The script fetches the source files each run; it does not create a cache. It
only replaces the output after a successful download and write. Coverage
depends on the data NDBC currently publishes; missing station periods remain
gaps.

Source: [NDBC measurement descriptions](https://www.ndbc.noaa.gov/faq/measdes.shtml).
