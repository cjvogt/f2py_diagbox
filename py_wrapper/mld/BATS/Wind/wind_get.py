#!/usr/bin/env python3
"""
Extract raw NCEP/NCAR Reanalysis 1 monthly-mean 10 m wind speed at the single
grid point nearest BATS (31.67N, 64.17W = 295.83E), for interannual variability.
 
Source: ncep.reanalysis.derived/surface_gauss/wspd.10m.mon.mean.nc
        (T62 Gaussian grid, ~1.9 deg; monthly mean of 6-hourly wind speed)
 
Outputs:
  bats_wspd10m_mon_<START>_<END>.nc   single-point series + provenance
  bats_wspd10m_mon_<START>_<END>.csv  two columns: decyear, wspd (m/s)
"""
import pandas as pd
import xarray as xr
from datetime import datetime, timezone
 
URL = ("https://psl.noaa.gov/thredds/dodsC/Datasets/ncep.reanalysis.derived/"
       "surface_gauss/wspd.10m.mon.mean.nc")
 
# Period to extract (record starts Jan 1948). Widen for longer interannual records.
START, END = "1981-01", "2030-12"
 
# BATS site; lon converted to 0-360E to match the grid
SITE_LAT, SITE_LON = 31.67, 360 - 64.17
 
ds = xr.open_dataset(URL)
wspd = ds["wspd"]
if "level" in wspd.dims:              # some Gaussian files carry a size-1 level (10 m)
    wspd = wspd.isel(level=0)
 
# Single nearest native grid point: no interpolation, values as stored
pt = wspd.sel(lat=SITE_LAT, lon=SITE_LON, method="nearest") \
         .sel(time=slice(START, END)).load()
glat, glon = float(pt.lat), float(pt.lon)
 
# Clean inherited metadata so netCDF4 can write it
sub = pt.to_dataset()
for v in sub.variables.values():
    for k in [k for k in v.attrs if k.startswith("_") or k == "actual_range"]:
        del v.attrs[k]
    v.encoding = {}
 
orig = {k: v for k, v in ds.attrs.items() if not k.startswith("_")}
sub.attrs = {
    "source_url": URL,
    "extracted_utc": datetime.now(timezone.utc).isoformat(),
    "period": f"{START} to {END}",
    "site": f"BATS {SITE_LAT}N {SITE_LON:.2f}E",
    "grid_point": f"{glat:.4f}N {glon:.4f}E (nearest native T62 Gaussian point, no interpolation)",
    "original_global_attrs": repr(orig),
}
 
tag = f"mon_{START[:4]}_{END[:4]}"
sub.to_netcdf(f"bats_wspd10m_{tag}.nc")
 
# CSV: decimal year at mid-month (equal-length months), wind speed in m/s
t = pt["time"].to_index()
out = pd.DataFrame({"decyear": t.year + (t.month - 0.5) / 12, "wspd": pt.values})
out.to_csv(f"bats_wspd10m_{tag}.csv", index=False, float_format="%.4f")
 
print(f"Grid point used: {glat:.4f}N, {glon:.4f}E")
print(f"{len(out)} months written -> bats_wspd10m_{tag}.csv")
 