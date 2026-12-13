#!/usr/bin/env python3
"""
Extract raw NCEP/NCAR Reanalysis 1 monthly-mean 10 m wind speed at the single
grid point nearest BATS (31.67N, 64.17W = 295.83E), for interannual variability.
 
Source: ncep.reanalysis.derived/surface_gauss/wspd.10m.mon.mean.nc
        (T62 Gaussian grid, ~1.9 deg; monthly mean of 6-hourly wind speed)
 
Outputs:
  bats_wspd10m_mon_<START>_<END>.nc    single-point series + provenance
  bats_wspd10m_mon_<START>_<END>.csv   two columns: decyear, wspd (m/s)
  bats_wspd10m_mon_<START>_<END>.ads2  fixed-width ADSN file for the legacy
                                       spline/harmonic program (same layout as
                                       S-BATS_Raw.ads2)
"""
import hashlib
import math
import os
import shutil
import time
import urllib.error
import urllib.request
import pandas as pd
import xarray as xr
from datetime import datetime, timezone
 
# The source file is downloaded once and read locally afterwards (avoids PSL rate limits,
# and keeps the exact file used). Delete LOCAL_FILE to force a fresh download.
LOCAL_FILE = "wspd.10m.mon.mean.nc"
DOWNLOAD_URLS = [
    "https://downloads.psl.noaa.gov/Datasets/ncep.reanalysis.derived/surface_gauss/wspd.10m.mon.mean.nc",
    "https://psl.noaa.gov/thredds/fileServer/Datasets/ncep.reanalysis.derived/surface_gauss/wspd.10m.mon.mean.nc",
]
URL = DOWNLOAD_URLS[0]   # recorded as the source in the outputs
 
# Period to extract (record starts Jan 1948). Widen for longer interannual records.
START, END = "1981-01", "2030-12"
 
# BATS site; lon converted to 0-360E to match the grid
SITE_LAT, SITE_LON = 31.67, 360 - 64.17
 
# ---------------------------------------------------------------------------
# ADSN output settings (layout copied from S-BATS_Raw.ads2)
# ---------------------------------------------------------------------------
ADSN_EXT = "ads2"          # extension of the example file
ADSN_CRUISE = "WND"        # 2nd header field ("DIC" in the example)
ADSN_SHIP, ADSN_SRC = "unkwn", "bt"   # last two header fields, as in the example
ADSN_DEPTH = 10.0          # level depth/height written for each station (example's single-level stations use 10.0)
ADSN_BOTTOM = 10.0         # "bottom depth" field (example uses 10.0)
ADSN_VALUE_COL = 0         # which of the 12 value columns holds wind speed (0 = first, the temperature slot)
# Dates: "legacy" = the 12 fixed dates the example uses every year (365/12-day spacing);
#        "midmonth" = 15th of each month
ADSN_DATE_MODE = "legacy"
LEGACY_MMDD = ["0101", "0130", "0302", "0401", "0502", "0601",
               "0701", "0801", "0831", "1001", "1031", "1201"]
MISSING, FLAG_GOOD, FLAG_MISSING = -99.99, 2, -9
 
# Fixed-width formats, verified to reproduce S-BATS_Raw.ads2 byte for byte
HDR_FMT = ('"header"{cruise:>5s}{stn:7d}{nlev:4d} {date:6s}{lat:8.2f}{lon:8.2f}'
           '{bot:9.1f}{zmin:9.1f}{zmax:9.1f}{ship:>6s}{src:>3s}')
VAL_W = [7, 8, 8, 8, 8, 8, 7, 8, 7, 7, 7, 7]   # widths of the 12 value columns
VAL_P = [2, 3, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2]   # decimals of the 12 value columns
 
 
def adsn_row(bottle, cast, depth, vals, flags):
    s = f"{bottle:3d}{cast:4d}{depth:6.1f}"
    s += "".join(f"{v:{w}.{p}f}" for v, w, p in zip(vals, VAL_W, VAL_P))
    return s + " " + "".join(f"{f:2d}" for f in flags)
 
 
def write_adsn(path, times, values, lat, lon_east):
    """Write one single-level station per month in the legacy ADSN layout."""
    lon_west = 360.0 - lon_east          # example stores longitude as positive degrees West
    names = ["dummy"] * 12
    units = ["[]"] * 12
    names[ADSN_VALUE_COL], units[ADSN_VALUE_COL] = "wind speed", "[m/s]"
 
    lines = [
        '"header", cruise, station number, number of levels, date, latitude, longitude, '
        'bottom depth, minimum depth, maximum depth, ship, data source (converted by wind_get.py)',
        " bottle, cast, depth," + ",".join(f"{n:<12s}" for n in names) + ", flags",
        " , ,[m]," + ",".join(f"{u:<12s}" for u in units) + ",",
    ]
    for stn, (t, v) in enumerate(zip(times, values), start=1):
        mmdd = LEGACY_MMDD[t.month - 1] if ADSN_DATE_MODE == "legacy" else f"{t.month:02d}15"
        date = f"{t.year % 100:02d}{mmdd}"
        lines.append(HDR_FMT.format(cruise=ADSN_CRUISE, stn=stn, nlev=1, date=date,
                                    lat=lat, lon=lon_west, bot=ADSN_BOTTOM,
                                    zmin=ADSN_DEPTH, zmax=ADSN_DEPTH,
                                    ship=ADSN_SHIP, src=ADSN_SRC))
        vals = [MISSING] * 12
        flags = [FLAG_MISSING] * 12
        if not math.isnan(v):
            vals[ADSN_VALUE_COL], flags[ADSN_VALUE_COL] = float(v), FLAG_GOOD
        lines.append(adsn_row(1, 1, ADSN_DEPTH, vals, flags))
 
    with open(path, "w", newline="\n") as f:
        f.write("\n".join(lines) + "\n")
 
 
def download(path, urls, tries=4):
    """Download once to `path`; back off and retry on HTTP 429 (rate limit)."""
    if os.path.exists(path):
        print(f"Using existing local file {path}")
        return
    for url in urls:
        for attempt in range(1, tries + 1):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (wind_get.py)"})
                with urllib.request.urlopen(req, timeout=300) as r, open(path + ".part", "wb") as f:
                    shutil.copyfileobj(r, f)
                os.replace(path + ".part", path)
                print(f"Downloaded {url} -> {path}")
                return
            except urllib.error.HTTPError as e:
                if e.code == 429 and attempt < tries:
                    wait = 120 * attempt
                    print(f"HTTP 429 (rate limited) from {url}; waiting {wait} s before retry {attempt + 1}/{tries}")
                    time.sleep(wait)
                    continue
                print(f"HTTP {e.code} from {url}; trying next source")
                break
            except urllib.error.URLError as e:
                print(f"Could not reach {url} ({e.reason}); trying next source")
                break
    raise RuntimeError("Download failed from all sources; wait a while (rate limit) and rerun, "
                       f"or download the file manually and save it as {path}")
 
 
download(LOCAL_FILE, DOWNLOAD_URLS)
with open(LOCAL_FILE, "rb") as f:
    sha256 = hashlib.sha256(f.read()).hexdigest()
 
ds = xr.open_dataset(LOCAL_FILE)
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
    "source_file": LOCAL_FILE,
    "source_sha256": sha256,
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
 
# ADSN for the legacy program (two-digit years: keep the record within one century)
if t.year.max() - t.year.min() >= 100:
    raise ValueError("ADSN dates use two-digit years; the period must span < 100 years")
write_adsn(f"bats_wspd10m_{tag}.{ADSN_EXT}", t, pt.values, glat, glon)
 
print(f"Grid point used: {glat:.4f}N, {glon:.4f}E")
print(f"{len(out)} months written -> bats_wspd10m_{tag}.csv / .{ADSN_EXT}")
 