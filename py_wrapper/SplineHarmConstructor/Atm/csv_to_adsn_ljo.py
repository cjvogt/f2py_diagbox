#!/usr/bin/env python3
"""
Convert Scripps CO2 Program La Jolla Pier (LJO) daily flask CSVs into the
default 12-tracer ADS format read by getdata_adsn.F (no -D option), i.e. the
same layout as S-BATS_Raw.ads2.
 
Each sampling day becomes one "station" with a single level at z = 0 m:
    station header : format 9000  A9,1x,A5,1x,I4,1x,I3,1x,A6,1x,F7.2,1x,F7.2,
                                  1x,3(F8.1,1x),A5,1x,A2
    data line      : format 9100  I3,1x,I3,1x,F5.0,1x,F6.2,1x,F7.3,1x,F7.2,1x,
                                  F7.2,1x,F7.2,1x,F7.2,1x,F6.2,1x,F7.2,
                                  4(1x,F6.2),1x,12(I2)
 
Tracer slots used (tracer.h default list):
    6  pCO2_ocean [ppm]      <- atmospheric CO2 (ppm, SIO '12' scale)
    7  delta_13C  [per mil]  <- d13C-CO2 (per mil, Scripps isotope scale)
All other slots are blanknine (-99.99) with flag -9.
 
Flags follow the convention of the BATS file: 2 = good, -9 = missing.
Scripps flags <= 0 are "accepted" -> 2. Scripps flags > 0 are "rejected" ->
value blanked, flag -9 (or kept with flag 1 if --keep-rejected is given, so
that flaglevsel = 2 still excludes them). Days on which neither tracer
survives are not written at all.
 
Usage:
    python3 csv_to_adsn_ljo.py daily_flask_co2_isotopes_ljo.csv out.ads2 \
        [--merge daily_merge_co2_ljo.csv] [--co2-from iso|merge] \
        [--keep-rejected] [--start-year 1983] [--end-year 2100] \
        [--detrend DEG] [--t-ref 1990] [--d13c-slot 7|2]
 
With --detrend the values written are data minus a smooth polynomial trend, so
that a hayr/norder=7 harmfit gives unbiased seasonal coefficients and splinefit
fits only the anomalies. make_model_spline.py adds the trend back afterwards.
"""
import argparse
import math
import re
import sys
 
BLANK = -99.99
HDR = '"header"'
NTRA = 12
SLOT_CO2 = 6   # 1-based tracer index
SLOT_D13C = 7
 
# field widths/decimals for the 12 tracers in format 9100 (default ADS)
TRA_FMT = [(6, 2), (7, 3), (7, 2), (7, 2), (7, 2), (7, 2),
           (6, 2), (7, 2), (6, 2), (6, 2), (6, 2), (6, 2)]
 
 
def ffmt(v, w, d):
    s = f"{v:{w}.{d}f}"
    if len(s) > w:
        raise ValueError(f"value {v} does not fit F{w}.{d}")
    return s
 
 
def read_scripps(path):
    """Return (column names, list of row dicts) from a Scripps daily CSV."""
    names, rows = None, []
    with open(path, newline="") as fh:
        for line in fh:
            s = line.strip()
            if names is None and s.startswith('"') and "Sample" in s and "FGC" in s:
                names = [c.strip() for c in s.strip('"').split(",")]
                continue
            if re.match(r"^\d{4}-\d{2}-\d{2},", s):
                if names is None:
                    sys.exit(f"{path}: data before column header")
                vals = [v.strip() for v in s.split(",")]
                if len(vals) != len(names):
                    sys.exit(f"{path}: column count mismatch in line: {s}")
                rows.append(vals)
    if names is None:
        sys.exit(f"{path}: column header not found")
    # first four columns are all called 'Sample'/'Excel' -> name them
    names[0:4] = ["date", "time", "excel", "decyear"]
    return names, [dict(zip(names, r)) for r in rows]
 
 
def num(s):
    try:
        v = float(s)
    except ValueError:
        return math.nan
    return v
 
 
def accept(value, flag, keep_rejected):
    """Map Scripps value/flag -> (value, ADS flag)."""
    if math.isnan(value):
        return BLANK, -9
    f = int(flag)
    if f <= 0:
        return value, 2
    if keep_rejected:
        return value, 1
    return BLANK, -9
 
 
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("iso_csv", help="daily_flask_co2_isotopes_ljo.csv")
    ap.add_argument("out", help="output .ads2 file")
    ap.add_argument("--merge", help="daily_merge_co2_ljo.csv (optional)")
    ap.add_argument("--co2-from", choices=["iso", "merge"], default="iso",
                    help="which file supplies CO2 values/flags (default: iso, newer archive)")
    ap.add_argument("--keep-rejected", action="store_true",
                    help="write rejected values with flag 1 instead of blanking them")
    ap.add_argument("--start-year", type=int, default=0)
    ap.add_argument("--end-year", type=int, default=9999)
    ap.add_argument("--cruise", default="LJO", help="5-char cruise id (default LJO)")
    ap.add_argument("--lat", type=float, default=32.87)
    ap.add_argument("--lon", type=float, default=117.26,
                    help="longitude; default 117.26 uses the W-positive sign of the BATS file")
    ap.add_argument("--ship", default="unkwn")
    ap.add_argument("--source", default="fl")
    ap.add_argument("--detrend", type=int, metavar="DEG",
                    help="remove a polynomial trend of this degree (fitted jointly with "
                         "3 annual harmonics) and write its coefficients to OUT.trend")
    ap.add_argument("--t-ref", type=float, default=1990.0,
                    help="reference year for the trend polynomial (default 1990)")
    ap.add_argument("--d13c-slot", type=int, choices=[2, 7], default=7,
                    help="tracer slot for d13C: 7 = delta_13C (F6.2, default), "
                         "2 = salinity slot (F7.3, keeps 3 decimals)")
    a = ap.parse_args()
 
    _, iso = read_scripps(a.iso_csv)
    co2_src = {(r["date"], r["time"]): r for r in iso}
    if a.merge:
        _, mrg = read_scripps(a.merge)
        mkeys = {(r["date"], r["time"]): r for r in mrg}
        missing = [k for k in mkeys if k not in co2_src]
        nflag = sum(1 for k, r in mkeys.items() if k in co2_src
                    and r["FGC"] != co2_src[k]["FGC"])
        nval = sum(1 for k, r in mkeys.items() if k in co2_src
                   and r["Cx"] != co2_src[k]["CO2"])
        print(f"merge file: {len(mkeys)} days, {len(missing)} not in isotope file, "
              f"{nval} CO2 values and {nflag} CO2 flags differ from isotope file",
              file=sys.stderr)
        if a.co2_from == "merge":
            co2_src = {k: {"CO2": r["Cx"], "FGC": r["FGC"]} for k, r in mkeys.items()}
    elif a.co2_from == "merge":
        sys.exit("--co2-from merge needs --merge")
 
    cruise = a.cruise[:5].ljust(5)
    out = []
    out.append('"header", cruise, station number, number of levels, date, latitude, '
               'longitude, bottom depth, minimum depth, maximum depth, ship, data source '
               '(converted by csv_to_adsn_ljo.py)')
    out.append(' bottle, cast, depth,temperature ,salinity    ,dummy       ,dummy       '
               ',dummy       ,CO2_atm     ,d13C_CO2    ,dummy       ,dummy       ,dummy'
               '       ,dummy       ,dummy       , flags')
    out.append(' , ,[m],[deg C]     ,[psu]       ,[]          ,[]          ,[]          '
               ',[ppm]       ,[per mil]   ,[]          ,[]          ,[]          ,[]'
               '          ,[]          ,')
 
    # ---- pass 1: select accepted values -------------------------------
    recs = []
    seen = set()
    for r in iso:
        y = int(r["date"][:4])
        if not (a.start_year <= y <= a.end_year):
            continue
        key = (r["date"], r["time"])
        c = co2_src.get(key)
        co2, fco2 = (accept(num(c["CO2"]), c["FGC"], a.keep_rejected)
                     if c else (BLANK, -9))
        d13, fd13 = accept(num(r["13C-CO2"]), r["FG3"], a.keep_rejected)
        if fco2 == -9 and fd13 == -9:
            continue
        if r["date"] in seen:
            sys.exit(f"two samples on {r['date']}: YYMMDD cannot distinguish them")
        seen.add(r["date"])
        recs.append({"date": r["date"], "t": float(r["decyear"]),
                     "co2": [co2, fco2], "d13": [d13, fd13]})
    if len(recs) > 5000:
        sys.exit("more than nstamax=5000 stations")
 
    # ---- optional: remove a polynomial trend ----------------------------
    trend_lines = []
    if a.detrend is not None:
        for name in ("co2", "d13"):
            good = [(q["t"], q[name][0]) for q in recs if q[name][1] == 2]
            p = fit_trend([g[0] for g in good], [g[1] for g in good],
                          a.detrend, a.t_ref)
            for q in recs:
                if q[name][1] != -9:
                    q[name][0] = q[name][0] - eval_trend(p, q["t"], a.t_ref)
            trend_lines.append(f"{'pco2a' if name == 'co2' else 'dc13a'} "
                               f"{a.t_ref:.4f} {a.detrend:d} "
                               + " ".join(f"{v:.10e}" for v in p))
        tfile = a.out + ".trend"
        with open(tfile, "w") as fh:
            fh.write("# trend(t) = sum_k p_k * (t - t_ref)**k , t in decimal years\n"
                     "# fitted jointly with mean + 3 annual harmonics to accepted data,\n"
                     "# then subtracted from the values written to " + a.out + "\n"
                     "# variable  t_ref  degree  p_0 ... p_degree\n")
            fh.write("\n".join(trend_lines) + "\n")
        print(f"trend removed (degree {a.detrend}, t_ref {a.t_ref}); "
              f"coefficients in {tfile}", file=sys.stderr)
 
    # ---- pass 2: write ADS ----------------------------------------------
    nsta = nco2 = nd13 = 0
    for q in recs:
        nsta += 1
        nco2 += q["co2"][1] != -9
        nd13 += q["d13"][1] != -9
        d = q["date"]
        yymmdd = d[2:4] + d[5:7] + d[8:10]
        out.append(f'{HDR:<9} {cruise} {nsta:4d} {1:3d} {yymmdd} '
                   f'{ffmt(a.lat, 7, 2)} {ffmt(a.lon, 7, 2)} '
                   f'{ffmt(0.0, 8, 1)} {ffmt(0.0, 8, 1)} {ffmt(0.0, 8, 1)} '
                   f'{a.ship[:5]:<5} {a.source[:2]:<2}')
        tra = [BLANK] * NTRA
        flg = [-9] * NTRA
        tra[SLOT_CO2 - 1], flg[SLOT_CO2 - 1] = q["co2"]
        tra[a.d13c_slot - 1], flg[a.d13c_slot - 1] = q["d13"]
        if tra[1] == BLANK:
            tra[1] = -99.990
        fields = " ".join(ffmt(v, w, dd) for v, (w, dd) in zip(tra, TRA_FMT))
        flags = "".join(f"{f:2d}" for f in flg)
        out.append(f"{1:3d} {1:3d} {ffmt(0.0, 5, 1)} {fields} {flags}")
 
    with open(a.out, "w") as fh:
        fh.write("\n".join(out) + "\n")
    print(f"wrote {a.out}: {nsta} stations, {nco2} CO2 values (tracer {SLOT_CO2}), "
          f"{nd13} d13C values (tracer {a.d13c_slot}), "
          f"{recs[0]['date'] if recs else '-'} .. {recs[-1]['date'] if recs else '-'}",
          file=sys.stderr)
 
 
def fit_trend(t, y, deg, t_ref):
    """Joint least-squares fit of poly(deg) + 3 annual harmonics (same phase
    convention as the model's harmonic(): time-1900, sin then cos).
    Returns only the polynomial coefficients p_0..p_deg."""
    import numpy as np
    t = np.asarray(t); y = np.asarray(y)
    x = t - 1900.0
    cols = [(t - t_ref) ** k for k in range(deg + 1)]
    for k in (1, 2, 3):
        cols += [np.sin(2 * np.pi * k * x), np.cos(2 * np.pi * k * x)]
    co, *_ = np.linalg.lstsq(np.column_stack(cols), y, rcond=None)
    return [float(v) for v in co[:deg + 1]]
 
 
def eval_trend(p, t, t_ref):
    return sum(c * (t - t_ref) ** k for k, c in enumerate(p))
 
 
 
 
if __name__ == "__main__":
    main()
 