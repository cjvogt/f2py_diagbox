#!/usr/bin/env python3
"""
plot_harm_spline.py - plot harmonic-fit coefficients from harm_coeff.h
against spline files (spline_data.<Var>Test).

The harmonic fit is evaluated as

    f(t) = c1 + c2 sin(2pi t) + c3 cos(2pi t)
              + c4 sin(4pi t) + c5 cos(4pi t)
              + c6 sin(6pi t) + c7 cos(6pi t)        (t in decimal years)

Coefficients are read directly from the Fortran include file, honouring the
#ifdef / #elif / #else branches, so the plot always uses exactly what the
model compiles with for a given CPP flag.

Spline files are two whitespace-separated columns: decimal year, value.
If the spline is an anomaly about the harmonic (mean ~ 0), the script adds it
to the harmonic to rebuild the full series; if it is an absolute series it is
plotted as is. This is auto-detected and can be forced with --mode.

Examples
--------
  python plot_harm_spline.py harm_coeff.h spline_data.MLDTest
  python plot_harm_spline.py harm_coeff.h spline_data.*Test --branch BERM_BATS_EXT
  python plot_harm_spline.py harm_coeff.h spline_data.MLDTest --compare BERM_BATS_EXT default
  python plot_harm_spline.py harm_coeff.h spline_data.MLDTest --start 2000 --end 2005
  python plot_harm_spline.py harm_coeff.h --list            # show branches/variables
"""

import argparse
import math
import os
import re
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

# --------------------------------------------------------------------------
# spline-file suffix  ->  (Fortran array name, label, unit)
# taken from the comments in the BERM_BATS_EXT branch of harm_coeff.h
# --------------------------------------------------------------------------
SUFFIX_MAP = {
    "TempTest":  ("c_temp",   "Mixed-layer temperature",       "°C"),
    "SalTest":   ("c_sal",    "Mixed-layer salinity",          "psu"),
    "sdicTest":  ("c_sdic",   "Mixed-layer normalized DIC",    "µmol kg⁻¹"),
    "salkTest":  ("c_salk",   "Mixed-layer normalized Alk",    "µmol kg⁻¹"),
    "dc13Test":  ("c_dc13",   "Mixed-layer δ¹³C",              "‰"),
    "fco2Test":  ("c_fco2_o", "Mixed-layer fCO₂",              "ppm"),
    "CO2aTest":  ("c_pco2a",  "Atmospheric pCO₂",              "ppm"),
    "d13CaTest": ("c_dc13a",  "Atmospheric δ¹³C",              "‰"),
    "MLDTest":   ("c_h",      "Mixed-layer depth",             "m"),
    "dcdzTest":  ("c_dCdz",   "dC/dz",                         "µmol kg⁻¹ m⁻¹"),
    "kzTest":    ("c_kz_var", "Seasonally varying Kz",         "m² s⁻¹"),
    "WindTest":    ("c_ws",     "Wind speed",                    "m s⁻¹"),
}
NAME_INFO = {v[0].lower(): (v[1], v[2]) for v in SUFFIX_MAP.values()}

# --------------------------------------------------------------------------
# legacy spline files (the set the model lists under "--SPLINE: chosen spline
# files") -> Fortran array name.  Matched on the file's basename.
# NOTE: the model's own listing pairs sdic with the *salk* file and salk with
# the *sdic* file; here each file is paired with the variable in its name.
# --------------------------------------------------------------------------
LEGACY_MAP = {
    "spline_data.sdic_berm_bats_020501":     "c_sdic",
    "spline_data.salk_berm_bats_020501":     "c_salk",
    "spline_data.dc13_berm_bats_020501":     "c_dc13",
    "spline_data.temp_berm_bats_020501":     "c_temp",
    "spline_data.sal_berm_bats_020501":      "c_sal",
    "spline_data.pco2_berm_bats_020501":       "c_fco2_o",
    "ws_ncep_monthly_spline.out":              "c_ws",
    "mld_ts_stas_bats_1-156_res_spline.out":   "c_h",
    "spline_atmdc13_ljo_bme.out":              "c_dc13a",
    "spline_atmco2_ljo_bme.out":               "c_pco2a",
    "kz_spl_stas_83-99.dat":                   "c_kz_var",
    "ddicdz_bats_1-156_res_spline.out":        "c_dCdz",
}
 
# which coefficient branch each map belongs to by default
MAP_DEFAULT_BRANCH = {"ext": "BERM_BATS_EXT", "legacy": "default"}
 
# known CPP flags in harm_coeff.h; "default" = none defined (#else branch)
KNOWN_BRANCHES = ["BATS_89_93", "BERM_BATS_83_98", "BERM_BATS_EXT", "default"]
 
# palette (dataviz reference instance, light mode)
INK, INK2 = "#191919", "#666666"
GRID, AXIS = "#e7e7e7", "#c2c2c2"
SERIES = ["#257de0", "#f47230", "#00b894", "#6a4ce2", "#ec4647", "#008a17"]
 
 
# ==========================================================================
# Fortran include-file parser
# ==========================================================================
def _cpp_condition(directive_arg, defines):
    """Evaluate the argument of #ifdef/#elif: 'X', 'defined(X)', '!defined(X)'."""
    arg = directive_arg.strip()
    neg = arg.startswith("!")
    if neg:
        arg = arg[1:].strip()
    m = re.fullmatch(r"defined\s*\(\s*(\w+)\s*\)|(\w+)", arg)
    if not m:
        raise ValueError(f"cannot evaluate CPP condition: {directive_arg!r}")
    name = m.group(1) or m.group(2)
    val = name in defines
    return (not val) if neg else val
 
 
def _active_lines(lines, defines):
    """Yield source lines that survive the C preprocessor for `defines`."""
    stack = []  # entries: [parent_active, this_branch_active, any_branch_taken]
    active = True
    for raw in lines:
        s = raw.strip()
        if s.startswith("#"):
            tok = s[1:].split(None, 1)
            d = tok[0] if tok else ""
            arg = tok[1] if len(tok) > 1 else ""
            if d in ("ifdef", "ifndef", "if"):
                cond = _cpp_condition(arg, defines)
                if d == "ifndef":
                    cond = not cond
                stack.append([active, cond, cond])
                active = active and cond
            elif d == "elif":
                parent, _, taken = stack[-1]
                cond = (not taken) and _cpp_condition(arg, defines)
                stack[-1] = [parent, cond, taken or cond]
                active = parent and cond
            elif d == "else":
                parent, _, taken = stack[-1]
                stack[-1] = [parent, not taken, True]
                active = parent and not taken
            elif d == "endif":
                active = stack.pop()[0]
            continue
        if active:
            yield raw
 
 
def parse_harm_coeff(path, branch):
    """Return {array_name: np.array(7)} for the given CPP branch."""
    defines = set() if branch in (None, "", "default") else {branch}
    with open(path) as fh:
        lines = fh.read().splitlines()
 
    # fixed-form Fortran: drop comment lines, strip inline '!', join continuations
    stmts = []
    for raw in _active_lines(lines, defines):
        if not raw.strip() or raw[:1] in "cC*!":
            continue
        code = raw.split("!", 1)[0].rstrip()
        is_cont = len(code) > 5 and code[:5].strip() == "" and code[5] not in " 0"
        if is_cont and stmts:
            stmts[-1] += " " + code[6:]
        else:
            stmts.append(code)
 
    coeffs = {}
    for st in stmts:
        for name, body in re.findall(r"data\s+(\w+)\s*/([^/]*)/", st, re.I):
            vals = [float(v.strip().lower().replace("d", "e"))
                    for v in body.split(",") if v.strip()]
            coeffs[name.lower()] = np.array(vals)
    return coeffs
 
 
def harmonic(c, t):
    """Evaluate mean + sum_k [a_k sin(2pi k t) + b_k cos(2pi k t)]."""
    t = np.asarray(t, dtype=float)
    out = np.full_like(t, c[0])
    for k in range(1, (len(c) - 1) // 2 + 1):
        w = 2.0 * np.pi * k * t
        out += c[2 * k - 1] * np.sin(w) + c[2 * k] * np.cos(w)
    return out
 
 
def amp_phase(c):
    """Amplitude and month of maximum for each harmonic."""
    rows = []
    for k in range(1, (len(c) - 1) // 2 + 1):
        a, b = c[2 * k - 1], c[2 * k]
        amp = math.hypot(a, b)
        # a sin(w)+b cos(w) = amp cos(w - phi), phi = atan2(a, b); max at w = phi
        tmax = (math.atan2(a, b) / (2 * math.pi * k)) % (1.0 / k)
        rows.append((k, amp, tmax * 12.0))
    return rows
 
 
# ==========================================================================
# helpers
# ==========================================================================
def var_from_filename(path, which="ext"):
    base = os.path.basename(path)
    if which == "legacy":
        name = LEGACY_MAP.get(base)
        if name is None:                         # case-insensitive fallback
            name = next((v for k, v in LEGACY_MAP.items()
                         if k.lower() == base.lower()), None)
        if name is None:
            return None
        label, unit = NAME_INFO[name.lower()]
        return name, label, unit
    suffix = base.split(".")[-1]
    if suffix in SUFFIX_MAP:
        return SUFFIX_MAP[suffix]
    for key, val in SUFFIX_MAP.items():          # case-insensitive fallback
        if key.lower() == suffix.lower():
            return val
    return None
 
 
def load_spline(path):
    # tolerant read: skips header/text lines, uses the first two columns
    d = np.genfromtxt(path, invalid_raise=False, usecols=(0, 1))
    if d.ndim != 2 or d.shape[1] < 2:
        raise ValueError(f"{path}: expected two columns (decimal year, value)")
    d = d[np.all(np.isfinite(d), axis=1)]
    d = d[np.argsort(d[:, 0])]
    return d[:, 0], d[:, 1]
 
 
def style_axes(ax):
    ax.set_facecolor("white")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(AXIS)
    ax.tick_params(colors=INK2, labelsize=9, length=3)
    ax.grid(True, color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    ax.xaxis.label.set_color(INK2)
    ax.yaxis.label.set_color(INK2)
 
 
def summarize(name, c, label, unit):
    print(f"\n{name}  ({label}, {unit})")
    print(f"  mean             : {c[0]: .5g}")
    for k, amp, mmax in amp_phase(c):
        print(f"  harmonic {k} ({12 // k:>2d}-mo): amp {amp: .5g}, max at month {mmax:5.2f}")
 
 
# ==========================================================================
# plotting
# ==========================================================================
def plot_one(spline_path, coeff_sets, args):
    info = var_from_filename(spline_path, args.map)
    if args.var:
        vname = args.var.lower()
        label, unit = NAME_INFO.get(vname, (vname, ""))
    elif info:
        vname, label, unit = info
        vname = vname.lower()          # parser stores names lower-case
    else:
        print(f"\nskipping '{spline_path}': not in the '{args.map}' map "
              f"(use --map, or --var c_xxx)")
        return
 
    t, s = load_spline(spline_path)
    if args.start is not None or args.end is not None:
        lo = args.start if args.start is not None else -np.inf
        hi = args.end if args.end is not None else np.inf
        keep = (t >= lo) & (t <= hi)
        t, s = t[keep], s[keep]
        if t.size == 0:
            sys.exit("No spline points in the requested time window.")
 
    primary = args.branch
    if vname not in coeff_sets[primary]:
        print(f"\nskipping '{spline_path}': {vname} not defined in branch '{primary}'")
        return
    c = coeff_sets[primary][vname]
    if len(c) != 7:
        print(f"warning: {vname} has {len(c)} coefficients (expected 7)")
 
    h = harmonic(c, t)
    if args.sqrt:                      # e.g. wind fit done on ws^2
        h = np.sqrt(np.clip(h, 0, None))
 
    mode = args.mode
    if mode == "auto":
        mode = "anomaly" if abs(np.mean(s)) < 0.25 * max(abs(c[0]), 1e-30) else "absolute"
    full = h + s if mode == "anomaly" else s
    resid = s if mode == "anomaly" else s - h
 
    summarize(vname, c, label, unit)
    print(f"  spline file      : {spline_path}  ({t.size} pts, "
          f"{t[0]:.3f}-{t[-1]:.3f}, treated as {mode})")
    print(f"  residual mean/sd : {resid.mean(): .4g} / {resid.std(): .4g}")
 
    # ------------------------------------------------------------------ figure
    fig = plt.figure(figsize=(13, 8.2), facecolor="white")
    gs = fig.add_gridspec(2, 3, height_ratios=[1.35, 1], hspace=0.38, wspace=0.28)
    ax_ts = fig.add_subplot(gs[0, :])
    ax_an = fig.add_subplot(gs[1, :2], sharex=ax_ts)
    ax_se = fig.add_subplot(gs[1, 2])
    for ax in (ax_ts, ax_an, ax_se):
        style_axes(ax)
 
    tt = np.linspace(t[0], t[-1], max(2000, 40 * int(np.ceil(t[-1] - t[0]))))
    hh = harmonic(c, tt)
    if args.sqrt:
        hh = np.sqrt(np.clip(hh, 0, None))
 
    # (a) full series
    ax_ts.plot(t, full, color=SERIES[0], lw=1.2,
               label="Spline" + (" + harmonic" if mode == "anomaly" else ""))
    ax_ts.plot(tt, hh, color=SERIES[1], lw=2,
               label=f"Harmonic fit ({primary})")
    if args.invert:
        ax_ts.invert_yaxis()
    ax_ts.set_ylabel(f"{label} [{unit}]")
    ax_ts.set_title("(a) Full series", loc="left", fontsize=10, color=INK)
    ax_ts.legend(frameon=False, fontsize=9, labelcolor=INK2, loc="best")
 
    # (b) anomaly / residual
    ax_an.axhline(0, color=AXIS, lw=1)
    ax_an.plot(t, resid, color=SERIES[0], lw=1.0)
    ax_an.set_ylabel(f"Anomaly [{unit}]")
    ax_an.set_xlabel("Year")
    ax_an.set_title("(b) Spline minus harmonic fit", loc="left", fontsize=10, color=INK)
    if args.anom_lim:
        ax_an.set_ylim(-args.anom_lim, args.anom_lim)
 
    # (c) seasonal cycle: folded data + harmonic of each branch
    frac = t - np.floor(t)
    ax_se.scatter(frac * 12, full, s=8, color=SERIES[0], alpha=0.18,
                  edgecolors="none", label="Folded data")
    # monthly median of folded data
    mbins = np.floor(frac * 12).astype(int)
    med = [np.median(full[mbins == m]) if np.any(mbins == m) else np.nan for m in range(12)]
    ax_se.plot(np.arange(12) + 0.5, med, "o", ms=6, color=SERIES[0],
               mec="white", mew=1.5, label="Monthly median")
    yr = np.linspace(0, 1, 366)
    branches = [primary] + [b for b in args.compare if b != primary]
    for i, b in enumerate(branches):
        cb = coeff_sets[b].get(vname)
        if cb is None:
            continue
        yb = harmonic(cb, yr)
        if args.sqrt:
            yb = np.sqrt(np.clip(yb, 0, None))
        ax_se.plot(yr * 12, yb, lw=2, color=SERIES[(i + 1) % len(SERIES)],
                   ls="-" if i == 0 else "--", label=f"Harmonic ({b})")
    ax_se.set_xlim(0, 12)
    ax_se.set_xticks([0.5, 3.5, 6.5, 9.5])
    ax_se.set_xticklabels(["Jan", "Apr", "Jul", "Oct"])
    lo, hi = np.nanpercentile(full, [1, 99])
    pad = 0.1 * (hi - lo)
    ax_se.set_ylim(lo - pad, hi + pad)
    if args.invert:
        ax_se.invert_yaxis()
    ax_se.set_title("(c) Seasonal cycle", loc="left", fontsize=10, color=INK)
    ax_se.legend(frameon=False, fontsize=8, labelcolor=INK2, loc="best")
 
    fig.suptitle(f"{label}: harmonic fit vs spline  ·  {vname}  ·  "
                 f"{os.path.basename(spline_path)}",
                 x=0.06, ha="left", fontsize=12, color=INK)
 
    out = args.out
    if out is None or len(args.splines) > 1:
        stem = os.path.basename(spline_path).replace(".", "_")
        outdir = args.out if (args.out and os.path.isdir(args.out)) else "."
        out = os.path.join(outdir, f"{stem}_{primary}.{args.fmt}")
    fig.savefig(out, dpi=args.dpi, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  wrote            : {out}")
 
    if args.csv:
        csv = os.path.splitext(out)[0] + ".csv"
        np.savetxt(csv, np.column_stack([t, s, h, full]), delimiter=",", fmt="%.6f",
                   header="decimal_year,spline,harmonic,full", comments="")
        print(f"  wrote            : {csv}")
 
 
# ==========================================================================
def main():
    p = argparse.ArgumentParser(
        description="Plot harmonic coefficients from harm_coeff.h against spline files.",
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    p.add_argument("header", help="path to harm_coeff.h")
    p.add_argument("splines", nargs="*", help="spline_data.<Var>Test file(s)")
    p.add_argument("--map", choices=["ext", "legacy"], default="ext",
                   help="spline-file map: 'ext' = spline_data.<Var>Test files; "
                        "'legacy' = the model's original spline files "
                        "(spline_data.*_berm_bats_extended, *_spline.out, ...)")
    p.add_argument("--spline-dir", default="splines",
                   help="where to look for spline files when none are given "
                        "on the command line (default: ./splines)")
    p.add_argument("--branch", default=None,
                   help="CPP flag selecting the coefficient set "
                        f"({', '.join(KNOWN_BRANCHES)}); default follows --map: "
                        "ext -> BERM_BATS_EXT, legacy -> default (#else)")
    p.add_argument("--compare", nargs="*", default=[], metavar="BRANCH",
                   help="extra branches to overlay in the seasonal-cycle panel")
    p.add_argument("--var", help="force Fortran array name, e.g. c_h")
    p.add_argument("--mode", choices=["auto", "anomaly", "absolute"], default="auto",
                   help="is the spline an anomaly about the harmonic or absolute values?")
    p.add_argument("--start", type=float, help="first decimal year to plot")
    p.add_argument("--end", type=float, help="last decimal year to plot")
    p.add_argument("--anom-lim", type=float, help="symmetric y-limit for anomaly panel")
    p.add_argument("--invert", action="store_true",
                   help="invert y-axis (depth-down, handy for MLD)")
    p.add_argument("--sqrt", action="store_true",
                   help="take sqrt of harmonic (if the fit was done on ws^2)")
    p.add_argument("--out", help="output file (single spline) or directory")
    p.add_argument("--fmt", default="png", help="output format when auto-naming")
    p.add_argument("--dpi", type=int, default=150)
    p.add_argument("--csv", action="store_true", help="also write t, spline, harmonic, full")
    p.add_argument("--list", action="store_true",
                   help="print coefficients of every branch and exit")
    args = p.parse_args()
 
    if args.branch is None:
        args.branch = MAP_DEFAULT_BRANCH[args.map]
 
    # no files given: collect the map's files from --spline-dir
    if not args.splines and not args.list:
        if args.map == "legacy":
            cands = [os.path.join(args.spline_dir, f) for f in LEGACY_MAP]
        else:
            cands = sorted(glob.glob(os.path.join(args.spline_dir, "spline_data.*Test")))
        args.splines = [f for f in cands if os.path.isfile(f)]
        for f in cands:
            if not os.path.isfile(f):
                print(f"missing: {f}")
        if not args.splines:
            sys.exit(f"No '{args.map}' spline files found in '{args.spline_dir}'")
        print(f"using {len(args.splines)} '{args.map}' spline files from {args.spline_dir}/")
 
    branches = sorted(set([args.branch] + args.compare + KNOWN_BRANCHES),
                      key=lambda b: KNOWN_BRANCHES.index(b) if b in KNOWN_BRANCHES else 99)
    coeff_sets = {b: parse_harm_coeff(args.header, b) for b in branches}
 
    if args.list or not args.splines:
        for b in branches:
            print(f"\n=== branch: {b} ===")
            for name, c in coeff_sets[b].items():
                print(f"  {name:<9s} " + " ".join(f"{v: .5g}" for v in c))
        if not args.splines:
            return
 
    for f in args.splines:
        plot_one(f, coeff_sets, args)
 
 
if __name__ == "__main__":
    main()
 