# === description ====
#
# Builds heading priors for the Mangum testbed, in four variants that differ in
# WHICH EXTERNAL INPUTS THEY CONSUME. The distinction is not cosmetic: a fireline
# speed estimate that was built from wind speed cannot afterwards be used as the
# response in an analysis of how wind speed affects fireline speed. See
# docs/causal_dag for the full argument; the short version is in the table.
#
#   mode       wind dir   wind speed   slope    safe as response vs wind speed?
#   -------    --------   ----------   -----    -------------------------------
#   none          -           -          -      yes (no external input at all)
#   slope         -           -         yes     yes (terrain is not weather)
#   winddir      yes          -         yes     conditionally - wind direction
#                                               and speed are correlated
#   full         yes         yes        yes     NO - directly circular
#
# "winddir" deliberately combines wind and slope with a FIXED wind weight. The
# physically natural thing is to weight wind by its speed, but that would let
# wind speed set the heading direction, reintroducing the dependency through a
# side door.
#
# Outputs (to the Mangum data dir):
#   terrain.npz - slope (deg) and the unit upslope vector on the fire grid
#   priors.npz  - per-mode heading rasters. "slope" is constant in time; the
#                 wind modes carry one (e, n) pair per annulus index.
#
# usage: python mangum_priors.py [data_dir] [kaibab_dir]

import json
import os
import sys
from pathlib import Path

import numpy as np
from osgeo import gdal

import fv_common as fc

gdal.UseExceptions()

DATA = (sys.argv[1] if len(sys.argv) > 1 else
        str(Path.home() / "Documents/westwide_treatment_effects/derived_data/fireline_vectors/mangum"))
KAIBAB = sys.argv[2] if len(sys.argv) > 2 else str(Path.home() / "Documents/kaibab")

# --- prior shape constants (documented so they can be challenged) ---
TAN_REF = 0.50     # slope at which the terrain push reaches tanh(1) = 0.76 of max
S_MAX = 0.55       # most eccentricity we will ever attribute to slope alone
W_FIX = 1.00       # fixed wind weight for "winddir": independent of wind speed
E_CAP = 0.90       # never hand the optimiser a prior at the parameterisation wall

meta = json.load(open(os.path.join(DATA, "meta.json")))
gt = meta["geotransform"]
CELL = float(meta["cell"])
H, W = meta["shape"]
countdown = np.load(os.path.join(DATA, "countdown.npy"))
idx, times = fc.countdown_to_idx(countdown)
wind = np.load(os.path.join(DATA, "wind_uv.npy"))
K = int(idx.max())


# === terrain ===
dem_path = os.path.join(KAIBAB, "raw", "dem_roi.tif")
dem_ds = gdal.Warp("", dem_path, format="MEM", dstSRS="EPSG:%d" % meta["epsg"],
                   xRes=CELL, yRes=CELL, resampleAlg="average",
                   outputBounds=(gt[0], gt[3] + gt[5] * H, gt[0] + gt[1] * W, gt[3]))
dem = dem_ds.GetRasterBand(1).ReadAsArray().astype(np.float64)
nd = dem_ds.GetRasterBand(1).GetNoDataValue()
if nd is not None:
    dem[dem == nd] = np.nan

# gradient of elevation; row index increases southward, so north = -d/drow
dz_drow, dz_dcol = np.gradient(dem, CELL)
up_e, up_n = dz_dcol, -dz_drow              # points toward increasing elevation
grade = np.hypot(up_e, up_n)                # rise over run
slope_deg = np.degrees(np.arctan(grade))
ue, un = fc.unit(up_e, up_n)
flat = ~np.isfinite(ue) | (grade < 1e-6)
ue[flat], un[flat] = 0.0, 0.0

burned = idx > 0
sl_ok = np.isfinite(slope_deg) & burned
print("slope on burned ground: median %.1f deg, p90 %.1f deg, coverage %.1f%%"
      % (np.median(slope_deg[sl_ok]), np.percentile(slope_deg[sl_ok], 90),
         100 * sl_ok.sum() / burned.sum()))
np.savez_compressed(os.path.join(DATA, "terrain.npz"),
                    slope_deg=slope_deg.astype(np.float32),
                    up_e=ue.astype(np.float32), up_n=un.astype(np.float32))

# terrain push: saturating in steepness, so cliffs do not dominate
phi_s = S_MAX * np.tanh(grade / TAN_REF)
phi_s[~np.isfinite(phi_s)] = 0.0


def lb_from_wind(speed_ms):
    """Alexander (1985) length-to-breadth from 10 m open wind, speed in m/s.
    NOTE: the WindNinja fields are most likely 20 ft (6.1 m) winds, so this
    slightly understates the 10 m wind and therefore the eccentricity. Only the
    'full' mode depends on this, and that mode is not recommended for the
    wind-speed analysis anyway."""
    u_kmh = np.clip(speed_ms, 0, None) * 3.6
    return 1.0 + 8.729 * (1.0 - np.exp(-0.030 * u_kmh)) ** 2.155


def ecc_from_lb(lb):
    lb = np.maximum(lb, 1.0 + 1e-9)
    return np.sqrt(1.0 - 1.0 / lb ** 2)


# === the four variants ===
out = {}

# 1. slope only - no weather input whatsoever, constant across intervals
out["slope_e"], out["slope_n"] = ue.astype(np.float32), un.astype(np.float32)

wu, wv = wind[0], wind[1]
wspd = np.hypot(wu, wv)
w_e, w_n = fc.unit(wu, wv)
calm = ~np.isfinite(w_e)
w_e = np.where(calm, 0.0, w_e)
w_n = np.where(calm, 0.0, w_n)

# 2. wind direction + slope, fixed wind weight (no speed anywhere)
vx = W_FIX * w_e + phi_s * ue
vy = W_FIX * w_n + phi_s * un
de, dn = fc.unit(vx, vy)
out["winddir_e"] = np.nan_to_num(de).astype(np.float32)
out["winddir_n"] = np.nan_to_num(dn).astype(np.float32)

# 3. full: wind speed sets the wind push, slope adds its own; magnitude kept
e_w = ecc_from_lb(lb_from_wind(wspd))
fx = e_w * w_e + phi_s * ue
fy = e_w * w_n + phi_s * un
mag = np.minimum(np.hypot(fx, fy), E_CAP)
fe, fn = fc.unit(fx, fy)
out["full_e"] = np.nan_to_num(fe * mag).astype(np.float32)
out["full_n"] = np.nan_to_num(fn * mag).astype(np.float32)

np.savez_compressed(os.path.join(DATA, "priors.npz"), **out)

# === report what each prior claims, per interval ===
print("\n%5s %8s %11s %11s %11s %9s"
      % ("idx", "cells", "wind brg", "slope brg", "winddir brg", "full |b|"))
for k in range(1, K + 1):
    m = (idx == k) & np.isfinite(wu)
    if m.sum() < 200:
        continue
    b = lambda e, n: np.degrees(np.arctan2(np.nanmean(e[m]), np.nanmean(n[m]))) % 360
    print("%5d %8d %11.1f %11.1f %11.1f %9.2f"
          % (k, m.sum(), b(w_e, w_n), b(ue, un), b(de, dn),
             float(np.nanmedian(np.hypot(out["full_e"], out["full_n"])[m]))))

ang = fc.angdiff(w_e, w_n, ue, un)
mm = burned & np.isfinite(ang) & (wspd > 1.0) & (grade > 0.02)
print("\nwind heading vs upslope heading: median %.0f deg apart (%d cells)"
      % (np.median(ang[mm]), mm.sum()))
print("median slope-only eccentricity on burned ground: %.2f" % np.median(phi_s[burned]))
print("median full-mode eccentricity:                   %.2f"
      % np.nanmedian(np.hypot(out["full_e"], out["full_n"])[burned]))
print("wrote terrain.npz and priors.npz to " + DATA)
