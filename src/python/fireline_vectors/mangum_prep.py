# === description ====
#
# Builds the Mangum fire testbed (North Kaibab, AZ, June 2020) from the kaibab
# project, which is the one fire available here that has BOTH nested IR
# perimeters and WindNinja wind fields. Pocket has perimeters but no wind, so
# the wind prior could never be tested on it.
#
# Inputs (read-only, from the kaibab project):
#   raw/irPerimsTimed.tif - countdown raster, same convention as this repo's
#                           polygonToRaster.py output (seconds to extinction,
#                           0 outside the fire).
#   wind_out/interval_<j>/wind_field_<n>.tif - WindNinja output, 10 bands. We
#                           use u (east, m/s), v (north, m/s), the per-file
#                           wf_countdown_constant (that field's timestamp), and
#                           mob (the moment of burn of each pixel).
#
# Band convention, verified against the data: "dir" is meteorological (the
# direction the wind blows FROM), while (u, v) is the vector the wind blows
# TOWARD. The fire is pushed along (u, v), so this script uses u/v only and
# ignores dir - using dir directly would flip every arrow 180 degrees.
#
# Interval numbering: the kaibab classify() call bins moment-of-burn by
# ascending countdown, so its interval j is this repo's annulus index 18 - j.
# Verified empirically against each folder's mob range: interval_3 is the last
# perimeter, interval_17 the interior of the first.
#
# The wind rasters are resampled onto the projected grid by direct nearest-cell
# indexing rather than gdal.Warp: the wind fields are mostly nodata (each is
# masked to one thin annulus), and warping a mostly-nodata float raster is where
# resampling quietly turns everything into nodata. Indexing is also faster,
# since the lon/lat -> source-cell mapping is computed once and reused.
#
# Output (to derived_data/fireline_vectors/mangum/):
#   countdown.npy - countdown raster on a projected, square-celled grid
#   wind_uv.npy   - (2, H, W) wind at each pixel's own moment of burn. For every
#                   pixel we pick the wind field whose timestamp is closest to
#                   when that pixel burned, which is sharper than an
#                   interval-mean wind.
#   meta.json     - geotransform, CRS, cell size, perimeter countdown values
#
# usage: python mangum_prep.py [kaibab_dir] [out_dir]

import glob
import json
import os
import sys
from pathlib import Path

import numpy as np
from osgeo import gdal, osr
from scipy import ndimage as ndi

gdal.UseExceptions()

KAIBAB = sys.argv[1] if len(sys.argv) > 1 else str(Path.home() / "Documents/kaibab")
OUT = (sys.argv[2] if len(sys.argv) > 2 else
       str(Path.home() / "Documents/westwide_treatment_effects/derived_data/fireline_vectors/mangum"))

EPSG = 32612      # UTM 12N: the DEM's CRS, and correct for this longitude
CELL = 25.0       # m; close to the ~25 m native spacing of the inputs
DEC = 840         # decimated read size for wind fields (~50 m)
MIN_DEC_CELLS = 500   # below this, re-read that interval at full resolution

os.makedirs(OUT, exist_ok=True)


def band_index(ds):
    return {ds.GetRasterBand(b).GetDescription(): b for b in range(1, ds.RasterCount + 1)}


def read_band(ds, bands, name, n):
    """Read one named band decimated to n x n (n=0 for full resolution)."""
    b = ds.GetRasterBand(bands[name])
    if n:
        return b.ReadAsArray(buf_xsize=n, buf_ysize=n).astype(np.float64)
    return b.ReadAsArray().astype(np.float64)


# === 1. perimeters -> projected, square-celled countdown raster ===
ir_path = os.path.join(KAIBAB, "raw", "irPerimsTimed.tif")
# the source carries a compound CRS (WGS84 + EGM96 height); state the horizontal
# CRS explicitly so the warp is unambiguous.
warped = gdal.Warp("", ir_path, format="MEM", srcSRS="EPSG:4326",
                   dstSRS="EPSG:%d" % EPSG, xRes=CELL, yRes=CELL,
                   resampleAlg="near", targetAlignedPixels=True)
countdown = np.nan_to_num(warped.GetRasterBand(1).ReadAsArray(), nan=0.0).astype(np.int64)
gt = warped.GetGeoTransform()
H, W = countdown.shape

vals = np.unique(countdown[countdown > 0])[::-1]
burned = countdown > 0
print("countdown grid: %d x %d at %.0f m, %d perimeters" % (W, H, CELL, vals.size))
print("  burned cells: %d (%.0f km2)" % (burned.sum(), burned.sum() * CELL ** 2 / 1e6))
np.save(os.path.join(OUT, "countdown.npy"), countdown)

# annulus index k holds the cells whose countdown == vals[k-1]
idx = np.zeros_like(countdown, dtype=np.int32)
for k, v in enumerate(vals, 1):
    idx[countdown == v] = k


# === 2. map every projected cell onto the wind grid, once ===
probe = gdal.Open(sorted(glob.glob(os.path.join(
    KAIBAB, "wind_out", "interval_9", "wind_field_*.tif")))[0])
sgt = probe.GetGeoTransform()
SX, SY = probe.RasterXSize, probe.RasterYSize

src = osr.SpatialReference()
src.ImportFromEPSG(EPSG)
dst = osr.SpatialReference()
dst.ImportFromEPSG(4326)
# ask for lon/lat rather than the EPSG:4326 authority order of lat/lon
for s in (src, dst):
    s.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
tx = osr.CoordinateTransformation(src, dst)

rows, cols = np.nonzero(burned)          # only burned cells ever need wind
east = gt[0] + (cols + 0.5) * gt[1]
north = gt[3] + (rows + 0.5) * gt[5]
pts = tx.TransformPoints(np.column_stack([east, north]).tolist())
pts = np.asarray(pts)
lon, lat = pts[:, 0], pts[:, 1]
print("burned-cell lon %.4f..%.4f lat %.4f..%.4f" % (lon.min(), lon.max(), lat.min(), lat.max()))

# fractional position within the FULL-resolution source grid; a decimated read
# of size n is just this scaled by n / SX.
fcol = (lon - sgt[0]) / sgt[1]
frow = (lat - sgt[3]) / sgt[5]


def sample(arr, n):
    """Nearest-cell sample of a decimated (n x n) source array at the burned
    cells. Returns values plus a validity mask."""
    sc = (n / SX) if n else 1.0
    sr = (n / SY) if n else 1.0
    c = np.floor(fcol * sc).astype(np.int64)
    r = np.floor(frow * sr).astype(np.int64)
    ok = (r >= 0) & (r < arr.shape[0]) & (c >= 0) & (c < arr.shape[1])
    out = np.full(r.shape, np.nan)
    out[ok] = arr[r[ok], c[ok]]
    return out, ok & np.isfinite(out)


# === 3. wind at each pixel's moment of burn ===
# Each pixel belongs to exactly one interval, so one (u, v) pair per pixel is
# enough: assemble a single pair of rasters rather than one per interval.
wind_u = np.full((H, W), np.nan, np.float32)
wind_v = np.full((H, W), np.nan, np.float32)

for j in range(3, 18):                   # kaibab intervals holding burned area
    k = 18 - j                           # this repo's annulus index
    files = sorted(glob.glob(os.path.join(
        KAIBAB, "wind_out", "interval_%d" % j, "wind_field_*.tif")))
    target = idx == k
    if not files or not target.any():
        print("  interval_%2d (idx %2d): skipped (%d files, %d cells)"
              % (j, k, len(files), target.sum()))
        continue

    ds0 = gdal.Open(files[0])
    nm = band_index(ds0)
    # thin annuli can vanish under decimation; fall back to full resolution
    n = DEC
    mob = read_band(ds0, nm, "mob", n)
    if np.isfinite(mob).sum() < MIN_DEC_CELLS:
        n = 0
        mob = read_band(ds0, nm, "mob", n)

    best = np.full(mob.shape, np.inf)
    U = np.full(mob.shape, np.nan)
    V = np.full(mob.shape, np.nan)
    used = 0
    for fn in files:
        d = gdal.Open(fn)
        nb = band_index(d)
        # read the timestamp band at the same decimation, so it is present
        # wherever u/v are
        c = read_band(d, nb, "wf_countdown_constant", n)
        c = c[np.isfinite(c)]
        if not c.size:
            continue
        u = read_band(d, nb, "u", n)
        v = read_band(d, nb, "v", n)
        # how far this wind field's timestamp sits from each pixel's burn time
        dt = np.abs(float(np.median(c)) - mob)
        upd = (dt < best) & np.isfinite(u) & np.isfinite(v) & np.isfinite(mob)
        best[upd], U[upd], V[upd] = dt[upd], u[upd], v[upd]
        used += 1

    uu, ok_u = sample(U, n)
    vv, ok_v = sample(V, n)
    sel = target[rows, cols] & ok_u & ok_v
    wind_u[rows[sel], cols[sel]] = uu[sel]
    wind_v[rows[sel], cols[sel]] = vv[sel]

    nsel = int(sel.sum())
    if nsel:
        spd = np.hypot(uu[sel], vv[sel])
        bearing = np.degrees(np.arctan2(uu[sel].mean(), vv[sel].mean())) % 360
        print("  interval_%2d (idx %2d): %3d fields, %7d of %7d cells, "
              "speed %.2f m/s, mean push bearing %5.1f deg"
              % (j, k, used, nsel, target.sum(), np.median(spd), bearing))
    else:
        print("  interval_%2d (idx %2d): %3d fields, NO cells matched (%d in annulus)"
              % (j, k, used, target.sum()))

# fill any cells left unmatched from the nearest wind within the same annulus
for k in range(1, vals.size + 1):
    target = idx == k
    good = target & np.isfinite(wind_u)
    hole = target & ~np.isfinite(wind_u)
    if hole.any() and good.any():
        _, (gr, gc) = ndi.distance_transform_edt(~good, return_indices=True)
        wind_u[hole] = wind_u[gr[hole], gc[hole]]
        wind_v[hole] = wind_v[gr[hole], gc[hole]]

np.save(os.path.join(OUT, "wind_uv.npy"), np.stack([wind_u, wind_v]))
cov = np.isfinite(wind_u) & burned
print("wind coverage: %d of %d burned cells (%.1f%%)"
      % (cov.sum(), burned.sum(), cov.sum() / max(burned.sum(), 1) * 100))

json.dump(dict(geotransform=list(gt), epsg=EPSG, cell=CELL, shape=[int(H), int(W)],
               countdown_values=[int(v) for v in vals]),
          open(os.path.join(OUT, "meta.json"), "w"), indent=1)
print("wrote " + OUT)
