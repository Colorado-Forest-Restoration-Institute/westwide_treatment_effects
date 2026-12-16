# === description ====
#
# Measures the circularity rather than only asserting it.
#
# The eventual research question is "how does wind speed affect fireline
# speed?". Here we run that analysis - deliberately naively - on the fireline
# speed produced under each prior variant, and watch the apparent wind effect
# change as a function of what the ESTIMATOR was allowed to see.
#
#   log(normal ROS) = a + g * wind_speed            [+ h * slope, adjusted fit]
#
# g is the apparent wind effect. If the estimate were independent of wind, g
# would be a (noisy, confounded, but not circular) estimate of a real effect.
# Where the estimator consumed wind speed, part of g is the estimator reading
# its own input back out.
#
# Inference detail: neighbouring cells are not independent - they share a fitted
# parameter patch - so a naive standard error would be far too small. We block
# bootstrap over 1 km tiles, which is larger than the 500 m parameter grid, so
# resampled units are roughly independent.
#
# The wind covariate itself comes from the kaibab moment-of-burn raster (an
# EDT product of the perimeters), NOT from our fitted arrival times, so the
# pairing of wind to cell is the same for every variant and does not itself
# depend on the model being tested.
#
# usage: python mangum_circularity.py [data_dir]

import json
import os
import sys
from pathlib import Path

import numpy as np

import fv_common as fc

DATA = (sys.argv[1] if len(sys.argv) > 1 else
        str(Path.home() / "Documents/westwide_treatment_effects/derived_data/fireline_vectors/mangum"))
BLOCK = 40        # cells per bootstrap tile side -> 1 km at 25 m
NBOOT = 300
CASES = ["none_weak", "none", "slope", "winddir", "full"]
USES_WIND_SPEED = {"full"}
USES_WIND_DIR = {"winddir", "full"}

meta = json.load(open(os.path.join(DATA, "meta.json")))
CELL = float(meta["cell"])
countdown = np.load(os.path.join(DATA, "countdown.npy"))
wind = np.load(os.path.join(DATA, "wind_uv.npy"))
terr = dict(np.load(os.path.join(DATA, "terrain.npz")))
idx_full, times = fc.countdown_to_idx(countdown)
sl = fc.bbox_slices(idx_full > 0, 20)
idx = idx_full[sl]
wu, wv = wind[0][sl], wind[1][sl]
slope = terr["slope_deg"][sl]
up_e, up_n = terr["up_e"][sl], terr["up_n"][sl]
wspd = np.hypot(wu, wv)
H, W = idx.shape

rows, cols = np.mgrid[0:H, 0:W]
block_id = (rows // BLOCK) * (W // BLOCK + 1) + (cols // BLOCK)


def block_bootstrap(X, y, groups, nboot=NBOOT, seed=0):
    """OLS slope(s) with a block bootstrap CI. X excludes the intercept.

    Resampling hundreds of thousands of rows per replicate would be needlessly
    slow. For OLS the fit depends on the data only through the per-block sums
    A'A and A'y, so we accumulate those once and each replicate is a sum of
    small matrices plus one tiny solve. Exactly equivalent, far cheaper."""
    rng = np.random.default_rng(seed)
    A = np.column_stack([np.ones(X.shape[0]), X])
    k = A.shape[1]
    beta = np.linalg.lstsq(A, y, rcond=None)[0]
    uniq, inv = np.unique(groups, return_inverse=True)
    nb = uniq.size
    # per-block sufficient statistics, accumulated with bincount over the
    # flattened outer products
    XtX = np.zeros((nb, k, k))
    Xty = np.zeros((nb, k))
    for i in range(k):
        Xty[:, i] = np.bincount(inv, A[:, i] * y, nb)
        for j in range(i, k):
            v = np.bincount(inv, A[:, i] * A[:, j], nb)
            XtX[:, i, j] = v
            XtX[:, j, i] = v
    out = []
    for _ in range(nboot):
        pick = rng.integers(0, nb, nb)
        try:
            out.append(np.linalg.solve(XtX[pick].sum(0), Xty[pick].sum(0)))
        except np.linalg.LinAlgError:
            pass
    out = np.array(out)
    lo, hi = np.percentile(out, [2.5, 97.5], axis=0)
    return beta, lo, hi


# Three candidate responses, which depend on the fitted beta to very different
# degrees. Normal ROS is the physically right response for a wind-ROS question;
# head ROS is the most directly exposed to the prior (it divides by 1 - |beta|);
# path speed sits between. Testing all three shows which outputs a wind prior
# actually contaminates, instead of assuming.
RESPONSES = ["F", "path", "head"]
results = {}
print("%-10s %7s %7s %8s   %s"
      % ("case", "misfit", "ecc", "headdeg",
         "  ".join("%-22s" % ("g_adj [" + r + "]") for r in RESPONSES)))
for tag in CASES:
    path = os.path.join(DATA, "case_%s.npz" % tag)
    if not os.path.exists(path):
        print("%-10s (not fitted yet)" % tag)
        continue
    o = dict(np.load(path))
    meta_j = os.path.join(DATA, "case_%s.json" % tag)
    rms = json.load(open(meta_j))["cell_weighted_rms"] if os.path.exists(meta_j) else np.nan
    o["path"] = np.hypot(o["ve"], o["vn"])

    base = (idx >= 2) & np.isfinite(wspd) & np.isfinite(slope) & np.isfinite(o["ecc"])
    rec = dict(misfit=float(rms), uses_wind_speed=tag in USES_WIND_SPEED,
               uses_wind_dir=tag in USES_WIND_DIR)
    for resp in RESPONSES:
        ok = base & np.isfinite(o[resp]) & (o[resp] > 0)
        y = np.log(o[resp][ok])
        ws, sld = wspd[ok], slope[ok]
        g = block_bootstrap(ws[:, None], y, block_id[ok])
        ga = block_bootstrap(np.column_stack([ws, sld]), y, block_id[ok])
        rec[resp] = dict(g=float(g[0][1]), g_lo=float(g[1][1]), g_hi=float(g[2][1]),
                         g_adj=float(ga[0][1]), g_adj_lo=float(ga[1][1]),
                         g_adj_hi=float(ga[2][1]), n=int(ok.sum()))
    ok = base & np.isfinite(o["F"]) & (o["F"] > 0)
    rec["ecc"] = float(np.nanmedian(o["ecc"][ok]))

    # Between-interval version. Pooling cells mixes two very different
    # contrasts: spatial (terrain-modified wind within one day) and temporal
    # (windy days vs calm days). "Windy days burn faster" is the temporal one,
    # so summarise each interval and regress across the 14 of them.
    ks, mw, mf = [], [], []
    for k in range(2, int(idx.max()) + 1):
        m = ok & (idx == k)
        if m.sum() >= 2000:
            ks.append(k)
            mw.append(float(np.median(wspd[m])))
            mf.append(float(np.median(o["F"][m])))
    if len(ks) >= 6:
        A = np.column_stack([np.ones(len(ks)), np.array(mw)])
        yv = np.log(mf)
        bi = np.linalg.lstsq(A, yv, rcond=None)[0]
        # with ~11 intervals the uncertainty is substantial; resample intervals
        rg = np.random.default_rng(1)
        bs = []
        for _ in range(4000):
            p = rg.integers(0, len(ks), len(ks))
            try:
                bs.append(np.linalg.lstsq(A[p], yv[p], rcond=None)[0][1])
            except np.linalg.LinAlgError:
                pass
        lo, hi = np.percentile(bs, [2.5, 97.5])
        rec["between"] = dict(g=float(bi[1]), g_lo=float(lo), g_hi=float(hi),
                              n_intervals=len(ks))
    else:
        rec["between"] = dict(g=float("nan"), g_lo=float("nan"), g_hi=float("nan"),
                              n_intervals=len(ks))
    # the headline analysis uses normal ROS; mirror it at the top level
    rec.update({k: rec["F"][k] for k in ("g", "g_lo", "g_hi", "g_adj", "g_adj_lo", "g_adj_hi", "n")})

    # independent check: does the fitted heading agree with the measured wind?
    hv = fc.angdiff(o["he"], o["hn"], wu, wv)
    hok = ok & np.isfinite(hv) & (wspd >= 1.0) & (o["ecc"] >= 0.15)
    rec["head_vs_wind"] = float(np.median(hv[hok])) if hok.any() else np.nan

    results[tag] = rec
    print("%-10s %7.3f %7.2f %8.1f   %s"
          % (tag, rec["misfit"], rec["ecc"], rec["head_vs_wind"],
             "  ".join("%+6.3f [%+6.3f,%+6.3f]" % (rec[r]["g_adj"], rec[r]["g_adj_lo"],
                                                   rec[r]["g_adj_hi"]) for r in RESPONSES)))

print("\napparent change per +1 m/s of wind, by response and by what the estimator read")
print("%-10s %10s %10s %10s" % ("case", "normal ROS", "path speed", "head ROS"))
for tag in CASES:
    if tag not in results:
        continue
    r = results[tag]
    flag = "   <- consumed wind speed" if r["uses_wind_speed"] else ""
    print("%-10s %9.1f%% %9.1f%% %9.1f%%%s"
          % (tag, 100 * (np.exp(r["F"]["g_adj"]) - 1), 100 * (np.exp(r["path"]["g_adj"]) - 1),
             100 * (np.exp(r["head"]["g_adj"]) - 1), flag))
if "none" in results and "full" in results:
    for resp in RESPONSES:
        a = 100 * (np.exp(results["none"][resp]["g_adj"]) - 1)
        b = 100 * (np.exp(results["full"][resp]["g_adj"]) - 1)
        print("  %-10s none %+6.1f%%  ->  full %+6.1f%%   (difference %+.1f pts)"
              % (resp, a, b, b - a))

json.dump(results, open(os.path.join(DATA, "circularity.json"), "w"), indent=1)
print("\nwrote circularity.json")
