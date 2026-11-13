# === description ====
#
# Is the binding constraint the parameter grid, or the perimeter cadence?
#
# A 400 m treatment unit is far smaller than one day's fire advance. The fire
# crosses it in hours, between two observations, so the only trace it leaves in
# daily perimeters is a slight distortion of the next perimeter's shape. If
# that is the real limit, then no choice of control-grid spacing recovers the
# signal, and the fix is more frequent perimeters (extra NIROPS flights,
# VIIRS/GOES detections) rather than a finer fit.
#
# This holds the fire, the patches and the fitting machinery fixed, and varies
# only how often the fire is observed.
#
# usage: python treat_cadence.py [out_dir] [size_m]

import json
import os
import sys

import numpy as np
from scipy import ndimage as ndi

import fv_common as fc
import methods_huygens as mh
import synth
import treat_resolve as tr

OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(tr.OUT, "cadence")
SIZE = float(sys.argv[2]) if len(sys.argv) > 2 else 400.0
NPERIMS = [4, 8, 16]
ELLS = [200.0, 500.0]
os.makedirs(OUT, exist_ok=True)

cache = os.path.join(OUT, "sim_s%d.npz" % SIZE)
if os.path.exists(cache):
    d = np.load(cache)
    T10, treat, trueS, pid = d["T10"], d["treat"], d["trueS"], d["pid"]
    t_lo, t_hi = float(d["t_lo"]), float(d["t_hi"])
else:
    sc = tr.build(SIZE)
    print("simulating %d patches of %.0f m ..." % (len(sc["patches"]), SIZE), flush=True)
    g, T, _ = synth.simulate(sc)
    f = int(round(tr.CELL / tr.FINE))
    T10 = fc.block_nanmean(g.to_raster(T), f)
    treat = fc.block_nanmean(sc["treat"].astype(float), f) > 0.5
    trueS = fc.block_nanmean(sc["true_S"], f)
    pid = sc["pid"][::f, ::f][:treat.shape[0], :treat.shape[1]]
    t_lo, t_hi = float(sc["times"][0]), float(sc["times"][-1])
    np.savez_compressed(cache, T10=T10, treat=treat, trueS=trueS, pid=pid,
                        t_lo=t_lo, t_hi=t_hi)

dist = ndi.distance_transform_edt(~treat) * tr.CELL
ring = (dist > 0) & (dist <= tr.RING_M)
rng = np.random.default_rng(7)
out = {}
print("\nrecovery of the true slowdown for %.0f m units, by observation cadence" % SIZE)
print("%-22s %-16s %-16s" % ("perimeters", "ell 200 m", "ell 500 m"))
for n in NPERIMS:
    times = np.linspace(t_lo, t_hi, n)
    idx = fc.perimeters_to_idx(T10, times)
    burned = idx > 0
    # true normal ROS, derived from the same arrival times the fit will see
    Ts = fc.smooth_masked(np.where(burned, T10, np.nan), burned, 1.5)
    gr, gc = np.gradient(Ts, tr.CELL)
    with np.errstate(invalid="ignore", divide="ignore"):
        trueF = 1.0 / np.hypot(gc, gr)
    trueF[~burned] = np.nan
    row, rec = [], {}
    for ell in ELLS:
        p = os.path.join(OUT, "fit_s%d_n%d_e%d.npz" % (SIZE, n, ell))
        if os.path.exists(p):
            o = dict(np.load(p))
        else:
            o = mh.huygens_inverse(idx, times, tr.CELL, float(times[0]), ell=ell,
                                   ell_aniso=1500.0, verbose=False)
            o = {k: v.astype(np.float32) for k, v in o.items() if isinstance(v, np.ndarray)}
            np.savez_compressed(p, **o)
        with np.errstate(invalid="ignore", divide="ignore"):
            base = o["head"] * (1.0 - o["ecc"]) / np.maximum(o["rho"], 1e-6)
        m = tr.measure(base, trueS, treat, ring, idx, pid, rng)
        if m is None:
            row.append("%-16s" % "-")
        else:
            row.append("%4.0f%% [%3.0f,%3.0f]" % (100 * m["recovery"], 100 * m["lo"],
                                                  100 * m["hi"]))
            rec["%d" % ell] = m
    out["%d" % n] = rec
    hrs = (t_hi - t_lo) / max(n - 1, 1)
    print("%-22s %s" % ("%2d  (every %4.1f h)" % (n, hrs), "  ".join(row)), flush=True)

json.dump(dict(size_m=SIZE, nperims=NPERIMS, ells=ELLS, results=out),
          open(os.path.join(OUT, "cadence_s%d.json" % SIZE), "w"), indent=1)
print("wrote " + OUT)
