# === description ====
#
# How much of a treatment signal survives depends not only on the patch size
# and the control-grid spacing, but on HOW FAR AWAY the untreated comparison
# units sit.
#
# If controls are close, the smoothing that erases the patch erases the control
# too, and the contrast cancels. If controls are far away, more of the signal
# survives - but the comparison is then between different places, which is a
# confounding problem rather than an attenuation one.
#
# This sweeps the comparison distance over the fits already cached by
# treat_resolve.py, so it costs nothing to run. It tells the downstream
# analysis what attenuation to expect for a given control design.
#
# usage: python treat_ring_sweep.py [out_dir]

import json
import os
import sys

import numpy as np
from scipy import ndimage as ndi

import treat_resolve as tr

OUT = sys.argv[1] if len(sys.argv) > 1 else tr.OUT
BANDS = [(0, 200), (200, 600), (600, 1500), (1500, 4000)]
SIZES = [100.0, 200.0, 400.0, 800.0]

rng = np.random.default_rng(5)
out = {}
print("recovery of the true slowdown, by comparison distance")
print("response: exp(a), the fitted isotropic baseline rate\n")
hdr = "  ".join("%11s" % ("%d-%d m" % b) for b in BANDS)
print("%-9s %-8s %s" % ("patch", "ell", hdr))
for size in SIZES:
    cache = os.path.join(OUT, "obs_s%d.npz" % size)
    if not os.path.exists(cache):
        continue
    d = np.load(cache)
    idx, treat, trueS, pid = d["idx"], d["treat"], d["trueS"], d["pid"]
    dist = ndi.distance_transform_edt(~treat) * tr.CELL
    for ell in tr.ELLS:
        p = os.path.join(OUT, "fit_s%d_e%d.npz" % (size, ell))
        if not os.path.exists(p):
            continue
        o = dict(np.load(p))
        with np.errstate(invalid="ignore", divide="ignore"):
            base = o["head"] * (1.0 - o["ecc"]) / np.maximum(o["rho"], 1e-6)
        row, rec = [], {}
        for lo, hi in BANDS:
            ring = (dist > lo) & (dist <= hi)
            m = tr.measure(base, trueS, treat, ring, idx, pid, rng)
            if m is None:
                row.append("%11s" % "-")
            else:
                row.append("%5.0f%% [%2.0f,%2.0f]" % (100 * m["recovery"],
                                                      100 * m["lo"], 100 * m["hi"]))
                rec["%d-%d" % (lo, hi)] = m
        out["s%d_e%d" % (size, ell)] = rec
        print("%-9s %-8s %s" % ("%d m" % size if ell == tr.ELLS[0] else "",
                                "%d m" % ell, "  ".join(row)))
    print()
json.dump(out, open(os.path.join(OUT, "ring_sweep.json"), "w"), indent=1)
print("wrote ring_sweep.json")
