# === description ====
#
# Fits the Mangum fire under each prior variant, so the effect of the prior can
# be separated from the effect of regularisation strength.
#
# Runs, all at ell=500 m / ell_aniso=1500 m:
#   none_weak    lam_aniso 2e-5   no prior, the published default
#   none         lam_aniso 2e-4   no prior, matched penalty  <- the control
#   slope        lam_aniso 2e-4   terrain-only heading prior
#   winddir      lam_aniso 2e-4   wind direction + slope, no wind speed
#   full         lam_aniso 2e-4   wind direction AND speed (circular; reference)
#
# "none" at the matched penalty is the control: every prior run differs from it
# only in WHERE the anisotropy penalty pulls, never in how hard. Comparing a
# prior run against none_weak would confound the two.
#
# Per-interval priors: wind_uv.npy already holds the wind at each cell's own
# moment of burn, so a cell's wind is interval-specific. The fitter samples the
# prior at coarse control-grid nodes, which can land outside the annulus being
# fitted, so for each interval we nearest-fill its own wind across the fitting
# window first. Otherwise one interval would be primed with another's weather.
#
# usage: python mangum_cases.py [data_dir] [modes...]

import json
import os
import sys
import time
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

import fv_common as fc
import methods_huygens as mh

DATA = (sys.argv[1] if len(sys.argv) > 1 else
        str(Path.home() / "Documents/westwide_treatment_effects/derived_data/fireline_vectors/mangum"))
ELL, ELL_A, LEAD_H = 500.0, 1500.0, 24.0
CASES = [("none_weak", None, 2e-5), ("none", None, 2e-4), ("slope", "slope", 2e-4),
         ("winddir", "winddir", 2e-4), ("full", "full", 2e-4)]

meta = json.load(open(os.path.join(DATA, "meta.json")))
CELL = float(meta["cell"])
countdown = np.load(os.path.join(DATA, "countdown.npy"))
priors = dict(np.load(os.path.join(DATA, "priors.npz")))
idx_full, times = fc.countdown_to_idx(countdown)
sl = fc.bbox_slices(idx_full > 0, 20)
idx = idx_full[sl]
P = {k: v[sl] for k, v in priors.items()}
K = int(idx.max())
MODE_OF = {"slope": "direction", "winddir": "direction", "full": "full"}


def fill_from_interval(e, n, k):
    """Carry interval k's own prior across its fitting window, so coarse control
    nodes that fall outside the annulus still get interval-appropriate values."""
    m = (idx == k) & np.isfinite(e) & (np.hypot(e, n) > 0)
    if not m.any():
        return None
    win = fc.bbox_slices(idx == k, 40)
    oe = np.full(idx.shape, np.nan, np.float32)
    on = np.full(idx.shape, np.nan, np.float32)
    sub = m[win]
    if sub.any():
        _, (gr, gc) = ndi.distance_transform_edt(~sub, return_indices=True)
        oe[win], on[win] = e[win][gr, gc], n[win][gr, gc]
    return oe, on


def make_prior(name):
    if name is None:
        return None
    base_e, base_n = P[name + "_e"], P[name + "_n"]
    cache = {}

    def prior(k):
        if k not in cache:
            got = fill_from_interval(base_e, base_n, k)
            cache[k] = None if got is None else dict(mode=MODE_OF[name], e=got[0], n=got[1])
        return cache[k]

    return prior


wanted = sys.argv[2:] or [c[0] for c in CASES]
for tag, name, lam in CASES:
    if tag not in wanted:
        continue
    out_path = os.path.join(DATA, "case_%s.npz" % tag)
    if os.path.exists(out_path):
        print("%-10s cached" % tag)
        continue
    t = time.time()
    out = mh.huygens_inverse(idx, times, CELL, LEAD_H, ell=ELL, ell_aniso=ELL_A,
                             lam_aniso=lam, beta_prior=make_prior(name), verbose=False)
    rms = np.sqrt(np.average([r["data_rms"] ** 2 for r in out["log"]],
                             weights=[r["cells"] for r in out["log"]]))
    arrays = {k: v.astype(np.float32) for k, v in out.items() if isinstance(v, np.ndarray)}
    np.savez_compressed(out_path, **arrays)
    json.dump(dict(tag=tag, prior=name, lam_aniso=lam, ell=ELL, ell_aniso=ELL_A,
                   cell_weighted_rms=float(rms), log=out["log"]),
              open(os.path.join(DATA, "case_%s.json" % tag), "w"), indent=1)
    ecc = out["ecc"][idx >= 2]
    print("%-10s %6.0f s   misfit rms %.3f of interval   fitted ecc median %.2f"
          % (tag, time.time() - t, rms, np.nanmedian(ecc)))
print("done")
