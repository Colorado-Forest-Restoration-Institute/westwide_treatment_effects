# === description ====
#
# Can this method see a fuel treatment at all?
#
# The treatment estimand needs the fitted spread rate to vary at the scale of a
# treatment unit. The method represents spread rate on a control grid of
# spacing `ell`, so structure smaller than that spacing is partly smoothed into
# its surroundings. That is attenuation of the treatment effect, and it happens
# before any statistics are run.
#
# Design. One simulation per patch size, so patches of a single size can be
# packed densely enough to give real power. Square patches of known slower fuel
# are planted on a jittered grid; the fire is then observed exactly as the real
# pipeline sees it (perimeters only) and fitted at several control-grid
# spacings.
#
# Estimator. The same contrast an analyst would run: log spread rate on a
# treated indicator with ANNULUS FIXED EFFECTS. The fitted rate is a separate
# field per interval, so an unmatched comparison would partly measure the jump
# between intervals rather than the treatment. Uncertainty comes from a
# bootstrap over whole patches, since cells within a patch are not independent.
#
# Calibration. The identical contrast is computed on the known true rate field.
# Reporting the ratio removes the background fuel variation that happens to sit
# under the patches, and makes the number directly interpretable:
#
#   recovery = 1.0  the treatment effect would be measured at its true size
#   recovery = 0.3  a regression would see 30% of the real effect
#
# Two responses are measured. F is the per-cell normal rate of spread, what an
# analyst would most likely use. exp(a) is the fitted isotropic baseline rate,
# with directional effects removed, which is closer to "how fast does this fuel
# carry fire" and should show treatment more cleanly.
#
# usage: python treat_resolve.py [out_dir] [sizes...]

import json
import os
import sys
from pathlib import Path

import numpy as np

import fv_common as fc
import methods_huygens as mh
import synth

OUT = (sys.argv[1] if len(sys.argv) > 1 else
       str(Path.home() / "Documents/westwide_treatment_effects/derived_data/fireline_vectors/treat"))
os.makedirs(OUT, exist_ok=True)

FINE, CELL = 5.0, 10.0
TRUE_MULT = 0.5          # treated fuel spreads at half the rate
ELLS = [200.0, 500.0, 1000.0]
RING_M = 200.0           # untreated comparison ring around each patch
NBOOT = 600


def build(size_m):
    """A mild-wind fire with many square slow patches, all of one size."""
    sc = synth.scenario("ellipse", seed=5)
    H, W = sc["mask"].shape
    rows, cols = np.mgrid[0:H, 0:W]
    X, Y = cols * FINE, (H - 1 - rows) * FINE
    step = max(2.2 * size_m, 520.0) + RING_M
    rng = np.random.default_rng(17)

    treat = np.zeros((H, W), bool)
    pid = np.zeros((H, W), np.int32)
    patches = []
    n = 0
    for gx in np.arange(900, 5200, step):
        for gy in np.arange(900, 5200, step):
            cx = gx + rng.uniform(-0.1, 0.1) * step
            cy = gy + rng.uniform(-0.1, 0.1) * step
            if np.hypot(cx - 1200, cy - 1200) < 800:
                continue          # keep clear of the ignition point
            m = (np.abs(X - cx) <= size_m / 2) & (np.abs(Y - cy) <= size_m / 2)
            if not m.any():
                continue
            n += 1
            treat |= m
            pid[m] = n
            patches.append((float(cx), float(cy)))
    # synth.scenario builds the ellipse intervals as [p] * 4 - the SAME dict
    # four times - so mutating p["S"] in a loop would apply the multiplier four
    # times over. Build fresh per-interval dicts from one multiplied field.
    treated_S = sc["params"][0]["S"] * np.where(treat, TRUE_MULT, 1.0)
    sc["params"] = [dict(p, S=treated_S) for p in sc["params"]]
    sc["true_S"] = treated_S
    sc["treat"], sc["pid"], sc["patches"], sc["size_m"] = treat, pid, patches, size_m
    return sc


def observe(sc):
    g, T, _ = synth.simulate(sc)
    f = int(round(CELL / FINE))
    T10 = fc.block_nanmean(g.to_raster(T), f)
    idx = fc.perimeters_to_idx(T10, sc["times"])
    treat = fc.block_nanmean(sc["treat"].astype(float), f) > 0.5
    trueS = fc.block_nanmean(sc["true_S"], f)
    # nearest patch id, taken at the block centre
    pid = sc["pid"][::f, ::f][:treat.shape[0], :treat.shape[1]]
    # The TRUE normal rate of spread, derived from the simulated arrival times
    # exactly as the fitted F is derived from the fitted ones. F is an emergent
    # geometric quantity - a slow patch also deflects the front around itself -
    # so contrasting a fitted F against the MATERIAL rate trueS would compare
    # two different things. trueS remains the right comparator for exp(a).
    burned = idx > 0
    Ts = fc.smooth_masked(np.where(burned, T10, np.nan), burned, 1.5)
    g_row, g_col = np.gradient(Ts, CELL)
    with np.errstate(invalid="ignore", divide="ignore"):
        trueF = 1.0 / np.hypot(g_col, g_row)
    trueF[~burned] = np.nan
    return idx, treat, trueS, trueF, pid


def ring_mask(treat, size_m):
    """Untreated ground within RING_M of any patch."""
    from scipy import ndimage as ndi
    d = ndi.distance_transform_edt(~treat) * CELL
    return (d > 0) & (d <= RING_M)


def fe_contrast(y, treated, ring, idx, pid, boot_ids=None):
    """Treated-vs-ring difference in mean log rate, with annulus fixed effects.
    Weights each annulus by its effective sample size."""
    tot_w, tot_wd = 0.0, 0.0
    for k in range(2, int(idx.max()) + 1):
        ann = idx == k
        a = treated & ann
        b = ring & ann
        if boot_ids is not None:
            a = a & np.isin(pid, boot_ids)
        na, nb = a.sum(), b.sum()
        if na < 30 or nb < 60:
            continue
        d = y[a].mean() - y[b].mean()
        w = na * nb / float(na + nb)
        tot_w += w
        tot_wd += w * d
    return tot_wd / tot_w if tot_w > 0 else np.nan


def measure(F, trueS, treat, ring, idx, pid, rng):
    ok = (idx >= 2) & np.isfinite(F) & (F > 0) & np.isfinite(trueS) & (trueS > 0)
    t, r = treat & ok, ring & ok
    if t.sum() < 200 or r.sum() < 400:
        return None
    yf, yt = np.log(np.where(ok, F, 1.0)), np.log(np.where(ok, trueS, 1.0))
    b_fit = fe_contrast(yf, t, r, idx, pid)
    b_true = fe_contrast(yt, t, r, idx, pid)
    if not np.isfinite(b_fit) or not np.isfinite(b_true) or b_true > -0.1:
        return None
    ids = np.unique(pid[t])
    ids = ids[ids > 0]
    bs = []
    for _ in range(NBOOT):
        pick = rng.choice(ids, ids.size, replace=True)
        v = fe_contrast(yf, t, r, idx, pid, boot_ids=np.unique(pick))
        if np.isfinite(v):
            bs.append(v / b_true)
    lo, hi = (np.percentile(bs, [2.5, 97.5]) if len(bs) > 50 else (np.nan, np.nan))
    return dict(recovery=float(b_fit / b_true), lo=float(lo), hi=float(hi),
                b_fit=float(b_fit), b_true=float(b_true),
                n_patches=int(ids.size), n_treated_cells=int(t.sum()))


if __name__ == "__main__":
    sizes = [float(x) for x in sys.argv[2:]] or [100.0, 200.0, 400.0, 800.0]
    rng = np.random.default_rng(3)
    out = {}
    for size in sizes:
        tag = "s%d" % size
        cache = os.path.join(OUT, "obs_%s.npz" % tag)
        if os.path.exists(cache):
            d = np.load(cache)
            idx, treat, trueS, trueF, pid, times = (d["idx"], d["treat"], d["trueS"],
                                                    d["trueF"], d["pid"], d["times"])
        else:
            sc = build(size)
            print("size %4.0f m: simulating with %d patches ..." % (size, len(sc["patches"])),
                  flush=True)
            idx, treat, trueS, trueF, pid = observe(sc)
            times = sc["times"]
            np.savez_compressed(cache, idx=idx, treat=treat, trueS=trueS, trueF=trueF,
                                pid=pid, times=times)
        ring = ring_mask(treat, size)
        print("size %4.0f m: burned %d, treated %d, ring %d"
              % (size, (idx > 0).sum(), (treat & (idx > 0)).sum(), (ring & (idx > 0)).sum()),
              flush=True)
        out[tag] = {}
        for ell in ELLS:
            p = os.path.join(OUT, "fit_%s_e%d.npz" % (tag, ell))
            if os.path.exists(p):
                o = dict(np.load(p))
            else:
                o = mh.huygens_inverse(idx, times, CELL, float(times[0]), ell=ell,
                                       ell_aniso=max(ell * 3, 1500.0), verbose=False)
                o = {k: v.astype(np.float32) for k, v in o.items() if isinstance(v, np.ndarray)}
                np.savez_compressed(p, **o)
            # isotropic baseline rate, backed out of the reported fields
            with np.errstate(invalid="ignore", divide="ignore"):
                base = o["head"] * (1.0 - o["ecc"]) / np.maximum(o["rho"], 1e-6)
            res = {}
            for nm, fld, ref in (("F", o["F"], trueF), ("base", base, trueS)):
                m = measure(fld, ref, treat, ring, idx, pid, rng)
                if m:
                    res[nm] = m
            out[tag]["%d" % ell] = res
            if res:
                print("   ell %4.0f m:  " % ell + "   ".join(
                    "%s %3.0f%% [%3.0f,%3.0f]" % (nm, 100 * r["recovery"], 100 * r["lo"],
                                                  100 * r["hi"]) for nm, r in res.items())
                      + "   (%d patches)" % list(res.values())[0]["n_patches"], flush=True)
            else:
                print("   ell %4.0f m:  no usable contrast" % ell, flush=True)
    json.dump(dict(true_mult=TRUE_MULT, ells=ELLS, sizes=sizes, results=out),
              open(os.path.join(OUT, "resolvability.json"), "w"), indent=1)
    print("wrote " + OUT)
