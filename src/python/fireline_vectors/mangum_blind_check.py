# === description ====
#
# Blind check: does the inverse Huygens model (P3) recover the real wind?
#
# The model is fitted to the Mangum perimeters with NO wind information at all.
# We then ask whether the heading it invents agrees with the WindNinja wind that
# actually blew at the moment each pixel burned. The model never sees the wind,
# so agreement is independent evidence that it recovers real fire behaviour
# rather than fitting noise.
#
# Two controls, because "both fields roughly point outward" would produce
# spurious agreement on its own:
#
#   1. Baseline. The same comparison for the current method's front normal (P0).
#      P3 is only interesting if it beats that.
#   2. Permutation null. Each interval's fitted heading is re-scored against
#      every OTHER interval's wind. If agreement is real and time-specific, the
#      matched pairing must beat the mismatched ones. This controls for any
#      constant direction shared by the whole fire.
#
# usage: python mangum_blind_check.py [data_dir] [ell] [ell_aniso]

import json
import os
import sys
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import fv_common as fc
import methods_basic as mb
import methods_huygens as mh

DATA = (sys.argv[1] if len(sys.argv) > 1 else
        str(Path.home() / "Documents/westwide_treatment_effects/derived_data/fireline_vectors/mangum"))
ELL = float(sys.argv[2]) if len(sys.argv) > 2 else 500.0
ELL_A = float(sys.argv[3]) if len(sys.argv) > 3 else 1500.0
LEAD_H = 24.0
MIN_SPEED = 1.0    # m/s; below this the wind direction is not meaningful
MIN_ECC = 0.15     # below this the fitted ellipse has no real heading

meta = json.load(open(os.path.join(DATA, "meta.json")))
CELL = float(meta["cell"])
countdown = np.load(os.path.join(DATA, "countdown.npy"))
wind = np.load(os.path.join(DATA, "wind_uv.npy"))

idx_full, times = fc.countdown_to_idx(countdown)
sl = fc.bbox_slices(idx_full > 0, 20)
idx = idx_full[sl]
wu, wv = wind[0][sl], wind[1][sl]
K = int(idx.max())
print("Mangum: %s grid at %.0f m, %d perimeters, %d burned cells"
      % (str(idx.shape), CELL, K, int((idx > 0).sum())))
print("interval times (h): %s" % np.round(times, 1))

# === fit both methods, with no wind input ===
t = time.time()
p0 = mb.gradient_field(mb.edt_blend_T(idx, times, CELL, LEAD_H), CELL, sigma=2.0)
print("P0 done in %.0f s" % (time.time() - t))

cache = os.path.join(DATA, "p3_ell%d_%d.npz" % (ELL, ELL_A))
if os.path.exists(cache):
    p3 = dict(np.load(cache))
    print("loaded cached P3 from %s" % cache)
else:
    t = time.time()
    p3 = mh.huygens_inverse(idx, times, CELL, LEAD_H, ell=ELL, ell_aniso=ELL_A, verbose=True)
    print("P3 done in %.0f s" % (time.time() - t))
    np.savez_compressed(cache, **{k: v for k, v in p3.items() if isinstance(v, np.ndarray)})

# === comparison set ===
# idx 1 rests on the ignition-point guess, so it is excluded as everywhere else.
spd = np.hypot(wu, wv)
ok = ((idx >= 2) & np.isfinite(wu) & (spd >= MIN_SPEED)
      & np.isfinite(p3["he"]) & (p3["ecc"] >= MIN_ECC) & np.isfinite(p0["ne"]))
print("comparison cells: %d (%.0f%% of burned, after speed/eccentricity cuts)"
      % (ok.sum(), 100 * ok.sum() / max((idx >= 2).sum(), 1)))


def ang(ae, an, be, bn, m):
    return fc.angdiff(ae[m], an[m], be[m], bn[m])


res = {}
res["P3 fitted heading vs wind"] = ang(p3["he"], p3["hn"], wu, wv, ok)
res["P3 ray direction vs wind"] = ang(p3["ve"], p3["vn"], wu, wv, ok)
res["P0 front normal vs wind (baseline)"] = ang(p0["ne"], p0["nn"], wu, wv, ok)

print()
print("%-38s %8s %8s %8s" % ("", "median", "p25", "frac<45"))
for k, v in res.items():
    print("%-38s %7.1f%s %7.1f%s %7.0f%%"
          % (k, np.median(v), "", np.percentile(v, 25), "", 100 * (v < 45).mean()))

# === permutation null: match each interval's heading to another's wind ===
# Pool per-interval mean vectors so the test is over intervals, not cells
# (cells within an interval are not independent).
def mean_unit(e, n, m):
    ue, un = fc.unit(e[m], n[m])
    return np.nanmean(ue), np.nanmean(un)


ks = [k for k in range(2, K + 1) if (ok & (idx == k)).sum() > 200]
head = {k: mean_unit(p3["he"], p3["hn"], ok & (idx == k)) for k in ks}
nrm = {k: mean_unit(p0["ne"], p0["nn"], ok & (idx == k)) for k in ks}
wnd = {k: mean_unit(wu, wv, ok & (idx == k)) for k in ks}
print()
print("per-interval bearings (deg, compass)")
print("%5s %10s %10s %10s %8s %8s" % ("idx", "P3 head", "P0 normal", "wind", "d(P3)", "d(P0)"))
rows = []
for k in ks:
    b = lambda p: np.degrees(np.arctan2(p[0], p[1])) % 360
    dh = fc.angdiff(head[k][0], head[k][1], wnd[k][0], wnd[k][1])
    dn = fc.angdiff(nrm[k][0], nrm[k][1], wnd[k][0], wnd[k][1])
    rows.append((k, b(head[k]), b(nrm[k]), b(wnd[k]), float(dh), float(dn)))
    print("%5d %10.1f %10.1f %10.1f %8.1f %8.1f" % rows[-1])

# Pool over cells but permute whole intervals: cells within an interval share a
# fitted field and are not independent, while an unweighted mean over intervals
# would let a 400-cell annulus outvote a 100,000-cell one. So the statistic is
# the cell-pooled median angle between each cell's direction and the mean wind
# of whichever interval it is assigned, and only the assignment is shuffled.
cell_dir = {}
for k in ks:
    m = ok & (idx == k)
    cell_dir[k] = (p3["he"][m], p3["hn"][m], p0["ne"][m], p0["nn"][m])


def pooled(assign, col):
    out = []
    for k in ks:
        e, n = cell_dir[k][col], cell_dir[k][col + 1]
        w = wnd[assign[k]]
        out.append(fc.angdiff(e, n, w[0], w[1]))
    return float(np.median(np.concatenate(out)))


ident = {k: k for k in ks}
obs = pooled(ident, 0)
obs0 = pooled(ident, 2)
rng = np.random.default_rng(0)
null = np.array([pooled(dict(zip(ks, rng.permutation(ks))), 0) for _ in range(2000)])
null0 = np.array([pooled(dict(zip(ks, rng.permutation(ks))), 2) for _ in range(2000)])
p = float((null <= obs).mean())
p0v = float((null0 <= obs0).mean())
print()
print("permutation test: %d intervals shuffled, cells pooled, 2000 shuffles" % len(ks))
print("  %-34s %7s %10s %9s" % ("", "matched", "null mean", "p"))
print("  %-34s %6.1f%s %9.1f%s %9.4f" % ("P3 fitted heading vs wind", obs, "", null.mean(), "", p))
print("  %-34s %6.1f%s %9.1f%s %9.4f" % ("P0 front normal vs wind", obs0, "", null0.mean(), "", p0v))

# the same test on the intervals that carry most of the fire's growth, where the
# fit is best constrained and a thin-annulus fit cannot dominate
big = [k for k in ks if (ok & (idx == k)).sum() > 20000]
if len(big) >= 4:
    sub = lambda a, c: float(np.median(np.concatenate(
        [fc.angdiff(cell_dir[k][c], cell_dir[k][c + 1], wnd[a[k]][0], wnd[a[k]][1]) for k in big])))
    o_b, o_b0 = sub(ident, 0), sub(ident, 2)
    nb = np.array([sub(dict(zip(big, rng.permutation(big))), 0) for _ in range(2000)])
    print("  --- intervals over 20k cells only (%s) ---" % ",".join(map(str, big)))
    print("  %-34s %6.1f%s %9.1f%s %9.4f"
          % ("P3 fitted heading vs wind", o_b, "", nb.mean(), "", float((nb <= o_b).mean())))
    print("  %-34s %6.1f" % ("P0 front normal vs wind", o_b0))

summary = dict(cells=int(ok.sum()), ell=ELL, ell_aniso=ELL_A,
               median_deg={k: float(np.median(v)) for k, v in res.items()},
               frac_under_45={k: float((v < 45).mean()) for k, v in res.items()},
               interval_rows=[list(map(float, r)) for r in rows],
               permutation=dict(observed_p3=float(obs), observed_p0=float(obs0),
                                null_mean=float(null.mean()), p_value=p, observed_p0_null=float(null0.mean()), p_value_p0=p0v))
json.dump(summary, open(os.path.join(DATA, "blind_check.json"), "w"), indent=1)

# === figure ===
fig, axes = plt.subplots(1, 3, figsize=(19, 7))
win = fc.bbox_slices(idx > 0, 4)
for ax, (ve, vn, title) in zip(axes, [
        (wu, wv, "WindNinja wind at each cell's moment of burn"),
        (p3["he"], p3["hn"], "P3 fitted heading (model never saw the wind)"),
        (p0["ne"], p0["nn"], "P0 front normal (baseline)")]):
    fc.draw_field(ax, idx, ve, vn, np.hypot(ve, vn), title, step=26,
                  vlim=(-0.5, 1.2), window=win)
plt.tight_layout()
plt.savefig(os.path.join(DATA, "blind_check.png"), dpi=70, bbox_inches="tight")

fig, ax = plt.subplots(figsize=(7, 4.4))
ax.hist(null, bins=60, color="#9aa5ab", label="mismatched intervals (null)")
ax.axvline(obs, color="#B3261E", lw=2.5, label="P3 heading vs matched wind")
ax.axvline(obs0, color="#2D4A5C", lw=2.5, ls="--", label="P0 normal vs matched wind")
ax.set_xlabel("mean angular error (deg)")
ax.set_ylabel("shuffles")
ax.legend(fontsize=9)
plt.tight_layout()
plt.savefig(os.path.join(DATA, "blind_check_null.png"), dpi=90, bbox_inches="tight")
print("wrote blind_check.json / .png to %s" % DATA)
