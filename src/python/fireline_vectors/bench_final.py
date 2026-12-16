# Final synthetic benchmark: every candidate on one scenario, scored raw and
# after a common 50 m vector smoothing. usage: python bench_final.py <scenario>
import os
os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")   # torch + MKL in arcgispro-py3

import json
import sys
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import fv_common as fc
import methods_basic as mb
import methods_huygens as mh
import synth

name = sys.argv[1]
tr = synth.load_truth(name)
idx, times, cell, lead = tr["idx"], tr["times"], tr["cell"], tr["lead"]

runs, secs = {}, {}


def timed(key, fn):
    t = time.time()
    runs[key] = fn()
    secs[key] = time.time() - t
    print(f"{name}: {key} {secs[key]:.0f}s", flush=True)


timed("P0 EDT blend (current), raw gradient",
      lambda: mb.gradient_field(mb.edt_blend_T(idx, times, cell, lead), cell))
timed("P0 EDT blend, 50 m gradient",
      lambda: mb.gradient_field(mb.edt_blend_T(idx, times, cell, lead), cell, sigma=5.0))
timed("P1 harmonic (Laplace)", lambda: mb.harmonic(idx, times, cell, lead))
timed("P2 harmonic + slip closure, 400 m",
      lambda: mb.slip_closure(idx, runs["P1 harmonic (Laplace)"], cell, 400.0))
timed("P3 inverse Huygens, 1 km",
      lambda: mh.huygens_inverse(idx, times, cell, lead, ell=1000.0, verbose=False))
timed("P3 inverse Huygens, 500 m / 1.5 km",
      lambda: mh.huygens_inverse(idx, times, cell, lead, ell=500.0, ell_aniso=1500.0, verbose=False))
timed("P3 + imperfect heading prior",
      lambda: mh.huygens_inverse(idx, times, cell, lead, ell=500.0, ell_aniso=1500.0, lam_aniso=2e-4,
                                 beta_prior=synth.heading_prior(name), verbose=False))
import methods_registration as mr
timed("P4 diffeomorphic registration, 300 m",
      lambda: mr.registration(idx, times, cell, lead, sigma_v=300.0, verbose=False))

res = {}
for k, o in runs.items():
    spd = np.hypot(o["ve"], o["vn"])
    se, sn = fc.smooth_vectors_by_label(o["ve"], o["vn"], idx, 5.0)
    o50 = dict(o, ve=se * spd, vn=sn * spd)
    res[k] = dict(raw=fc.evaluate(o, tr, idx), smoothed50=fc.evaluate(o50, tr, idx), seconds=secs[k])
truth_as_out = dict(T=tr["T"], ne=tr["ne"], nn=tr["nn"], F=tr["F"],
                    ve=tr["re"] * tr["rs"], vn=tr["rn"] * tr["rs"])
res["TRUTH"] = dict(raw=fc.evaluate(truth_as_out, tr, idx))
json.dump(res, open(f"bench_final_{name}.json", "w"), indent=1)

panels = [("TRUTH (ray vectors)", truth_as_out)] + list(runs.items())
fig, axes = plt.subplots(3, 3, figsize=(18, 18.5))
for ax, (title, o) in zip(axes.ravel(), panels):
    im = fc.draw_field(ax, idx, o["ve"], o["vn"], np.hypot(o["ve"], o["vn"]), title, step=18, vlim=(0.3, 2.3))
fig.colorbar(im, ax=axes.ravel().tolist(), shrink=0.4, label="log10 path speed (m/h)")
plt.savefig(f"bench_final_{name}.png", dpi=55, bbox_inches="tight")
np.savez_compressed(f"bench_final_{name}_fields.npz",
                    **{f"{i}_{c}": runs[k][c].astype(np.float32) for i, k in enumerate(runs) for c in ("ve", "vn")})
print("done", name)
