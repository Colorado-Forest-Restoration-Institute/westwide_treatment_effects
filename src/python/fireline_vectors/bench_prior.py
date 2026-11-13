# Inverse Huygens with an IMPERFECT heading prior, standing in for WindNinja +
# slope. The prior is the scenario's true heading, rotated by a constant bias
# plus a smooth random error, with eccentricity scaled by ecc_scale.
# usage: python bench_prior.py <scenario> <bias_deg> <noise_deg> <ecc_scale> [key=value ...]
import json
import sys
import time

import numpy as np

import fv_common as fc
import methods_huygens as mh
import synth

name = sys.argv[1]
bias, noise_deg, ecc_scale = (float(x) for x in sys.argv[2:5])
kw = {k: float(v) for k, v in (a.split("=") for a in sys.argv[5:])}

d = synth.load_truth(name)
sc = synth.scenario(name)
idx, times, cell, lead = d["idx"], d["times"], d["cell"], d["lead"]
rng = np.random.default_rng(99)
H5 = sc["mask"].shape[0]
err = np.radians(bias + noise_deg * fc.random_field(sc["mask"].shape, 3000.0 / sc["fine"], rng))


def prior_for(k):
    p = sc["params"][k - 1]
    if p["kind"] == "focal":
        be = np.broadcast_to(p["be"], sc["mask"].shape)
        bn = np.broadcast_to(p["bn"], sc["mask"].shape)
        th, e = np.arctan2(bn, be), np.hypot(be, bn)
    else:
        th = p["th"]
        e = np.full(sc["mask"].shape, (1 - p["Rb"].mean() / p["Rh"].mean()) / (1 + p["Rb"].mean() / p["Rh"].mean()))
    th, e = (th + err)[::2, ::2], (e * ecc_scale)[::2, ::2]
    return e * np.cos(th), e * np.sin(th)


t = time.time()
out = mh.huygens_inverse(idx, times, cell, lead, beta_prior=prior_for, verbose=False, **kw)
res = fc.evaluate(out, d, idx)
res["seconds"] = time.time() - t

# how good is the prior heading itself, used directly as the arrow direction?
pe = np.full(idx.shape, np.nan)
pn = np.full(idx.shape, np.nan)
for k in range(1, len(times) + 1):
    be, bn = prior_for(k)
    m = idx == k
    pe[m], pn[m] = be[m], bn[m]
ok = (idx >= 2) & np.isfinite(d["re50"]) & (np.hypot(pe, pn) > 0)
res["prior_heading_as_arrow_err_med"] = float(np.median(fc.angdiff(pe, pn, d["re50"], d["rn50"])[ok])) if ok.any() else None

tag = f"prior_{name}_b{bias:g}_n{noise_deg:g}_e{ecc_scale:g}_" + "_".join(f"{k}{v:g}" for k, v in kw.items())
print(tag, json.dumps({k: round(v, 3) if isinstance(v, float) else v for k, v in res.items()}))
json.dump(res, open(tag + ".json", "w"), indent=1)
