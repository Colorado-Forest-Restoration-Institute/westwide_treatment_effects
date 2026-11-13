# usage: python bench_one.py <scenario> <method> [key=value ...]
#   method: huygens | registration
import json
import sys
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import fv_common as fc

name, method = sys.argv[1], sys.argv[2]
kw = {}
for arg in sys.argv[3:]:
    k, v = arg.split("=")
    kw[k] = float(v) if k not in ("maxiter", "iters", "steps") else int(v)

d = dict(np.load(f"truth_{name}.npz"))
cell, lead = float(d["cell"]), float(d["lead"])
idx, times = d["idx"], d["times"]
d["re50"], d["rn50"] = fc.smooth_vectors_by_label(d["re"], d["rn"], idx, 5.0)

t = time.time()
if method == "huygens":
    import methods_huygens as mh
    out = mh.huygens_inverse(idx, times, cell, lead, **kw)
else:
    import methods_registration as mr
    out = mr.registration(idx, times, cell, lead, **kw)
elapsed = time.time() - t
res = fc.evaluate(out, d, idx)
res["seconds"] = elapsed
tag = f"{method}_{name}_" + "_".join(f"{k}{v}" for k, v in kw.items())
print(tag)
print(json.dumps(res, indent=1))
np.savez_compressed(tag + ".npz", **{k: v for k, v in out.items() if isinstance(v, np.ndarray)})
json.dump(dict(res=res, log=out.get("log"), kw=kw), open(tag + ".json", "w"), indent=1)

fig, ax = plt.subplots(1, 2, figsize=(13, 6.5))
tv = (d["re"] * d["rs"], d["rn"] * d["rs"])
fc.draw_field(ax[0], idx, *tv, np.hypot(*tv), "TRUTH ray", step=18, vlim=(0.5, 2.5))
fc.draw_field(ax[1], idx, out["ve"], out["vn"], np.hypot(out["ve"], out["vn"]), tag, step=18, vlim=(0.5, 2.5))
plt.tight_layout()
plt.savefig(tag + ".png", dpi=70)
