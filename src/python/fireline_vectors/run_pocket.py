# Run one candidate method on the Pocket fire countdown raster (exported from
# daily_progression.gdb to Daily_Progression_countdown.npy).
# usage: python run_pocket.py <method> [key=value ...]
#   method: edt | edt50 | harmonic | slip | huygens | registration
import json
import sys
import time

import numpy as np

import fv_common as fc

method = sys.argv[1]
kw = {}
for a in sys.argv[2:]:
    k, v = a.split("=")
    kw[k] = int(v) if k in ("maxiter", "iters", "steps") else float(v)

CELL, LEAD_H = 10.0, 24.0
cd = np.load("Daily_Progression_countdown.npy")
idx_full, times = fc.countdown_to_idx(cd)
sl = fc.bbox_slices(idx_full > 0, 60)
idx = idx_full[sl]
np.savez_compressed("pocket_idx.npz", idx=idx, times=times, r0=sl[0].start, c0=sl[1].start)
print(f"{idx.shape}, {len(times)} perimeters, times (h) = {times}")

t = time.time()
if method in ("edt", "edt50"):
    import methods_basic as mb
    out = mb.gradient_field(mb.edt_blend_T(idx, times, CELL, LEAD_H), CELL,
                            sigma=5.0 if method == "edt50" else 0.0)
elif method in ("harmonic", "slip"):
    import methods_basic as mb
    out = mb.harmonic(idx, times, CELL, LEAD_H)
    if method == "slip":
        out = mb.slip_closure(idx, out, CELL, kw.get("ell", 400.0))
elif method == "huygens":
    import methods_huygens as mh
    out = mh.huygens_inverse(idx, times, CELL, LEAD_H, **kw)
elif method == "registration":
    import methods_registration as mr
    out = mr.registration(idx, times, CELL, LEAD_H, **kw)
else:
    raise ValueError(method)
elapsed = time.time() - t

tag = "pocket_" + method + "".join(f"_{k}{v:g}" for k, v in kw.items())
arrays = {k: v.astype(np.float32) for k, v in out.items() if isinstance(v, np.ndarray)}
np.savez_compressed(tag + ".npz", **arrays)
json.dump(dict(seconds=elapsed, kw=kw, log=out.get("log")), open(tag + ".json", "w"), indent=1)
print(f"{tag}: {elapsed:.0f}s")
