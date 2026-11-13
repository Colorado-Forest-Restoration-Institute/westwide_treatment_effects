# === description ====
# Synthetic fires with KNOWN arrival time and spread vectors, for scoring the
# candidate methods. Truth is simulated on a 5 m grid with a 16-direction
# anisotropic Huygens (graph eikonal) model, then observed the way the real
# pipeline sees a fire: 10 m cells labelled by which perimeter first contains
# them.
#
# Scenarios
#   ellipse   - uniform wind, focal-ellipse wavelet (LB ~1.7), fine fuel noise
#   complex   - egg-shaped (non-elliptical) wavelets, heading field that
#               meanders in space and shifts between days, patchy ROS, a lake
#               and a ridge with a gap
#   isotropic - no wind/slope anisotropy, patchy ROS plus a fast canyon
#
# Truth "ray" vectors are the direction/speed of the shortest-path ray into
# each cell - the path a point on the fire front actually travelled. Truth
# "normal" vectors come from a lightly smoothed arrival-time gradient.

import os
import sys

import numpy as np

import fv_common as fc

HERE = os.path.dirname(os.path.abspath(__file__))


def _seg_dist(X, Y, p, q):
    px, py = p
    qx, qy = q
    vx, vy = qx - px, qy - py
    t = np.clip(((X - px) * vx + (Y - py) * vy) / (vx * vx + vy * vy), 0, 1)
    return np.hypot(X - px - t * vx, Y - py - t * vy)


def scenario(name, seed=1, fine=5.0, size_m=6000.0):
    rng = np.random.default_rng(seed)
    H = W = int(round(size_m / fine))
    rows, cols = np.mgrid[0:H, 0:W]
    X, Y = cols * fine, (H - 1 - rows) * fine
    mask = np.ones((H, W), bool)
    noise = fc.random_field((H, W), 20.0 / fine, rng)

    def rf(corr_m):
        return fc.random_field((H, W), corr_m / fine, rng)

    if name == "ellipse":
        S = 12.0 * np.exp(0.25 * noise)          # semi-latus rectum, m/h
        e, th = 0.8, np.radians(45.0)
        p = dict(kind="focal", S=S, be=e * np.cos(th), bn=e * np.sin(th))
        params = [p] * 4
        times = np.array([12.0, 36.0, 60.0, 84.0])
        ign = (1200.0, 1200.0)
    elif name == "complex":
        meander = 35.0 * rf(1500.0)
        Rh = 32.0 * np.exp(0.35 * rf(600.0) + 0.3 * noise)
        params = [dict(kind="egg", Rh=Rh, Rb=0.1 * Rh, th=np.radians(d + meander), p=2.5)
                  for d in (60.0, 60.0, 15.0, 110.0)]
        lake = ((X - 3200) / 400) ** 2 + ((Y - 2600) / 250) ** 2 < 1
        ridge = (_seg_dist(X, Y, (500, 4300), (4500, 4700)) < 8) & (np.abs(X - 2500) > 150)
        mask &= ~lake & ~ridge
        times = np.array([10.0, 34.0, 58.0, 82.0])
        ign = (1500.0, 1800.0)
    elif name == "isotropic":
        R = 12.0 * np.exp(0.45 * rf(700.0) + 0.3 * noise)
        yc = 3000 + 600 * np.sin(2 * np.pi * X / 4000.0)
        R = np.where(np.abs(Y - yc) < 60, 3.0 * R, R)
        params = [dict(kind="focal", S=R, be=0.0, bn=0.0)] * 4
        times = np.array([12.0, 36.0, 60.0, 84.0])
        ign = (2200.0, 2600.0)
    else:
        raise ValueError(name)
    ign_mask = np.hypot(X - ign[0], Y - ign[1]) <= 15.0
    return dict(name=name, fine=fine, mask=mask, params=params, times=times,
                ign_mask=ign_mask & mask)


def heading_prior(name, bias_deg=15.0, noise_deg=20.0, ecc_scale=0.8, seed=99, cell=10.0):
    """Imperfect stand-in for a WindNinja + slope heading prior: the true
    heading rotated by a constant bias plus a smooth random error (3 km
    correlation), with the true eccentricity scaled by ecc_scale. Returns a
    callable k -> (beta_east, beta_north) rasters at the observation grid."""
    sc = scenario(name)
    rng = np.random.default_rng(seed)
    f = int(round(cell / sc["fine"]))
    shape = sc["mask"].shape
    err = np.radians(bias_deg + noise_deg * fc.random_field(shape, 3000.0 / sc["fine"], rng))

    def prior(k):
        p = sc["params"][k - 1]
        if p["kind"] == "focal":
            be = np.broadcast_to(p["be"], shape)
            bn = np.broadcast_to(p["bn"], shape)
            th, e = np.arctan2(bn, be), np.hypot(be, bn)
        else:
            q = p["Rb"].mean() / p["Rh"].mean()
            th, e = p["th"], np.full(shape, (1 - q) / (1 + q))
        th, e = (th + err)[::f, ::f], (e * ecc_scale)[::f, ::f]
        return e * np.cos(th), e * np.sin(th)

    return prior


def _slowness(p, flat_nodes, ue, un):
    if p["kind"] == "focal":
        S = p["S"].ravel()[flat_nodes]
        be = p["be"] if np.isscalar(p["be"]) else p["be"].ravel()[flat_nodes]
        bn = p["bn"] if np.isscalar(p["bn"]) else p["bn"].ravel()[flat_nodes]
        return (1.0 - ue * be - un * bn) / S
    th = p["th"].ravel()[flat_nodes]
    cospsi = ue * np.cos(th) + un * np.sin(th)
    Rh = p["Rh"].ravel()[flat_nodes]
    Rb = p["Rb"].ravel()[flat_nodes]
    return 1.0 / (Rb + (Rh - Rb) * ((1 + cospsi) / 2) ** p["p"])


def simulate(sc, radius=2):
    g = fc.GridGraph(sc["mask"], sc["fine"], radius=radius)
    W = sc["mask"].shape[1]
    flat = g.rr * W + g.cc
    ue, un, L = g.edge_geometry()
    T = np.full(g.n, np.inf)
    pred = np.full(g.n, -1, np.int64)
    T[g.node_of[sc["ign_mask"]]] = 0.0
    t_prev = 0.0
    for k, t_end in enumerate(sc["times"]):
        p = sc["params"][k]
        w = 0.5 * L * (_slowness(p, flat[g.src], ue, un) + _slowness(p, flat[g.dst], ue, un))
        seeds = np.nonzero(T <= t_prev)[0]
        Tk, pk = g.solve(w, seeds, T[seeds], limit=t_end - T[seeds].min() + 1e-6)
        new = (Tk <= t_end) & ~(T <= t_prev)
        T[new] = Tk[new]
        pred[new] = pk[new]
        t_prev = t_end
        print(f"  period {k}: {new.sum()} new cells")
    return g, T, pred


def make_truth(name, cell=10.0):
    sc = scenario(name)
    g, T, pred = simulate(sc)
    f = int(round(cell / sc["fine"]))
    re5, rn5, rs5 = g.ray_vectors(T, pred, k=6)
    T5 = g.to_raster(T)                       # nan on barriers, inf unburned
    T10 = fc.block_nanmean(T5, f)
    barrier10 = fc.block_nanmean(np.where(sc["mask"], 0.0, 1.0), f) > 0
    T10[barrier10] = np.nan
    re = fc.block_nanmean(g.to_raster(re5), f)
    rn = fc.block_nanmean(g.to_raster(rn5), f)
    re, rn = fc.unit(re, rn)
    rs = fc.block_nanmean(g.to_raster(rs5), f)
    idx = fc.perimeters_to_idx(T10, sc["times"])
    burned = idx > 0
    Tb = np.where(burned, T10, np.nan)
    Ts = fc.smooth_masked(Tb, burned, 1.0)
    g_row, g_col = np.gradient(Ts, cell)
    mag = np.hypot(g_col, g_row)
    with np.errstate(invalid="ignore", divide="ignore"):
        ne, nn, F = g_col / mag, -g_row / mag, 1.0 / mag
    for a in (re, rn, rs, ne, nn, F):
        a[~burned] = np.nan
    return dict(idx=idx, times=sc["times"], cell=cell, T=Tb, re=re, rn=rn, rs=rs,
                ne=ne, nn=nn, F=F, lead=float(sc["times"][0]), barrier=barrier10)


def load_truth(name):
    path = os.path.join(HERE, f"truth_{name}.npz")
    if not os.path.exists(path):
        print(f"simulating {name} ...")
        tr = make_truth(name)
        np.savez_compressed(path, **tr)
    d = dict(np.load(path))
    d["cell"] = float(d["cell"])
    d["lead"] = float(d["lead"])
    # truth at the 50 m analysis scale (vector mean within each interval)
    d["re50"], d["rn50"] = fc.smooth_vectors_by_label(d["re"], d["rn"], d["idx"], 5.0)
    return d


if __name__ == "__main__":
    for nm in sys.argv[1:] or ["ellipse", "complex", "isotropic"]:
        tr = load_truth(nm)
        print(nm, "cells per perimeter:", np.bincount(tr["idx"].ravel()))
