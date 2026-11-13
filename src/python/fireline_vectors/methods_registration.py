# === description ====
# P4: diffeomorphic registration of successive perimeters (the approach used
# in computational anatomy to warp one organ outline onto another).
#
# For each interval, find ONE smooth, stationary velocity field v(x) whose flow
# carries the earlier perimeter onto the later one in unit time:
#     dx/dtau = v(x),  tau in [0, 1]  (tau = fraction of the interval)
# v is a Gaussian-smoothed control field (smoothing length sigma_v = the
# method's scale knob), so it cannot follow pixel-scale wiggles. The loss is
# symmetric: points on the earlier perimeter flowed forward must land on the
# later perimeter, and points on the later perimeter flowed backward must land
# on the earlier one (so every new lobe has to be grown from somewhere), plus a
# small kinetic-energy penalty that picks the least motion among equally good
# fits. Because the field is smooth and stationary, flow lines never cross and
# neighbouring points move together.
#
# Products per cell: arrival time (how long the backward flow takes to reach
# the earlier burned area), the velocity v at that cell (direction + speed),
# and normal ROS from the arrival-time gradient.

import os
import time

import numpy as np
import torch
import torch.nn.functional as tF
from scipy import ndimage as ndi

import fv_common as fc
from methods_basic import gradient_field

torch.set_num_threads(max(1, (os.cpu_count() or 2) // 2))
DT = torch.float32


def signed_distance(inside, cell):
    d_out = ndi.distance_transform_edt(~inside)
    d_in = ndi.distance_transform_edt(inside)
    return np.where(inside, -(d_in - 0.5), d_out - 0.5) * cell


def boundary_points(inside):
    """Pixel-edge midpoints between inside and outside cells, (row, col)."""
    r, c = np.nonzero(inside[:, :-1] != inside[:, 1:])
    p1 = np.stack([r.astype(float), c + 0.5], 1)
    r, c = np.nonzero(inside[:-1, :] != inside[1:, :])
    p2 = np.stack([r + 0.5, c.astype(float)], 1)
    return np.concatenate([p1, p2])


def sample(grid, p_rc, step):
    """Bilinear sample of a (C, h, w) grid with spacing `step` fine cells at
    points in fine-cell (row, col) coordinates -> (N, C)."""
    C, h, w = grid.shape
    y = p_rc[:, 0] / step / (h - 1) * 2 - 1
    x = p_rc[:, 1] / step / (w - 1) * 2 - 1
    g = torch.stack([x, y], 1).view(1, 1, -1, 2)
    out = tF.grid_sample(grid.unsqueeze(0), g, mode="bilinear",
                         padding_mode="border", align_corners=True)
    return out.view(C, -1).t()


def gaussian_blur(m, sigma_cells):
    rad = max(int(np.ceil(3 * sigma_cells)), 1)
    xs = torch.arange(-rad, rad + 1, dtype=DT)
    k = torch.exp(-0.5 * (xs / sigma_cells) ** 2)
    k = k / k.sum()
    C = m.shape[0]
    x = m.unsqueeze(0)
    x = tF.conv2d(x, k.view(1, 1, 1, -1).repeat(C, 1, 1, 1), padding=(0, rad), groups=C)
    x = tF.conv2d(x, k.view(1, 1, -1, 1).repeat(C, 1, 1, 1), padding=(rad, 0), groups=C)
    return x[0]


def huber(x, d=1.0):
    ax = x.abs()
    return torch.where(ax <= d, 0.5 * x * x, d * (ax - 0.5 * d))


class IntervalRegistration:
    def __init__(self, ann, cell, sigma_v, seed_radius=3, max_points=80000):
        self.cell = cell
        self.t0, self.t1 = ann["t0"], ann["t1"]
        self.dt = self.t1 - self.t0
        A = ann["A"]
        seeds = ndi.binary_dilation(ann["seeds"], fc.SQUARE, iterations=seed_radius)
        R0 = ann["earlier"] | seeds
        R1 = ann["earlier"] | A
        pad = int(np.ceil(2.0 * sigma_v / cell)) + 4
        self.sl = fc.bbox_slices(A, pad)
        R0w, R1w = R0[self.sl], R1[self.sl]
        self.Aw = A[self.sl]
        self.h, self.w = self.Aw.shape
        self.sdf0 = torch.tensor(signed_distance(R0w, cell), dtype=DT)[None]
        self.sdf1 = torch.tensor(signed_distance(R1w, cell), dtype=DT)[None]
        rng = np.random.default_rng(0)
        pts = []
        for R in (R0w, R1w):
            P = boundary_points(R)
            if P.shape[0] > max_points:
                P = P[rng.choice(P.shape[0], max_points, replace=False)]
            pts.append(torch.tensor(P, dtype=DT))
        self.P0, self.P1 = pts

    def _vel_rc(self, v, p):
        en = sample(v, p, self.step)                  # east, north (m per unit tau)
        return torch.stack([-en[:, 1], en[:, 0]], 1) / self.cell

    def flow(self, p, v, steps, sign):
        dtau = sign / steps
        for _ in range(steps):
            k1 = self._vel_rc(v, p)
            p = p + dtau * self._vel_rc(v, p + 0.5 * dtau * k1)
        return p

    def loss(self, v, steps):
        q1 = self.flow(self.P0, v, steps, 1.0)
        q0 = self.flow(self.P1, v, steps, -1.0)
        d1 = sample(self.sdf1, q1, 1.0)[:, 0] / self.cell
        d0 = sample(self.sdf0, q0, 1.0)[:, 0] / self.cell
        data = huber(d1).mean() + huber(d0).mean()
        kin = (v ** 2).mean() / self.vref ** 2
        return data + self.lam * kin, data

    def fit(self, sigma_v, stages=(4, 2, 1), iters=60, steps=12, lam=0.05, verbose=False):
        self.lam = lam
        self.gs = max(sigma_v / 4.0, 2 * self.cell)
        self.step = self.gs / self.cell
        hv = int(np.ceil((self.h - 1) / self.step)) + 1
        wv = int(np.ceil((self.w - 1) / self.step)) + 1
        with torch.no_grad():
            d = sample(self.sdf1, self.P0, 1.0)[:, 0].abs()
            self.vref = float(max(np.percentile(d.numpy(), 90), self.cell))
        self.v = torch.zeros(2, hv, wv, dtype=DT)
        for f in stages:
            sig_cells = sigma_v * f / self.gs
            m = torch.zeros(2, hv, wv, dtype=DT, requires_grad=True)
            opt = torch.optim.LBFGS([m], lr=1.0, max_iter=iters, history_size=20,
                                    line_search_fn="strong_wolfe")

            def closure():
                opt.zero_grad()
                L, _ = self.loss(self.v + self.vref * gaussian_blur(m, sig_cells), steps)
                L.backward()
                return L

            t = time.time()
            opt.step(closure)
            with torch.no_grad():
                self.v = self.v + self.vref * gaussian_blur(m, sig_cells)
                L, data = self.loss(self.v, steps)
            if verbose:
                print(f"    sigma {sigma_v * f:.0f} m: loss={L.item():.4g} data={data.item():.4g} "
                      f"{time.time() - t:.1f}s")

    def products(self, steps=24):
        rr, cc = np.nonzero(self.Aw)
        P = torch.tensor(np.stack([rr, cc], 1).astype(np.float32))
        with torch.no_grad():
            en = sample(self.v, P, self.step)
            prev = sample(self.sdf0, P, 1.0)[:, 0]
            tau = torch.ones(P.shape[0])
            found = torch.zeros(P.shape[0], dtype=torch.bool)
            p = P.clone()
            dtau = 1.0 / steps
            for s in range(steps):
                k1 = self._vel_rc(self.v, p)
                p = p - dtau * self._vel_rc(self.v, p - 0.5 * dtau * k1)
                cur = sample(self.sdf0, p, 1.0)[:, 0]
                cross = (~found) & (cur <= 0)
                frac = (prev / (prev - cur).clamp_min(1e-9)).clamp(0, 1)
                tau = torch.where(cross, (s + frac) * dtau, tau)
                found |= cross
                prev = cur
        return (rr, cc, self.t0 + tau.numpy() * self.dt,
                en[:, 0].numpy() / self.dt, en[:, 1].numpy() / self.dt, found.numpy())


def registration(idx, times, cell, lead, sigma_v=300.0, stages=(4, 2, 1), iters=60,
                 steps=12, lam=0.05, verbose=True):
    T = np.full(idx.shape, np.nan)
    ve = np.full(idx.shape, np.nan)
    vn = np.full(idx.shape, np.nan)
    log = []
    for ann in fc.iter_annuli(idx, times, lead):
        t = time.time()
        reg = IntervalRegistration(ann, cell, sigma_v)
        if verbose:
            print(f"  interval {ann['k']}: {ann['A'].sum()} cells, window {reg.h}x{reg.w}, "
                  f"{reg.P0.shape[0]}+{reg.P1.shape[0]} boundary points")
        reg.fit(sigma_v, stages=stages, iters=iters, steps=steps, lam=lam, verbose=verbose)
        rr, cc, Tk, vek, vnk, found = reg.products()
        r0, c0 = reg.sl[0].start, reg.sl[1].start
        T[rr + r0, cc + c0] = Tk
        ve[rr + r0, cc + c0] = vek
        vn[rr + r0, cc + c0] = vnk
        log.append(dict(k=ann["k"], seconds=time.time() - t, reached=float(found.mean())))
    base = gradient_field(T, cell, sigma=1.0)
    return dict(T=T, ne=base["ne"], nn=base["nn"], F=base["F"], ve=ve, vn=vn, log=log)
