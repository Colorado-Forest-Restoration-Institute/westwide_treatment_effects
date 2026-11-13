# === description ====
# P3: inverse anisotropic Huygens spread ("fire-behaviour tomography").
#
# Each perimeter interval is explained by a spread model, not by interpolating
# isochrones. Local fire behaviour is an elliptical Huygens wavelet with the
# ignition point at its rear focus (Anderson/Richards-style fire ellipse):
#
#     slowness in travel direction u:   s(x, u) = exp(-a(x)) * (1 - u . beta(x))
#
# i.e. ray speed r(u) = exp(a) / (1 - u . beta): head ROS exp(a)/(1-|beta|)
# along beta, backing ROS exp(a)/(1+|beta|), eccentricity |beta| < 1. (This
# is a Randers metric - mathematically the same as Zermelo's navigation
# problem, a boat in a current.) a(x) and beta(x) are bilinear interpolations
# of coarse control grids with spacings `ell` (speed) and `ell_aniso`
# (anisotropy) meters: those spacings are the method's explicit observation
# scales.
#
# Fit: first-arrival times T from the earlier perimeter (a discrete eikonal
# solve on a 16-direction grid graph, Dijkstra) should reach the cells just
# outside the later perimeter at t1, and not later than t1 anywhere inside.
# The exact gradient of that misfit w.r.t. every edge travel time is the
# receiver misfit summed over each edge's downstream subtree of the
# shortest-path tree (the adjoint-state method of seismic traveltime
# tomography, discretized). L-BFGS, coarse-to-fine over the grid spacings.
#
# Output per cell: the ray (the path a point on the front travelled) direction
# and speed, the normal rate of spread, and the fitted "fire behaviour" fields
# (head ROS, heading, eccentricity).

import time

import numpy as np
from scipy import ndimage as ndi
from scipy import sparse
from scipy.optimize import minimize
from scipy.sparse.linalg import spsolve

import fv_common as fc


def _bilinear_matrix(rows, cols, h, w, G):
    """Sparse (n, ng) bilinear interpolation from a control grid with spacing
    G cells covering an h x w window."""
    ni = max(int(np.ceil((h - 1) / G)) + 1, 2)
    nj = max(int(np.ceil((w - 1) / G)) + 1, 2)
    fr, fcl = rows / G, cols / G
    i0 = np.clip(np.floor(fr).astype(int), 0, ni - 2)
    j0 = np.clip(np.floor(fcl).astype(int), 0, nj - 2)
    wr, wc = fr - i0, fcl - j0
    n = rows.size
    I = np.repeat(np.arange(n), 4)
    J = np.stack([i0 * nj + j0, i0 * nj + j0 + 1, (i0 + 1) * nj + j0, (i0 + 1) * nj + j0 + 1], 1).ravel()
    V = np.stack([(1 - wr) * (1 - wc), (1 - wr) * wc, wr * (1 - wc), wr * wc], 1).ravel()
    return sparse.csr_matrix((V, (I, J)), shape=(n, ni * nj)), ni, nj


def _grid_diff(ni, nj):
    """First-difference operator (edges x nodes) of an ni x nj grid."""
    idx = np.arange(ni * nj).reshape(ni, nj)
    a = np.concatenate([idx[:, :-1].ravel(), idx[:-1, :].ravel()])
    b = np.concatenate([idx[:, 1:].ravel(), idx[1:, :].ravel()])
    e = np.arange(a.size)
    return sparse.csr_matrix((np.concatenate([np.ones(a.size), -np.ones(a.size)]),
                              (np.concatenate([e, e]), np.concatenate([a, b]))),
                             shape=(a.size, ni * nj))


class IntervalFit:
    """Fits (a, beta) for one perimeter interval."""

    def __init__(self, ann, cell, radius=2, emax=0.95, huber=0.05,
                 w_inside=1.0, lam_smooth=1e-3, lam_aniso=2e-5, beta_prior=None,
                 ray_mode="gradient", sigma_T=1.5):
        self.cell, self.emax, self.huber = cell, emax, huber
        self.ray_mode, self.sigma_T = ray_mode, sigma_T
        # Optional heading prior, as a dict:
        #   {"mode": "full",      "e": raster, "n": raster}
        #       pull beta toward this whole vector - direction AND magnitude.
        #       Magnitude normally derives from wind SPEED, so any estimate made
        #       this way is a function of wind speed and must not be used as the
        #       response in a wind-speed analysis (see docs/DAG).
        #   {"mode": "direction", "e": raster, "n": raster}
        #       (e, n) is a UNIT heading. Only the component of beta
        #       perpendicular to it is penalised, so the fitted eccentricity
        #       stays free and is determined by perimeter geometry alone.
        # A zero-length prior vector degrades gracefully to the default pull
        # toward isotropy, so calm or flat cells need no special casing.
        if isinstance(beta_prior, (tuple, list)):
            beta_prior = dict(mode="full", e=beta_prior[0], n=beta_prior[1])
        self.beta_prior = beta_prior
        self.w_inside, self.lam_smooth, self.lam_aniso = w_inside, lam_smooth, lam_aniso
        self.t0, self.t1 = ann["t0"], ann["t1"]
        self.dt = self.t1 - self.t0
        A = ann["A"]
        self.sl = sl = fc.bbox_slices(A, radius + 3)
        Aw = A[sl]
        ring_in = ann["earlier"][sl] & ndi.binary_dilation(Aw, fc.SQUARE, iterations=radius + 1)
        ring_out = ann["later"][sl] & ndi.binary_dilation(Aw, fc.SQUARE, iterations=2)
        seeds, sinks = ann["seeds"][sl], ann["sinks"][sl]
        self.g = g = fc.GridGraph(Aw | ring_in | ring_out, cell, radius=radius)
        self.ue, self.un, self.L = g.edge_geometry()
        nd = g.node_of
        self.sources = np.concatenate([nd[ring_in], nd[seeds & Aw]])
        self.receivers = nd[(ring_out & ndi.binary_dilation(Aw, fc.CROSS)) | sinks]
        self.inside = nd[Aw & ~seeds]
        self.Aw = Aw
        self.last = dict(data_rms=np.nan)

    # -- parameterization --------------------------------------------------
    def set_grid(self, ell_a, ell_b):
        h, w = self.Aw.shape
        r, c = self.g.rr.astype(float), self.g.cc.astype(float)
        self.blocks = []
        for ell in (ell_a, ell_b, ell_b):
            G = max(ell / self.cell, 2.0)
            B, ni, nj = _bilinear_matrix(r, c, h, w, G)
            self.blocks.append(dict(B=B, D=_grid_diff(ni, nj), ng=ni * nj, shape=(ni, nj), G=G))
        self.off = np.cumsum([0] + [b["ng"] for b in self.blocks])
        self.prior_mode = None
        self.prior_e = self.prior_n = None
        if self.beta_prior is not None:
            blk = self.blocks[1]
            gi, gj = np.meshgrid(np.arange(blk["shape"][0]) * blk["G"],
                                 np.arange(blk["shape"][1]) * blk["G"], indexing="ij")
            gi = np.clip(gi, 0, h - 1).ravel() + self.sl[0].start
            gj = np.clip(gj, 0, w - 1).ravel() + self.sl[1].start
            H, W = self.beta_prior["e"].shape
            rc = [np.clip(gi, 0, H - 1), np.clip(gj, 0, W - 1)]
            pe = np.nan_to_num(ndi.map_coordinates(self.beta_prior["e"], rc, order=1))
            pn = np.nan_to_num(ndi.map_coordinates(self.beta_prior["n"], rc, order=1))
            self.prior_mode = self.beta_prior["mode"]
            if self.prior_mode == "full":
                # convert a target beta into the unconstrained b it maps from:
                # beta = emax * b / sqrt(1 + |b|^2)  =>  |b| = m / sqrt(emax^2 - m^2)
                mag = np.hypot(pe, pn)
                m = np.minimum(mag, 0.98 * self.emax)
                scale = np.where(mag > 1e-12, m / np.maximum(mag, 1e-12), 0.0) / np.sqrt(
                    np.maximum(self.emax ** 2 - m ** 2, 1e-12))
                self.prior_e, self.prior_n = pe * scale, pn * scale
            else:
                # unit heading; zero length where there is no prior information
                mag = np.hypot(pe, pn)
                ok = mag > 1e-9
                self.prior_e = np.where(ok, pe / np.maximum(mag, 1e-12), 0.0)
                self.prior_n = np.where(ok, pn / np.maximum(mag, 1e-12), 0.0)

    def _split(self, p):
        return [p[self.off[s]:self.off[s + 1]] for s in range(3)]

    def node_params(self, p):
        a, bx, by = (blk["B"] @ v for blk, v in zip(self.blocks, self._split(p)))
        rho = np.sqrt(1 + bx * bx + by * by)
        return a, bx, by, rho, self.emax * bx / rho, self.emax * by / rho

    def forward(self, p):
        a, bx, by, rho, be, bn = self.node_params(p)
        sig = np.exp(-a)
        g = self.g
        s_src = sig[g.src] * (1 - self.ue * be[g.src] - self.un * bn[g.src])
        s_dst = sig[g.dst] * (1 - self.ue * be[g.dst] - self.un * bn[g.dst])
        T, pred = g.solve(0.5 * self.L * (s_src + s_dst), self.sources, self.t0)
        return T, pred, (a, bx, by, rho, be, bn, sig)

    # -- objective ---------------------------------------------------------
    def objective(self, p):
        g = self.g
        T, pred, (a, bx, by, rho, be, bn, sig) = self.forward(p)
        n = g.n
        b = np.zeros(n)
        # receivers arrive at t1 (Huber, in units of the interval length)
        Tr = T[self.receivers]
        okr = np.isfinite(Tr)
        nr = max(okr.sum(), 1)
        r = (Tr[okr] - self.t1) / self.dt
        d = self.huber
        absr = np.abs(r)
        phi = np.where(absr <= d, 0.5 * r * r, d * (absr - 0.5 * d)).sum() / nr
        np.add.at(b, self.receivers[okr], np.clip(r, -d, d) / self.dt / nr)
        # nothing inside the later perimeter arrives after t1
        Ti = T[self.inside]
        oki = np.isfinite(Ti)
        ni_ = max(oki.sum(), 1)
        q = np.maximum(0.0, (Ti[oki] - self.t1) / self.dt)
        phi += self.w_inside * np.sum(q * q) / ni_
        np.add.at(b, self.inside[oki], self.w_inside * 2 * q / self.dt / ni_)

        # adjoint: dphi/dw_e = misfit summed over the subtree below edge e
        S = g.subtree_sum(T, pred, b)
        j = np.nonzero(pred >= 0)[0]
        i = pred[j]
        de = (g.cc[j] - g.cc[i]) * self.cell
        dn = -(g.rr[j] - g.rr[i]) * self.cell
        Lij = np.hypot(de, dn)
        ue, un = de / Lij, dn / Lij
        coef = 0.5 * Lij * S[j]
        gs = (np.bincount(i, coef * (1 - ue * be[i] - un * bn[i]), n)
              + np.bincount(j, coef * (1 - ue * be[j] - un * bn[j]), n))
        gbe = -(np.bincount(i, coef * sig[i] * ue, n) + np.bincount(j, coef * sig[j] * ue, n))
        gbn = -(np.bincount(i, coef * sig[i] * un, n) + np.bincount(j, coef * sig[j] * un, n))
        ga = -sig * gs
        fac = self.emax / rho
        proj = (bx * gbe + by * gbn) / (rho * rho)
        node_grads = (ga, fac * (gbe - bx * proj), fac * (gbn - by * proj))
        grad = np.concatenate([blk["B"].T @ gn_ for blk, gn_ in zip(self.blocks, node_grads)])

        # smoothness, independently per control grid
        for s, (blk, v) in enumerate(zip(self.blocks, self._split(p))):
            Dv = blk["D"] @ v
            m = max(blk["D"].shape[0], 1)
            phi += self.lam_smooth * (Dv @ Dv) / m
            gsl = slice(self.off[s], self.off[s + 1])
            grad[gsl] += self.lam_smooth * 2 * (blk["D"].T @ Dv) / m

        # anisotropy penalty, joint over (bx, by) because a direction-only
        # prior couples the two components
        ng = self.blocks[1]["ng"]
        sx = slice(self.off[1], self.off[2])
        sy = slice(self.off[2], self.off[3])
        bx, by = p[sx], p[sy]
        lam = self.lam_aniso / ng
        if self.prior_mode == "full":
            dx, dy = bx - self.prior_e, by - self.prior_n
            phi += lam * (dx @ dx + dy @ dy)
            grad[sx] += lam * 2 * dx
            grad[sy] += lam * 2 * dy
        elif self.prior_mode == "direction":
            # penalise only the part of b across the prior heading, leaving its
            # magnitude free, plus a one-sided term so b cannot settle on the
            # reverse heading. Where the prior vector is zero this reduces
            # exactly to the isotropy pull below.
            hx, hy = self.prior_e, self.prior_n
            par = bx * hx + by * hy
            px_, py_ = bx - par * hx, by - par * hy
            phi += lam * (px_ @ px_ + py_ @ py_)
            grad[sx] += lam * 2 * (px_ - (px_ * hx + py_ * hy) * hx)
            grad[sy] += lam * 2 * (py_ - (px_ * hx + py_ * hy) * hy)
            neg = np.minimum(par, 0.0)
            phi += lam * (neg @ neg)
            grad[sx] += lam * 2 * neg * hx
            grad[sy] += lam * 2 * neg * hy
        else:
            phi += lam * (bx @ bx + by @ by)
            grad[sx] += lam * 2 * bx
            grad[sy] += lam * 2 * by
        self.last = dict(data_rms=float(np.sqrt(np.mean(r * r))) if r.size else np.nan)
        return phi, grad

    # -- fitting -----------------------------------------------------------
    def initial_params(self):
        # constant isotropic speed that brings the median receiver in on time
        T, _ = self.g.solve(self.L, self.sources, 0.0)
        D = T[self.receivers]
        D = D[np.isfinite(D)]
        v0 = np.median(D) / self.dt if D.size else 10.0
        # start from the prior only when it carries a magnitude; a direction
        # prior says nothing about how anisotropic the fire was, so that case
        # starts isotropic and lets the perimeters set the magnitude.
        if self.prior_mode == "full":
            bx0, by0 = self.prior_e, self.prior_n
        else:
            bx0 = np.zeros(self.blocks[1]["ng"])
            by0 = np.zeros(self.blocks[2]["ng"])
        return np.concatenate([np.full(self.blocks[0]["ng"], np.log(max(v0, 1e-3))), bx0, by0])

    def _reproject(self, p_old, blocks_old, off_old):
        out = []
        for s in range(3):
            vals = blocks_old[s]["B"] @ p_old[off_old[s]:off_old[s + 1]]
            B = self.blocks[s]["B"]
            BtB = (B.T @ B + 1e-6 * sparse.eye(B.shape[1])).tocsc()
            out.append(spsolve(BtB, B.T @ vals))
        return np.concatenate(out)

    def fit(self, ell_a, ell_b, stages=(4, 2, 1), maxiter=40, verbose=False):
        p = None
        for f in stages:
            old = (getattr(self, "blocks", None), getattr(self, "off", None))
            self.set_grid(ell_a * f, ell_b * f)
            p = self.initial_params() if p is None else self._reproject(p, *old)
            t = time.time()
            res = minimize(self.objective, p, jac=True, method="L-BFGS-B",
                           options=dict(maxiter=maxiter, maxcor=20))
            p = res.x
            if verbose:
                print(f"    grids {ell_a * f:.0f}/{ell_b * f:.0f} m: phi={res.fun:.3g} "
                      f"rms={self.last['data_rms']:.3f} nit={res.nit} {time.time() - t:.1f}s")
        self.p = p
        return p

    # -- products ----------------------------------------------------------
    def products(self, kback=3, stretch=True):
        g = self.g
        T, pred, (a, bx, by, rho, be, bn, sig) = self.forward(self.p)
        rho_time = np.ones(g.n)
        if stretch:
            # rescale time along each ray so its receiver lands exactly on t1
            rec_b = np.zeros(g.n)
            cnt_b = np.zeros(g.n)
            Tr = T[self.receivers]
            ok = np.isfinite(Tr)
            np.add.at(rec_b, self.receivers[ok], (Tr[ok] - self.t0) / self.dt)
            np.add.at(cnt_b, self.receivers[ok], 1.0)
            num = g.subtree_sum(T, pred, rec_b)
            cnt = g.subtree_sum(T, pred, cnt_b)
            R = g.to_raster(np.where(cnt > 0, num / np.maximum(cnt, 1), np.nan))
            miss = ~np.isfinite(R) & g.mask
            if miss.any() and np.isfinite(R).any():
                _, (ir, ic) = ndi.distance_transform_edt(~np.isfinite(R), return_indices=True)
                R[miss] = R[ir[miss], ic[miss]]
            rho_time = np.clip(R[g.rr, g.cc], 0.2, 5.0)
        Tc = self.t0 + (T - self.t0) / rho_time
        if self.ray_mode == "tree":
            # direction of the last few shortest-path edges (quantized by the
            # stencil), normal from the metric: grad T || sigma * (u - beta)
            ue, un, spd = g.ray_vectors(Tc, pred, k=kback)
            ne_, nn_ = ue - be, un - bn
            gmag = sig * np.hypot(ne_, nn_) / rho_time
            ne_, nn_ = fc.unit(ne_, nn_)
        else:
            # smooth grad T, then invert the metric: for this wavelet the ray
            # direction u satisfies u = beta + lam * n with |u| = 1, so
            # lam = -(beta.n) + sqrt((beta.n)^2 + 1 - |beta|^2). Ray speed is
            # the one consistent with T along u: 1 / (grad T . u).
            Tr = g.to_raster(Tc)
            valid = np.isfinite(Tr)
            Ts = fc.smooth_masked(Tr, valid, self.sigma_T)
            g_row, g_col = np.gradient(Ts, self.cell)
            ge, gn = g_col[g.rr, g.cc], -g_row[g.rr, g.cc]
            gmag = np.hypot(ge, gn)
            ne_, nn_ = fc.unit(ge, gn)
            bdotn = be * ne_ + bn * nn_
            lam = -bdotn + np.sqrt(bdotn ** 2 + 1 - (be ** 2 + bn ** 2))
            ue, un = fc.unit(be + lam * ne_, bn + lam * nn_)
            with np.errstate(invalid="ignore", divide="ignore"):
                spd = 1.0 / (ge * ue + gn * un)
            spd[~(spd > 0)] = np.nan
        head = np.exp(a) / (1 - np.hypot(be, bn))
        vals = dict(T=Tc, ue=ue, un=un, spd=spd, ne=ne_, nn=nn_, F=1.0 / gmag,
                    head=head * rho_time, ecc=np.hypot(be, bn), he=be, hn=bn, rho=rho_time)
        return {k: g.to_raster(v) for k, v in vals.items()}


def huygens_inverse(idx, times, cell, lead, ell=1000.0, ell_aniso=None, radius=2,
                    stages=(4, 2, 1), maxiter=40, smooth_out=1.5, verbose=True,
                    beta_prior=None, **kw):
    """beta_prior: optional callable k -> (be, bn) rasters (or None) giving a
    heading/eccentricity prior for interval k."""
    ell_aniso = ell if ell_aniso is None else ell_aniso
    keys = ["T", "ue", "un", "spd", "ne", "nn", "F", "head", "ecc", "he", "hn", "rho"]
    full = {k: np.full(idx.shape, np.nan) for k in keys}
    log = []
    for ann in fc.iter_annuli(idx, times, lead):
        t = time.time()
        prior = beta_prior(ann["k"]) if beta_prior is not None else None
        fit = IntervalFit(ann, cell, radius=radius, beta_prior=prior, **kw)
        if verbose:
            print(f"  interval {ann['k']}: {ann['A'].sum()} cells, {fit.g.n} nodes, "
                  f"{fit.receivers.size} receivers, {ann['n_spots']} spot seeds")
        fit.fit(ell, ell_aniso, stages=stages, maxiter=maxiter, verbose=verbose)
        pr = fit.products()
        for k in keys:
            full[k][fit.sl][fit.Aw] = pr[k][fit.Aw]
        log.append(dict(k=ann["k"], cells=int(ann["A"].sum()), seconds=time.time() - t,
                        data_rms=fit.last["data_rms"]))
    ve, vn = full["ue"], full["un"]
    if smooth_out:
        ve, vn = fc.smooth_vectors_by_label(ve, vn, idx, smooth_out)
    spd = full["spd"]
    return dict(T=full["T"], ne=full["ne"], nn=full["nn"], F=full["F"],
                ve=ve * spd, vn=vn * spd, head=full["head"], ecc=full["ecc"],
                he=full["he"], hn=full["hn"], rho=full["rho"], log=log)
