# === description ====
# Candidate methods built on an interpolated arrival-time surface T:
#
#   P0  edt_blend_T      - the current interpolateMomentOfBurn.py approach
#                          (signed-distance blending), re-implemented without
#                          arcpy, + gradient_field() as the "flow" step.
#   P1  harmonic         - Laplace (potential-flow / steady heat) interpolation
#                          of each interval, the canonical FEM problem.
#   P2  slip_closure     - keeps the normal rate of spread from any T, and
#                          fills in the unobservable tangential component by
#                          minimizing spatial variation of the velocity field
#                          (Horn-Schunck-style regularization of the aperture
#                          problem).

import numpy as np
from scipy import ndimage as ndi
from scipy import sparse
from scipy.sparse.linalg import spsolve

from fv_common import bbox_slices, iter_annuli, smooth_masked

NBR4 = ((0, 1), (0, -1), (1, 0), (-1, 0))


def gradient_field(T, cell, sigma=0.0):
    """Direction = normalized gradient of T, normal ROS = 1/|grad T|.
    sigma (cells) > 0 smooths T first (Gaussian scale-space derivative)."""
    valid = np.isfinite(T)
    Ts = smooth_masked(T, valid, sigma) if sigma > 0 else T
    g_row, g_col = np.gradient(Ts, cell)
    return field_from_grad(T, g_col, -g_row)


def field_from_grad(T, ge, gn):
    mag = np.hypot(ge, gn)
    with np.errstate(invalid="ignore", divide="ignore"):
        ne, nn, F = ge / mag, gn / mag, 1.0 / mag
    bad = ~np.isfinite(F) | (mag <= 0)
    for a in (ne, nn, F):
        a[bad] = np.nan
    return dict(T=T, ne=ne, nn=nn, F=F, ve=F * ne, vn=F * nn)


# === P0: signed-distance blend (current method) ===
def edt_blend_T(idx, times, cell, lead):
    T = np.full(idx.shape, np.nan)
    for a in iter_annuli(idx, times, lead):
        d_in = ndi.distance_transform_edt(~(a["earlier"] | a["seeds"]))
        d_out = ndi.distance_transform_edt(~(a["later"] | a["sinks"]))
        with np.errstate(invalid="ignore", divide="ignore"):
            s = d_in / (d_in + d_out)
        A = a["A"]
        T[A] = a["t0"] + s[A] * (a["t1"] - a["t0"])
    return T


# === P1: harmonic interpolation ===
def harmonic(idx, times, cell, lead):
    """Solve Laplace(u) = 0 on each interval's new growth with u = 0 on the
    earlier perimeter (and spot seeds) and u = 1 on the later perimeter (and
    sinks); T = t0 + u * dt. 5-point finite differences on the raster, which
    is the same stiffness matrix as bilinear FEM on this grid up to lumping."""
    H, W = idx.shape
    T = np.full(idx.shape, np.nan)
    ge = np.full(idx.shape, np.nan)
    gn = np.full(idx.shape, np.nan)
    for a in iter_annuli(idx, times, lead):
        sl = bbox_slices(a["A"], pad=1)
        free = (a["A"] & ~a["seeds"] & ~a["sinks"])[sl]
        zero = (a["earlier"] | a["seeds"])[sl]
        one = (a["later"] | a["sinks"])[sl] & ~zero
        h, w = free.shape
        rr, cc = np.nonzero(free)
        m = rr.size
        nid = np.full((h, w), -1, np.int64)
        nid[rr, cc] = np.arange(m)
        diag = np.zeros(m)
        rhs = np.zeros(m)
        I, J = [], []
        for dr, dc in NBR4:
            r2, c2 = rr + dr, cc + dc
            inb = (r2 >= 0) & (r2 < h) & (c2 >= 0) & (c2 < w)
            r2c, c2c = np.clip(r2, 0, h - 1), np.clip(c2, 0, w - 1)
            is_free = inb & free[r2c, c2c]
            is_zero = inb & zero[r2c, c2c]
            is_one = inb & one[r2c, c2c]
            diag += is_free | is_zero | is_one
            rhs += is_one
            i = np.nonzero(is_free)[0]
            I.append(i)
            J.append(nid[r2c[i], c2c[i]])
        I, J = np.concatenate(I), np.concatenate(J)
        M = sparse.csr_matrix(
            (np.concatenate([diag, -np.ones(I.size)]),
             (np.concatenate([np.arange(m), I]), np.concatenate([np.arange(m), J]))),
            shape=(m, m))
        u = spsolve(M, rhs) if m else np.zeros(0)

        U = np.full((h, w), np.nan)
        U[zero] = 0.0
        U[one] = 1.0
        U[free] = u
        Up = np.pad(U, 1, constant_values=np.nan)
        with np.errstate(invalid="ignore"), np.testing.suppress_warnings() as sup:
            sup.filter(RuntimeWarning)
            du_dc = np.nanmean(np.stack([Up[1:-1, 2:] - U, U - Up[1:-1, :-2]]), 0)
            du_dr = np.nanmean(np.stack([Up[2:, 1:-1] - U, U - Up[:-2, 1:-1]]), 0)
        dt = a["t1"] - a["t0"]
        Ac = a["A"][sl]
        T[sl][Ac] = a["t0"] + U[Ac] * dt
        ge[sl][Ac] = du_dc[Ac] * dt / cell
        gn[sl][Ac] = -du_dr[Ac] * dt / cell
    return field_from_grad(T, ge, gn)


# === P2: tangential-slip closure ===
def slip_closure(idx, base, cell, ell):
    """v = F n + tau t, where F n is fixed by the arrival-time surface (the
    observable part) and tau(x) minimizes
        sum_edges |v_i - v_j|^2 + (cell/ell)^2 sum_i tau_i^2
    within each interval (edges never cross a perimeter). ell (m) sets how far
    the smoothing reaches. Linear SPD system per interval."""
    F, ne, nn = base["F"], base["ne"], base["nn"]
    ve, vn = F * ne, F * nn
    ve, vn = ve.copy(), vn.copy()
    lam = (cell / ell) ** 2
    valid_all = np.isfinite(F) & np.isfinite(ne)
    for k in range(1, int(idx.max()) + 1):
        A = (idx == k) & valid_all
        if A.sum() < 2:
            continue
        sl = bbox_slices(A, 0)
        Ac = A[sl]
        h, w = Ac.shape
        rr, cc = np.nonzero(Ac)
        m = rr.size
        nid = np.full((h, w), -1, np.int64)
        nid[rr, cc] = np.arange(m)
        Fc, nec, nnc = F[sl][Ac], ne[sl][Ac], nn[sl][Ac]
        te, tn = -nnc, nec
        ae, an = Fc * nec, Fc * nnc
        diag = np.full(m, lam)
        rhs = np.zeros(m)
        I, J, V = [], [], []
        for dr, dc in ((0, 1), (1, 0)):
            r2, c2 = rr + dr, cc + dc
            inb = (r2 < h) & (c2 < w)
            ok = np.zeros(m, bool)
            ok[inb] = Ac[r2[inb], c2[inb]]
            i = np.nonzero(ok)[0]
            j = nid[r2[i], c2[i]]
            c = te[i] * te[j] + tn[i] * tn[j]
            de, dn = ae[i] - ae[j], an[i] - an[j]
            np.add.at(diag, i, 1.0)
            np.add.at(diag, j, 1.0)
            np.add.at(rhs, i, -(te[i] * de + tn[i] * dn))
            np.add.at(rhs, j, te[j] * de + tn[j] * dn)
            I += [i, j]
            J += [j, i]
            V += [-c, -c]
        M = sparse.csr_matrix(
            (np.concatenate(V + [diag]),
             (np.concatenate(I + [np.arange(m)]), np.concatenate(J + [np.arange(m)]))),
            shape=(m, m))
        tau = spsolve(M, rhs)
        ve[sl][Ac] = ae + tau * te
        vn[sl][Ac] = an + tau * tn
    out = dict(base)
    out["ve"], out["vn"] = ve, vn
    return out
