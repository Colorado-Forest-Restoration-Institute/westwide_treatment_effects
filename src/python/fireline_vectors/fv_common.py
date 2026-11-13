# === description ====
# Shared utilities for the fireline-vector prototypes.
#
# Conventions used by every prototype:
#   * rasters are numpy arrays indexed [row, col], row 0 = NORTH edge (same as
#     arcpy.RasterToNumPyArray); vector components are (east, north)
#   * time in hours, distance in meters, speed in m/h
#   * `idx` raster: 0 = not burned by the last perimeter; k = 1..K = the cell
#     first appears inside perimeter k (1 = earliest). times[k-1] = time of
#     perimeter k.

import numpy as np
from scipy import ndimage as ndi
from scipy import sparse
from scipy.sparse import csgraph

CROSS = ndi.generate_binary_structure(2, 1)   # 4-connectivity
SQUARE = np.ones((3, 3), bool)                 # 8-connectivity


# === grid graph (anisotropic travel times via Dijkstra) ===
def primitive_offsets(radius):
    """Neighbour offsets (drow, dcol) with coprime components and
    max(|drow|, |dcol|) <= radius. radius 1 -> 8, 2 -> 16, 3 -> 32 directions."""
    out = []
    for dr in range(-radius, radius + 1):
        for dc in range(-radius, radius + 1):
            if (dr or dc) and np.gcd(abs(dr), abs(dc)) == 1:
                out.append((dr, dc))
    return np.array(out, dtype=np.int64)


class GridGraph:
    """Directed graph over the True cells of `mask`, edges to every primitive
    offset within `radius`. Shortest paths on it approximate first-arrival
    times of a Huygens front whose (direction-dependent) slowness is given per
    edge, i.e. a discrete anisotropic eikonal solver.

    Edges that would jump over a False cell are dropped, so thin barriers
    hold."""

    def __init__(self, mask, cell, radius=2):
        mask = np.asarray(mask, bool)
        H, W = mask.shape
        self.shape, self.cell, self.mask = mask.shape, float(cell), mask
        rr, cc = np.nonzero(mask)
        self.rr, self.cc, self.n = rr, cc, rr.size
        node_of = np.full(mask.shape, -1, np.int64)
        node_of[rr, cc] = np.arange(self.n)
        self.node_of = node_of

        offs = primitive_offsets(radius)
        length = np.hypot(offs[:, 0], offs[:, 1])
        self.off_e = offs[:, 1] / length
        self.off_n = -offs[:, 0] / length
        self.off_L = length * self.cell

        src, dst, oid = [], [], []
        for k, (dr, dc) in enumerate(offs):
            r2, c2 = rr + dr, cc + dc
            inb = np.nonzero((r2 >= 0) & (r2 < H) & (c2 >= 0) & (c2 < W))[0]
            keep = mask[r2[inb], c2[inb]]
            for f in (1 / 3, 0.5, 2 / 3):
                rm = np.floor(rr[inb] + f * dr + 0.5).astype(np.int64)
                cm = np.floor(cc[inb] + f * dc + 0.5).astype(np.int64)
                keep &= mask[rm, cm]
            i = inb[keep]
            src.append(i)
            dst.append(node_of[r2[i], c2[i]])
            oid.append(np.full(i.size, k, np.int16))
        self.src = np.concatenate(src)
        self.dst = np.concatenate(dst)
        self.oid = np.concatenate(oid)
        self.E = self.src.size

        # CSR skeleton, plus a super-source row (node n) linked to every node so
        # multi-source runs with different start times need no rebuild. perm
        # maps CSR data slots back to [edges..., super-edges...].
        n = self.n
        rows = np.concatenate([self.src, np.full(n, n)])
        cols = np.concatenate([self.dst, np.arange(n)])
        order = np.arange(1, self.E + n + 1, dtype=np.float64)
        self.csr = sparse.coo_matrix((order, (rows, cols)), shape=(n + 1, n + 1)).tocsr()
        self.perm = (self.csr.data - 1).astype(np.int64)

    def edge_geometry(self):
        """(unit east, unit north, length m) per edge."""
        return self.off_e[self.oid], self.off_n[self.oid], self.off_L[self.oid]

    def solve(self, w_edges, src_nodes, src_times, limit=np.inf):
        """First-arrival times from `src_nodes` (starting at `src_times`) with
        edge travel times `w_edges`. Returns (T, pred); pred = -1 for sources
        and unreached nodes."""
        n = self.n
        src_nodes = np.asarray(src_nodes, np.int64)
        src_times = np.broadcast_to(np.asarray(src_times, float), src_nodes.shape)
        t0 = float(src_times.min())
        ws = np.full(n, 1e30)
        np.minimum.at(ws, src_nodes, src_times - t0 + 1e-9)
        data = np.concatenate([np.asarray(w_edges, float) + 1e-12, ws])
        self.csr.data = data[self.perm]
        d, pred = csgraph.dijkstra(
            self.csr, directed=True, indices=n, return_predecessors=True,
            limit=min(limit, 1e29),
        )
        T = d[:n] + t0
        pred = pred[:n].astype(np.int64)
        pred[(pred == n) | (pred < 0) | ~np.isfinite(T)] = -1
        return T, pred

    def ancestor(self, pred, k):
        anc = np.arange(self.n)
        for _ in range(k):
            p = pred[anc]
            anc = np.where(p >= 0, p, anc)
        return anc

    def ray_vectors(self, T, pred, k=3):
        """Unit direction and speed of the shortest-path ray arriving at each
        node, measured over its last k tree edges."""
        anc = self.ancestor(pred, k)
        de = (self.cc - self.cc[anc]) * self.cell
        dn = -(self.rr - self.rr[anc]) * self.cell
        dist = np.hypot(de, dn)
        dt = T - T[anc]
        bad = (dist == 0) | ~np.isfinite(dt) | (dt <= 0)
        with np.errstate(invalid="ignore", divide="ignore"):
            ue, un, spd = de / dist, dn / dist, dist / dt
        ue[bad] = un[bad] = spd[bad] = np.nan
        return ue, un, spd

    def subtree_sum(self, T, pred, b):
        """S_j = b_j + sum of S over j's children in the shortest-path tree.
        Children always arrive later than parents, so one pass in decreasing-T
        order suffices (this is the adjoint of the path-sum)."""
        order = np.argsort(-np.where(np.isfinite(T), T, -np.inf), kind="stable")
        S = np.asarray(b, float).copy().tolist()
        par = pred.tolist()
        for j in order.tolist():
            p = par[j]
            if p >= 0:
                S[p] += S[j]
        return np.asarray(S)

    def to_raster(self, vals, fill=np.nan):
        out = np.full(self.shape, fill, dtype=float)
        out[self.rr, self.cc] = vals
        return out


# === raster helpers ===
def random_field(shape, corr_cells, rng):
    f = ndi.gaussian_filter(rng.standard_normal(shape), corr_cells, mode="reflect")
    return (f - f.mean()) / f.std()


def block_nanmean(a, f):
    H, W = a.shape
    b = a[: H // f * f, : W // f * f].reshape(H // f, f, W // f, f)
    with np.errstate(invalid="ignore"), np.testing.suppress_warnings() as sup:
        sup.filter(RuntimeWarning)
        return np.nanmean(b, axis=(1, 3))


def bbox_slices(mask, pad):
    r = np.nonzero(mask.any(1))[0]
    c = np.nonzero(mask.any(0))[0]
    H, W = mask.shape
    return (slice(max(r[0] - pad, 0), min(r[-1] + pad + 1, H)),
            slice(max(c[0] - pad, 0), min(c[-1] + pad + 1, W)))


def smooth_masked(a, valid, sigma):
    """Gaussian normalized convolution: smooths `a` using only `valid` cells."""
    w = ndi.gaussian_filter(valid.astype(float), sigma)
    s = ndi.gaussian_filter(np.where(valid, a, 0.0), sigma)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(valid, s / w, np.nan)


def unit(e, n):
    m = np.hypot(e, n)
    with np.errstate(invalid="ignore", divide="ignore"):
        return e / m, n / m


# === perimeter bookkeeping ===
def countdown_to_idx(countdown):
    """polygonToRaster.py countdown raster -> (idx, times in hours after the
    first perimeter)."""
    vals = np.unique(countdown[countdown > 0])[::-1]
    idx = np.zeros(countdown.shape, np.int32)
    for k, v in enumerate(vals, 1):
        idx[countdown == v] = k
    return idx, (vals[0] - vals) / 3600.0


def perimeters_to_idx(T, times):
    idx = np.searchsorted(times, np.where(np.isfinite(T), T, np.inf), side="left") + 1
    idx[~np.isfinite(T) | (idx > len(times))] = 0
    return idx.astype(np.int32)


def iter_annuli(idx, times, lead):
    """Yield one dict per perimeter interval k with the masks every method
    needs. Components of the new growth that don't touch earlier burned area
    (spot fires, or the first perimeter) get a seed at their deepest cell,
    ignited at the start of the interval. Components that don't touch
    later/unburned ground (islands that burned out) get a sink at their
    deepest cell, reached at the end of the interval. 4-connectivity is used
    throughout so the seeds agree with 4-neighbour finite differences."""
    for k in range(1, len(times) + 1):
        A = idx == k
        if not A.any():
            continue
        earlier = (idx >= 1) & (idx < k)
        later = ~(A | earlier)
        t1 = float(times[k - 1])
        t0 = float(times[k - 2]) if k > 1 else t1 - lead
        lab, nlab = ndi.label(A, structure=CROSS)
        comps = np.arange(1, nlab + 1)
        touch_e = np.unique(lab[ndi.binary_dilation(earlier, CROSS) & A])
        touch_l = np.unique(lab[ndi.binary_dilation(later, CROSS) & A])
        depth = ndi.distance_transform_edt(A)
        seeds = np.zeros_like(A)
        sinks = np.zeros_like(A)
        need_seed = np.setdiff1d(comps, touch_e)
        if need_seed.size:
            for r, c in ndi.maximum_position(depth, lab, need_seed):
                seeds[r, c] = True
        need_sink = np.setdiff1d(np.setdiff1d(comps, touch_l), need_seed)
        if need_sink.size:
            for r, c in ndi.maximum_position(depth, lab, need_sink):
                sinks[r, c] = True
        yield dict(k=k, A=A, earlier=earlier, later=later, seeds=seeds,
                   sinks=sinks, t0=t0, t1=t1, n_spots=int(need_seed.size))


# === evaluation ===
def smooth_vectors_by_label(ve, vn, labels, sigma):
    """Gaussian vector average (unit result) that never mixes labels."""
    oe = np.full(ve.shape, np.nan)
    on = np.full(ve.shape, np.nan)
    ue, un = unit(ve, vn)
    for k in np.unique(labels[labels > 0]):
        m = (labels == k) & np.isfinite(ue)
        if not m.any():
            continue
        sl = bbox_slices(m, int(3 * sigma) + 1)
        mm = m[sl]
        se = ndi.gaussian_filter(np.where(mm, ue[sl], 0.0), sigma)
        sn = ndi.gaussian_filter(np.where(mm, un[sl], 0.0), sigma)
        e, n = unit(se, sn)
        oe[sl][mm] = e[mm]
        on[sl][mm] = n[mm]
    return oe, on


def angdiff(ae, an, be, bn):
    return np.degrees(np.abs(np.arctan2(ae * bn - an * be, ae * be + an * bn)))


def neighbour_turning(ve, vn, labels):
    """Angles (deg) between 4-neighbour vectors sharing a label > 0."""
    out = []
    for a, b in (((slice(None), slice(1, None)), (slice(None), slice(None, -1))),
                 ((slice(1, None), slice(None)), (slice(None, -1), slice(None)))):
        same = (labels[a] == labels[b]) & (labels[a] > 0)
        d = angdiff(ve[a], vn[a], ve[b], vn[b])[same]
        out.append(d[np.isfinite(d)])
    return np.concatenate(out)


def evaluate(out, truth, idx, min_k=2):
    """Compare a method's output dict (T, ne, nn, F, ve, vn) with truth
    (T, ne, nn, F, re, rn, rs). Cells inside perimeter 1 are excluded (their
    values rest on the ignition-point guess)."""
    ev = (idx >= min_k) & np.isfinite(truth["re"]) & np.isfinite(truth["F"])
    ok = ev & np.isfinite(out["ve"]) & np.isfinite(out["F"])
    res = {"coverage": ok.sum() / max(ev.sum(), 1)}
    if "T" in out and out["T"] is not None:
        d = (out["T"] - truth["T"])[ok & np.isfinite(out["T"])]
        res["T_rmse_h"] = float(np.sqrt(np.mean(d ** 2)))
    a_ray = angdiff(out["ve"], out["vn"], truth["re"], truth["rn"])[ok]
    a_nrm = angdiff(out["ne"], out["nn"], truth["ne"], truth["nn"])[ok]
    res["ray_dir_err_med"] = float(np.median(a_ray))
    res["ray_dir_err_p90"] = float(np.percentile(a_ray, 90))
    if "re50" in truth:
        ok50 = ok & np.isfinite(truth["re50"])
        a50 = angdiff(out["ve"], out["vn"], truth["re50"], truth["rn50"])[ok50]
        res["ray50_dir_err_med"] = float(np.median(a50))
        res["ray50_dir_err_p90"] = float(np.percentile(a50, 90))
    res["nrm_dir_err_med"] = float(np.median(a_nrm))
    spd = np.hypot(out["ve"], out["vn"])
    res["ray_speed_log2err_med"] = float(np.median(np.abs(np.log2(spd[ok] / truth["rs"][ok]))))
    res["normal_ros_log2err_med"] = float(np.median(np.abs(np.log2(out["F"][ok] / truth["F"][ok]))))
    turn = neighbour_turning(np.where(ok, out["ve"], np.nan), np.where(ok, out["vn"], np.nan), idx)
    res["turning_mean_deg"] = float(turn.mean())
    res["turning_p99_deg"] = float(np.percentile(turn, 99))
    return res


# === plotting ===
def draw_field(ax, idx, ve, vn, speed, title, step=20, vlim=None, window=None,
               arrow_color="k"):
    """Speed (log10 m/h) background, perimeters in white, unit arrows."""
    H, W = idx.shape
    rs, cs = window if window is not None else (slice(0, H), slice(0, W))
    sub = idx[rs, cs]
    s = np.where(sub > 0, np.log10(np.clip(speed[rs, cs], 1e-3, None)), np.nan)
    kw = {} if vlim is None else dict(vmin=vlim[0], vmax=vlim[1])
    im = ax.imshow(s, cmap="viridis", interpolation="nearest", **kw)
    for k in range(1, int(idx.max()) + 1):
        m = (sub >= 1) & (sub <= k)
        if m.any() and not m.all():
            ax.contour(m.astype(float), levels=[0.5], colors="w", linewidths=0.6)
    h, w = sub.shape
    R, C = np.mgrid[step // 2:h:step, step // 2:w:step]
    ue, un = unit(ve[rs, cs][R, C], vn[rs, cs][R, C])
    keep = np.isfinite(ue) & (sub[R, C] > 0)
    ax.quiver(C[keep], R[keep], ue[keep], un[keep], color=arrow_color,
              angles="uv", scale_units="xy", scale=1.0 / (0.8 * step),
              width=0.0035, headwidth=3.5, headlength=4, headaxislength=3.5,
              pivot="middle")
    ax.set_title(title, fontsize=9)
    ax.set_xticks([])
    ax.set_yticks([])
    return im
