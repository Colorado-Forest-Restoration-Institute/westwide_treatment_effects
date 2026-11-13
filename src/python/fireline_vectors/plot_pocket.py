import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import fv_common as fc

cd = np.load("Daily_Progression_countdown.npy")
idx_full, times = fc.countdown_to_idx(cd)
idx = idx_full[fc.bbox_slices(idx_full > 0, 60)]

RUNS = [
    ("P0 current: EDT blend, raw gradient", "pocket_edt.npz"),
    ("P0 EDT blend, 50 m gradient", "pocket_edt50.npz"),
    ("P1 harmonic (Laplace)", "pocket_harmonic.npz"),
    ("P2 harmonic + slip closure, 400 m", "pocket_slip.npz"),
    ("P3 inverse Huygens, 1 km", "pocket_huygens_ell1000.npz"),
    ("P3 inverse Huygens, 500 m / 1.5 km", "pocket_huygens_ell500_ell_aniso1500.npz"),
    ("P4 diffeomorphic registration, 300 m", "pocket_registration_sigma_v300.npz"),
]
runs = [(t, np.load(f)) for t, f in RUNS if os.path.exists(f)]
VLIM = (-0.5, 2.5)   # log10 m/h


def grid(n, size):
    cols = min(n, 4)
    rows = math.ceil(n / cols)
    fig, axes = plt.subplots(rows, cols, figsize=(size * cols, size * 1.05 * rows), squeeze=False)
    for ax in axes.ravel()[n:]:
        ax.axis("off")
    return fig, axes.ravel()


fig, axes = grid(len(runs), 6)
for ax, (t, o) in zip(axes, runs):
    im = fc.draw_field(ax, idx, o["ve"], o["vn"], np.hypot(o["ve"], o["vn"]), t, step=40, vlim=VLIM)
fig.colorbar(im, ax=axes.tolist(), shrink=0.5, label="log10 path speed (m/h)")
plt.savefig("pocket_full.png", dpi=60, bbox_inches="tight")
plt.close(fig)

WINDOWS = {
    "west_finger": (slice(540, 840), slice(440, 740)),
    "ne_lobe": (slice(140, 540), slice(740, 1140)),
    "sw_lobe": (slice(1140, 1540), slice(290, 690)),
}
for wname, win in WINDOWS.items():
    fig, axes = grid(len(runs), 5)
    for ax, (t, o) in zip(axes, runs):
        fc.draw_field(ax, idx, o["ve"], o["vn"], np.hypot(o["ve"], o["vn"]), t, step=12, vlim=VLIM, window=win)
    plt.savefig(f"pocket_zoom_{wname}.png", dpi=60, bbox_inches="tight")
    plt.close(fig)

for t, f in RUNS:
    if "huygens" in f and os.path.exists(f):
        o = np.load(f)
        fig, ax = plt.subplots(1, 2, figsize=(13, 7))
        fc.draw_field(ax[0], idx, o["he"], o["hn"], o["head"], "fitted heading (arrows), head ROS", step=40, vlim=VLIM)
        im = ax[1].imshow(np.where(idx > 0, o["ecc"], np.nan), cmap="magma", vmin=0, vmax=0.95)
        ax[1].set_title("fitted eccentricity |beta| (0 = no preferred direction)")
        fig.colorbar(im, ax=ax[1], shrink=0.7)
        plt.savefig(f.replace(".npz", "_behaviour.png"), dpi=60, bbox_inches="tight")
        plt.close(fig)
print("plotted", [t for t, _ in runs])
