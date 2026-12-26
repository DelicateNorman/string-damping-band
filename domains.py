"""Forbidden sets, fixed-design contact geometry and conflicting midpoints."""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

ink = "#153552"
sea = "#00746d"
rust = "#b13e1e"
soft = "#d6eceb"
fig, axs = plt.subplots(1, 2, figsize=(10.9, 4.25), constrained_layout=True)
for i, ax in enumerate(axs):
    x, A, a, c, lim = [
        (0.338653542307368, 0.296008107540051, 0.656621836580651, 3.79488073357, 1.35),
        (0.3395, 0.298, 0.654, 3.81, 3.9),
    ][i]
    l = np.array([x, 1 - 2 * x, x])
    H = np.array([[1, -1, 0], [-1, 2, -1], [0, -1, 1]]) / np.sqrt(l * l[:, None]) / A
    u, v = np.meshgrid(np.linspace(-lim, lim, 541), np.linspace(-1.32, 1.32, 421))
    r = a * u + v / (2 * a)
    t = -a * u + v / (2 * a)
    Z = np.broadcast_to(H, (*u.shape, 3, 3)).astype(complex)
    Z[..., range(3), range(3)] += 1j * np.pi * np.stack([r, -r - t, t], axis=-1) / l
    g = np.linalg.eigvals(Z).real.min(axis=-1)
    ax.contourf(u, v, g, [-1, c], colors=[soft])
    ax.contour(u, v, g, levels=[c], colors=[sea], linewidths=1.2)
    ax.set_xlabel("X")
    ax.set_ylabel("Y")
    ax.axhline(0, color=ink, alpha=0.22, lw=0.65)
    ax.axvline(0, color=ink, alpha=0.22, lw=0.65)
    ax.set_title(
        [
            "A   Convex subset at the tuned design",
            "B   A design with conflicting tests",
        ][i],
        loc="left",
        weight="bold",
        color=ink,
        pad=10,
    )
    ax.spines[["top", "right"]].set_visible(False)
    if i == 0:
        X = np.linspace(-1, 1, 301)
        h = 1 + 0.158421684 * (0.25 - X * X)
        ax.fill_between(X, -h, h, color=sea, alpha=0.21)
        ax.plot(np.r_[X, X[::-1], -1], np.r_[h, -h[::-1], h[0]], color=ink, lw=1.7)
        ax.scatter(
            [-1, 1, 0.5, 0.5, -0.5, -0.5],
            [0, 0, 1, -1, 1, -1],
            s=27,
            color=ink,
            zorder=4,
        )
    else:
        q = np.array([0, -a * 0.96])
        for i0, j0 in [(3.053, -1.525), (2.399, -0.871)]:
            for sign in [-1, 1]:
                v = np.array([sign * (i0 - j0) / (2 * a), a * (i0 + j0)])
                ax.plot(*np.stack([q, v]).T, color=ink, lw=1.2)
                ax.scatter(*v, s=32, c=ink, zorder=5)
                ax.scatter(*((v + q) / 2), marker="x", c=rust, s=48, lw=2, zorder=6)
        ax.scatter(*q, c=ink, s=36, zorder=5)
        ax.text(0.07, q[1] - 0.15, "−Q", color=ink)
        ax.legend(
            handles=[
                Patch(color=soft, label="Forbidden set"),
                Line2D(
                    [], [], color=rust, marker="x", ls="", label="Excluded midpoint"
                ),
            ],
            loc="lower center",
            ncol=2,
            fontsize=9,
            frameon=True,
        )
fig.savefig("domains.png", dpi=190)
