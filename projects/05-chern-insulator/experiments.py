"""Reproduce the figures in README.md:  python projects/05-chern-insulator/experiments.py   (about 20 s)"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, ListedColormap

from chern import chern, edge_modes, haldane, ribbon_bands

FIG = Path(__file__).parent / "figures"
BLUE, ORANGE, GREY, INK, MUTED = "#2a78d6", "#eb6834", "#d9d9d9", "#1f1f1f", "#6b6b6b"
plt.style.use(Path(__file__).parents[1] / "style.mplstyle")

T2 = 0.1


def phase_diagram(n=61):
    """Chern number on a grid of (phi, M) against Haldane's exact boundary."""
    phi, m = np.linspace(-np.pi, np.pi, n), np.linspace(-6.5, 6.5, n)
    C = np.array([[chern(haldane(y * T2, x), n=24) for x in phi] for y in m])
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    ax.pcolormesh(phi, m, C, cmap=ListedColormap([ORANGE, "#f4f4f4", BLUE]), vmin=-1.5, vmax=1.5, alpha=0.75, lw=0)
    x = np.linspace(-np.pi, np.pi, 400)
    for sign in (1, -1):
        ax.plot(x, sign * 3 * np.sqrt(3) * np.sin(x), color=INK, lw=1.5)
    for x, y, label in [(np.pi / 2, 0, "C = 1"), (-np.pi / 2, 0, "C = −1"), (0, 4.6, "C = 0")]:
        ax.text(x, y, label, ha="center", va="center", color=INK, fontsize=11)
    ax.set(xlabel=r"hopping phase $\phi$", ylabel=r"sublattice offset $M / t_2$", xticks=[-np.pi, 0, np.pi],
           xticklabels=[r"$-\pi$", "0", r"$\pi$"], title=r"Computed Chern number; line: exact $M = \pm 3\sqrt{3}\, t_2 \sin\phi$")
    ax.grid(False)
    fig.tight_layout()
    fig.savefig(FIG / "phase_diagram.png")
    M, P = np.meshgrid(m, phi, indexing="ij")
    exact = np.where(np.abs(M) < 3 * np.sqrt(3) * np.abs(np.sin(P)), np.sign(np.sin(P)), 0)
    print(f"phase diagram: {np.sum(C != exact)} of {C.size} points differ from the exact result")


def edges(width=30, n_k=300):
    """Spectrum of a strip in the topological and the trivial phase; colour = which edge the state sits on."""
    k1, cmap = np.linspace(0, 2 * np.pi, n_k), LinearSegmentedColormap.from_list("edge", [ORANGE, GREY, BLUE])
    fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.8), sharey=True)
    for ax, M in zip(axes, (0.2, 0.8)):
        H = haldane(M, np.pi / 2, t2=T2)
        E, side = ribbon_bands(H, width, k1)
        order = np.argsort(np.abs(side).ravel())  # draw edge states last
        points = ax.scatter(np.repeat(k1, E.shape[1])[order], E.ravel()[order], c=side.ravel()[order], cmap=cmap,
                            vmin=-1, vmax=1, s=1.5, lw=0)
        ax.set(xlabel=r"$k_1$", xlim=(0, 2 * np.pi), ylim=(-1.5, 1.5), xticks=[0, np.pi, 2 * np.pi],
               xticklabels=["0", r"$\pi$", r"$2\pi$"], title=f"M = {M:g}: C = {chern(H)}")
        print(f"M = {M}: C = {chern(H)}, net upward crossings on one edge = {edge_modes(H, energy=0.1)}")
    axes[0].set_ylabel("energy / t")
    bar = fig.colorbar(points, ax=axes, ticks=[-1, 0, 1], pad=0.02)
    bar.ax.set_yticklabels(["one edge", "bulk", "other edge"])
    bar.outline.set_visible(False)
    fig.savefig(FIG / "edge_states.png", bbox_inches="tight")


if __name__ == "__main__":
    FIG.mkdir(exist_ok=True)
    phase_diagram()
    edges()
