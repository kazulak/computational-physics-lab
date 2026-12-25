"""Reproduce the figures in README.md:  python projects/06-kpz-growth/experiments.py   (about 1 minute)"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import kurtosis, skew

from kpz import corner_times, flat_times, moments, pdf, rows, tw1_cdf, tw2_cdf

FIG = Path(__file__).parent / "figures"
BLUE, ORANGE, INK, MUTED = "#2a78d6", "#eb6834", "#1f1f1f", "#6b6b6b"
plt.style.use(Path(__file__).parents[1] / "style.mplstyle")


def growth(N=400):
    """One growing cluster with its deterministic shape, and the size of the fluctuations against N."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(8.4, 3.8), width_ratios=[1, 1.1])
    G = np.array([row[0] for row in rows(N, 1, np.random.default_rng(1))])
    times = np.array([100, 200, 300, 400])
    cells = np.arange(1, N + 1)
    left.contour(cells, cells, G, levels=times, colors=BLUE, linewidths=1)
    for t in times:  # limit shape: (sqrt x + sqrt y)^2 = t
        x = np.linspace(0, t, 300)
        left.plot(x, (np.sqrt(t) - np.sqrt(x)) ** 2, color=INK, lw=0.8, ls="--")
    left.set(xlabel="i", ylabel="j", xlim=(0, N), ylim=(0, N), aspect="equal", title="Growing cluster and limit shape")

    Ns = np.array([25, 50, 100, 200, 400])
    std = np.array([corner_times(n, 4000, np.random.default_rng([2, n])).std() for n in Ns])
    exponent = np.polyfit(np.log(Ns), np.log(std), 1)[0]
    exact = 2 ** (4 / 3) * Ns ** (1 / 3) * np.sqrt(moments(tw2_cdf)[1])
    right.loglog(Ns, std, "o", color=BLUE)
    right.loglog(Ns, exact, color=INK, lw=0.8, ls="--")
    right.annotate(r"Tracy–Widom: $2^{4/3} N^{1/3} \sigma_{\mathrm{TW2}}$", (Ns[2], exact[2]), xytext=(8, -14),
                   textcoords="offset points", color=INK, fontsize=9)
    right.set(xlabel="N", ylabel="standard deviation of G(N, N)", title="Fluctuations approach the exact law",
              xticks=Ns, xticklabels=Ns, yticks=[5, 10, 20], yticklabels=[5, 10, 20])
    right.minorticks_off()
    fig.tight_layout()
    fig.savefig(FIG / "growth.png")
    print(f"std exponent {exponent:.3f}; std / exact asymptote:", np.round(std / exact, 3))


def distributions(N=100, samples=40_000):
    """Rescaled growth times from a corner and to a line against the two Tracy-Widom laws."""
    cases = [("curved front", corner_times, 2 ** (4 / 3), tw2_cdf, "TW2 (GUE)", BLUE),
             ("flat front", flat_times, 2 ** (2 / 3), tw1_cdf, "TW1 (GOE)", ORANGE)]
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    s = np.linspace(-6, 5, 111)
    print(f"{'':14s}{'mean':>9}{'variance':>10}{'skewness':>10}{'kurtosis':>10}")
    for i, (name, times, scale, cdf, law, color) in enumerate(cases):
        x = (times(N, samples, np.random.default_rng([3, i])) - 4 * N) / (scale * N ** (1 / 3))
        density, edge = np.histogram(x, bins=np.arange(-6, 5.01, 0.25), density=True)
        ax.semilogy((edge[1:] + edge[:-1])[density > 0] / 2, density[density > 0], "o", ms=4, color=color,
                    label=f"{name}, N = {N}")
        ax.semilogy(s, pdf(cdf, s), color=color, lw=1.2, label=law)
        print(f"{name:14s}{x.mean():9.3f}{x.var():10.3f}{skew(x):10.3f}{kurtosis(x):10.3f}")
        print(f"{law:14s}" + "".join(f"{m:{w}.3f}" for m, w in zip(moments(cdf), (9, 10, 10, 10))))
    ax.set(xlabel="rescaled growth time", ylabel="probability density", xlim=(-6, 5), ylim=(1e-4, 1),
           title="The shape of the front decides the law")
    ax.legend(frameon=False, fontsize=9, loc="lower center")
    fig.tight_layout()
    fig.savefig(FIG / "distributions.png")


if __name__ == "__main__":
    FIG.mkdir(exist_ok=True)
    growth()
    distributions()
