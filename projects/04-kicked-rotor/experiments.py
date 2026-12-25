"""Reproduce the figures in README.md:  python projects/04-kicked-rotor/experiments.py   (about 30 s)"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from kicked_rotor import evolve, localization_length, momentum_grid, standard_map

FIG = Path(__file__).parent / "figures"
BLUE, ORANGE, AQUA, YELLOW, INK, MUTED = "#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#1f1f1f", "#6b6b6b"
plt.style.use(Path(__file__).parents[1] / "style.mplstyle")

N, K = 4096, 5.0
START = np.eye(1, N, dtype=complex)[0]  # the state n = 0


def growth(k=8.0, T=2000):
    """<n^2> against time: classical ensemble, generic quantum rotor, resonance."""
    tau, t = K / k, np.arange(T + 1)
    x = np.random.default_rng(0).uniform(0, 2 * np.pi, 20_000)
    classical = standard_map(x, np.zeros_like(x), K, T) / tau**2  # p = tau n
    quantum = evolve(START, k, tau, T)[1]
    resonant = evolve(START, k, 4 * np.pi, 200)[1]
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    for y, color, label, at, offset in [(classical, ORANGE, f"classical, K = {K:g}: diffusion", T, (0, 7)),
                                        (quantum, BLUE, f"quantum, K = {K:g}: localized", T, (0, -20)),
                                        (resonant, AQUA, r"quantum, $\tau = 4\pi$: ballistic", 100, (-10, 4))]:
        ax.loglog(t[1:len(y)], y[1:], color=color)
        ax.annotate(label, (at, y[at]), xytext=offset, textcoords="offset points", ha="right", color=INK, fontsize=9)
    ax.set(xlabel="kicks t", ylabel=r"$\langle n^2 \rangle$", xlim=(1, T),
           title=f"Three rotors with the same kick strength, k = {k:g}")
    fig.tight_layout()
    fig.savefig(FIG / "growth.png")
    slope = np.polyfit(np.log(t[100:]), np.log(classical[100:]), 1)[0]
    print(f"classical <n^2> ~ t^{slope:.2f}, {classical[-1]:.0f} at t = {T}; "
          f"quantum mean over the last half {quantum[T // 2:].mean():.0f}")
    print("quantum / classical at t = 5, 20, 100, 2000:", np.round(quantum[[5, 20, 100, T]] / classical[[5, 20, 100, T]], 3))


def localization(ks=(4.0, 6.0, 8.0, 12.0), T=2000):
    """Time-averaged momentum distributions and their localization lengths."""
    n = momentum_grid(N)[0]
    order, ell = np.argsort(n), []
    fig, (left, right) = plt.subplots(1, 2, figsize=(8.4, 3.8), width_ratios=[3, 2])
    for k, color in zip(ks, (YELLOW, AQUA, BLUE, ORANGE)):
        prob = evolve(START, k, K / k, T)[2]
        ell.append(localization_length(n, prob, 10, 40 + 2.5 * k**2))
        left.semilogy(n[order], prob[order], color=color, lw=1, label=f"k = {k:g}")
    left.set(xlabel="momentum n", ylabel=r"time-averaged $|\psi_n|^2$", xlim=(-700, 700), ylim=(1e-12, 1),
             title="Exponential tails")
    left.legend(frameon=False, fontsize=9)
    exponent, _ = np.polyfit(np.log(ks), np.log(ell), 1)
    a = np.exp(np.mean(np.log(ell) - 2 * np.log(ks)))
    right.loglog(ks, ell, "o", color=BLUE)
    right.loglog(ks, a * np.square(ks), color=MUTED, lw=1, ls="--")
    right.annotate(r"$\propto k^2$", (ks[-2], a * ks[-2] ** 2), xytext=(-6, 8), textcoords="offset points",
                   ha="right", color=INK, fontsize=9)
    right.set(xlabel="kick strength k", ylabel=r"localization length $\ell$", title="Length grows as $k^2$",
              xticks=ks, xticklabels=[f"{k:g}" for k in ks])
    right.minorticks_off()
    fig.tight_layout()
    fig.savefig(FIG / "localization.png")
    print("ell =", dict(zip(ks, np.round(ell, 1))), f"free-fit exponent {exponent:.2f}")


if __name__ == "__main__":
    FIG.mkdir(exist_ok=True)
    growth()
    localization()
