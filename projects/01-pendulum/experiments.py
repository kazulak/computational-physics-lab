"""Reproduce the figures in README.md:  python projects/01-pendulum/experiments.py   (about 3 minutes)"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from pendulum import energy_conserving, lyapunov, pendulum, rk4, symplectic, trajectory

FIG = Path(__file__).parent / "figures"
BLUE, ORANGE, AQUA, INK, MUTED = "#2a78d6", "#eb6834", "#1baf7a", "#1f1f1f", "#6b6b6b"
plt.style.use(Path(__file__).parents[1] / "style.mplstyle")

G = 9.81
H = pendulum([1.0, 1.0], [1.0, 1.0], G)
CHAOTIC, REGULAR = np.array([2.0, 2.5, 0.0, 0.0]), np.array([0.3, 0.3, 0.0, 0.0])


def energy_drift(t_end=300.0, dt=0.02):
    """Same H, same dt, three steps that preserve different things."""
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    t = dt * np.arange(round(t_end / dt) + 1)
    for method, label, color, va in [(rk4, "RK4: drifts", ORANGE, "bottom"),
                                     (symplectic, "symplectic: bounded", BLUE, "top"),
                                     (energy_conserving, "energy-conserving: round-off", AQUA, "bottom")]:
        E = H(trajectory(method(H, dt), CHAOTIC, len(t) - 1))
        error = np.maximum.accumulate(np.abs(E / E[0] - 1))
        ax.semilogy(t[1:], error[1:], color=color)
        ax.annotate(label, (t_end, error[-1]), xytext=(-4, 5 if va == "bottom" else -5), textcoords="offset points",
                    ha="right", va=va, color=INK, fontsize=9)
        print(f"{method.__name__:18s} max |dE/E0|: " + ", ".join(
            f"{error[round(s / dt)]:.2e} (t = {s})" for s in (100, 200, 300)))
    ax.set(xlabel="t [s]", ylabel=r"largest $|E/E_0 - 1|$ up to time $t$", xlim=(0, t_end), ylim=(1e-16, 1),
           title=f"Energy error of a chaotic double pendulum, dt = {dt} s")
    fig.tight_layout()
    fig.savefig(FIG / "energy_drift.png")


def same_energy_starts(q1):
    """Starts at rest with the energy of CHAOTIC (V = g [2 (1 - cos q1) + 1 - cos q2] fixes q2)."""
    q2 = np.arccos(1 - (H(CHAOTIC) / G - 2 * (1 - np.cos(q1))))
    return np.stack([q1, q2, 0 * q1, 0 * q1], axis=-1)


def chaos(t_end=600.0, dt=0.01):
    """Running Lyapunov estimate for several starts on one energy shell, and for a low-energy start."""
    starts = np.vstack([same_energy_starts(np.array([1.95, 1.98, 2.0, 2.02, 2.05, 2.1])), REGULAR])
    t, lam = lyapunov(rk4(H, dt), starts, dt, round(t_end / dt))
    final = lam[-1, :-1]
    print("chaotic starts, lambda =", np.round(final, 3), f"mean {final.mean():.3f}, std {final.std(ddof=1):.3f}")
    print(f"at t = 10 s the same starts give {lam[99, :-1].min():.2f} to {lam[99, :-1].max():.2f}")
    print(f"regular start, lambda = {lam[-1, -1]:.4f}")
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    ax.semilogx(t, lam[:, :-1], color=ORANGE, lw=1)
    ax.semilogx(t, lam[:, -1], color=BLUE)
    ax.annotate(rf"high energy, 6 starts: $\lambda \approx {final.mean():.1f}\ \mathrm{{s^{{-1}}}}$", (t_end, final.max()),
                xytext=(-4, 24), textcoords="offset points", ha="right", color=INK, fontsize=9)
    ax.annotate(r"low energy: $\lambda \to 0$", (t_end, lam[-1, -1]), xytext=(-4, 10), textcoords="offset points",
                ha="right", color=INK, fontsize=9)
    ax.set(xlabel="averaging time t [s]", ylabel=r"estimate of $\lambda_{\max}$ [s$^{-1}$]", xlim=(1, t_end), ylim=(-0.2, 2.6),
           title="Largest Lyapunov exponent needs a long average")
    fig.tight_layout()
    fig.savefig(FIG / "chaos.png")


if __name__ == "__main__":
    FIG.mkdir(exist_ok=True)
    energy_drift()
    chaos()
