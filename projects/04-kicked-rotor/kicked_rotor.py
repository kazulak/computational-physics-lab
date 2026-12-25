"""Kicked rotor: classical chaotic diffusion vs quantum dynamical localization.

Classical standard map (kick period 1, angle x, momentum p):
    p_{t+1} = p_t + K sin x_t,    x_{t+1} = x_t + p_{t+1}  (mod 2 pi)
Quantum rotor (hbar_eff = tau, kick strength k, classical parameter K = k tau), one period:
    psi -> exp(-i tau n^2 / 2) exp(-i k cos theta) psi          i.e.  period = free . kick
Momentum basis: integers n in FFT order; angles theta_j = 2 pi j / N.
The kick is diagonal in theta and the free rotation is diagonal in n; FFTs switch between them.
"""

from itertools import accumulate, repeat

import numpy as np


# ---------------------------------------------------------------- classical
def kick_map(x, p, K):
    """One iteration of the standard map; returns new arrays (x mod 2 pi, p)."""
    p = p + K * np.sin(x)
    return np.mod(x + p, 2 * np.pi), p


def standard_map(x, p, K, n_kicks):
    """Iterate an ensemble (1D arrays x, p). Returns <(p_t - p_0)^2> for t = 0..n_kicks."""
    orbit = accumulate(repeat(K, n_kicks), lambda state, K: kick_map(*state, K), initial=(x, p))
    return np.array([np.mean((p_t - p) ** 2) for _, p_t in orbit])


# ---------------------------------------------------------------- quantum
def momentum_grid(N):
    """Integer momenta n (FFT order) and angles theta for an N-state basis, N even."""
    return np.rint(np.fft.fftfreq(N, 1 / N)).astype(int), 2 * np.pi * np.arange(N) / N


def floquet(N, k, tau):
    """The one-period evolution psi -> free(kick(psi)). Both factors are exact, so there is no time-step error."""
    n, theta = momentum_grid(N)
    kick_phase, free_phase = np.exp(-1j * k * np.cos(theta)), np.exp(-0.5j * tau * n**2)

    def kick(psi):
        return np.fft.fft(kick_phase * np.fft.ifft(psi))

    def free(psi):
        return free_phase * psi

    return lambda psi: free(kick(psi))


def evolve(psi0, k, tau, n_kicks, average_from=None):
    """Apply the Floquet operator n_kicks times to psi0 (momentum basis, FFT order).

    Returns (psi, n2, prob):
        psi   final state after n_kicks kicks
        n2    <n^2> after t = 0..n_kicks kicks
        prob  |psi_n|^2 averaged over t = average_from..n_kicks (default average_from = n_kicks // 2)
    """
    N, start = len(psi0), n_kicks // 2 if average_from is None else average_from
    period, n = floquet(N, k, tau), momentum_grid(N)[0]
    psi, n2, total = np.asarray(psi0, complex), np.empty(n_kicks + 1), np.zeros(N)
    for t in range(n_kicks + 1):
        if t > 0:
            psi = period(psi)
        weight = np.abs(psi) ** 2
        n2[t] = weight @ n**2
        if t >= start:
            total += weight
    return psi, n2, total / (n_kicks + 1 - start)


def localization_length(n, prob, n_min, n_max):
    """Fit prob ~ A exp(-2|n| / ell) on n_min <= |n| <= n_max (least squares on log prob) and return ell."""
    distance = np.abs(n)
    window = (distance >= n_min) & (distance <= n_max)
    return -2 / np.polyfit(distance[window], np.log(prob[window]), 1)[0]
