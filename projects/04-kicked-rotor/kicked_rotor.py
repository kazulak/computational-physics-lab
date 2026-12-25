"""Kicked rotor: classical chaotic diffusion vs quantum dynamical localization.

Classical standard map (kick period 1, angle x, momentum p):
    p_{t+1} = p_t + K sin x_t,    x_{t+1} = x_t + p_{t+1}  (mod 2 pi)
Quantum rotor (hbar_eff = tau, kick strength k, classical parameter K = k tau), one period:
    psi -> exp(-i tau n^2 / 2) exp(-i k cos theta) psi
Momentum basis: integers n in FFT order, n = np.fft.fftfreq(N, 1 / N); angles theta_j = 2 pi j / N.
The kick is diagonal in theta and the free rotation is diagonal in n; switch between them with FFTs.
"""

import numpy as np


def kick_map(x, p, K):
    """One iteration of the standard map; returns new arrays (x mod 2 pi, p). Inputs are not modified."""
    raise NotImplementedError


def standard_map(x, p, K, n_kicks):
    """Iterate an ensemble (1D arrays x, p) for n_kicks kicks.
    Returns <(p_t - p_0)^2> for t = 0..n_kicks (length n_kicks + 1); equals <p_t^2> when p_0 = 0."""
    raise NotImplementedError


def momentum_grid(N):
    """Integer momenta n (int array, FFT order) and angles theta (float array) for an N-state basis, N even."""
    raise NotImplementedError


def evolve(psi0, k, tau, n_kicks, average_from=None):
    """Apply the Floquet operator n_kicks times to psi0 (complex array, momentum basis, FFT order).

    Returns (psi, n2, prob):
        psi   final state after n_kicks kicks
        n2    <n^2> after t = 0..n_kicks kicks (length n_kicks + 1; n2[0] is for psi0)
        prob  |psi_n|^2 averaged over t = average_from..n_kicks (default average_from = n_kicks // 2)
    """
    raise NotImplementedError


def localization_length(n, prob, n_min, n_max):
    """Fit prob ~ A exp(-2|n| / ell) on n_min <= |n| <= n_max (least squares on log prob) and return ell.
    This is the localization length of the time-averaged distribution (convention discussed in README)."""
    raise NotImplementedError
