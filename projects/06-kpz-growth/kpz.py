"""Random growth in the KPZ universality class, and the exact laws of its fluctuations.

Corner growth: cell (i, j) fills an exponential waiting time w_ij after both neighbours (i-1, j) and (i, j-1):
    G(i, j) = max(G(i-1, j), G(i, j-1)) + w_ij
G is the largest sum of w over up-right paths, a matrix product in which (+, x) are replaced by (max, +).
Exact results used as references:
    G(N, N) has the law of the largest eigenvalue of X X^H, X an N x N complex Gaussian matrix, for every N;
    the maximum of G over the line i + j = n + 1 that of X X^T / 2, X an n x (n + 1) real Gaussian matrix
    G(N, N)               ~ 4 N + 2^(4/3) N^(1/3) TW2      (from a corner: curved front)
    max_{i+j=2N} G(i, j)  ~ 4 N + 2^(2/3) N^(1/3) TW1      (to a line: flat front)
"""

import numpy as np
from scipy.special import airy


# ---------------------------------------------------------------- growth
def add_row(G, w):
    """Next row of G. Unrolling the recursion along the row gives G'_j = max_{l <= j} (G_l + w_l + ... + w_j),
    which is a running maximum once the cumulative sum of w is taken out."""
    S = np.cumsum(w, -1)
    return S + np.maximum.accumulate(G - S + w, -1)


def rows(N, samples, rng):
    """Yield G(i, 1..N) for i = 1..N, for many independent samples: arrays (samples, N)."""
    G = np.zeros((samples, N))
    for _ in range(N):
        G = add_row(G, rng.standard_exponential(G.shape))
        yield G


def corner_times(N, samples, rng):
    """Samples of G(N, N), the time at which the corner-grown cluster reaches the diagonal cell."""
    *_, last = rows(N, samples, rng)
    return last[:, -1]


def flat_times(N, samples, rng):
    """Samples of max_{i+j=2N} G(i, j), equal in law to the height of a front that starts flat."""
    G, best = np.zeros((samples, 2 * N - 1)), np.zeros(samples)
    for i in range(1, 2 * N):
        G = add_row(G, rng.standard_exponential(G.shape))[:, : 2 * N - i]  # cells beyond i + j = 2N are not needed
        best = np.maximum(best, G[:, -1])
        G = G[:, :-1]
    return best


def complex_eigenvalues(N, samples, rng):
    """Largest eigenvalue of X X^H for an N x N complex Gaussian X with <|X_ij|^2> = 1 (random-matrix class GUE)."""
    X = (rng.normal(size=(samples, N, N)) + 1j * rng.normal(size=(samples, N, N))) / np.sqrt(2)
    return np.linalg.norm(X, ord=2, axis=(-2, -1)) ** 2


def real_eigenvalues(n, samples, rng):
    """Largest eigenvalue of X X^T / 2 for an n x (n + 1) real standard Gaussian X (random-matrix class GOE)."""
    return np.linalg.norm(rng.normal(size=(samples, n, n + 1)), ord=2, axis=(-2, -1)) ** 2 / 2


# ---------------------------------------------------------------- Tracy-Widom laws as Fredholm determinants
def _fredholm(kernel, s, points=48, length=16.0):
    """det(1 - K) on L^2(s, infinity), by Gauss-Legendre quadrature (Bornemann)."""
    x, w = np.polynomial.legendre.leggauss(points)
    x, w = s + length * (x + 1) / 2, np.sqrt(length * w / 2)
    return np.linalg.det(np.eye(points) - w[:, None] * kernel(x[:, None], x[None, :]) * w)


def _airy_kernel(x, y):
    (ax, dax, *_), (ay, day, *_) = airy(x), airy(y)
    apart = np.where(x == y, 1.0, x - y)
    return np.where(x == y, dax**2 - x * ax**2, (ax * day - dax * ay) / apart)


def tw2_cdf(s):
    """Tracy-Widom GUE: det(1 - K_Airy) on (s, infinity)."""
    return np.vectorize(lambda s: _fredholm(_airy_kernel, s))(s)


def tw1_cdf(s):
    """Tracy-Widom GOE (Ferrari-Spohn): det(1 - Ai((x + y) / 2) / 2) on (s, infinity)."""
    return np.vectorize(lambda s: _fredholm(lambda x, y: airy((x + y) / 2)[0] / 2, s, length=24.0))(s)


def pdf(cdf, s, eps=3e-5):
    """Density as the derivative of the CDF, by complex step (see study 01). The step cannot be tiny here: scipy's
    complex airy is accurate relative to |Ai|, not separately in its imaginary part. The error is ~ eps^2."""
    return cdf(np.asarray(s) + 1j * eps).imag / eps


def moments(cdf, lo=-10.0, hi=14.0, points=241):
    """Mean, variance, skewness and excess kurtosis of a smooth distribution given by its CDF."""
    s = np.linspace(lo, hi, points)
    p = pdf(cdf, s) * (s[1] - s[0])
    mean = p @ s
    var = p @ (s - mean) ** 2
    return mean, var, p @ (s - mean) ** 3 / var**1.5, p @ (s - mean) ** 4 / var**2 - 3
