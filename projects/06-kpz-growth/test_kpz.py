import numpy as np
import pytest
from scipy.stats import gamma, ks_2samp, kstest

from kpz import (add_row, complex_eigenvalues, corner_times, flat_times, moments, real_eigenvalues, tw1_cdf,
                 tw2_cdf)


def test_row_update_equals_the_cell_by_cell_recursion():
    rng = np.random.default_rng(0)
    w, G = rng.exponential(size=(6, 9)), np.zeros((7, 10))
    fast = np.zeros(9)
    for i in range(6):
        fast = add_row(fast, w[i])
        for j in range(9):
            G[i + 1, j + 1] = max(G[i, j + 1], G[i + 1, j]) + w[i, j]
        assert np.allclose(fast, G[i + 1, 1:], atol=1e-12)


def test_flat_times_equal_the_maximum_over_the_antidiagonal():
    """Same random numbers through a direct recursion on the triangle i + j <= 2N."""
    N, rng = 4, np.random.default_rng(1)
    replay, G, w = np.random.default_rng(1), np.zeros((2 * N, 2 * N)), {}
    for i in range(1, 2 * N):
        row = replay.standard_exponential((1, 2 * N - i))[0]
        for j in range(1, 2 * N - i + 1):
            G[i, j] = max(G[i - 1, j], G[i, j - 1]) + row[j - 1]
    assert flat_times(N, 1, rng)[0] == pytest.approx(max(G[i, 2 * N - i] for i in range(1, 2 * N)), abs=1e-12)


@pytest.mark.parametrize("N", [1, 2, 8])
def test_growth_time_has_the_law_of_a_random_matrix_eigenvalue(N):
    """Exact for every N (Johansson), so no asymptotics are involved."""
    a = corner_times(N, 40_000, np.random.default_rng(N))
    b = complex_eigenvalues(N, 40_000, np.random.default_rng(100 + N))
    assert ks_2samp(a, b).pvalue > 1e-3
    if N == 1:
        assert kstest(a, gamma(1).cdf).pvalue > 1e-3


@pytest.mark.parametrize("N", [1, 2, 5])
def test_flat_front_has_the_law_of_a_real_random_matrix(N):
    a = flat_times(N, 40_000, np.random.default_rng(N))
    b = real_eigenvalues(2 * N - 1, 40_000, np.random.default_rng(100 + N))
    assert ks_2samp(a, b).pvalue > 1e-3


@pytest.mark.parametrize("cdf, published", [(tw2_cdf, (-1.7710868074, 0.8131947928, 0.2240842036, 0.0934480876)),
                                            (tw1_cdf, (-1.2065335745, 1.6077810345, 0.2934645240, 0.1652429384))])
def test_tracy_widom_moments_match_published_values(cdf, published):
    """Mean, variance, skewness, excess kurtosis from Bornemann's tables."""
    assert np.allclose(moments(cdf), published, atol=1e-8)


def test_fluctuations_approach_the_exact_law():
    """std G / (2^(4/3) N^(1/3) sigma_TW2) = 1 - a N^(-2/3): checks the exponent 1/3 and the amplitude together."""
    Ns = np.array([25, 50, 100, 200])
    std = np.array([corner_times(N, 8000, np.random.default_rng(N)).std() for N in Ns])
    ratio = std / (2 ** (4 / 3) * Ns ** (1 / 3) * np.sqrt(0.8131947928))
    slope, limit = np.polyfit(Ns ** (-2 / 3), ratio, 1)
    print(np.round(ratio, 3), f"limit {limit:.3f}")
    assert limit == pytest.approx(1, abs=0.03) and slope < 0
