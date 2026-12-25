import numpy as np
import pytest
from scipy.special import jv

from kicked_rotor import evolve, kick_map, localization_length, momentum_grid, standard_map

TWO_PI = 2 * np.pi


def basis_state(N, index=0):
    psi = np.zeros(N, dtype=complex)
    psi[index] = 1.0
    return psi


def random_state(N, seed):
    rng = np.random.default_rng(seed)
    psi = rng.normal(size=N) + 1j * rng.normal(size=N)
    return psi / np.linalg.norm(psi)


def test_momentum_grid_fft_order():
    n, theta = momentum_grid(8)
    assert np.issubdtype(n.dtype, np.integer)
    assert np.array_equal(n, [0, 1, 2, 3, -4, -3, -2, -1])
    assert np.allclose(theta, TWO_PI * np.arange(8) / 8, atol=1e-15, rtol=0)


def test_kick_map_free_rotation_at_zero_kick():
    """K = 0: p is conserved and x' = (x + p) mod 2 pi."""
    rng = np.random.default_rng(0)
    x, p = rng.uniform(0, TWO_PI, 50), rng.uniform(-10, 10, 50)
    x_new, p_new = kick_map(x, p, 0.0)
    assert np.allclose(p_new, p, atol=1e-15, rtol=0)
    assert np.allclose(x_new, np.mod(x + p, TWO_PI), atol=1e-12, rtol=0)


def test_kick_map_formula_and_inputs_not_mutated():
    """p' = p + K sin x, x' = (x + p') mod 2 pi, with the inputs left untouched."""
    rng = np.random.default_rng(1)
    x, p = rng.uniform(0, TWO_PI, 20), rng.uniform(-5, 5, 20)
    x0, p0 = x.copy(), p.copy()
    x_new, p_new = kick_map(x, p, 3.7)
    assert np.array_equal(x, x0) and np.array_equal(p, p0)
    assert np.allclose(p_new, p0 + 3.7 * np.sin(x0), atol=1e-14, rtol=0)
    assert np.allclose(x_new, np.mod(x0 + p_new, TWO_PI), atol=1e-12, rtol=0)
    assert np.all((x_new >= 0) & (x_new < TWO_PI))


@pytest.mark.parametrize("K", [0.7, 5.0])
def test_kick_map_is_area_preserving(K):
    """The standard map is symplectic: the Jacobian determinant of one step is 1."""
    x0, p0, h = 1.1, 0.4, 1e-6  # x + p' stays well away from a multiple of 2 pi

    def step(x, p):
        a, b = kick_map(np.array([x]), np.array([p]), K)
        return a[0], b[0]

    xp, pp = step(x0 + h, p0)
    xm, pm = step(x0 - h, p0)
    xq, pq = step(x0, p0 + h)
    xr, pr = step(x0, p0 - h)
    jac = np.array([[xp - xm, xq - xr], [pp - pm, pq - pr]]) / (2 * h)
    assert abs(np.linalg.det(jac) - 1) < 1e-8


def test_standard_map_no_diffusion_at_zero_kick():
    rng = np.random.default_rng(2)
    d2 = standard_map(rng.uniform(0, TWO_PI, 100), rng.uniform(0, TWO_PI, 100), 0.0, 20)
    assert d2.shape == (21,)
    assert np.all(d2 == 0)


def test_standard_map_one_kick_on_uniform_grid():
    """p = 0 and x on a uniform grid: <(K sin x)^2> = K^2/2 exactly (grid average of sin^2)."""
    M, K = 64, 7.3
    x = TWO_PI * np.arange(M) / M
    d2 = standard_map(x, np.zeros(M), K, 1)
    assert d2[0] == 0
    assert abs(d2[1] - K**2 / 2) < 1e-12


@pytest.mark.parametrize("K", [30.0, 99.0])
def test_classical_diffusion_matches_rechester_white(K):
    """D = d2[T]/T vs (K^2/2)(1 - 2 J2 - 2 J1^2 + 2 J2^2 + 2 J3^2), the second-order
    correlation correction (Rechester-White). The plain quasilinear K^2/2 is 60% too large at K = 10.
    K = 30 and 99 lie outside the accelerator-mode windows [2 pi m, sqrt((2 pi m)^2 + 16)]."""
    T, M = 400, 200_000
    rng = np.random.default_rng(12345)
    x, p = rng.uniform(0, TWO_PI, M), rng.uniform(0, TWO_PI, M)
    ratio = standard_map(x, p, K, T)[T] / T / (K**2 / 2)
    rw = 1 - 2 * jv(2, K) - 2 * jv(1, K) ** 2 + 2 * jv(2, K) ** 2 + 2 * jv(3, K) ** 2
    print(f"K={K}: measured {ratio:.4f}, formula {rw:.4f}")
    assert ratio == pytest.approx(rw, rel=0.02)


def test_evolve_matches_bessel_floquet_matrix():
    """Jacobi-Anger: exp(-i k cos theta) has momentum matrix elements (-i)^(n-m) J_(n-m)(k);
    U = diag(exp(-i tau n^2/2)) K is built independently of any FFT and applied by matrix power.
    (cos is even, so this does not test the FFT sign convention.)"""
    N, k, tau = 128, 2.0, 1.3
    n, _ = momentum_grid(N)
    d = n[:, None] - n[None, :]
    U = np.diag(np.exp(-0.5j * tau * n**2)) @ ((-1j) ** (d % 4) * jv(d, k))
    psi, n2, _ = evolve(basis_state(N), k, tau, 5)
    assert np.allclose(psi, np.linalg.matrix_power(U, 5) @ basis_state(N), atol=1e-12, rtol=0)
    state = basis_state(N)
    for t in range(6):  # n2 at every step, not just the last
        assert n2[t] == pytest.approx(np.sum(n**2 * abs(state) ** 2), abs=1e-10)
        state = U @ state


def test_evolve_is_unitary_over_many_kicks():
    N = 4096
    psi, n2, _ = evolve(basis_state(N), 5.0, 1.0, 10_000)
    print(f"norm error {abs(np.linalg.norm(psi) - 1):.2e}")
    assert abs(np.linalg.norm(psi) - 1) < 1e-10
    assert n2.shape == (10_001,)


def test_quantum_resonance_ballistic_growth():
    """tau = 4 pi: free phases are 1, so after t kicks psi_n = (-i)^n J_n(k t) and <n^2> = (k t)^2 / 2."""
    k = 1.5
    _, n2, _ = evolve(basis_state(1024), k, 4 * np.pi, 50)
    t = np.arange(1, 51)
    print(f"max rel err {np.max(abs(n2[1:] / (k**2 * t**2 / 2) - 1)):.2e}")
    assert n2[0] == 0
    assert np.allclose(n2[1:], k**2 * t**2 / 2, rtol=1e-10, atol=0)


def test_antiresonance_two_kicks_return_initial_state():
    """tau = 2 pi: free phase exp(-i pi n^2) = (-1)^n is a shift of theta by pi, so U^2 = 1 on the grid."""
    psi0 = random_state(256, 7)
    psi, n2, _ = evolve(psi0, 3.0, TWO_PI, 2)
    print(f"max |psi - psi0| {abs(psi - psi0).max():.2e}, n2 {n2}")
    assert abs(psi - psi0).max() < 1e-10  # phases pi n^2 ~ 1e5 carry ~1e-11 rounding
    assert n2[2] == pytest.approx(n2[0], rel=1e-9)  # same phase rounding, weighted by n^2


def test_dynamical_localization_stops_diffusion():
    """K = 5, k = 8. Without interference (random phases at every kick) <n^2> = k^2 t / 2 for ever. The quantum
    rotor follows that at first, then saturates far below it, well inside the basis."""
    N, k, T = 4096, 8.0, 2000
    n, _ = momentum_grid(N)
    _, n2, prob = evolve(basis_state(N), k, 5 / k, T)
    late, middle = n2[T // 2 :].mean(), n2[T // 4 : T // 2].mean()
    print(f"late <n^2> / diffusive value {late / (k**2 * T / 2):.4f}, late / middle {late / middle:.2f}")
    assert n2[1] == pytest.approx(k**2 / 2, rel=1e-12)
    assert late < 0.1 * k**2 * T / 2
    assert 0.5 < late / middle < 2
    assert prob[np.abs(n) > N // 2 - 50].sum() < 1e-20


def test_localization_length_scales_as_k_squared():
    """At fixed K, ell ~ k^2. The prefactor depends on convention and fluctuates, so only the exponent is tested."""
    N, ks = 4096, np.array([4.0, 6.0, 8.0, 12.0])
    n, _ = momentum_grid(N)
    ell = [localization_length(n, evolve(basis_state(N), k, 5 / k, 2000)[2], 10, 40 + 2.5 * k**2) for k in ks]
    exponent = np.polyfit(np.log(ks), np.log(ell), 1)[0]
    print(f"ell = {np.round(ell, 1)}, exponent {exponent:.2f}")
    assert abs(exponent - 2) < 0.5


def test_average_from_semantics():
    N, k, tau = 128, 2.0, 1.3
    psi0 = random_state(N, 3)
    sq = [abs(evolve(psi0, k, tau, t)[0]) ** 2 for t in range(3)]
    assert np.allclose(evolve(psi0, k, tau, 2, average_from=0)[2], np.mean(sq, axis=0), atol=1e-15, rtol=0)
    # default average_from = n_kicks // 2 = 1 -> mean over t = 1, 2
    assert np.allclose(evolve(psi0, k, tau, 2)[2], np.mean(sq[1:], axis=0), atol=1e-15, rtol=0)


def test_evolve_zero_kicks_returns_initial_state():
    psi0 = basis_state(64, 3)
    psi, n2, _ = evolve(psi0, 2.0, 1.0, 0)
    assert np.allclose(psi, psi0, atol=0)
    assert n2.shape == (1,)
    assert n2[0] == pytest.approx(9.0)


@pytest.mark.parametrize("window", [(0, 100), (5, 60), (20, 200)])
def test_localization_length_recovers_exponential(window):
    """prob = A exp(-2|n|/ell) is a straight line in log prob versus |n|; the fit must return ell."""
    n, _ = momentum_grid(512)
    ell = 25.0
    prob = 3.7e-2 * np.exp(-2 * np.abs(n) / ell)
    assert localization_length(n, prob, *window) == pytest.approx(ell, rel=1e-10)


def test_localization_length_uses_only_the_window_and_both_sides():
    """Outside the window the data are not exponential; inside, the two sides have ell = 20 and 30.
    The common straight-line fit then has the mean slope: 2/ell = (2/20 + 2/30) / 2, so ell = 24."""
    n, _ = momentum_grid(512)
    prob = np.exp(-2 * np.abs(n) / np.where(n > 0, 20.0, 30.0))
    prob[np.abs(n) < 10] = 5.0
    prob[np.abs(n) > 100] = 1e-3
    assert localization_length(n, prob, 10, 100) == pytest.approx(24.0, rel=1e-10)
