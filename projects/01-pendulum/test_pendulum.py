import numpy as np
import pytest
from scipy.integrate import solve_ivp
from scipy.special import ellipk

from pendulum import energy_conserving, flow, gradient, lyapunov, pendulum, rk4, symplectic, trajectory

DOUBLE = pendulum([1.0, 1.0], [1.0, 1.0])
CHAOTIC = np.array([2.0, 2.5, 0.0, 0.0])


def oscillator(y):
    return (y**2).sum(-1) / 2


def jacobian(F, y, h=1e-6):
    return np.array([(F(y + h * e) - F(y - h * e)) / (2 * h) for e in np.eye(y.size)]).T


def test_gradient_matches_finite_differences():
    H, y = pendulum([1.0, 0.7, 1.3], [1.0, 0.8, 1.2]), np.random.default_rng(0).normal(size=6)
    assert np.allclose(gradient(H)(y), jacobian(H, y), atol=1e-7)


def test_double_pendulum_matches_textbook_lagrangian():
    """Closed-form accelerations of the double pendulum, derived without the Hamiltonian."""
    m1, m2, l1, l2, g = 1.0, 2.0, 1.0, 0.5, 9.81
    th, w = np.array([0.4, -1.1]), np.array([0.3, 2.0])
    d = th[0] - th[1]
    den = 2 * m1 + m2 - m2 * np.cos(2 * d)
    a1 = (-g * (2 * m1 + m2) * np.sin(th[0]) - m2 * g * np.sin(th[0] - 2 * th[1])
          - 2 * np.sin(d) * m2 * (w[1] ** 2 * l2 + w[0] ** 2 * l1 * np.cos(d))) / (l1 * den)
    a2 = (2 * np.sin(d) * (w[0] ** 2 * l1 * (m1 + m2) + g * (m1 + m2) * np.cos(th[0])
          + w[1] ** 2 * l2 * m2 * np.cos(d))) / (l2 * den)
    M = np.array([[(m1 + m2) * l1**2, m2 * l1 * l2 * np.cos(d)], [m2 * l1 * l2 * np.cos(d), m2 * l2**2]])
    f, y = flow(pendulum([m1, m2], [l1, l2], g)), np.r_[th, M @ w]
    assert np.allclose(f(y)[:2], w, atol=1e-13)
    qddot = jacobian(lambda z: f(z)[:2], y) @ f(y)  # d/dt of qdot along the flow
    assert np.allclose(qddot, [a1, a2], rtol=1e-6)


@pytest.mark.parametrize("theta0", [0.1, 2.0, 3.0])
def test_single_pendulum_period_matches_elliptic_integral(theta0):
    """Exact period T = 4 sqrt(l/g) K(sin^2(theta0/2)) at any amplitude."""
    l, g = 1.3, 9.81
    f, T = flow(pendulum([0.5], [l], g)), 4 * np.sqrt(l / g) * ellipk(np.sin(theta0 / 2) ** 2)
    sol = solve_ivp(lambda t, y: f(y), (0, 3 * T), [theta0, 0.0], events=lambda t, y: y[0], rtol=1e-11, atol=1e-12)
    assert np.isclose(2 * np.mean(np.diff(sol.t_events[0])), T, rtol=1e-7)  # q = 0 twice per period


@pytest.mark.parametrize("method, order", [(rk4, 4), (symplectic, 2), (energy_conserving, 2)])
def test_convergence_order(method, order):
    """Global error at t = 1 against a tight DOP853 reference, on the double pendulum."""
    y0, f = np.array([1.0, -0.5, 0.3, 0.2]), flow(DOUBLE)
    exact = solve_ivp(lambda t, y: f(y), (0, 1), y0, method="DOP853", rtol=1e-13, atol=1e-13).y[:, -1]
    errors = [np.linalg.norm(trajectory(method(DOUBLE, 1 / n), y0, n)[-1] - exact) for n in (100, 200, 400)]
    assert np.allclose(np.log2(np.divide(errors[:-1], errors[1:])), order, atol=0.15)


def test_each_method_preserves_what_it_claims():
    """Energy: only the discrete gradient. Symplectic form (D^T J D = J): only implicit midpoint."""
    y0, dt = np.array([1.0, -0.5, 0.3, 0.2]), 0.05
    Jm = np.block([[np.zeros((2, 2)), np.eye(2)], [-np.eye(2), np.zeros((2, 2))]])
    energy, form = {}, {}
    for method in (rk4, symplectic, energy_conserving):
        step = method(DOUBLE, dt)
        D = jacobian(step, y0)
        energy[method], form[method] = abs(DOUBLE(step(y0)) - DOUBLE(y0)), np.linalg.norm(D.T @ Jm @ D - Jm)
    print(energy, form)
    assert energy[energy_conserving] < 1e-12 and form[symplectic] < 1e-8
    assert min(energy[rk4], energy[symplectic], form[rk4], form[energy_conserving]) > 1e-7


def test_energy_is_constant_on_a_chaotic_trajectory():
    E = DOUBLE(trajectory(energy_conserving(DOUBLE, 0.02), CHAOTIC, 1000))
    assert np.max(np.abs(E / E[0] - 1)) < 1e-11


def test_lyapunov_of_solvable_systems():
    """H = (p^2 - w^2 q^2)/2 separates as exp(w t), so the exponent is w; the harmonic oscillator has 0."""
    w, dt, n = 1.7, 0.02, 5000
    saddle = lambda y: (y[..., 1] ** 2 - w**2 * y[..., 0] ** 2) / 2
    assert lyapunov(rk4(saddle, dt), np.zeros(2), dt, n)[1][-1] == pytest.approx(w, rel=0.01)
    assert abs(lyapunov(rk4(oscillator, dt), np.array([1.0, 0.0]), dt, n)[1][-1]) < 0.01
