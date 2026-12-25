"""Hamiltonian mechanics from the energy alone, applied to the planar N-link pendulum.

Write down H(y), y = (q, p). Everything else is derived from it:
    gradient(H)                            exact dH/dy, by complex-step differentiation
    flow(H)                                Hamilton's equations  dy/dt = J grad H
    rk4 / symplectic / energy_conserving   (H, dt) -> step,  where a step is a pure function y -> y
    trajectory, lyapunov                   work with any step
H must accept arrays of shape (..., 2n) and be analytic (no abs, no conj).
"""

import numpy as np


# ---------------------------------------------------------------- the model: one function
def pendulum(masses, lengths, g=9.81):
    """Energy of N point masses on rigid massless rods; q are absolute angles from the downward vertical.

    H = 1/2 p^T M(q)^-1 p + sum_j g l_j mu_j (1 - cos q_j),   M_ij = l_i l_j mu_max(i,j) cos(q_i - q_j),
    where mu_j = sum_{k >= j} m_k is the mass hanging below joint j."""
    m, l = np.asarray(masses, float), np.asarray(lengths, float)
    n, mu = m.size, np.cumsum(m[::-1])[::-1]
    i = np.arange(n)
    A = np.outer(l, l) * mu[np.maximum.outer(i, i)]

    def H(y):
        q, p = y[..., :n], y[..., n:]
        M = A * np.cos(q[..., :, None] - q[..., None, :])
        qdot = np.linalg.solve(M, p[..., None])[..., 0]
        return (p * qdot).sum(-1) / 2 + (g * l * mu * (1 - np.cos(q))).sum(-1)

    return H


# ---------------------------------------------------------------- derivatives of H
def gradient(H, eps=1e-30):
    """dH/dy = Im H(y + i eps e_k) / eps. Nothing is subtracted, so it is exact to round-off."""
    return lambda y: H(y[..., None, :] + 1j * eps * np.eye(y.shape[-1])).imag / eps


def J(v):
    """Symplectic rotation: (dH/dq, dH/dp) -> (dH/dp, -dH/dq)."""
    n = v.shape[-1] // 2
    return np.concatenate([v[..., n:], -v[..., :n]], axis=-1)


def flow(H):
    grad = gradient(H)
    return lambda y: J(grad(y))


# ---------------------------------------------------------------- steps
def rk4(H, dt):
    """Order 4, but preserves neither the energy nor the symplectic form."""
    f = flow(H)

    def step(y):
        k1 = f(y)
        k2 = f(y + dt / 2 * k1)
        k3 = f(y + dt / 2 * k2)
        k4 = f(y + dt * k3)
        return y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)

    return step


def _implicit(increment, tol=1e-13, max_iter=100):
    """Step that solves z = y + increment(y, z) by fixed-point iteration."""
    def step(y):
        z = y + increment(y, y)
        for _ in range(max_iter):
            z, previous = y + increment(y, z), z
            if np.max(np.abs(z - previous)) < tol:
                return z
        raise RuntimeError("fixed-point iteration did not converge; reduce dt")

    return step


def symplectic(H, dt):
    """Implicit midpoint rule: order 2, symplectic for every H, separable or not."""
    f = flow(H)
    return _implicit(lambda y, z: dt * f((y + z) / 2))


def energy_conserving(H, dt):
    """Gonzalez discrete gradient: order 2, H(z) = H(y) for every H and dt.

    Take the midpoint gradient g and correct it along d = z - y until g.d = H(z) - H(y).
    The step is d = dt J(g), and J(g) is orthogonal to g, so H(z) - H(y) = 0."""
    grad = gradient(H)

    def increment(y, z):
        d, g = z - y, grad((y + z) / 2)
        d2 = (d * d).sum(-1, keepdims=True)
        missing = (H(z) - H(y))[..., None] - (g * d).sum(-1, keepdims=True)
        return dt * J(g + d * np.divide(missing, d2, out=np.zeros_like(d2), where=d2 > 0))

    return _implicit(increment)


# ---------------------------------------------------------------- things to do with a step
def trajectory(step, y, n):
    """States after 0..n steps, shape (n + 1, ...)."""
    ys = [y]
    for _ in range(n):
        ys.append(step(ys[-1]))
    return np.array(ys)


def lyapunov(step, y, dt, n, every=10, d0=1e-8):
    """Largest Lyapunov exponent by Benettin's method: follow a neighbour at distance d0, record its
    growth and pull it back to d0 every `every` steps. Returns times and the running estimate, whose
    long-time limit is the exponent. A batch of starting points (..., 2n) is followed at once."""
    pair, growth = np.stack([y, y + d0 * np.eye(y.shape[-1])[0]]), []
    for _ in range(n // every):
        for _ in range(every):
            pair = step(pair)
        separation = pair[1] - pair[0]
        d = np.linalg.norm(separation, axis=-1, keepdims=True)
        growth.append(np.log(d[..., 0] / d0))
        pair[1] = pair[0] + separation * d0 / d
    t = dt * every * np.arange(1, len(growth) + 1)
    return t, np.cumsum(growth, axis=0) / t.reshape(-1, *[1] * (y.ndim - 1))
