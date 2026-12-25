# 01 · N-link pendulum: declare the energy, derive the rest

**Question.** The energy of a free pendulum is constant, but in a simulation it usually isn't. Can the integrator
guarantee it, and what does that cost?

## Model

The only physics in the code is one function, the energy of $N$ point masses on rigid massless rods. With absolute
angles $q_i$, momenta $p_i$ and $\mu_j = \sum_{k\ge j} m_k$:

$$
H(q,p) = \tfrac12\, p^\top M(q)^{-1} p + \sum_j g\, l_j\, \mu_j\,(1-\cos q_j),
\qquad M_{ij}(q) = l_i l_j\, \mu_{\max(i,j)} \cos(q_i - q_j).
$$

Everything else is derived from $H$ by functions that know nothing about pendulums:

```python
H    = pendulum(masses=[1, 1], lengths=[1, 1])     # y -> energy
step = energy_conserving(H, dt=0.02)               # y -> y
ys   = trajectory(step, y0, n=1000)
```

- **Equations of motion.** $\dot y = J\,\nabla H(y)$, with the exact gradient from complex-step differentiation,
  $\partial_k H = \mathrm{Im}\,H(y + i\varepsilon e_k)/\varepsilon$ [1]. No forces are derived by hand.
  The [playground](../../playground) does the same in Rust with dual numbers.
- **Steps** are pure functions $y \mapsto y$, so the same `trajectory`, `lyapunov` and tests work for all three:

| Step | Update $d = y_{n+1} - y_n$ | Preserves |
|---|---|---|
| `rk4` | explicit, order 4 | neither |
| `symplectic` (implicit midpoint) | $d = \Delta t\, J\,g$, with $g = \nabla H(\tfrac{y_n+y_{n+1}}2)$ | phase-space structure |
| `energy_conserving` (discrete gradient [2]) | $d = \Delta t\, J\,\bar g$, with $\bar g = g + d\,\dfrac{H(y_{n+1}) - H(y_n) - g\cdot d}{\lvert d\rvert^2}$ | energy |

Why the last one works: $\bar g$ is built so that $\bar g\cdot d = H(y_{n+1}) - H(y_n)$. Since $d = \Delta t\,J\bar g$ is
orthogonal to $\bar g$, the energy change is zero for any $H$ and any $\Delta t$.

Code: [`pendulum.py`](pendulum.py).

## Validation ([`test_pendulum.py`](test_pendulum.py))

| Check | Agreement |
|---|---|
| Accelerations vs the textbook double-pendulum Lagrangian result | $10^{-6}$ relative |
| Single-pendulum period vs $4\sqrt{l/g}\,K(\sin^2\tfrac{\theta_0}{2})$, up to $\theta_0 = 3$ rad | $10^{-7}$ relative |
| $\nabla H$ vs finite differences, $N = 3$ | $10^{-7}$ |
| Convergence orders 4, 2, 2 on the double pendulum | ±0.15 |
| One step conserves energy only for `energy_conserving`; $D^\top J D = J$ only for `symplectic` | ✓ |
| `lyapunov` on solvable systems: $H = (p^2-\omega^2q^2)/2$ gives $\omega$, the harmonic oscillator gives 0 | 1 % |

## Results

Reproduce with `python projects/01-pendulum/experiments.py` (1–3 min). Double pendulum, $m = l = 1$, released from rest.

![energy error](figures/energy_drift.png)

From $\theta = (2.0, 2.5)$ rad the motion is chaotic. RK4 drifts steadily (4.8 % at 300 s). The symplectic step makes a 1.7 %
error early on that never grows. The energy-conserving step accumulates only $6\times10^{-12}$, from solver tolerance and round-off.

![Lyapunov exponent](figures/chaos.png)

Six starts with the same energy give $\lambda_{\max} = 1.44\ \mathrm{s^{-1}}$ after 600 s, with a spread of 0.03. After 10 s the same
starts give anything from 0.9 to 1.8. At low energy, from $(0.3, 0.3)$ rad, the estimate falls towards 0: regular motion.

## Lessons

- **Constant energy is not the same as a correct trajectory.** It is one constraint among many; in the chaotic regime
  every method loses the true trajectory within some tens of seconds.
- **You have to choose.** For a system with no other conserved quantities, a fixed-step method cannot in general be both
  symplectic and exactly energy-conserving [3].
- **A short-time growth rate is not a Lyapunov exponent.** An earlier version fitted 4 s of one trajectory and got 1.9.
  Benettin's method [4], averaged over a long run, gives 1.4.
- Deriving the motion from $H$ costs speed (one gradient ≈ 0.1 ms) but removes the hand-derived equations, where sign errors hide.

## References

1. W. Squire and G. Trapp, SIAM Rev. **40**, 110 (1998), [doi](https://doi.org/10.1137/S003614459631241X)
2. O. Gonzalez, J. Nonlinear Sci. **6**, 449 (1996), [doi](https://doi.org/10.1007/BF02440162)
3. Ge Zhong and J. E. Marsden, Phys. Lett. A **133**, 134 (1988), [doi](https://doi.org/10.1016/0375-9601(88)90773-6)
4. G. Benettin, L. Galgani, A. Giorgilli and J.-M. Strelcyn, Meccanica **15**, 9 (1980), [doi](https://doi.org/10.1007/BF02128236)
