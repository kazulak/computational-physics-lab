# 04 · Quantum kicked rotor: chaos vs dynamical localization

**Question.** A classical kicked rotor diffuses chaotically for ever. Why does the quantum rotor stop, and why is this
Anderson localization even though nothing is disordered?

## Model

A free rotor receives a kick $K\cos x$ once per unit time. Integrating Hamilton's equations over one period gives the
standard map, which is exactly symplectic:

$$
p' = p + K\sin x, \qquad x' = x + p' \pmod{2\pi}.
$$

Quantum mechanically $p = \tau n$ with integer $n$ and effective Planck constant $\tau$. One period is a product of two operators:

$$
U = \underbrace{e^{-i\tau n^2/2}}_{\text{free rotation}}\;\underbrace{e^{-ik\cos\theta}}_{\text{kick}}, \qquad K = k\tau .
$$

The kick is diagonal in angle and the rotation in momentum, so the code applies `free(kick(psi))` with an FFT in between.
The kick is instantaneous, so this is exact: there is no time-step error.

**Why it localizes.** The eigenstates of $U$ obey a tight-binding equation in momentum space [1],
$T_n u_n + \sum_r W_r\, u_{n+r} = E\,u_n$, with on-site energies $T_n = \tan[(\omega - \tau n^2/2)/2]$. For generic $\tau$ the phases $\tau n^2/2$
are spread so irregularly modulo $2\pi$ that they act like the random site energies of Anderson's model, and in one dimension those localize every state.

Code: [`kicked_rotor.py`](kicked_rotor.py).

## Validation ([`test_kicked_rotor.py`](test_kicked_rotor.py))

| Check | Agreement |
|---|---|
| Classical diffusion rate vs the Rechester–White formula [2], $K = 30, 99$ | 0.2 % (test: 2 %) |
| $U^5$ vs a matrix built from Bessel functions, no FFT involved | $10^{-12}$ |
| Resonance $\tau = 4\pi$: $\langle n^2\rangle = (kt)^2/2$ exactly | $10^{-14}$ relative |
| Antiresonance $\tau = 2\pi$: $U^2 = 1$ | $5\times10^{-13}$ |
| Norm after 10 000 kicks | $10^{-12}$ |
| Late $\langle n^2\rangle$ relative to diffusion without interference ($k = 8$) | 0.013 (test: < 0.1) |

The last test fails if the phases are randomised at every kick, so it does detect localization.

## Results

Reproduce with `python projects/04-kicked-rotor/experiments.py` (about 30 s).

![growth](figures/growth.png)

The quantum rotor follows classical diffusion for about 20 kicks, then stops: $\langle n^2\rangle$ settles near 830 while the classical value
reaches 64 000. At the resonance $\tau = 4\pi$ the free rotation does nothing, all kicks add up, and growth is ballistic.

![localization](figures/localization.png)

The frozen distribution falls off exponentially, $|\psi_n|^2 \sim e^{-2|n|/\ell}$. A free fit over $k = 4$ to 12 gives $\ell \sim k^{2.2}$, consistent
with the expected $k^2$: $\ell$ fluctuates strongly from one $k$ to the next, and four points cannot pin the exponent down.

## Lessons

- **Interference can imitate disorder.** The phases are fully deterministic; they only need to be irregular enough.
- **Arithmetic matters.** When $\tau/4\pi$ is rational the phases repeat and localization is lost. $\tau = 4\pi$ is resonant; $\tau = 2\pi$ returns after two kicks.
- **The break time is set by the localization length.** The rotor cannot tell that its spectrum is discrete until it has explored about $\ell$ states,
  which takes $t^* \sim \ell$ kicks up to a constant.
- **A test must be able to fail for the right reason.** An early test checked that nothing reached the edge of the basis. Plain diffusion passed it too.

## References

1. S. Fishman, D. R. Grempel and R. E. Prange, Phys. Rev. Lett. **49**, 509 (1982), [doi](https://doi.org/10.1103/PhysRevLett.49.509)
2. A. B. Rechester and R. B. White, Phys. Rev. Lett. **44**, 1586 (1980), [doi](https://doi.org/10.1103/PhysRevLett.44.1586)
3. Experiment with cold atoms: F. L. Moore et al., Phys. Rev. Lett. **75**, 4598 (1995), [doi](https://doi.org/10.1103/PhysRevLett.75.4598)
