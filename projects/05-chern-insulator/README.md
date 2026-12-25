# 05 · Chern insulator: an integer hidden in a band structure

**Question.** Two insulators can have almost the same energy bands, yet one conducts along its edges and the other does not.
What tells them apart, and can it be computed without rounding?

## Model

Haldane's model [1]: electrons hop on a honeycomb lattice, with amplitude $t$ between the sublattices A and B, $t_2 e^{\pm i\phi}$
within each of them, and an energy offset $\pm M$ between them. With the momentum written as $(k_1, k_2) \in [0, 2\pi)^2$ along the reciprocal vectors:

$$
H(k) = \begin{pmatrix} s + m & f \\ f^* & s - m \end{pmatrix}, \qquad
\begin{aligned}
f &= t\,(1 + e^{ik_1} + e^{ik_2}) \\
s &= 2t_2\cos\phi\,[\cos k_1 + \cos k_2 + \cos(k_1 - k_2)] \\
m &= M - 2t_2\sin\phi\,[\sin k_1 - \sin k_2 - \sin(k_1 - k_2)]
\end{aligned}
$$

This function is the only model-specific code. As in [study 01](../01-pendulum), the rest is derived from it:

- **Bulk: `chern(H)`.** On a grid of momenta, multiply the overlaps of neighbouring eigenstates around each plaquette [2]. The phase is the Berry flux $F$ through it.
  The Brillouin zone is a torus, so every link is used twice, in opposite directions, and $C = \frac{1}{2\pi}\sum F$ is
  **an integer by construction**, on any grid and for any choice of eigenvector phases.
- **Edges: `ribbon(H, width)`.** The Fourier coefficients of $H$ in $k_2$ are the hoppings between rows of cells. Writing them into a matrix without wrapping around cuts the crystal open.

Code: [`chern.py`](chern.py).

## Validation ([`test_chern.py`](test_chern.py))

| Check | Agreement |
|---|---|
| Phase boundary vs Haldane's exact $\lvert M\rvert = 3\sqrt3\,t_2\lvert\sin\phi\rvert$, 5 % inside and outside | exact |
| $C$ vs the winding of $d(k)/\lvert d(k)\rvert$ around the sphere, a separate integral | $5\times10^{-4}$, sign included |
| $C = 0$ with time reversal ($\phi = 0$) and when both bands are filled | exact |
| Total flux$/2\pi$ is an integer on grids of 5 to 40 points | $10^{-12}$ |
| Ribbon with its boundary closed again vs the bulk energies | $10^{-12}$ |
| States crossing the gap on one edge vs $C$ | equal, sign included |

## Results

Reproduce with `python projects/05-chern-insulator/experiments.py` (about 10 s).

![phase diagram](figures/phase_diagram.png)

The computed Chern number matches the exact phase diagram at all 3721 points, with only 24 × 24 momenta each.

![edge states](figures/edge_states.png)

Spectrum of a strip 30 cells wide. In both cases the bulk is gapped. For $C = 1$ one state per edge crosses the gap, in opposite
directions on the two edges: a one-way channel. For $C = 0$ the edge states do not connect the bands.

## Lessons

- **Discretize the geometry, not the formula.** Integrating the Berry curvature gives 0.9998. Multiplying phases around plaquettes gives 1.
- **The integer can only change when the gap closes.** At $|M| = 3\sqrt3\,t_2|\sin\phi|$ the bands touch at a corner of the Brillouin zone.
- **The bulk knows about its edges.** $C$ is computed without any boundary, yet it counts the edge channels.
- **Signs are conventions, so fix one.** The original formula [2] uses the opposite sign of the Berry phase. Comparing with a second method, sign included, exposed that.

## References

1. F. D. M. Haldane, Phys. Rev. Lett. **61**, 2015 (1988), [doi](https://doi.org/10.1103/PhysRevLett.61.2015)
2. T. Fukui, Y. Hatsugai and H. Suzuki, J. Phys. Soc. Jpn. **74**, 1674 (2005), [doi](https://doi.org/10.1143/JPSJ.74.1674)
3. Bulk and edge: Y. Hatsugai, Phys. Rev. Lett. **71**, 3697 (1993), [doi](https://doi.org/10.1103/PhysRevLett.71.3697)
