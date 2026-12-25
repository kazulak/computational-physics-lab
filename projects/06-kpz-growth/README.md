# 06 · KPZ growth: rough fronts and random matrices

**Question.** Averages of many independent random numbers have Gaussian fluctuations. What replaces the Gaussian for a randomly growing front?

## Model

A cluster grows from the corner of a grid. Cell $(i,j)$ can only fill after its neighbours $(i-1,j)$ and $(i,j-1)$, and then takes a random time $w_{ij}$ with
$P(w > t) = e^{-t}$. Its filling time is

$$
G(i,j) = \max\big[G(i-1,j),\,G(i,j-1)\big] + w_{ij}.
$$

This belongs to the Kardar–Parisi–Zhang (KPZ) class of growth processes [1]. Unrolling the recursion along a row turns it into a running maximum,
so a whole row, for thousands of samples at once, is one line of NumPy:

```python
S = np.cumsum(w, -1)
G = S + np.maximum.accumulate(G - S + w, -1)
```

**Exact results.** $G(N,N)$ has the same distribution as the largest eigenvalue of $XX^\dagger$, with $X$ an $N\times N$ complex Gaussian matrix [2]. For large $N$ the
fluctuations grow as $N^{1/3}$ and follow the Tracy–Widom laws:

$$
G(N,N) \simeq 4N + 2^{4/3}N^{1/3}\,\mathrm{TW}_2, \qquad \max_{i+j=2N} G(i,j) \simeq 4N + 2^{2/3}N^{1/3}\,\mathrm{TW}_1 .
$$

The first is a front growing from a point (curved), the second is equivalent to one growing from a line (flat) [3]. The reference curves are computed as Fredholm determinants [4, 5].

Code: [`kpz.py`](kpz.py).

## Validation ([`test_kpz.py`](test_kpz.py))

| Check | Agreement |
|---|---|
| Row update vs the cell-by-cell recursion, corner and flat | $10^{-12}$ |
| $G(N,N)$ vs complex random-matrix eigenvalues, $N = 1, 2, 8$, 40 000 samples each | same law (Kolmogorov–Smirnov) |
| Flat front vs *real* random-matrix eigenvalues, $n \times (n+1)$ with $n = 2N-1$ | same law |
| Mean, variance, skewness, kurtosis of TW₁ and TW₂ vs published values | $10^{-8}$ |
| Standard deviation / exact asymptote, extrapolated to $N \to \infty$ | 0.994 (exact 1) |

The matrix comparison is sharp: for the flat front, $n = 9$ fits at $N = 5$, while $n = 8$ and $n = 10$ are rejected.

## Results

Reproduce with `python projects/06-kpz-growth/experiments.py` (about 80 s).

![growth](figures/growth.png)

Left: one cluster at four times, against its limit shape $\sqrt i + \sqrt j = \sqrt t$. Right: the fluctuations approach the exact law from below,
from 93 % of it at $N = 25$ to 98 % at $N = 400$.

![distributions](figures/distributions.png)

The curved front follows TW₂ over three decades. The flat front follows the shape of TW₁ but is still shifted: at $N = 100$ its mean is $-1.46$ instead of $-1.21$.

| $N = 100$, 40 000 samples | mean | variance | skewness | excess kurtosis |
|---|---|---|---|---|
| curved | −1.750 | 0.770 | 0.268 | 0.106 |
| TW₂ | −1.771 | 0.813 | 0.224 | 0.093 |
| flat | −1.455 | 1.576 | 0.348 | 0.279 |
| TW₁ | −1.207 | 1.608 | 0.293 | 0.165 |

## Lessons

- **Universality has classes within classes.** The same growth rule gives different laws for curved and flat fronts.
- **A fitted exponent can mislead.** A straight fit gives 0.35, not 1/3, because the amplitude is still converging. Extrapolating the ratio to the exact law tests exponent and amplitude together.
- **Finite-size identities beat asymptotics as tests.** The random-matrix comparison holds for every $N$, so any mismatch is a bug.
- **Complex-step differentiation has a limit.** SciPy's complex Airy function is not accurate for tiny imaginary parts, so the densities need a step of $3\times10^{-5}$ rather than $10^{-30}$.

## References

1. M. Kardar, G. Parisi and Y.-C. Zhang, Phys. Rev. Lett. **56**, 889 (1986), [doi](https://doi.org/10.1103/PhysRevLett.56.889)
2. K. Johansson, Commun. Math. Phys. **209**, 437 (2000), [doi](https://doi.org/10.1007/s002200050027)
3. J. Baik and E. M. Rains, Duke Math. J. **109**, 1 (2001), [doi](https://doi.org/10.1215/S0012-7094-01-10911-3)
4. F. Bornemann, Math. Comp. **79**, 871 (2010), [doi](https://doi.org/10.1090/S0025-5718-09-02280-7)
5. P. L. Ferrari and H. Spohn, J. Phys. A **38**, L557 (2005), [doi](https://doi.org/10.1088/0305-4470/38/33/L02)
6. Experiment with liquid crystals: K. A. Takeuchi and M. Sano, Phys. Rev. Lett. **104**, 230601 (2010), [doi](https://doi.org/10.1103/PhysRevLett.104.230601)
