# Computational Physics Lab

A set of small computational physics studies. Each one asks a concrete question, builds a minimal model,
checks it against something known independently, and reports what the numerics show.

| # | Study | Question | Main result |
|---|---|---|---|
| 01 | [N-link pendulum](projects/01-pendulum) | Can an integrator keep the energy constant by construction? | Yes: error $6\times10^{-12}$ after 300 s, vs 2 % (symplectic) and 5 % (RK4). Chaos: $\lambda_{\max} \approx 1.4\ \mathrm{s^{-1}}$ |
| 02 | [2D Ising model](projects/02-ising) | Where is the critical point, and why do local updates fail near it? | $T_c = 2.26 \pm 0.01$ (exact 2.269); $z = 2.19 \pm 0.13$ (Metropolis) vs $0.18 \pm 0.07$ (Wolff) |
| 03 | [Transverse-field Ising chain](projects/03-spin-chain) | What does a quantum phase transition look like in 20 spins? | gap curves cross within $10^{-3}$ of $h_c = J$; central charge $c = 0.50 \pm 0.01$ (exact 1/2) |
| 04 | [Quantum kicked rotor](projects/04-kicked-rotor) | Why does a quantum rotor stop diffusing when the classical one does not? | $\langle n^2\rangle$ is 1 % of the classical value after 2000 kicks; localization length grows roughly as $k^2$ |
| 05 | [Chern insulator](projects/05-chern-insulator) | What distinguishes two insulators with the same kind of bands? | an exact integer; matches Haldane's phase diagram at all 3721 points and counts the edge states |
| 06 | [KPZ growth](projects/06-kpz-growth) | What replaces the Gaussian for a randomly growing front? | Tracy–Widom laws, a different one for curved and flat fronts; same law as random-matrix eigenvalues |

**[Playground](playground):** double pendulums, an electron in a crystal and an Ising magnet, live in the browser (Rust).

Several studies share one idea: write down a single function, the energy or the Hamiltonian, and derive everything else from it.

Next: quench dynamics of the Ising chain.

## Usage

Python 3.10 or newer.

```bash
pip install -r requirements.txt
pytest                                        # all checks
python projects/01-pendulum/experiments.py    # regenerate a study's figures
```

## Rules

1. One study at a time, each in its own folder: `README.md`, one model file, `experiments.py`, tests, `figures/`.
2. Every result is tested against something independent: an exact solution, a conservation law or a published number.
3. Every figure comes from `experiments.py`.
4. Plain NumPy, SciPy and Matplotlib. Code is shared only once two studies need it.
