# 04 · Quantum kicked rotor: chaos vs dynamical localization

**Question.** The classical kicked rotor diffuses chaotically forever. Why does the quantum rotor stop diffusing,
and why is this Anderson localization even though there is no disorder?

## Model

<!-- TODO:
- the kicked Hamiltonian H = p^2/2 + K cos x * sum_t delta(t - n) and how the standard map follows from it
  (and why it is exactly symplectic, cf. project 01);
- the quantum Floquet operator U = exp(-i tau n^2/2) exp(-i k cos theta), hbar_eff = tau, K = k tau;
- the split-step / FFT scheme and why it is exact for this problem (no time-step error);
- the Fishman–Grempel–Prange mapping to a 1D Anderson model with pseudo-random on-site energies. -->

Code: [`kicked_rotor.py`](kicked_rotor.py).

## Validation ([`test_kicked_rotor.py`](test_kicked_rotor.py))

<!-- TODO: check | agreement table with measured numbers. -->

## Results

<!-- TODO: figures with 2-3 sentence interpretations. -->

## Lessons

<!-- TODO, answer:
1. Why does localization happen with no disorder?
2. Why does a rational tau / 4 pi change everything (resonance, anti-resonance)?
3. What sets the break time at which quantum and classical dynamics part ways? -->

## References

<!-- TODO -->
