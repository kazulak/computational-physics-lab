# Playground

Three live simulations in the browser, computed in Rust and compiled to WebAssembly.

```bash
cd playground
python -m http.server        # then open http://localhost:8000
```

| Demo | What to try |
|---|---|
| **Double pendulums** | Watch thousands of nearly identical pendulums fan out. Then start them at small angles. |
| **Electron in a crystal** | Drag the lattice vectors and watch the Wigner–Seitz cell and the Brillouin zone change. Under a constant force the electron swings back and forth (Bloch oscillation). |
| **Ising magnet** | Cool it through $T_c$ and compare with Onsager's exact energy. |

## One idea: declare an energy, derive the rest

The pendulum and the electron are each one energy function, written once for any number type:

```rust
fn energy<T: Real>(&self, y: [T; 4]) -> T
```

A **dual number** $v + d\,\varepsilon$ with $\varepsilon^2 = 0$ carries a derivative along with a value, because $f(v + d\varepsilon) = f(v) + f'(v)\,d\,\varepsilon$.
Passing different number types to the same function gives different physics:

| Number type | Pendulum, $H(q, p)$ | Electron, $E(k) - F\cdot r$ |
|---|---|---|
| `f64` | energy | energy |
| `Dual` | equations of motion | velocity $\partial E/\partial k$, and $\dot k = F$ |
| `Dual<Dual>` | growth of tiny displacements: Lyapunov exponent | inverse effective mass $\partial^2 E/\partial k^2$ |

The same integrator, `rk4`, moves both systems. The electron is semiclassical: one band, no scattering, no tunnelling to other bands.

## Code

| File | Contents |
|---|---|
| [`dual.rs`](src/dual.rs) | dual numbers |
| [`mechanics.rs`](src/mechanics.rs) | Hamilton's equations, RK4, Lyapunov exponent, double pendulum |
| [`crystal.rs`](src/crystal.rs) | reciprocal lattice, Wigner–Seitz cell, tight-binding band |
| [`ising.rs`](src/ising.rs) | checkerboard Metropolis, Onsager's energy |
| [`web.rs`](src/web.rs), [`index.html`](index.html) | the page |

No dependencies, in Rust or JavaScript. `cargo test --release` checks, among others:

- the pendulum against [study 01](../projects/01-pendulum): trajectory to $10^{-8}$, and $\lambda = 1.44\ \mathrm{s^{-1}}$ by a different method;
- cell areas against the exact values, and that a Bloch oscillation closes after one period;
- Ising energies against exact enumeration (4 × 4) and Onsager (256 × 256).

On one core, an RK4 step of the pendulum takes 0.7 µs (NumPy in study 01: 210 µs), and a sweep of a 512 × 512 Ising lattice 2 ms (NumPy in study 02: 14 ms).

## Rebuild

`playground.wasm` is committed, so running the page needs no Rust. After changing the code:

```bash
rustup target add wasm32-unknown-unknown
cargo rustc --lib --release --target wasm32-unknown-unknown --crate-type cdylib
cp target/wasm32-unknown-unknown/release/playground.wasm .
```
