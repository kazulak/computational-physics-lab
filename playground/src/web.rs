//! What the page calls. Each demo is an object created by `*_new`; JavaScript keeps the pointer and reads results
//! straight from WebAssembly memory. The page creates every object once and never frees it while it is in use.

use crate::crystal::{fold, reciprocal, wigner_seitz, Electron, Vec2};
use crate::ising::{onsager_energy, Ising};
use crate::mechanics::{rk4, DoublePendulum, Lyapunov};

// ---------------------------------------------------------------- pendulums
pub struct Pendulums {
    states: Vec<[f64; 4]>,
    tracers: Vec<Lyapunov>,
    points: Vec<f32>, // x1 y1 x2 y2 for each pendulum
}

/// n double pendulums at rest whose first angles are spread evenly over `width` radians.
#[no_mangle]
pub extern "C" fn pendulums_new(n: usize, q1: f64, q2: f64, width: f64) -> *mut Pendulums {
    let start = |i: usize, n: usize, width: f64| [q1 + width * (i as f64 / (n - 1) as f64 - 0.5), q2, 0.0, 0.0];
    let mut p = Pendulums {
        states: (0..n).map(|i| start(i, n, width)).collect(),
        tracers: (0..64).map(|i| Lyapunov::new(start(i, 64, 1e-3))).collect(),
        points: vec![0.0; 4 * n],
    };
    p.place();
    Box::into_raw(Box::new(p))
}

impl Pendulums {
    fn place(&mut self) {
        for (p, y) in self.points.chunks_exact_mut(4).zip(&self.states) {
            let (x1, y1) = (y[0].sin(), -y[0].cos());
            p.copy_from_slice(&[x1 as f32, y1 as f32, (x1 + y[1].sin()) as f32, (y1 - y[1].cos()) as f32]);
        }
    }
}

#[no_mangle]
pub unsafe extern "C" fn pendulums_step(p: *mut Pendulums, steps: usize, dt: f64) {
    let p = &mut *p;
    for _ in 0..steps {
        p.states.iter_mut().for_each(|y| *y = rk4(&DoublePendulum, *y, dt));
        p.tracers.iter_mut().for_each(|l| l.step(&DoublePendulum, dt));
    }
    p.place();
}

#[no_mangle]
pub unsafe extern "C" fn pendulums_points(p: *const Pendulums) -> *const f32 {
    (*p).points.as_ptr()
}

#[no_mangle]
pub unsafe extern "C" fn pendulums_lyapunov(p: *const Pendulums) -> f64 {
    let tracers = &(*p).tracers;
    tracers.iter().map(Lyapunov::exponent).sum::<f64>() / tracers.len() as f64
}

/// Root-mean-square distance of the second bobs from their mean position.
#[no_mangle]
pub unsafe extern "C" fn pendulums_spread(p: *const Pendulums) -> f64 {
    let states = &(*p).states;
    let bob = |y: &[f64; 4]| [y[0].sin() + y[1].sin(), y[0].cos() + y[1].cos()];
    let n = states.len() as f64;
    let mean = states.iter().map(bob).fold([0.0, 0.0], |m, b| [m[0] + b[0] / n, m[1] + b[1] / n]);
    states.iter().map(bob).map(|b| ((b[0] - mean[0]).powi(2) + (b[1] - mean[1]).powi(2)) / n).sum::<f64>().sqrt()
}

#[no_mangle]
pub unsafe extern "C" fn pendulums_free(p: *mut Pendulums) {
    drop(Box::from_raw(p));
}

// ---------------------------------------------------------------- crystal
pub struct Crystal {
    basis: [Vec2; 2],
    electron: Electron,
    state: [f64; 4],
    out: Vec<f64>,
}

#[no_mangle]
pub extern "C" fn crystal_new() -> *mut Crystal {
    let basis = [[1.0, 0.0], [0.0, 1.0]];
    let electron = Electron::new(basis, [0.0; 2]);
    Box::into_raw(Box::new(Crystal { basis, electron, state: [0.0; 4], out: Vec::new() }))
}

/// Set the lattice vectors and the force, and put the electron back at r = 0, k = 0.
#[no_mangle]
pub unsafe extern "C" fn crystal_set(c: *mut Crystal, ax: f64, ay: f64, bx: f64, by: f64, fx: f64, fy: f64) {
    let c = &mut *c;
    c.basis = [[ax, ay], [bx, by]];
    c.electron = Electron::new(c.basis, [fx, fy]);
    c.state = [0.0; 4];
}

#[no_mangle]
pub unsafe extern "C" fn crystal_step(c: *mut Crystal, steps: usize, dt: f64) {
    let c = &mut *c;
    (0..steps).for_each(|_| c.state = rk4(&c.electron, c.state, dt));
}

/// Result buffer of the functions below.
#[no_mangle]
pub unsafe extern "C" fn crystal_out(c: *const Crystal) -> *const f64 {
    (*c).out.as_ptr()
}

/// Corners of the Wigner-Seitz cell (zone = 0) or of the first Brillouin zone (zone = 1); returns their number.
#[no_mangle]
pub unsafe extern "C" fn crystal_cell(c: *mut Crystal, zone: usize) -> usize {
    let c = &mut *c;
    c.out = wigner_seitz(if zone == 1 { reciprocal(c.basis) } else { c.basis }).concat();
    c.out.len() / 2
}

/// Reciprocal vectors b1, b2.
#[no_mangle]
pub unsafe extern "C" fn crystal_reciprocal(c: *mut Crystal) {
    (*c).out = reciprocal((*c).basis).concat();
}

/// Band energy on an n x n grid over [-range, range]^2, row by row from the top.
#[no_mangle]
pub unsafe extern "C" fn crystal_band(c: *mut Crystal, n: usize, range: f64) {
    let c = &mut *c;
    let at = |i: usize| ((i as f64 + 0.5) / n as f64 * 2.0 - 1.0) * range;
    c.out = (0..n * n).map(|p| c.electron.band([at(p % n), -at(p / n)])).collect();
}

/// x, y, k folded into the first zone, velocity, and inverse mass along the force.
#[no_mangle]
pub unsafe extern "C" fn crystal_electron(c: *mut Crystal) {
    let c = &mut *c;
    let [x, y, kx, ky] = c.state;
    let (k, (v, m), f) =
        (fold([kx, ky], reciprocal(c.basis)), c.electron.velocity_and_inverse_mass([kx, ky]), c.electron.force);
    let along =
        (0..2).flat_map(|i| (0..2).map(move |j| f[i] * m[i][j] * f[j])).sum::<f64>() / (f[0] * f[0] + f[1] * f[1]);
    c.out = vec![x, y, k[0], k[1], v[0], v[1], along];
}

// ---------------------------------------------------------------- Ising
pub struct IsingView {
    system: Ising,
    pixels: Vec<u32>,
}

#[no_mangle]
pub extern "C" fn ising_new(size: usize, seed: u32) -> *mut IsingView {
    Box::into_raw(Box::new(IsingView { system: Ising::new(size, seed), pixels: vec![0; size * size] }))
}

/// Run some sweeps and paint the spins as RGBA pixels (colours given as 0xAABBGGRR).
#[no_mangle]
pub unsafe extern "C" fn ising_step(
    s: *mut IsingView,
    sweeps: usize,
    temperature: f64,
    up: u32,
    down: u32,
) -> *const u32 {
    let s = &mut *s;
    (0..sweeps).for_each(|_| s.system.sweep(temperature));
    s.pixels.iter_mut().zip(&s.system.spins).for_each(|(p, &spin)| *p = if spin > 0 { up } else { down });
    s.pixels.as_ptr()
}

#[no_mangle]
pub unsafe extern "C" fn ising_energy(s: *const IsingView) -> f64 {
    (*s).system.energy()
}

#[no_mangle]
pub unsafe extern "C" fn ising_magnetization(s: *const IsingView) -> f64 {
    (*s).system.magnetization()
}

#[no_mangle]
pub extern "C" fn ising_exact_energy(temperature: f64) -> f64 {
    onsager_energy(temperature)
}

#[no_mangle]
pub unsafe extern "C" fn ising_free(s: *mut IsingView) {
    drop(Box::from_raw(s));
}
