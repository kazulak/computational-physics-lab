//! Hamiltonian mechanics for any energy function, two degrees of freedom: y = (q1, q2, p1, p2).

use crate::dual::{Dual, Real};

/// A physical system is its energy, written once for every number type.
pub trait Energy {
    fn energy<T: Real>(&self, y: [T; 4]) -> T;
}

/// Hamilton's equations: dq/dt = dH/dp, dp/dt = -dH/dq.
pub fn flow<T: Real>(system: &impl Energy, y: [T; 4]) -> [T; 4] {
    let g = system.energy::<Dual<T, 4>>(std::array::from_fn(|k| Dual::var(y[k], k))).d;
    [g[2], g[3], -g[0], -g[1]]
}

/// One Runge-Kutta 4 step. With T = f64 it moves a state; with a dual T it also moves small displacements.
pub fn rk4<T: Real>(system: &impl Energy, y: [T; 4], dt: f64) -> [T; 4] {
    let ahead = |k: [T; 4], h: f64| std::array::from_fn(|i| y[i] + T::from(h) * k[i]);
    let k1 = flow(system, y);
    let k2 = flow(system, ahead(k1, dt / 2.0));
    let k3 = flow(system, ahead(k2, dt / 2.0));
    let k4 = flow(system, ahead(k3, dt));
    let two = T::from(2.0);
    std::array::from_fn(|i| y[i] + T::from(dt / 6.0) * (k1[i] + two * k2[i] + two * k3[i] + k4[i]))
}

/// Largest Lyapunov exponent: carry one infinitesimal displacement along the orbit and average its growth rate.
#[derive(Clone)]
pub struct Lyapunov {
    y: [Dual<f64, 1>; 4],
    log_growth: f64,
    time: f64,
}

impl Lyapunov {
    pub fn new(y: [f64; 4]) -> Self {
        Lyapunov { y: std::array::from_fn(|i| Dual { v: y[i], d: [0.5] }), log_growth: 0.0, time: 0.0 }
    }
    pub fn step(&mut self, system: &impl Energy, dt: f64) {
        self.y = rk4(system, self.y, dt);
        let norm = self.y.iter().map(|x| x.d[0] * x.d[0]).sum::<f64>().sqrt();
        self.y.iter_mut().for_each(|x| x.d[0] /= norm);
        self.log_growth += norm.ln();
        self.time += dt;
    }
    pub fn exponent(&self) -> f64 {
        self.log_growth / self.time
    }
}

/// Double pendulum, m = l = 1: absolute angles q and their momenta p (study 01).
pub struct DoublePendulum;

pub const G: f64 = 9.81;

impl Energy for DoublePendulum {
    fn energy<T: Real>(&self, [q1, q2, p1, p2]: [T; 4]) -> T {
        let (one, two) = (T::from(1.0), T::from(2.0));
        let c = (q1 - q2).cos();
        let kinetic = (p1 * p1 - two * c * p1 * p2 + two * p2 * p2) / (two * (two - c * c));
        kinetic + T::from(G) * (two * (one - q1.cos()) + one - q2.cos())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const START: [f64; 4] = [2.0, 2.5, 0.0, 0.0];

    #[test]
    fn matches_the_python_study() {
        // DOP853 at rtol 1e-13 on study 01's Hamiltonian, t = 2
        let expected = [-2.9220322359, 0.1173851722, -2.5823046571, 3.5209223538];
        let y = (0..4000).fold(START, |y, _| rk4(&DoublePendulum, y, 5e-4));
        for i in 0..4 {
            assert!((y[i] - expected[i]).abs() < 1e-8, "{y:?}");
        }
    }

    #[test]
    fn exact_flow_is_symplectic() {
        // the Jacobian D of the whole trajectory comes from dual numbers; check D^T J D = J
        let y = std::array::from_fn(|k| Dual::<f64, 4>::var(START[k], k));
        let y = (0..2000).fold(y, |y, _| rk4(&DoublePendulum, y, 5e-4));
        for a in 0..4 {
            for b in 0..4 {
                let form = (0..2).map(|i| y[i].d[a] * y[i + 2].d[b] - y[i + 2].d[a] * y[i].d[b]).sum::<f64>();
                let expected = (b == a + 2) as i32 as f64 - (a == b + 2) as i32 as f64;
                assert!((form - expected).abs() < 1e-8, "{a} {b} {form}");
            }
        }
    }

    #[test]
    fn lyapunov_exponent_matches_study_01() {
        // six starts at rest with the same energy, 600 s each; the study found 1.44 +- 0.03
        let v = DoublePendulum.energy(START) / G;
        let mean = [1.95, 1.98, 2.0, 2.02, 2.05, 2.1f64]
            .map(|q1| {
                let q2 = (1.0 - (v - 2.0 * (1.0 - q1.cos()))).acos();
                let mut l = Lyapunov::new([q1, q2, 0.0, 0.0]);
                (0..120_000).for_each(|_| l.step(&DoublePendulum, 0.005));
                l.exponent()
            })
            .iter()
            .sum::<f64>()
            / 6.0;
        println!("lambda = {mean:.3}");
        assert!((mean - 1.44).abs() < 0.08, "{mean}");
    }
}
