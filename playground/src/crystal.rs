//! A two-dimensional crystal from its two lattice vectors: Wigner-Seitz cell, Brillouin zone, one tight-binding band.

use crate::dual::{Dual, Real};
use crate::mechanics::Energy;
use std::f64::consts::TAU;

pub type Vec2 = [f64; 2];

fn dot(a: Vec2, b: Vec2) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

/// Shortest basis of the same lattice (Lagrange-Gauss reduction).
pub fn reduce([mut a, mut b]: [Vec2; 2]) -> [Vec2; 2] {
    loop {
        if dot(a, a) > dot(b, b) {
            std::mem::swap(&mut a, &mut b);
        }
        let m = (dot(a, b) / dot(a, a)).round();
        if m == 0.0 {
            return [a, b];
        }
        b = [b[0] - m * a[0], b[1] - m * a[1]];
    }
}

/// Reciprocal vectors: a_i . b_j = 2 pi delta_ij.
pub fn reciprocal([a, b]: [Vec2; 2]) -> [Vec2; 2] {
    let s = TAU / (a[0] * b[1] - a[1] * b[0]);
    [[b[1] * s, -b[0] * s], [-a[1] * s, a[0] * s]]
}

/// Points closer to the origin than to any other lattice point: start from a large square and cut it with the
/// perpendicular bisector of every short lattice vector. On the reciprocal lattice this is the first Brillouin zone.
pub fn wigner_seitz(basis: [Vec2; 2]) -> Vec<Vec2> {
    let [a, b] = reduce(basis);
    let r = 2.0 * dot(b, b).sqrt();
    let mut cell = vec![[-r, -r], [r, -r], [r, r], [-r, r]];
    for (i, j) in (-2..=2).flat_map(|i| (-2..=2).map(move |j| (i as f64, j as f64))) {
        let g = [i * a[0] + j * b[0], i * a[1] + j * b[1]];
        if (i, j) != (0.0, 0.0) {
            cell = cut(&cell, g);
        }
    }
    cell
}

/// Keep the part of a convex polygon with x . g <= g . g / 2.
fn cut(polygon: &[Vec2], g: Vec2) -> Vec<Vec2> {
    let side = |p: Vec2| dot(p, g) - dot(g, g) / 2.0;
    let mut out = Vec::new();
    for (i, &p) in polygon.iter().enumerate() {
        let q = polygon[(i + 1) % polygon.len()];
        let (sp, sq) = (side(p), side(q));
        if sp <= 0.0 {
            out.push(p);
        }
        if (sp < 0.0 && sq > 0.0) || (sp > 0.0 && sq < 0.0) {
            let t = sp / (sp - sq);
            out.push([p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])]);
        }
    }
    out
}

/// Bring k back into the first Brillouin zone by subtracting the nearest reciprocal lattice vector.
pub fn fold(k: Vec2, reciprocal_basis: [Vec2; 2]) -> Vec2 {
    let [a, b] = reduce(reciprocal_basis);
    let [u, v] = reciprocal([a, b]).map(|w| (dot(k, w) / TAU).round());
    (-1..=1)
        .flat_map(|i| (-1..=1).map(move |j| (u + i as f64, v + j as f64)))
        .map(|(m, n)| [k[0] - m * a[0] - n * b[0], k[1] - m * a[1] - n * b[1]])
        .min_by(|p, q| dot(*p, *p).total_cmp(&dot(*q, *q)))
        .unwrap()
}

/// One band with hopping t(R) = exp(2 (1 - |R|)) / 4 to the three shortest pairs of neighbours, in a uniform force.
/// State: position r and crystal momentum k (hbar = 1).
pub struct Electron {
    hops: [(Vec2, f64); 3],
    pub force: Vec2,
}

impl Electron {
    pub fn new(basis: [Vec2; 2], force: Vec2) -> Self {
        let [a, b] = reduce(basis);
        let s = if dot(a, b) > 0.0 { -1.0 } else { 1.0 };
        let hops =
            [a, b, [a[0] + s * b[0], a[1] + s * b[1]]].map(|r| (r, (2.0 * (1.0 - dot(r, r).sqrt())).exp() / 4.0));
        Electron { hops, force }
    }

    /// E(k) = - sum_R 2 t(R) cos(k . R)
    pub fn band<T: Real>(&self, k: [T; 2]) -> T {
        self.hops
            .iter()
            .fold(T::from(0.0), |e, (r, t)| e - T::from(2.0 * t) * (T::from(r[0]) * k[0] + T::from(r[1]) * k[1]).cos())
    }

    /// Velocity dE/dk and inverse effective mass d²E/dk², from one evaluation with nested dual numbers.
    pub fn velocity_and_inverse_mass(&self, k: Vec2) -> (Vec2, [Vec2; 2]) {
        let e = self.band::<Dual<Dual<f64, 2>, 2>>(std::array::from_fn(|i| Dual::var(Dual::var(k[i], i), i)));
        (e.v.d, e.d.map(|row| row.d))
    }
}

impl Energy for Electron {
    /// Band energy plus the potential of the force: Hamilton's equations give dr/dt = dE/dk, dk/dt = F.
    fn energy<T: Real>(&self, [x, y, kx, ky]: [T; 4]) -> T {
        self.band([kx, ky]) - T::from(self.force[0]) * x - T::from(self.force[1]) * y
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mechanics::rk4;

    const LATTICES: [[Vec2; 2]; 4] = [
        [[1.0, 0.0], [0.0, 1.0]],
        [[1.0, 0.0], [0.5, 0.8660254037844386]],
        [[1.0, 0.0], [0.3, 1.2]],
        [[1.0, 0.0], [3.7, 0.9]],
    ];

    fn area(p: &[Vec2]) -> f64 {
        (0..p.len()).map(|i| p[i][0] * p[(i + 1) % p.len()][1] - p[i][1] * p[(i + 1) % p.len()][0]).sum::<f64>() / 2.0
    }

    #[test]
    fn cells_have_the_exact_area() {
        for basis in LATTICES {
            let det = basis[0][0] * basis[1][1] - basis[0][1] * basis[1][0];
            assert!((area(&wigner_seitz(basis)) - det).abs() < 1e-12);
            assert!((area(&wigner_seitz(reciprocal(basis))) - TAU * TAU / det).abs() < 1e-10);
        }
    }

    #[test]
    fn triangular_lattice_has_a_regular_hexagon() {
        let cell = wigner_seitz(LATTICES[1]);
        let long: Vec<_> = (0..cell.len())
            .map(|i| (cell[i][0] - cell[(i + 1) % cell.len()][0]).hypot(cell[i][1] - cell[(i + 1) % cell.len()][1]))
            .filter(|side| *side > 1e-9)
            .collect();
        assert_eq!(long.len(), 6);
        assert!(long.iter().all(|side| (side - 1.0 / 3f64.sqrt()).abs() < 1e-9), "{long:?}");
    }

    #[test]
    fn band_is_periodic_and_folding_stays_in_the_zone() {
        for basis in LATTICES {
            let (e, g) = (Electron::new(basis, [0.0; 2]), reciprocal(basis));
            let k = [0.3 + 2.0 * g[0][0] - 3.0 * g[1][0], -0.7 + 2.0 * g[0][1] - 3.0 * g[1][1]];
            assert!((e.band(k) - e.band([0.3, -0.7])).abs() < 1e-12);
            let f = fold(k, g);
            assert!((e.band(f) - e.band(k)).abs() < 1e-12);
            for (i, j) in (-3..=3).flat_map(|i| (-3..=3).map(move |j| (i as f64, j as f64))) {
                let r = [i * g[0][0] + j * g[1][0], i * g[0][1] + j * g[1][1]];
                assert!(dot(f, r) <= dot(r, r) / 2.0 + 1e-9);
            }
        }
    }

    #[test]
    fn nested_duals_give_velocity_and_mass() {
        // square lattice, nearest and diagonal hops by hand: 4 E = -2 (cos kx + cos ky) - 2 t cos(kx + ky)
        let (kx, ky, t) = (0.4f64, -1.1f64, (2.0 * (1.0 - 2f64.sqrt())).exp());
        let (v, m) = Electron::new(LATTICES[0], [0.0; 2]).velocity_and_inverse_mass([kx, ky]);
        let (v, m) = (v.map(|x| 4.0 * x), m.map(|row| row.map(|x| 4.0 * x)));
        let (s, c) = (kx + ky).sin_cos();
        assert!(
            (v[0] - 2.0 * kx.sin() - 2.0 * t * s).abs() < 1e-14 && (v[1] - 2.0 * ky.sin() - 2.0 * t * s).abs() < 1e-14
        );
        assert!((m[0][0] - 2.0 * kx.cos() - 2.0 * t * c).abs() < 1e-14 && (m[0][1] - 2.0 * t * c).abs() < 1e-14);
    }

    #[test]
    fn bloch_oscillation_returns_after_one_period() {
        // force along a reciprocal vector g: after T = |g| / F the momentum has crossed the zone once, and the
        // displacement along F is zero because r . F = E(k(t)) - E(k(0))
        for basis in LATTICES {
            let g = reciprocal(basis)[0];
            let (f, n) = (0.5, 20_000);
            let period = dot(g, g).sqrt() / f;
            let force = g.map(|x| x * f / dot(g, g).sqrt());
            let system = Electron::new(basis, force);
            let start = [0.0, 0.0, 0.2, 0.1];
            let (mut y, mut farthest) = (start, 0f64);
            for _ in 0..n {
                y = rk4(&system, y, period / n as f64);
                farthest = farthest.max(dot([y[0], y[1]], force).abs());
            }
            assert!((y[2] - start[2] - g[0]).abs() < 1e-9 && (y[3] - start[3] - g[1]).abs() < 1e-9);
            assert!(dot([y[0], y[1]], force).abs() < 1e-9 && farthest > 0.1, "{y:?} {farthest}");
        }
    }
}
