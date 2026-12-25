//! 2D Ising model, checkerboard Metropolis (study 02), and Onsager's exact energy to compare with.

/// xoshiro128++ random numbers.
struct Rng([u32; 4]);

impl Rng {
    fn next(&mut self) -> u32 {
        let s = &mut self.0;
        let out = s[0].wrapping_add(s[3]).rotate_left(7).wrapping_add(s[0]);
        let t = s[1] << 9;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = s[3].rotate_left(11);
        out
    }
}

pub struct Ising {
    pub size: usize,
    pub spins: Vec<i8>,
    rng: Rng,
}

impl Ising {
    /// Random start on a size x size periodic lattice (size even).
    pub fn new(size: usize, seed: u32) -> Self {
        assert!(size % 2 == 0, "the checkerboard needs an even size");
        let mut rng = Rng([seed, 0x9E3779B9, 0x243F6A88, 0xB7E15162]);
        (0..20).for_each(|_| _ = rng.next());
        let spins = (0..size * size).map(|_| if rng.next() >> 31 == 0 { 1 } else { -1 }).collect();
        Ising { size, spins, rng }
    }

    /// One Metropolis sweep: sites of one colour share no bond, so they can be updated in any order.
    /// The inner loop has no unpredictable branch: it always draws a number and always writes the spin back.
    pub fn sweep(&mut self, temperature: f64) {
        let n = self.size;
        // acceptance probability of dE = 2 s h as a 32-bit threshold, indexed by (s h + 4) / 2 for s h = -4..4
        let accept =
            [-8.0, -4.0, 0.0, 4.0, 8.0].map(|de: f64| ((-de / temperature).exp().min(1.0) * 4294967296.0) as u64);
        for colour in 0..2 {
            for i in 0..n {
                let (up, down, row) = ((i + n - 1) % n * n, (i + 1) % n * n, i * n);
                for j in ((i + colour) % 2..n).step_by(2) {
                    let left = if j == 0 { n - 1 } else { j - 1 };
                    let right = if j + 1 == n { 0 } else { j + 1 };
                    let s = self.spins[row + j];
                    let h =
                        self.spins[up + j] + self.spins[down + j] + self.spins[row + left] + self.spins[row + right];
                    let flip = (self.rng.next() as u64) < accept[((s * h + 4) >> 1) as usize];
                    self.spins[row + j] = s * (1 - 2 * flip as i8);
                }
            }
        }
    }

    /// Energy per spin (J = 1).
    pub fn energy(&self) -> f64 {
        let n = self.size;
        let bonds: i64 = (0..n * n)
            .map(|k| {
                let (i, j) = (k / n, k % n);
                (self.spins[k] * (self.spins[(i + 1) % n * n + j] + self.spins[i * n + (j + 1) % n])) as i64
            })
            .sum();
        -bonds as f64 / (n * n) as f64
    }

    pub fn magnetization(&self) -> f64 {
        self.spins.iter().map(|&s| s as i64).sum::<i64>() as f64 / self.spins.len() as f64
    }
}

/// Onsager's energy per spin of the infinite lattice.
pub fn onsager_energy(temperature: f64) -> f64 {
    let b = 2.0 / temperature;
    let k = 2.0 * b.sinh() / b.cosh().powi(2);
    // complete elliptic integral K(k) by the arithmetic-geometric mean
    let (mut x, mut y) = (1.0, (1.0 - k * k).max(1e-300).sqrt());
    for _ in 0..40 {
        (x, y) = ((x + y) / 2.0, (x * y).sqrt());
    }
    let elliptic = std::f64::consts::FRAC_PI_2 / x;
    -(1.0 + std::f64::consts::FRAC_2_PI * (2.0 * b.tanh().powi(2) - 1.0) * elliptic) / b.tanh()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn onsager_formula_matches_study_02() {
        assert!((onsager_energy(1.5) + 1.95112).abs() < 1e-5);
        assert!((onsager_energy(3.5) + 0.66012).abs() < 1e-5);
        let tc = 2.0 / (1.0 + 2f64.sqrt()).ln();
        assert!((onsager_energy(tc) + 2f64.sqrt()).abs() < 1e-6); // exact at T_c: -sqrt 2
    }

    #[test]
    fn small_lattice_matches_exact_enumeration() {
        let t = 2.5;
        let (mut z, mut e_sum) = (0.0, 0.0);
        let mut system = Ising::new(4, 1);
        for state in 0u32..1 << 16 {
            system.spins.iter_mut().enumerate().for_each(|(i, s)| *s = if state >> i & 1 == 1 { 1 } else { -1 });
            let e = system.energy();
            let w = (-16.0 * e / t).exp();
            z += w;
            e_sum += w * e;
        }
        let n = 2_000_000;
        (0..1000).for_each(|_| system.sweep(t));
        let mean = (0..n)
            .map(|_| {
                system.sweep(t);
                system.energy()
            })
            .sum::<f64>()
            / n as f64;
        println!("sampled {mean:.5}, exact {:.5}", e_sum / z);
        assert!((mean - e_sum / z).abs() < 3e-3);
    }

    #[test]
    fn large_lattice_matches_onsager() {
        for t in [2.0, 3.0] {
            let mut system = Ising::new(256, 7);
            if t < 2.2 {
                system.spins.fill(1)
            }
            (0..2000).for_each(|_| system.sweep(t));
            let mean = (0..2000)
                .map(|_| {
                    system.sweep(t);
                    system.energy()
                })
                .sum::<f64>()
                / 2000.0;
            println!("T = {t}: sampled {mean:.5}, exact {:.5}", onsager_energy(t));
            assert!((mean - onsager_energy(t)).abs() < 1e-3);
        }
    }
}
