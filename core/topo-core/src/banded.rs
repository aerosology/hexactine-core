//! Cholesky's factorization of a band matrix: the direct solver for the coarsest level of a multigrid method.

use crate::job::{JobError, try_vec};
use std::simd::f64x8;
use std::simd::num::SimdFloat;

pub struct Banded {
    pub n: usize,
    band: usize,
    lost: f64,
    /// Row `i` holds the columns `i - band` to `i`.
    rows: Vec<f64>,
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    let (a8, a1) = a.as_chunks::<8>();
    let (b8, b1) = b.as_chunks::<8>();
    let sum = a8.iter().zip(b8).fold(f64x8::splat(0.0), |sum, (a, b)| {
        sum + f64x8::from_array(*a) * f64x8::from_array(*b)
    });
    a1.iter().zip(b1).fold(sum.reduce_sum(), |sum, (a, b)| sum + a * b)
}

impl Banded {
    /// A pivot below the share `lost` of its diagonal entry belongs to a motion that nothing holds. The solution leaves it out.
    pub fn new(n: usize, band: usize, lost: f64) -> Result<Self, JobError> {
        let band = band.min(n - 1);
        Ok(Self {
            n,
            band,
            lost,
            rows: try_vec(0.0, n * (band + 1))?,
        })
    }

    /// Empty and as large
    pub fn another(&self) -> Result<Self, JobError> {
        Self::new(self.n, self.band, self.lost)
    }

    pub fn clear(&mut self) {
        self.rows.fill(0.0);
    }

    pub fn set(&mut self, row: usize, column: usize, value: f64) {
        self.rows[row * (self.band + 1) + column + self.band - row] = value;
    }

    pub fn add(&mut self, row: usize, column: usize, value: f64) {
        self.rows[row * (self.band + 1) + column + self.band - row] += value;
    }

    pub fn factorize(&mut self) {
        let (band, width) = (self.band, self.band + 1);
        for i in 0..self.n {
            let first = i.saturating_sub(band);
            let (done, rest) = self.rows.split_at_mut(i * width);
            let row = &mut rest[..width];
            for j in first..i {
                let from = first.max(j.saturating_sub(band));
                let other = &done[j * width..][..width];
                let sum = dot(&row[from + band - i..j + band - i], &other[from + band - j..band]);
                row[j + band - i] = (row[j + band - i] - sum) / other[band];
            }
            let diagonal = row[band];
            let pivot = diagonal - dot(&row[..band], &row[..band]);
            row[band] = if pivot > self.lost * diagonal {
                pivot.sqrt()
            } else {
                f64::INFINITY
            };
        }
    }

    pub fn solve(&self, x: &mut [f64]) {
        let (band, width) = (self.band, self.band + 1);
        for i in 0..self.n {
            let first = i.saturating_sub(band);
            let row = &self.rows[i * width..][..width];
            x[i] = (x[i] - dot(&row[first + band - i..band], &x[first..i])) / row[band];
        }
        for i in (0..self.n).rev() {
            let first = i.saturating_sub(band);
            let row = &self.rows[i * width..][..width];
            x[i] /= row[band];
            let value = x[i];
            for (x, l) in x[first..i].iter_mut().zip(&row[first + band - i..band]) {
                *x -= l * value;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn chain(n: usize, ground: f64) -> (Banded, Vec<Vec<f64>>) {
        let mut full = vec![vec![0.0; n]; n];
        for i in 0..n {
            full[i][i] += ground;
            for step in [1, 11] {
                if i + step < n {
                    let k = 1.0 + i as f64 / 7.0;
                    full[i][i] += k;
                    full[i + step][i + step] += k;
                    full[i][i + step] -= k;
                    full[i + step][i] -= k;
                }
            }
        }
        let mut banded = Banded::new(n, 11, 1e-9).unwrap();
        for (i, row) in full.iter().enumerate() {
            for (j, value) in row.iter().enumerate().take(i + 1).skip(i.saturating_sub(11)) {
                banded.set(i, j, *value);
            }
        }
        banded.factorize();
        (banded, full)
    }

    fn product(full: &[Vec<f64>], x: &[f64]) -> Vec<f64> {
        full.iter()
            .map(|row| row.iter().zip(x).map(|(a, x)| a * x).sum())
            .collect()
    }

    #[test]
    fn solves_a_system() {
        for n in [1, 8, 40] {
            let (banded, full) = chain(n, 0.1);
            let exact: Vec<f64> = (0..n).map(|i| (i as f64).sin()).collect();
            let mut x = product(&full, &exact);
            banded.solve(&mut x);
            for (x, exact) in x.iter().zip(&exact) {
                assert!((x - exact).abs() < 1e-11, "{x} {exact}");
            }
        }
    }

    #[test]
    fn a_free_motion_is_left_out() {
        let (banded, full) = chain(40, 0.0);
        let mut force = vec![0.0; 40];
        (force[3], force[30]) = (1.0, -1.0);
        let mut x = force.clone();
        banded.solve(&mut x);
        for (back, force) in product(&full, &x).iter().zip(&force) {
            assert!((back - force).abs() < 1e-10, "{back} {force}");
        }
    }
}
