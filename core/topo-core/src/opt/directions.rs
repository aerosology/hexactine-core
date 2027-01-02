//! Forces whose direction is uncertain. Every one is a sum of forces along the axes, so the displacement of each direction
//! is the same sum of a few solutions, and the statistics of the compliance need no others.
//!
//! The goal is √(E² + (κ s)²) for the mean E and the standard deviation s of the compliance, after A. P. Torii (Computer
//! Methods in Applied Mechanics and Engineering 352, 2019), as in the Python version.

use super::weight::{self, Acting, Weight};
use crate::discretization::Discretization;
use crate::job::{Context, JobError, try_collect, try_vec};
use crate::math::exp;
use crate::pool::Pool;
use crate::problem::{Aim, Turning};
use crate::vector::{change, dot};

/// A direction and its weight in every mean. Up to the fourth degree, which the square of the compliance has, these few
/// directions have the means of the whole distribution, although a weight may be negative.
type Direction = ([f64; 3], f64);

fn everywhere() -> [Direction; 12] {
    let golden = (1.0 + 5f64.sqrt()) / 2.0;
    let length = (1.0 + golden * golden).sqrt();
    std::array::from_fn(|i| {
        let sign = |bit: usize| if i >> bit & 1 == 0 { 1.0 } else { -1.0 };
        let axis = i / 4;
        let mut corner = [0.0; 3];
        corner[(axis + 1) % 3] = sign(0) / length;
        corner[(axis + 2) % 3] = sign(1) * golden / length;
        (corner, 1.0 / 12.0)
    })
}

/// Turned from `force` around the axis `normal` by a normally distributed angle; ± `angle` degrees are two standard
/// deviations.
fn around(force: [f64; 3], normal: usize, angle: f64) -> [Direction; 12] {
    let length = force.iter().map(|f| f * f).sum::<f64>().sqrt();
    let ahead = force.map(|f| f / length);
    let mut aside = [0.0; 3];
    let [a, b] = [(normal + 1) % 3, (normal + 2) % 3];
    (aside[a], aside[b]) = (-ahead[b], ahead[a]);

    // Steps of 30 degrees around the circle; the weights give cos kt, k ≤ 4, the mean exp(-k² σ² / 2).
    let half = 3f64.sqrt() / 2.0;
    let cosines = [1.0, half, 0.5, 0.0, -0.5, -half, -1.0, -half, -0.5, 0.0, 0.5, half];
    let deviation = angle.to_radians() / 2.0;
    std::array::from_fn(|i| {
        let (cos, sin) = (cosines[i], cosines[(i + 9) % 12]);
        let waves: f64 = (1..=4)
            .map(|k| exp(-0.5 * (k * k) as f64 * deviation * deviation) * cosines[k * i % 12])
            .sum();
        let direction = [0, 1, 2].map(|d| cos * ahead[d] + sin * aside[d]);
        (direction, (1.0 + 2.0 * waves) / 12.0)
    })
}

pub struct Directions {
    /// One after another, three values per node: the fixed forces if there are any, then each other force as if it
    /// acted along x, y and z.
    loads: Vec<f64>,
    displacements: Vec<f64>,
    entered: Vec<f64>,
    /// The shares of the loads, one combination of directions after another, and the weights of the combinations.
    shares: Vec<f64>,
    weights: Vec<f64>,
    conservatism: f64,
    /// On a share, for each [`Discretization::set_load`] the first one that is the same: 0 is for the fixed forces, 1 to 3 for those along
    /// x, y and z.
    alike: [usize; 4],
    /// The forces beside the weight, which is one of the fixed ones; empty without
    beside_weight: Vec<f64>,
}

impl Directions {
    pub fn new(fixed: &[f64], turning: &[Turning], conservatism: f64, weighs: bool) -> Result<Self, JobError> {
        let mut beside_weight = vec![];
        if weighs {
            beside_weight = try_collect(fixed.iter().copied())?;
        }
        let steady = usize::from(weighs || fixed.iter().any(|f| *f != 0.0));
        let count = steady + 3 * turning.len();
        let mut loads = try_vec(0.0, count * fixed.len())?;
        let mut entered = vec![1.0; steady];
        let (mut shares, mut weights) = (vec![1.0; steady], vec![1.0]);
        if steady > 0 {
            loads[..fixed.len()].copy_from_slice(fixed);
        }
        for (one, turning) in turning.iter().enumerate() {
            let Turning { spread, force, aim } = turning;
            let size = force.iter().map(|f| f * f).sum::<f64>().sqrt();
            entered.extend(force.map(|f| f / size));
            for axis in 0..3 {
                let first = (steady + 3 * one + axis) * fixed.len();
                for (node, spread) in spread.iter().enumerate() {
                    loads[first + 3 * node + axis] = size * spread;
                }
            }
            let directions = match aim {
                Aim::Any => everywhere(),
                Aim::Around { normal, angle } => around(*force, *normal, *angle),
            };
            let before = steady + 3 * one;
            let (mut more, mut heavier) = (vec![], vec![]);
            for (combination, weight) in weights.iter().enumerate() {
                for (direction, its) in &directions {
                    more.extend_from_slice(&shares[combination * before..][..before]);
                    more.extend_from_slice(direction);
                    heavier.push(weight * its);
                }
            }
            (shares, weights) = (more, heavier);
        }
        Ok(Self {
            displacements: try_vec(0.0, loads.len())?,
            loads,
            entered,
            shares,
            weights,
            conservatism,
            alike: [0; 4],
            beside_weight,
        })
    }

    /// On a share, where the loads differ in what they become beyond its planes: what the discretization was given for each of its loads.
    pub fn on_share<T: PartialEq>(&mut self, by_load: &[T; 4]) {
        self.alike = std::array::from_fn(|n| by_load.iter().position(|one| *one == by_load[n]).unwrap_or(n));
    }

    /// For each of the loads the number for [`Discretization::set_load`]
    fn groups(&self) -> Vec<usize> {
        let steady = self.entered.len() % 3;
        let of = |one| if one < steady { 0 } else { 1 + (one - steady) % 3 };
        (0..self.entered.len()).map(|one| self.alike[of(one)]).collect()
    }

    pub fn set_weight(&mut self, acting: Acting<'_>) {
        let fixed = self.beside_weight.iter().zip(weight::forces(acting));
        self.loads
            .iter_mut()
            .zip(fixed)
            .for_each(|(to, (f, weight))| *to = f + weight);
    }

    /// Finds the displacements of all loads in the part with this density, and gives the most iterations of the solver.
    pub fn solve(
        &mut self,
        cx: &Context<'_>,
        on: &mut dyn Discretization,
        tolerance: f64,
        physical: &[f64],
    ) -> Result<usize, JobError> {
        let (groups, size) = (self.groups(), 3 * physical.len());
        let mut most = 0;
        on.set_density(cx, physical)?;
        for group in 0..4 {
            let of_group = (0..groups.len()).filter(|one| groups[*one] == group);
            for (n, one) in of_group.enumerate() {
                if n == 0 {
                    on.set_load(group)?;
                }
                let own = size * one..size * (one + 1);
                let displacement = &mut self.displacements[own.clone()];
                most = most.max(on.solve(cx, tolerance, &self.loads[own], displacement)?);
            }
        }
        Ok(most)
    }

    /// Adds the turning forces, as entered, to the fixed ones in `load`.
    pub fn add_entered(&self, load: &mut [f64]) {
        for one in (self.entered.len() % 3)..self.entered.len() {
            let own = &self.loads[one * load.len()..][..load.len()];
            load.iter_mut()
                .zip(own)
                .for_each(|(to, f)| *to += self.entered[one] * f);
        }
    }

    /// The goal for the solved displacements. Adds its derivative with respect to the density to `change`;
    /// a `weight` needs the physical density for this.
    pub fn goal(
        &self,
        cx: &Context<'_>,
        on: &dyn Discretization,
        weight: Option<(&Weight, &[f64])>,
        change: &mut [f64],
    ) -> Result<f64, JobError> {
        let count = self.entered.len();
        let size = self.loads.len() / count;
        let displacement = |i: usize| &self.displacements[i * size..][..size];
        let mut work = vec![0.0; count * count];
        // Between loads that differ beyond a plane, the work on both sides of it adds up to nothing, and so do their shares in the slopes:
        // the directions are mirrored as well.
        let groups = self.groups();
        for (i, j) in pairs(count).filter(|(i, j)| groups[*i] == groups[*j]) {
            work[i * count + j] = dot(cx.pool, &self.loads[i * size..][..size], displacement(j));
        }
        let (goal, slopes) = self.weigh(&work);
        if !goal.is_finite() {
            return Ok(goal);
        }
        let mut mixed = try_vec(0.0, size)?;
        for (i, slopes) in slopes.chunks_exact(count).enumerate() {
            sum_of(cx.pool, &self.displacements, slopes, &mut mixed);
            on.add_energy(cx, -1.0, displacement(i), &mixed, change)?;
            if let (0, Some((weight, physical))) = (i, weight) {
                weight.add_change(cx.pool, 0, 2.0, physical, &mixed, change);
            }
        }
        Ok(goal)
    }

    /// The goal from load · displacement of each pair of loads, row by row, and its derivatives with respect to these.
    fn weigh(&self, work: &[f64]) -> (f64, Vec<f64>) {
        let count = self.entered.len();
        let combinations = self.shares.chunks_exact(count);
        let compliance = |c: &[f64]| pairs(count).map(|(i, j)| c[i] * c[j] * work[i * count + j]).sum();
        let compliances: Vec<f64> = combinations.clone().map(compliance).collect();
        let weighted = || self.weights.iter().zip(&compliances);
        let mean: f64 = weighted().map(|(w, c)| w * c).sum();
        let variance: f64 = weighted().map(|(w, c)| w * (c - mean) * (c - mean)).sum();
        let caution = self.conservatism * self.conservatism;
        let goal = (mean * mean + caution * variance.max(0.0)).sqrt();
        let mut slopes = vec![0.0; count * count];
        for (c, (weight, compliance)) in combinations.zip(weighted()) {
            let gain = weight * (mean + caution * (compliance - mean)) / goal;
            for (i, j) in pairs(count) {
                slopes[i * count + j] += gain * c[i] * c[j];
            }
        }
        (goal, slopes)
    }
}

fn pairs(count: usize) -> impl Iterator<Item = (usize, usize)> {
    (0..count).flat_map(move |i| (0..count).map(move |j| (i, j)))
}

/// `to` = the sum of the fields, one after another in `fields`, each times its factor.
fn sum_of(pool: &Pool, fields: &[f64], factors: &[f64], to: &mut [f64]) {
    let size = to.len();
    change(pool, [to], |piece, [to]| {
        to.fill(0.0);
        for (field, factor) in fields.chunks_exact(size).zip(factors).filter(|(_, f)| **f != 0.0) {
            to.iter_mut()
                .zip(&field[piece.clone()])
                .for_each(|(to, x)| *to += factor * x);
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mean(directions: &[Direction], powers: [i32; 3]) -> f64 {
        let term = |(d, w): &Direction| w * (0..3).map(|c| d[c].powi(powers[c])).product::<f64>();
        directions.iter().map(term).sum()
    }

    fn near(a: f64, b: f64) {
        assert!((a - b).abs() < 1e-14, "{a} {b}");
    }

    #[test]
    fn any_direction_has_the_means_of_the_sphere() {
        let all = everywhere();
        near(mean(&all, [0, 0, 0]), 1.0);
        for d in 0..3 {
            let power = |n: i32, m: i32| {
                let mut powers = [0; 3];
                (powers[d], powers[(d + 1) % 3]) = (n, m);
                powers
            };
            for (n, m, expected) in [
                (1, 0, 0.0),
                (3, 0, 0.0),
                (1, 1, 0.0),
                (2, 1, 0.0),
                (3, 1, 0.0),
                (2, 0, 1.0 / 3.0),
                (4, 0, 0.2),
                (2, 2, 1.0 / 15.0),
            ] {
                near(mean(&all, power(n, m)), expected);
            }
        }
    }

    #[test]
    #[allow(clippy::disallowed_methods)]
    fn a_turn_has_the_means_of_the_normal_distribution() {
        let force = [3.0, 0.0, -4.0];
        for angle in [0.0, 6.0, 40.0, 90.0] {
            let few = around(force, 1, angle);
            let deviation = f64::to_radians(angle) / 2.0;
            let fine: Vec<Direction> = (-900..=900)
                .map(|i| {
                    let t = f64::from(i) * 0.01;
                    let (sin, cos) = (t * deviation).sin_cos();
                    let turned = [0.6 * cos - 0.8 * sin, 0.0, -0.8 * cos - 0.6 * sin];
                    (turned, 0.01 * (-0.5 * t * t).exp() / std::f64::consts::TAU.sqrt())
                })
                .collect();
            for (n, m) in (0..=4).flat_map(|n| (0..=4 - n).map(move |m| (n, m))) {
                near(mean(&few, [n, 0, m]), mean(&fine, [n, 0, m]));
            }
        }
    }
}
