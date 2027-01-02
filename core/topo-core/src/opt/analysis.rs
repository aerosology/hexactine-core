//! What a design does: its densities, the compliance, and how the values that the goal needs change with each cell.

use super::adjoint::Densities;
use super::differentiate::Evaluated;
use super::lightest::Largest;
use super::projection::project;
use super::vibration::Swung;
use super::{Movement, Optimization, contact_of, weight};
use crate::job::{Context, JobError, room_for, try_vec};
use crate::vector::{change, dot, lanes, sum};

/// Tolerance of the solver for a compliance that is only reported, which is then off by less than this: 4e-4 was the most in trials.
const ROUGH: f64 = 1e-3;

/// Which compliances an analysis is for
#[derive(Clone, Copy, PartialEq)]
pub enum Asked {
    /// Their mean by the [weights](crate::problem::Problem::weights) without a derivative: another value is the goal
    Value,
    /// The same with one derivative for all, which takes less time and memory than one for each
    Mean,
    /// That of each load, times its weight.
    Weighted,
    /// Of several loads the relative change of the product, in which a percent less is worth the same under each load, with the highest
    /// compliance as the value.
    Product,
    /// That of each load. With its mean `stress`, which needs [`Optimization::prepare_stress`] before.
    Each { stress: bool },
}

pub struct Analysis {
    /// As [`Asked`], with the derivative with respect to the design, which is empty where nobody asked for it
    pub compliances: Vec<(f64, Vec<f64>)>,
    /// The mean under each load, with the derivative of its logarithm with respect to the design; empty unless asked for
    pub stresses: Vec<(f64, Vec<f64>)>,
    pub volume: f64,
    pub volume_change: Vec<f64>,
    /// Of the output of a mechanism, with its derivatives.
    pub movement: Option<(f64, Vec<f64>)>,
    /// What is [limited](super::lightest::Lightest::limits), with the derivative of the logarithm of its mean with respect to the design
    pub largest: Vec<(Largest, Vec<f64>)>,
    /// Where the natural frequencies count and are not among the limited values
    pub swung: Option<Swung>,
    /// 1 / ω² of the slowest vibration, where the natural frequencies count
    pub slowest: Option<f64>,
    pub solver_iterations: usize,
    /// For the next iteration, as in [`State`]
    pub contact: Vec<bool>,
}

impl Optimization {
    pub(super) fn find_physical(&mut self, cx: &Context<'_>, beta: f64) -> Result<(), JobError> {
        self.evaluated = Evaluated::None;
        self.on.filter(cx, &self.state.design, &mut self.filtered)?;
        if self.physical.is_empty() {
            self.physical = try_vec(0.0, self.filtered.len())?;
        }
        let (physical, slope) = (&mut self.physical, &mut self.slope);
        project(cx.pool, beta, &self.filtered, physical, slope);
        for (node, (solid, void)) in self.solid.iter().zip(&self.void).enumerate() {
            if *solid || *void {
                physical[node] = if *solid { 1.0 } else { 0.0 };
                slope[node] = 0.0;
            }
        }
        if let Some(weight) = &mut self.weight {
            weight.follow(cx.pool, physical);
        }
        Ok(())
    }

    pub(super) fn analyze(&mut self, cx: &Context<'_>, beta: f64, asked: Asked) -> Result<Analysis, JobError> {
        self.find_physical(cx, beta)?;
        let (cells, nodes) = (self.state.design.len(), self.physical.len());
        // With its derivative with respect to the physical density
        let mut compliances: Vec<(f64, Vec<f64>)> = vec![];
        let (mut stresses, mut largest) = (vec![], vec![]);
        let densities = Densities {
            physical: &self.physical,
            slope: &self.slope,
            weight: self.weight.as_ref(),
            load: 0,
        };
        let exact = self.parameters.solver_tolerance();
        let tolerance = if asked == Asked::Value { exact.max(ROUGH) } else { exact };
        let mut solver_iterations = 0;
        let mut next = room_for(self.state.contact.len())?;
        if let Some(directions) = &mut self.directions {
            let mut change = try_vec(0.0, nodes)?;
            if let Some(weight) = &self.weight {
                directions.set_weight(weight.acting(0));
            }
            solver_iterations = directions.solve(cx, &mut *self.on, tolerance, &self.physical)?;
            let weight = self.weight.as_ref().map(|weight| (weight, &self.physical[..]));
            compliances.push((directions.goal(cx, &*self.on, weight, &mut change)?, change));
        } else {
            let (size, loads) = (3 * nodes, self.loads());
            for n in 0..loads {
                // What holds the part against one load may let it go under another, which is another matrix.
                self.on.set_load(n)?;
                if n == 0 || !self.state.contact.is_empty() {
                    self.on.set_contact(contact_of(&self.state.contact, loads, n));
                    self.on.set_density(cx, &self.physical)?;
                }
                let before = compliances.pop_if(|_| matches!(asked, Asked::Value | Asked::Mean | Asked::Product));
                let (mean, mut change) = before.map_or_else(|| Ok((0.0, try_vec(0.0, nodes)?)), Ok::<_, JobError>)?;
                let u = &mut self.displacement[size * n..][..size];
                let weight = self.weight.as_ref().map(|weight| weight.acting(n));
                let load = weight::with(&self.load[size * n..][..size], weight)?;
                let iterations = match self.on.solve(cx, tolerance, &load, u) {
                    // In a slender part, where the work of the forces shows more than the residual
                    Err(JobError::NotConverged { .. }) if tolerance > exact => self.on.solve(cx, exact, &load, u)?,
                    solved => solved?,
                };
                solver_iterations = solver_iterations.max(iterations);
                let u = &*u;
                let share = match asked {
                    Asked::Product => {
                        let work = dot(cx.pool, &load, u);
                        if work > 0.0 { 1.0 / (loads as f64 * work) } else { 0.0 }
                    }
                    Asked::Each { .. } => 1.0,
                    Asked::Value | Asked::Mean | Asked::Weighted => self.weights[n],
                };
                let mut compliance = match asked {
                    Asked::Value => dot(cx.pool, &load, u),
                    _ => self.on.add_energy(cx, -share, u, u, &mut change)?,
                };
                if let Some(weight) = self.weight.as_ref().filter(|_| asked != Asked::Value) {
                    weight.add_change(cx.pool, n, 2.0 * share, &self.physical, u, &mut change);
                }
                if !self.springs.is_empty() && asked != Asked::Value {
                    compliance += sum(cx.pool, u.len(), |piece| {
                        let (u, springs) = (&u[piece.clone()], &self.springs[piece]);
                        lanes(u.len(), |i| springs[i] * u[i] * u[i])
                    });
                }
                let value = match asked {
                    Asked::Product if mean > compliance => mean,
                    Asked::Product => compliance,
                    _ => mean + share * compliance,
                };
                compliances.push((value, change));
                let densities = Densities { load: n, ..densities };
                let with_stress = asked == Asked::Each { stress: true };
                if let Some(stressed) = self.stressed.as_mut().filter(|_| with_stress) {
                    let (stress, iterations) = stressed.mean(cx, &mut *self.on, &densities, u)?;
                    stresses.push(stress);
                    solver_iterations = solver_iterations.max(iterations);
                }
                if let Some(lightest) = &mut self.lightest {
                    let iterations = lightest.add_values(cx, &mut *self.on, &densities, u, &mut largest)?;
                    solver_iterations = solver_iterations.max(iterations);
                }
                // One round for each iteration: the contact changes in few places there, and costs no solve of its own. Without a load it
                // stays as it is.
                if load.iter().all(|f| *f == 0.0) {
                    next.extend_from_slice(contact_of(&self.state.contact, loads, n));
                    continue;
                }
                let forces = self.on.contact_forces(u)?;
                next.extend(forces.iter().map(|force| *force > 0.0));
            }
        }
        let (mut swung, mut slowest) = (None, None);
        if let Some(vibration) = &mut self.vibration {
            self.on.set_load(0)?;
            if self.load.len() > 3 * nodes && !self.state.contact.is_empty() {
                self.on
                    .set_contact(contact_of(&self.state.contact, self.load.len() / (3 * nodes), 0));
                self.on.set_density(cx, &self.physical)?;
            }
            let densities = [&self.physical[..], &self.slope];
            let of_design = vibration.of_design(cx, &mut *self.on, densities, self.state.iterations + 1)?;
            slowest = Some(of_design.slowest);
            if self.lightest.is_some() {
                largest.push(of_design.limited(cx.pool));
            } else {
                swung = Some(of_design);
            }
        }
        if !compliances.iter().all(|(compliance, _)| compliance.is_finite()) {
            return Err(JobError::NotConverged {
                iterations: solver_iterations,
            });
        }
        let volume = dot(cx.pool, self.on.volume_shares(), &self.physical);
        let mut movement = None;
        if let Some(Movement { output, adjoint, .. }) = &mut self.mechanism {
            let (u, change) = (&self.displacement, try_vec(0.0, nodes)?);
            let (change, iterations) = adjoint.back_to_cells(cx, &mut *self.on, &densities, u, output, change)?;
            solver_iterations = solver_iterations.max(iterations);
            movement = Some((dot(cx.pool, output, &self.displacement), change));
        }

        // Back through the projection and the filter to the cells
        let mut back = try_vec(0.0, nodes)?;
        if self.compliance_filtered.len() != compliances.len() * nodes {
            self.compliance_filtered = try_vec(0.0, compliances.len() * nodes)?;
        }
        let filtered = self.compliance_filtered.chunks_exact_mut(nodes);
        for ((_, change), filtered) in compliances.iter_mut().zip(filtered) {
            if asked == Asked::Value {
                change.clear();
                continue;
            }
            multiply(cx, change, &self.slope, &mut back);
            *change = try_vec(0.0, cells)?;
            self.on.filter_transposed(cx, &back, filtered, change)?;
        }
        multiply(cx, self.on.volume_shares(), &self.slope, &mut back);
        let mut volume_change = try_vec(0.0, cells)?;
        self.on
            .filter_transposed(cx, &back, &mut self.volume_filtered, &mut volume_change)?;
        Ok(Analysis {
            compliances,
            stresses,
            volume,
            volume_change,
            movement,
            largest,
            swung,
            slowest,
            solver_iterations,
            contact: next,
        })
    }
}

pub fn multiply(cx: &Context<'_>, a: &[f64], b: &[f64], to: &mut [f64]) {
    change(cx.pool, [to], |piece, [to]| {
        for ((to, a), b) in to.iter_mut().zip(&a[piece.clone()]).zip(&b[piece]) {
            *to = a * b;
        }
    });
}
