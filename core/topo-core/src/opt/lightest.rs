//! The goal of a part that is as light as possible while it keeps its limits: no place in it moves farther, or has more stress, than allowed, and
//! it does not swing slower.

use super::adjoint::{Adjoint, Densities};
use super::stress::Counted;
use super::vibration::value_of;
use super::{APART, FORMED, Optimization, contact_of, loaded_by_any, weight};
use crate::discretization::{Discretization, StressMean};
use crate::gradients::TOLERANCE;
use crate::job::{Context, JobError, try_vec};
use crate::pool::Pool;
use crate::problem::{Parameters, Problem, Zone};
use crate::vector::{change, largest, sum};

/// What may not be larger than a value anywhere in the part
#[derive(Clone, Copy)]
pub enum Limit {
    Displacement(f64),
    /// Of von Mises
    Stress(f64),
    /// Of 1 / ω² of the slowest vibration
    Swing(f64),
}

/// Start vectors of its own equations, and what it knows of the loads.
pub struct Lightest {
    /// Under each load
    pub of_loads: Vec<Limit>,
    pub of_swing: Option<Limit>,
    /// Whether the run has its [start](start).
    pub started: bool,
    /// Nodes with a load count as solid, as in the finished part.
    loaded: Vec<bool>,
    /// With a limit of the stress
    counted: Option<Counted>,
    /// For each load one for each limit
    adjoints: Vec<Adjoint>,
}

/// Except for a [displacement alone](Lightest::is_displacement_alone) the finished part is looked at only once in so many iterations, as it
/// takes a solution of its own for each load and a search for its vibration. In between its values change as those of the design do.
const LOOKS: usize = 3;

/// With a displacement alone [`State::finished`](super::State::finished) goes so much of the way down, by its logarithm, in one iteration.
const FALLS: f64 = 0.2;

/// Its factor while the finished part does not carry the load: more material until it does.
const RISES: f64 = 1.1;

/// Otherwise it is at least this, as the finished part has none that counts where all its struts are spared.
const LEAST: f64 = 0.01;

/// Under one load. The largest value has no derivative where it goes from one node to another. So the update takes the direction
/// from a power mean over the volume, which close to its end is nearly the largest value, and the size from the value itself.
#[derive(Clone, Copy)]
pub struct Largest {
    /// Length of the displacement at the node that moves farthest, the highest stress, or 1 / ω² of the slowest vibration of the design
    pub value: f64,
    /// What [`State::finished`](super::State::finished) refers to: the same value, or the mean of the stress or of the slowest vibrations, as
    /// the place of the highest one jumps from one iteration to the next
    pub steady: f64,
}

/// Of [`Optimization::follow_finished`]
#[derive(Default)]
pub(super) struct Followed {
    /// By [`Lightest::limits`], `None` where the finished part does not carry a load or a mass
    pub values: Option<Vec<f64>>,
    /// Or only taken from an iteration before
    pub is_measured: bool,
    /// Whether the part has come apart
    pub apart: bool,
}

/// The density of an even start is at least this.
const THINNEST: f64 = 0.1;

impl Limit {
    pub fn most(self) -> f64 {
        match self {
            Self::Displacement(most) | Self::Stress(most) | Self::Swing(most) => most,
        }
    }
}

impl Lightest {
    /// `None` without a limit.
    pub fn new(
        problem: &Problem,
        parameters: &Parameters,
        on: &dyn Discretization,
        started: bool,
    ) -> Result<Option<Self>, JobError> {
        let bad = |why: &str| Err(JobError::BadInput(why.into()));
        let of_loads = [
            parameters.max_displacement.map(Limit::Displacement),
            parameters.max_stress.map(Limit::Stress),
        ];
        let of_loads: Vec<Limit> = of_loads.into_iter().flatten().collect();
        let of_swing = parameters.least_frequency.map(|least| Limit::Swing(value_of(least)));
        if of_loads.is_empty() && of_swing.is_none() {
            return Ok(None);
        }
        if of_swing.is_some() != problem.swinging.is_some() {
            return bad(
                "a part whose masses are known needs a least frequency to become light, and a least frequency needs the masses",
            );
        }
        if !problem.output.is_empty() {
            return bad("a mechanism has to move: neither its displacement nor its stress can be limited");
        }
        if !problem.turning.is_empty() {
            return bad("neither displacement nor stress can be limited with forces of uncertain direction");
        }
        if parameters.volume_fraction != 1.0 {
            return bad("a part as light as possible finds its volume itself: its volume fraction has to be 1");
        }
        let nodes = problem.fixed.len() / 3;
        let loads = problem.load.len() / (3 * nodes);
        let counted = parameters
            .max_stress
            .map(|_| Counted::new(&problem.spared, &problem.zones, on))
            .transpose()?;
        Ok(Some(Self {
            started,
            counted,
            loaded: loaded_by_any(&problem.load, nodes)?,
            adjoints: (0..loads * of_loads.len())
                .map(|_| Adjoint::new(nodes, parameters.solver_tolerance()))
                .collect::<Result<_, _>>()?,
            of_loads,
            of_swing,
        }))
    }

    /// Those under the first load, under the next one and so on, then that of the vibration
    pub fn limits(&self, loads: usize) -> impl Iterator<Item = Limit> {
        let of_loads = (0..loads).flat_map(|_| self.of_loads.iter());
        of_loads.chain(&self.of_swing).copied()
    }

    /// Then the update makes the volume small under this limit. With any other the part becomes as stiff as possible for a volume that
    /// follows the limits.
    pub fn is_displacement_alone(&self, loads: usize) -> bool {
        loads == 1 && self.of_swing.is_none() && matches!(self.of_loads[..], [Limit::Displacement(_)])
    }

    /// The largest displacement in the part, which is there from `level` on
    fn farthest(&self, shares: &[f64], density: &[f64], level: f64, u: &[f64]) -> f64 {
        let there = |node: usize| shares[node] > 0.0 && (self.loaded[node] || density[node] >= level);
        let u = u.as_chunks::<3>().0.iter().enumerate();
        largest(u.filter(|(node, _)| there(*node)).map(|(_, u)| square(*u))).sqrt()
    }

    /// Adds the value for each limit under the load of `densities` with the derivative of the logarithm of its mean with respect to the
    /// density of each cell. Returns the iterations of the solver. The rest is as for [`Adjoint::back_to_cells`].
    pub fn add_values(
        &mut self,
        cx: &Context<'_>,
        on: &mut dyn Discretization,
        densities: &Densities<'_>,
        u: &[f64],
        to: &mut Vec<(Largest, Vec<f64>)>,
    ) -> Result<usize, JobError> {
        let (limits, mut most) = (self.of_loads.len(), 0);
        for n in 0..limits {
            let (mut pull, mut change) = (try_vec(0.0, u.len())?, try_vec(0.0, on.nodes())?);
            let found = self.largest(
                cx,
                on,
                self.of_loads[n],
                densities.physical,
                u,
                [&mut pull, &mut change],
            )?;
            let adjoint = &mut self.adjoints[limits * densities.load + n];
            let (change, iterations) = adjoint.back_to_cells(cx, on, densities, u, &pull, change)?;
            to.push((found, change));
            most = most.max(iterations);
        }
        Ok(most)
    }

    /// Adds the derivatives of the logarithm of the mean, for the displacement of (∫ ρ³ |u|¹⁶)^(1/16): first that with respect to the
    /// displacement `u`, then that with respect to the physical `density` at a fixed `u`.
    fn largest(
        &self,
        cx: &Context<'_>,
        on: &dyn Discretization,
        limit: Limit,
        density: &[f64],
        u: &[f64],
        [pull, derivative]: [&mut [f64]; 2],
    ) -> Result<Largest, JobError> {
        let Some(counted) = self.counted.as_ref().filter(|_| matches!(limit, Limit::Stress(_))) else {
            return Ok(self.movement(cx.pool, on.volume_shares(), density, u, [pull, derivative]));
        };
        let StressMean {
            largest: value,
            mean: steady,
        } = counted.mean(cx, on, u, pull, derivative)?;
        Ok(Largest { value, steady })
    }

    /// As [`Lightest::largest`], of the displacement. `shares` are those of the volume.
    fn movement(
        &self,
        pool: &Pool,
        shares: &[f64],
        density: &[f64],
        u: &[f64],
        [pull, derivative]: [&mut [f64]; 2],
    ) -> Largest {
        let value = self.farthest(shares, density, shown_from(density), u);
        let farthest = value * value;
        let u = u.as_chunks::<3>().0;
        let square = |node: usize| square(u[node]);
        if !(farthest > 0.0 && farthest < f64::INFINITY) {
            let value = farthest.sqrt();
            return Largest { value, steady: value };
        }
        let weight = |node: usize| match self.loaded[node] {
            true => 1.0,
            false => density[node] * density[node] * density[node],
        };
        // (|u| / largest) to the power of 14
        let power = |node: usize| {
            let r = square(node) / farthest;
            r * (r * r) * (r * r) * (r * r)
        };
        let all = sum(pool, u.len(), |piece| {
            piece
                .map(|n| shares[n] * weight(n) * power(n) * square(n) / farthest)
                .sum()
        });
        let (pulls, _) = pull.as_chunks_mut::<3>();
        change(pool, [pulls], |piece, [pull]| {
            for (node, pull) in piece.zip(pull) {
                let factor = shares[node] * weight(node) * power(node) / (all * farthest);
                *pull = u[node].map(|x| factor * x);
            }
        });
        change(pool, [derivative], |piece, [derivative]| {
            for (node, to) in piece.zip(derivative).filter(|(node, _)| !self.loaded[*node]) {
                let slope = 3.0 * density[node] * density[node];
                *to += shares[node] * slope * power(node) * square(node) / (farthest * 16.0 * all);
            }
        });
        Largest { value, steady: value }
    }
}

/// As `shownFrom` in `interface/protocol.ts`
pub fn shown_from(density: &[f64]) -> f64 {
    0.5f64.min(0.5 * largest(density.iter().copied()))
}

impl Optimization {
    /// Solves for the full part, which the design is until then, and gives the free cells the even density the run starts with.
    pub(super) fn start_light(&mut self, cx: &Context<'_>) -> Result<(), JobError> {
        self.find_physical(cx, self.state.beta)?;
        let (size, loads) = (3 * self.on.nodes(), self.loads());
        let Some(lightest) = &mut self.lightest else {
            return Ok(());
        };
        let mut full = vec![0.0; lightest.of_loads.len()];
        if let Some(vibration) = &mut self.vibration {
            let contact = contact_of(&self.state.contact, loads, 0);
            self.on.set_load(0)?;
            self.on.set_contact(contact);
            self.on.set_density(cx, &self.physical)?;
            let densities = [&self.physical[..], &self.slope];
            full.push(vibration.of_design(cx, &mut *self.on, densities, 0)?.slowest);
        }
        for n in 0..loads {
            self.on.set_load(n)?;
            if n == 0 || !self.state.contact.is_empty() {
                self.on.set_contact(contact_of(&self.state.contact, loads, n));
                self.on.set_density(cx, &self.physical)?;
            }
            let u = &mut self.displacement[size * n..][..size];
            let weight = self.weight.as_ref().map(|weight| weight.acting(n));
            let load = weight::with(&self.load[size * n..][..size], weight)?;
            if !lightest.of_loads.is_empty() {
                self.on.solve(cx, TOLERANCE, &load, u)?;
            }
            for (limit, full) in lightest.of_loads.iter().zip(&mut full) {
                let (mut pull, mut unused) = (try_vec(0.0, size)?, try_vec(0.0, self.physical.len())?);
                let found = lightest.largest(cx, &*self.on, *limit, &self.physical, u, [&mut pull, &mut unused])?;
                *full = if found.value > *full || found.value.is_nan() {
                    found.value
                } else {
                    *full
                };
            }
        }
        let mut even: f64 = 0.0;
        for (limit, full) in lightest.of_loads.iter().chain(&lightest.of_swing).zip(full) {
            even = even.max(start(full, *limit, self.weight.is_some(), &self.parameters)?);
        }
        for (x, zone) in self.state.design.iter_mut().zip(&self.zones) {
            *x = if *zone == Zone::Free { even } else { *x };
        }
        lightest.started = true;
        Ok(())
    }

    /// Turns the values of the design into what the finished part is taken to have, by [`State::finished`](super::State::finished), which this
    /// brings up to date.
    pub(super) fn follow_finished(
        &mut self,
        cx: &Context<'_>,
        number: usize,
        beta: f64,
        found: &mut [(Largest, Vec<f64>)],
    ) -> Result<Followed, JobError> {
        let Some(mut lightest) = self.lightest.take() else {
            return Ok(Followed::default());
        };
        let followed = self.follow(cx, &mut lightest, [number, self.parameters.max_iterations], beta, found);
        self.lightest = Some(lightest);
        followed
    }

    fn follow(
        &mut self,
        cx: &Context<'_>,
        lightest: &mut Lightest,
        [number, last]: [usize; 2],
        beta: f64,
        found: &mut [(Largest, Vec<f64>)],
    ) -> Result<Followed, JobError> {
        let loads = self.loads();
        let (formed, is_alone) = (beta >= FORMED, lightest.is_displacement_alone(loads));
        let is_due = number.is_multiple_of(LOOKS) || beta != self.state.beta || self.state.finished.is_empty();
        let looks = formed && (is_due || is_alone);
        // The last iteration says what the part has, but a run that goes on does as if it had not been the last one.
        let is_measured = !formed || looks || number >= last;
        let of_part = match formed && is_measured {
            true => self.of_finished(cx, lightest)?,
            false => vec![None; found.len()],
        };
        let mut factors = self.state.finished.clone();
        factors.resize(found.len(), 1.0);
        let (mut values, mut carries, mut apart) = (vec![], true, false);
        let all = found.iter_mut().zip(&mut factors).zip(of_part);
        for ((((largest, _), factor), of_part), limit) in all.zip(lightest.limits(loads)) {
            apart |= is_alone && largest.steady * factor.abs() > APART * limit.most();
            if !formed {
                values.push(largest.value);
                continue;
            }
            if looks {
                *factor = next_factor(*factor, *largest, of_part, is_alone);
            }
            largest.value = largest.steady * factor.abs();
            carries &= if is_measured { of_part.is_some() } else { *factor > 0.0 };
            values.push(of_part.unwrap_or(largest.value));
        }
        self.state.finished = factors;
        Ok(Followed {
            values: carries.then_some(values),
            is_measured,
            apart,
        })
    }

    /// What the finished part has of each limited value; `None` where it does not carry that load or a mass.
    fn of_finished(&mut self, cx: &Context<'_>, lightest: &Lightest) -> Result<Vec<Option<f64>>, JobError> {
        let level = shown_from(&self.physical);
        let mut all = vec![];
        for number in 0..self.loads() {
            if lightest.of_loads.is_empty() {
                break;
            }
            let carried = self.carry_if_solved(cx, level, number)?;
            for limit in &lightest.of_loads {
                let Some(part) = &carried else {
                    all.push(None);
                    continue;
                };
                all.push(match &lightest.counted {
                    Some(counted) if matches!(limit, Limit::Stress(_)) => {
                        self.highest_stress(cx, counted, &lightest.loaded, part, level, number)?
                    }
                    _ => {
                        let shares = self.on.volume_shares();
                        Some(lightest.farthest(shares, &part.density, level, &part.displacement))
                    }
                });
            }
        }
        if lightest.of_swing.is_some() {
            all.push(self.slowest_of_finished(cx, level)?);
        }
        Ok(all)
    }
}

/// The next [`State::finished`](super::State::finished), where the finished part `has` this.
fn next_factor(before: f64, design: Largest, has: Option<f64>, is_alone: bool) -> f64 {
    let Some(has) = has else {
        // Its struts are too thin to be part of it.
        return if is_alone { RISES * before } else { -before.abs() };
    };
    if design.value == 0.0 {
        return before.abs();
    }
    if !is_alone {
        return (has / design.steady).max(LEAST);
    }
    // A thin strut may be there in one iteration and be cut in the next. So the factor rises at once but falls slowly, or the part would lose
    // and gain the strut for ever.
    let now = (has / design.value).min(APART);
    if now > before {
        now
    } else {
        before * crate::math::pow(now / before, FALLS)
    }
}

fn square(u: [f64; 3]) -> f64 {
    u.iter().map(|x| x * x).sum()
}

/// The density at which an even part moves about as far as allowed, if the full one moves as far as `full`.
/// With a weight the full part need not be the stiffest, so it is no reason to refuse.
/// The stress of an even part, as a [mean](crate::discretization::StressMean) counts it, falls less with its density. Without
/// some of its material a part may have less stress, as at an inner corner, so there is no reason to refuse either.
pub fn start(full: f64, limit: Limit, weighs: bool, parameters: &Parameters) -> Result<f64, JobError> {
    let most = match limit {
        Limit::Displacement(most) => most,
        Limit::Stress(most) => {
            let even = crate::math::pow(full / most, 1.0 / (parameters.penalty - 0.5));
            return Ok(even.clamp(THINNEST, 1.0));
        }
        // A part that swings too slowly even when it is full stays full.
        Limit::Swing(most) => {
            let even = crate::math::pow(full / most, 1.0 / parameters.penalty);
            return Ok(even.clamp(THINNEST, 1.0));
        }
    };
    let share = full / most;
    if weighs && share > 1.0 {
        return Ok(1.0);
    }
    if share.is_nan() || share > 1.0 {
        return Err(JobError::BadInput(format!(
            "even the full part moves {:.3} times as far as allowed: allow more displacement, or add supports",
            share
        )));
    }
    let even = crate::math::pow(share, 1.0 / parameters.penalty);
    Ok(even.max(THINNEST))
}

#[cfg(test)]
mod tests {
    use super::super::analysis::Asked;
    use super::*;
    use crate::discretization::{CellKind, Grid, Mesh, number, place};
    use crate::job::CancelWord;
    use crate::masses::Component;
    use crate::problem::{Block, Condition, Material, Swinging};

    /// Against differences of the mean, of the displacement as it is defined, beside a zone and on springs, and with a device of the mass of
    /// the part that it carries beside its end.
    #[test]
    fn the_derivatives_of_the_mean_hold() {
        let pool = Pool::new();
        let cancel = CancelWord::new();
        let cx = Context {
            pool: &pool,
            cancel: &cancel,
            id: 1,
        };
        let grid = Grid {
            cells: [8, 4, 3],
            size: [0.5; 3],
            origin: [0.0; 3],
        };
        let block = |min, max| vec![Block { min, max }];
        let conditions = [
            Condition::Spring {
                blocks: block([0.0; 3], [0.0, 2.0, 1.5]),
                stiffness: [30.0; 3],
            },
            Condition::Load {
                blocks: block([4.0, 0.0, 0.0], [4.0, 1.0, 1.5]),
                traction: [0.2, -1.0, 0.0],
            },
            Condition::Zone {
                blocks: block([1.0, 0.5, 0.0], [2.0, 1.5, 1.5]),
                zone: Zone::Void,
            },
        ];
        let material = Material {
            young: 100.0,
            poisson: 0.25,
        };
        let mut problem = grid.problem(material, &conditions).unwrap();
        problem.body_force = vec![[0.1, -0.3, 0.0]];
        let parameters = Parameters {
            volume_fraction: 1.0,
            penalty: 2.5,
            epsilon: 1e-6,
            filter_radius: 0.5,
            move_limit: 0.02,
            beta_interval: 50,
            beta_max: 128.0,
            max_iterations: 10,
            tolerance: 1e-5,
            max_compliance: None,
            max_displacement: Some(1.0),
            max_stress: None,
            least_frequency: None,
            conservatism: None,
            bending_modes: false,
            solver_tolerance: None,
        };
        let stressed = Parameters {
            max_displacement: None,
            max_stress: Some(1.0),
            ..parameters
        };
        // A quarter of some cells, and nothing of the last one, is missing.
        let mut inside = vec![[1.0f32; 8]; 96];
        inside[95] = [0.0; 8];
        for (cell, shares) in inside.iter_mut().enumerate().skip(60).step_by(7) {
            shares[cell % 8] = 0.0;
            shares[(cell + 3) % 8] = 0.6;
        }
        let point = |node| place([9, 5, 4], node).map(|i| 0.5 * i as f64);
        let corners = |cell| {
            let [i, j, k] = place(grid.cells, cell);
            let base = [[0, 0], [1, 0], [1, 1], [0, 1]];
            [0, 1].map(|up| base.map(|[x, y]| number([9, 5, 4], [i + x, j + y, k + up]) as u32))
        };
        let mesh = Mesh {
            points: (0..180).map(point).collect(),
            kinds: vec![CellKind::Hexahedron; 96],
            nodes: (0..96).flat_map(corners).flatten().collect(),
        };
        let swinging = Parameters {
            least_frequency: Some(1.0),
            ..stressed
        };
        let device = Component {
            mass: 12.0,
            at: [5.0, 1.5, 0.3],
            shares: (0..180).filter(|node| node % 9 == 8).map(|node| (node, 1.0)).collect(),
        };
        let mut carrying = problem.clone();
        carrying.swinging = Some(Swinging {
            density: 1.0,
            carried: vec![device],
        });
        let jobs = [
            Optimization::on_grid(&grid, problem.clone(), parameters, None),
            Optimization::on_grid(&grid, problem.clone(), stressed, None),
            Optimization::on_cut_grid(&grid, &inside, problem.clone(), stressed, None),
            Optimization::on_mesh(&mesh, problem, stressed, None),
            Optimization::on_cut_grid(&grid, &inside, carrying.clone(), swinging, None),
            Optimization::on_mesh(&mesh, carrying, swinging, None),
        ];
        let start: Vec<f64> = (0..96).map(|i| 0.3 + 0.4 * (i * 31 % 17) as f64 / 16.0).collect();
        let direction: Vec<f64> = (0..96).map(|i| (i * 7919 % 101) as f64 / 101.0).collect();
        let at = |job: &mut Optimization, step: f64| {
            job.state.design = start.iter().zip(&direction).map(|(x, d)| x + step * d).collect();
            let (found, change) = job.analyze(&cx, 4.0, Asked::Mean).unwrap().largest.pop().unwrap();
            if job.vibration.is_some() {
                assert!(found.steady > found.value);
                return (found.steady.ln(), change);
            }
            if job.parameters.max_stress.is_some() {
                assert!(found.steady < found.value);
                return (found.steady.ln(), change);
            }
            let mut mean = 0.0;
            for (node, u) in job.displacement.chunks(3).enumerate() {
                let loaded = job.load[3 * node..][..3].iter().any(|f| *f != 0.0);
                let weight = if loaded { 1.0 } else { job.physical[node].powi(3) };
                let size = u.iter().map(|x| x * x).sum::<f64>().sqrt();
                mean += job.on.volume_shares()[node] * weight * size.powi(16);
            }
            (mean.ln() / 16.0, change)
        };
        for mut job in jobs.map(Result::unwrap) {
            let slope: f64 = at(&mut job, 0.0).1.iter().zip(&direction).map(|(a, b)| a * b).sum();
            // The solver is less exact for the stress, and the search for the vibrations.
            let (step, close) = match (job.vibration.is_some(), job.parameters.max_stress) {
                (true, _) => (2e-3, 5e-5),
                (_, Some(_)) => (5e-4, 2e-5),
                _ => (5e-4, 1e-5),
            };
            let difference = (at(&mut job, step).0 - at(&mut job, -step).0) / (2.0 * step);
            assert!((slope / difference - 1.0).abs() < close, "{slope} {difference}");
        }
    }

    #[test]
    fn a_part_that_carries_again_counts_as_such_even_without_a_stress_in_the_design() {
        let none = Largest {
            value: 0.0,
            steady: 0.0,
        };
        assert_eq!(next_factor(-0.8, none, Some(0.0), false), 0.8);
    }
}
