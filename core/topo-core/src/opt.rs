mod adjoint;
mod analysis;
mod asymptotes;
mod contact;
mod criteria;
mod differentiate;
mod directions;
mod evaluate;
mod kept;
mod lightest;
mod multipliers;
mod near;
mod projection;
mod stress;
mod update;
pub(crate) mod vibration;
mod weight;

use crate::accelerator::Accelerator;
use crate::discretization::{Discretization, Grid, Mesh, Volumes};
use crate::gradients::TOLERANCE;
use crate::grid::{Cubes, corners, nodes_of, shares_of_cells};
use crate::job::{Context, Job, JobError, Status, try_collect, try_vec};
use crate::mesh::{self, Folded, Free};
use crate::problem::{Parameters, Problem, Zone};
use crate::symmetry::{Mirrored, Symmetry, all_kinds, average};
use crate::vector::dot;
use adjoint::Adjoint;
use analysis::Asked;
use differentiate::Evaluated;
use directions::Directions;
pub use evaluate::Evaluation;
use kept::Best;
pub use kept::Kept;
use lightest::{Lightest, Limit};
pub use near::{Near, Remains};
use std::borrow::Cow;
pub use stress::Stress;
use stress::Stressed;
use vibration::{Vibration, add_kinds, frequency_of};
use weight::{Acting, Weight};

/// Frees the nodes that no cell uses: what holds only them holds nothing. Refuses a load on one with the message for
/// its number, counted from 1.
fn release(problem: &mut Problem, used: &[bool], refusal: impl Fn(usize) -> String) -> Result<(), JobError> {
    for (node, _) in used.iter().enumerate().filter(|(_, used)| !**used) {
        let components = 3 * node..3 * node + 3;
        let output = problem.output.get(components.clone()).unwrap_or_default();
        let turning = problem.turning.iter().map(|t| &t.spread[node]);
        let loads = problem.load.chunks_exact(3 * used.len());
        let loads = loads.flat_map(|case| &case[components.clone()]);
        let forces = loads.chain(output).chain(turning);
        if forces.into_iter().any(|f| *f != 0.0) {
            return Err(JobError::BadInput(refusal(node + 1)));
        }
        problem.fixed[components.clone()].fill(false);
        if !problem.springs.is_empty() {
            problem.springs[components].fill(0.0);
        }
    }
    Ok(())
}

/// Where a run stands between two iterations. Going on from it equals the uninterrupted run up to the tolerance of the
/// solver; [`Job::step`] on the same [`Optimization`] equals it bit for bit, because it still has the start vectors.
#[derive(Clone, Debug, PartialEq)]
pub struct State {
    pub design: Vec<f64>,
    pub iterations: usize,
    pub beta: f64,
    /// Which [contacts](Problem::contacts) hold in the next iteration; empty without any, and until the first steps
    /// have found it. A run that goes on without it finds it anew. With several loads one after another.
    pub contact: Vec<bool>,
    /// What the update of a [mechanism](Problem::output), with a [limited displacement](Parameters::max_displacement) or
    /// with a [body force](Problem::body_force) or for the [worst](Problem::worst) of several loads keeps, four values per cell: the
    /// design before, the one before that, and the lower and upper asymptotes. Without a limit besides that of the volume also the
    /// derivatives of the goals of the whole part at the design before, times the number of cells. Empty otherwise, and before the first iteration.
    pub asymptotes: Vec<f64>,
    /// With a [limited displacement](Parameters::max_displacement) how many times as far as the design the finished part
    /// moves, with a [limited stress](Parameters::max_stress) how many times the mean stress of the design its highest one
    /// is, with a [limited frequency](Parameters::least_frequency) the same for 1 / frequency², and below zero as long as the finished part does
    /// not carry a load or a mass, except with a displacement alone, see [`Optimization::follow_finished`]. One after another for the first
    /// load, then for the next ones, then for the frequency; empty without a limit, and before the first iteration, which stands for 1.
    pub finished: Vec<f64>,
}

/// Compliance and volume belong to the design the iteration started with, `change` to the update at its end, as in the
/// references.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Iteration {
    /// From 1.
    pub number: usize,
    /// With several loads the mean by their [weights](Problem::weights), or that of the [worst](Problem::worst), without its weight. With forces of [uncertain direction](Problem::turning) √(mean² + (conservatism · standard deviation)²).
    pub compliance: f64,
    /// Movement of the [output](Problem::output) of a mechanism.
    pub output: Option<f64>,
    /// How far the place moves that moves farthest, where this is [limited](Parameters::max_displacement). From β = 8 on
    /// in the finished part; `None` where that does not carry the load.
    pub displacement: Option<f64>,
    /// The highest stress, where this is [limited](Parameters::max_stress) and not [spared](Problem::spared). As for the
    /// displacement, but the finished part is looked at in every third iteration only; the others estimate it.
    pub stress: Option<f64>,
    /// The slowest one of the design, with [masses](Problem::swinging)
    pub frequency: Option<f64>,
    /// That of the finished part, where it is [limited](Parameters::least_frequency), as for the stress
    pub finished_frequency: Option<f64>,
    pub volume: f64,
    /// Of a cell density.
    pub change: f64,
    pub beta: f64,
    pub solver_iterations: usize,
}

/// If more rounds than this are needed, the contact does not settle.
const MOST_ROUNDS: usize = 20;

/// From this β on a [limited displacement](Parameters::max_displacement) is that of the finished part. At its walls the
/// density of a design is in between, which makes it softer: the more, the larger the cells. Before, there is no part yet.
const FORMED: f64 = 8.0;

/// Where a part moves so many times as far as allowed, or as its design, a strut is missing.
const APART: f64 = 1.5;

/// On the way to the contact: which ones hold in the next round, and the rounds done.
struct Search {
    holds: Vec<bool>,
    /// The loads for which this is found
    settled: Vec<bool>,
    rounds: usize,
}

/// From [`Optimization::displace_roughly`], three values per node each
pub struct Rough {
    pub displacement: Vec<f64>,
    pub left: Vec<f64>,
}

/// A finished part from [`Optimization::place_density`]
struct Finished {
    level: f64,
    /// The load whose contacts the solver has now
    load: Option<usize>,
    /// The volume at each node that a [body force](Problem::body_force) acts on
    weighing: Option<Vec<f64>>,
}

/// Void that takes up more than this share of the work of the load stands in for material that is missing.
const MOST_IN_VOID: f64 = 0.01;

/// A load on a node below this share of the largest is left over from rounding where faces are placed.
const ROUNDING: f64 = 1e-9;

/// For each node whether one of the loads, three values per node, acts on it.
fn loaded(load: &[f64]) -> Vec<bool> {
    let largest = load.iter().fold(0.0, |most: f64, f| most.max(f.abs()));
    let nodes = load.as_chunks::<3>().0.iter();
    nodes
        .map(|load| load.iter().any(|f| f.abs() > ROUNDING * largest))
        .collect()
}

/// For each of the nodes whether one of the loads acts on it
fn loaded_by_any(loads: &[f64], nodes: usize) -> Result<Vec<bool>, JobError> {
    let mut any = try_vec(false, nodes)?;
    for load in loads.chunks_exact(3 * nodes) {
        any.iter_mut().zip(loaded(load)).for_each(|(any, own)| *any |= own);
    }
    Ok(any)
}

/// Notes in `to` where `load` acts, whose values belong to it one by one.
fn mark(to: &mut [f64], load: impl Iterator<Item = f64> + Clone) {
    let largest = load.clone().fold(0.0, |most: f64, f| most.max(f.abs()));
    for (to, f) in to.iter_mut().zip(load).filter(|(_, f)| f.abs() > ROUNDING * largest) {
        *to = f.abs();
    }
}

pub struct Solid {
    pub displacement: Vec<f64>,
    pub stress: Vec<f64>,
    /// Per node, as it was solved: with what was made solid under the load.
    pub density: Vec<f64>,
    /// As from [`Discretization::answer`], less the [body force](Problem::body_force) on the node
    pub answer: Vec<f64>,
    /// Movement of the [output](Problem::output) of a mechanism.
    pub output: Option<f64>,
}

/// Of [`Solid`]
struct Carried {
    density: Vec<f64>,
    displacement: Vec<f64>,
    /// As in [`Finished`]
    weighing: Option<Vec<f64>>,
    /// For every node whether a cell around it has solid material
    around: Vec<bool>,
}

pub struct Optimization {
    parameters: Parameters,
    state: State,
    physical: Vec<f64>,
    last: Option<Iteration>,
    converged: bool,
    on: Box<dyn Discretization>,
    /// As entered, also where the direction is uncertain. Several stand one after another.
    load: Vec<f64>,
    /// How much the compliance under each load counts, together 1; empty for several loads that are only evaluated
    weights: Vec<f64>,
    /// As in [`Problem`], for more than one load
    worst: bool,
    /// Comes on top of the loads.
    weight: Option<Weight>,
    directions: Option<Directions>,
    springs: Vec<f64>,
    /// Until the contact is found.
    search: Option<Search>,
    placed: Option<Finished>,
    /// Whether the solver still has the design evaluated last, with the contacts of its last load
    evaluated: Evaluated,
    zones: Vec<Zone>,
    /// Which cells are, if it is only those [near the material](Optimization::near_material)
    computed: Option<Vec<bool>>,
    /// As from [`Symmetry::orbits`].
    orbits: Vec<u32>,
    /// How often the whole part has what is computed.
    copies: f64,
    /// Nodes inside a zone, whose physical density is 1 or 0: filter and projection would mix a zone with what lies
    /// beside it.
    solid: Vec<bool>,
    void: Vec<bool>,
    mechanism: Option<Movement>,
    lightest: Option<Lightest>,
    pub(crate) vibration: Option<Vibration>,
    /// As from [`Optimization::kinds`]
    kinds: Vec<Mirrored>,
    /// From [`Optimization::keep_best`] on
    best: Option<Best>,
    /// As in [`Problem::spared`]
    spared: Vec<bool>,
    /// From the first [evaluation](Optimization::evaluate) of the stress on
    stressed: Option<Stressed>,
    /// Derivative of the physical with respect to the filtered density.
    slope: Vec<f64>,
    // Start vectors of the solvers: each is the last solution of its own equation.
    filtered: Vec<f64>,
    displacement: Vec<f64>,
    /// As many as compliances were asked for; empty before the first analysis
    compliance_filtered: Vec<f64>,
    volume_filtered: Vec<f64>,
}

struct Movement {
    output: Vec<f64>,
    max_compliance: f64,
    adjoint: Adjoint,
}

impl Optimization {
    /// `from` goes on from an earlier state; without it the run starts with an even density.
    pub fn on_grid(
        grid: &Grid,
        problem: Problem,
        parameters: Parameters,
        from: Option<State>,
    ) -> Result<Self, JobError> {
        Self::on_cubes(grid, None, None, problem, parameters, from, &[[None; 3]])
    }

    /// [`Optimization::on_grid`] for a free mesh. Nodes without a cell have no equation and the density 0; a support on
    /// one counts for nothing, and a load on one is refused.
    pub fn on_mesh(
        mesh: &Mesh,
        problem: Problem,
        parameters: Parameters,
        from: Option<State>,
    ) -> Result<Self, JobError> {
        Self::on_share(mesh, None, problem, parameters, from)
    }

    /// [`Optimization::on_mesh`] with `folded` from the same mesh: keeps the design symmetric and computes only the share
    /// that this names. Designs, densities and displacements are those of its cells and nodes; compliance and volume are
    /// those of the whole part.
    pub fn on_folded_mesh(
        mesh: &Mesh,
        folded: &Folded,
        problem: Problem,
        parameters: Parameters,
        from: Option<State>,
    ) -> Result<Self, JobError> {
        Self::on_share(mesh, Some(folded), problem, parameters, from)
    }

    fn on_share(
        mesh: &Mesh,
        folded: Option<&Folded>,
        mut problem: Problem,
        parameters: Parameters,
        from: Option<State>,
    ) -> Result<Self, JobError> {
        let used = mesh::used(mesh)?;
        // Before the nodes without a cell are freed: a list of the wrong length is reported as such.
        problem.check(mesh.kinds.len(), used.len())?;
        release(&mut problem, &used, |node| {
            format!("a load acts on node {node}, counted in the order of the file, which belongs to no cell")
        })?;
        problem.check(mesh.kinds.len(), used.len())?;
        parameters.check()?;
        let (mut share, mut planes) = (mesh, vec![]);
        let (mut kinds, mut loads, mut swinging) = (vec![], 0, None);
        if let Some(folded) = folded {
            swinging = problem.swinging.clone().filter(|_| folded.copies() > 1);
            folded.reduce(&mut problem)?;
            (share, planes) = (&folded.mesh, folded.planes(!problem.turning.is_empty())?);
            if swinging.is_some() {
                loads = problem.load.len() / (3 * share.points.len());
                kinds = all_kinds(folded.mirrored());
                let of_kinds = kinds.iter().map(|kind| folded.planes_of_kind(kind));
                add_kinds(&mut planes, loads, of_kinds.collect::<Result<Vec<_>, _>>()?.into_iter());
            }
        }
        let on = Box::new(Free::new(share, &problem, &parameters, &planes)?);
        let vibration = problem.swinging.as_ref();
        let vibration = vibration.map(|swinging| Vibration::new(swinging, &share.points, &*on));
        let mut vibration = vibration.transpose()?;
        if let (Some(vibration), Some(whole), Some(folded)) = (&mut vibration, &swinging, folded) {
            let find = |node| {
                let (own, turn) = folded.image_of(node);
                (own, turn, mesh.points[node as usize])
            };
            vibration.on_share(&whole.carried, find, kinds, loads)?;
        }
        let solid = on.volume_of(|cell| problem.zones[cell] == Zone::Solid);
        check_solid_share(solid, &parameters)?;
        check_saved(
            from.as_ref(),
            share.kinds.len(),
            share.points.len(),
            &problem,
            &parameters,
        )?;
        let mut job = Self::new(on, problem, parameters, from)?;
        job.vibration = vibration;
        if let Some(folded) = folded {
            job.orbits = folded.orbits.clone();
            job.copies = folded.copies() as f64;
            if let (Some(directions), Ok(by_load)) = (&mut job.directions, <&[_; 4]>::try_from(&planes[..])) {
                directions.on_share(by_load);
            }
        }
        Ok(job)
    }

    /// A part in a grid, cut out by its surface. `inside` has for each cell the shares of its eighths in the part, 0 to
    /// 1; eighth `i` lies at the corner `i & 1`, `i >> 1 & 1`, `i >> 2` along x, y and z. They weigh stiffness, filter
    /// and volume: volume fraction and solid zones refer to the part.
    ///
    /// The numbering stays that of the whole grid. A cell without a share keeps the design 0; a node without one around
    /// it has the density 0 and no equation, and a load on it is refused.
    ///
    /// The solver converges only if loaded cells hang together through their sides with a part that is held. Loads must
    /// be integrated with the shape functions of the cells over what lies in the part: any other load moves nodes that
    /// only slivers hold by large amounts and spoils the compliance.
    pub fn on_cut_grid(
        grid: &Grid,
        inside: &[[f32; 8]],
        problem: Problem,
        parameters: Parameters,
        from: Option<State>,
    ) -> Result<Self, JobError> {
        Self::on_cubes(grid, Some(inside), None, problem, parameters, from, &[[None; 3]])
    }

    /// Keeps the design symmetric, and computes only the half, quarter or eighth of the grid that [`Symmetry`] names.
    /// Without `inside` the whole grid is the part; both are as in [`Optimization::on_cut_grid`]. Designs, densities
    /// and displacements are those of the cells and nodes that are computed; compliance and volume are those of the
    /// whole part.
    pub fn on_symmetric_grid(
        grid: &Grid,
        inside: Option<Vec<[f32; 8]>>,
        problem: Problem,
        symmetry: &Symmetry,
        parameters: Parameters,
        from: Option<State>,
    ) -> Result<Self, JobError> {
        Self::on_share_of_grid(grid, inside, problem, symmetry, parameters, from, None)
    }

    fn on_share_of_grid(
        grid: &Grid,
        inside: Option<Vec<[f32; 8]>>,
        mut problem: Problem,
        symmetry: &Symmetry,
        parameters: Parameters,
        mut from: Option<State>,
        near: Option<Near>,
    ) -> Result<Self, JobError> {
        grid.check()?;
        problem.check(grid.cell_count(), grid.node_count())?;
        let cut = inside.is_some();
        let mut inside = inside.unwrap_or_default();
        if cut {
            check_shares(&inside, grid)?;
        }
        let swinging = problem.swinging.clone().filter(|_| symmetry.is_halved());
        let half = symmetry.reduce(grid, &mut inside, &mut problem)?;
        let orbits = symmetry.orbits(grid)?;
        let near = near
            .map(|near| near::leave_out(near, &half, &mut inside, &problem, &orbits, from.as_mut()))
            .transpose()?;
        let (computed, whole) = near.unzip();
        let inside = cut.then_some(&inside[..]);
        let mut mirrored = symmetry.mirrored(!problem.turning.is_empty());
        let (loads, kinds) = (problem.load.len() / (3 * half.node_count()), all_kinds(mirrored[0]));
        let has_kinds = swinging.is_some() || symmetry.has_all_kinds;
        if has_kinds {
            add_kinds(&mut mirrored, loads, kinds.iter().copied());
        }
        let mut job = Self::on_cubes(&half, inside, whole, problem, parameters, from, &mirrored)?;
        if let (Some(vibration), Some(whole)) = (&mut job.vibration, &swinging) {
            let find = |node| {
                let (own, turn) = symmetry.image_of(grid.cells, node);
                (own, turn, grid.place_of(node as usize))
            };
            vibration.on_share(&whole.carried, find, kinds.clone(), loads)?;
        }
        job.kinds = if has_kinds { kinds } else { vec![] };
        job.computed = computed;
        if let (Some(directions), Ok(by_load)) = (&mut job.directions, <&[_; 4]>::try_from(&mirrored[..])) {
            directions.on_share(by_load);
        }
        job.orbits = orbits;
        job.copies = symmetry.copies() as f64;
        Ok(job)
    }

    /// The grid goes on beyond its end along the axes that are `mirrored`, for each load or once for all. `whole` is the volume of the part
    /// in cells, where `inside` has only some of it.
    fn on_cubes(
        grid: &Grid,
        inside: Option<&[[f32; 8]]>,
        whole: Option<f64>,
        mut problem: Problem,
        parameters: Parameters,
        from: Option<State>,
        mirrored: &[Mirrored],
    ) -> Result<Self, JobError> {
        grid.check()?;
        problem.check(grid.cell_count(), grid.node_count())?;
        parameters.check()?;
        if parameters.bending_modes {
            return Err(JobError::BadInput(
                "bending modes are for the cells of a free mesh, not for cubes".into(),
            ));
        }
        let Some(inside) = inside else {
            check_solid(&problem.zones, |_| 1.0, None, &parameters)?;
            check_saved(
                from.as_ref(),
                grid.cell_count(),
                grid.node_count(),
                &problem,
                &parameters,
            )?;
            let on = Box::new(Cubes::new(grid, None, None, &problem, &parameters, mirrored)?);
            return Self::in_grid(grid, on, problem, parameters, from);
        };
        check_shares(inside, grid)?;
        let part = shares_of_cells(inside)?;
        let nodes = nodes_of(grid, &part)?;
        release(&mut problem, &nodes, |_| {
            "a load lies beside the part, where nothing can carry it".into()
        })?;
        problem.face_springs.retain(|spring| part[spring.cell] > 0.0);
        problem.contacts.retain(|contact| part[contact.spring.cell] > 0.0);
        for (zone, share) in problem.zones.iter_mut().zip(&part) {
            if *share == 0.0 {
                *zone = Zone::Void;
            }
        }
        spare_slivers(&mut problem, grid, inside)?;
        problem.check(grid.cell_count(), grid.node_count())?;
        check_solid(&problem.zones, |cell| part[cell], whole, &parameters)?;
        check_saved(
            from.as_ref(),
            grid.cell_count(),
            grid.node_count(),
            &problem,
            &parameters,
        )?;
        let on = Box::new(Cubes::new(grid, Some(inside), whole, &problem, &parameters, mirrored)?);
        let mut job = Self::in_grid(grid, on, problem, parameters, from)?;
        for (x, share) in job.state.design.iter_mut().zip(&part) {
            *x = if *share > 0.0 { *x } else { 0.0 };
        }
        Ok(job)
    }

    fn in_grid(
        grid: &Grid,
        on: Box<Cubes>,
        problem: Problem,
        parameters: Parameters,
        from: Option<State>,
    ) -> Result<Self, JobError> {
        let vibration = match &problem.swinging {
            Some(swinging) => Some(Vibration::new(swinging, &grid.places()?, &*on)?),
            None => None,
        };
        Ok(Self {
            vibration,
            ..Self::new(on, problem, parameters, from)?
        })
    }

    fn new(
        on: Box<dyn Discretization>,
        problem: Problem,
        parameters: Parameters,
        from: Option<State>,
    ) -> Result<Self, JobError> {
        let started = from.as_ref().is_some_and(|state| state.iterations > 0);
        let lightest = Lightest::new(&problem, &parameters, &*on, started)?;
        let weight = Weight::new(&problem, parameters.penalty, &*on)?;
        let Problem {
            mut load,
            mut weights,
            worst,
            turning,
            springs,
            contacts,
            zones,
            output,
            spared,
            swinging,
            ..
        } = problem;
        // A light run finds its own start, from the full part.
        let from = from.filter(|_| lightest.is_none() || started);
        let state = match from {
            Some(state) => state,
            None => {
                let even = lightest.as_ref().map_or(parameters.volume_fraction, |_| 1.0);
                let mut design = try_vec(even, on.cells())?;
                for (x, zone) in design.iter_mut().zip(&zones) {
                    match zone {
                        Zone::Free => {}
                        // Not 1 and 0, so that the update can still move them.
                        Zone::Solid => *x = 0.995,
                        Zone::Void => *x = 0.005,
                    }
                }
                State {
                    design,
                    iterations: 0,
                    beta: 1.0,
                    contact: vec![],
                    asymptotes: vec![],
                    finished: vec![],
                }
            }
        };
        let loads = load.len() / (3 * on.nodes());
        if loads == 1 {
            weights = vec![1.0];
        }
        // By the largest first, as their sum may be too large for a number
        let most = weights.iter().copied().fold(0.0, f64::max);
        let all: f64 = weights.iter().map(|w| w / most).sum();
        weights.iter_mut().for_each(|w| *w = *w / most / all);
        let pieces = contacts.len() * loads;
        let search = (state.contact.len() != pieces).then_some(Search {
            holds: try_vec(true, pieces)?,
            settled: vec![false; loads],
            rounds: 0,
        });
        let nodes = on.nodes();
        let mechanism = match (output.is_empty(), parameters.max_compliance) {
            (true, None) => None,
            (true, Some(_)) => {
                return Err(JobError::BadInput(
                    "only a mechanism has a limit of its compliance".into(),
                ));
            }
            (false, None) => return Err(JobError::BadInput("a mechanism needs a limit of its compliance".into())),
            (false, Some(max_compliance)) => Some(Movement {
                output,
                max_compliance,
                adjoint: Adjoint::new(nodes, parameters.solver_tolerance())?,
            }),
        };
        let directions = match (turning.is_empty(), parameters.conservatism) {
            (true, _) => None,
            (false, None) => {
                return Err(JobError::BadInput("an uncertain direction needs a conservatism".into()));
            }
            (false, Some(conservatism)) => {
                let directions = Directions::new(&load, &turning, conservatism, weight.is_some())?;
                directions.add_entered(&mut load);
                Some(directions)
            }
        };
        let displacement = try_vec(0.0, load.len())?;
        Ok(Self {
            parameters,
            state,
            physical: vec![],
            last: None,
            converged: false,
            solid: on.nodes_inside(&|cell| zones[cell] == Zone::Solid)?,
            void: on.nodes_inside(&|cell| zones[cell] == Zone::Void)?,
            load,
            weights,
            worst: worst && loads > 1 && lightest.is_none() && swinging.is_none(),
            weight,
            directions,
            springs,
            search,
            placed: None,
            evaluated: Evaluated::None,
            zones,
            computed: None,
            mechanism,
            lightest,
            vibration: None,
            kinds: vec![],
            best: None,
            spared,
            stressed: None,
            orbits: vec![],
            copies: 1.0,
            slope: try_vec(0.0, nodes)?,
            filtered: try_vec(0.0, nodes)?,
            displacement,
            compliance_filtered: vec![],
            volume_filtered: try_vec(0.0, nodes)?,
            on,
        })
    }

    pub fn accelerate(&mut self, accelerator: Box<dyn Accelerator>) {
        self.on.accelerate(accelerator);
    }

    /// Takes the graphics card back, for the optimization that follows this one.
    pub fn release(&mut self) -> Option<Box<dyn Accelerator>> {
        self.on.release()
    }

    pub fn last(&self) -> Option<Iteration> {
        self.last
    }

    /// As [`Parameters::tolerance`] says, after the last iteration
    pub fn converged(&self) -> bool {
        self.converged
    }

    /// A run that ended at its limit goes on with the next step.
    pub fn set_max_iterations(&mut self, iterations: usize) {
        self.parameters.max_iterations = iterations;
    }

    pub fn state(&self) -> &State {
        &self.state
    }

    /// Filtered and projected densities per node, of the design the last iteration started with; empty before the first
    /// step. A first step at the limit fills them from the design it has. After [`Optimization::show_kept`] those of that one.
    pub fn physical(&self) -> &[f64] {
        self.shown().map_or(&self.physical, |kept| &kept.physical)
    }

    /// The filtered and projected densities of the design that the next iteration starts with. [`Optimization::physical`] then has them as well.
    pub fn densities(&mut self, cx: &Context<'_>) -> Result<&[f64], JobError> {
        self.hide_kept();
        self.find_physical(cx, self.state.beta)?;
        Ok(&self.physical)
    }

    /// Of the [`State`], for one of the [`Problem::load`]s
    pub fn contact(&self, load: usize) -> &[bool] {
        let contact = self.shown().map_or(&self.state.contact, |kept| &kept.contact);
        contact_of(contact, self.loads(), load)
    }

    pub fn loads(&self) -> usize {
        self.load.len() / (3 * self.on.nodes())
    }

    /// What becomes of a movement beyond the planes of a share, if it was asked for [all](Symmetry::with_all_kinds), that of the first load first.
    /// Their numbers follow those of the loads.
    pub fn kinds(&self) -> &[Mirrored] {
        &self.kinds
    }

    /// Three values per node; for a part from [`Optimization::place_density`] with what a
    /// [body force](Problem::body_force) does to it.
    pub fn load(&self, number: usize) -> Result<Option<Cow<'_, [f64]>>, JobError> {
        let load = self.load.chunks_exact(3 * self.on.nodes()).nth(number);
        let weighing = self.placed.as_ref().and_then(|placed| placed.weighing.as_deref());
        load.map(|load| weight::with(load, self.weight_on(number, weighing)))
            .transpose()
    }

    /// What a [body force](Problem::body_force) beside the load `number` does to a finished part
    fn weight_on<'a>(&self, number: usize, weighing: Option<&'a [f64]>) -> Option<Acting<'a>> {
        self.weight
            .as_ref()
            .zip(weighing)
            .map(|(weight, volumes)| weight.on(number, volumes))
    }

    /// One per cell of the design. What lies outside of a part is void.
    pub fn zones(&self) -> &[Zone] {
        &self.zones
    }

    /// The part as it is saved: solid where [`Optimization::physical`] exceeds `level`, void elsewhere, with the load
    /// of this number carried once more by the supports and contacts of the last iteration. `None` if the solid part does
    /// not carry it, `NotConverged` if the solver cannot tell. Under all loads the part is solid everywhere, about half a
    /// cell deep, or a load would have nothing to act on in a gap. A body without a load is left out: it carries nothing,
    /// and afloat in the void it costs the solver most of its steps. A run that goes on after this gives the same as
    /// without.
    pub fn solid(&mut self, cx: &Context<'_>, level: f64, number: usize) -> Result<Option<Solid>, JobError> {
        let Some(Carried {
            density,
            displacement,
            weighing,
            around,
        }) = self.carry(cx, TOLERANCE, level, number)?
        else {
            return Ok(None);
        };
        let mut stress = try_vec(0.0, self.on.nodes())?;
        self.on.von_mises(cx, &displacement, &mut stress)?;
        // There it would be that of solid material under the strain of the void.
        for (stress, _) in stress.iter_mut().zip(&around).filter(|(_, around)| !**around) {
            *stress = 0.0;
        }
        let output = self.mechanism.as_ref();
        let output = output.map(|m| self.copies * dot(cx.pool, &m.output, &displacement));
        let mut answer = self.on.answer(&displacement)?;
        if let Some(weight) = self.weight_on(number, weighing.as_deref()) {
            answer
                .iter_mut()
                .zip(weight::forces(weight))
                .for_each(|(to, f)| *to -= f);
        }
        Ok(Some(Solid {
            displacement,
            stress,
            density,
            answer,
            output,
        }))
    }

    fn carry(
        &mut self,
        cx: &Context<'_>,
        tolerance: f64,
        level: f64,
        number: usize,
    ) -> Result<Option<Carried>, JobError> {
        self.placed = None;
        self.on.set_load(number)?;
        if self.evaluated != Evaluated::None {
            self.evaluated = Evaluated::Design { load: None };
        }
        let mut density = try_collect(self.physical().iter().copied())?;
        let size = 3 * density.len();
        let is_loaded = loaded_by_any(&self.load, self.on.nodes())?;
        for (rho, _) in density
            .iter_mut()
            .zip(&is_loaded)
            .filter(|(rho, loaded)| **rho <= level && **loaded)
        {
            *rho = 1.0;
        }
        let weighing = self.weighing_of_solid(&density, level)?;
        // The place a mechanism is to move counts as a load, whether anything moves it or not.
        let output = self.mechanism.as_ref().map(|m| &m.output);
        let acts = |force: &[f64], node: usize| force[3 * node..][..3] != [0.0; 3];
        let at = |node: usize| {
            is_loaded[node]
                || output.is_some_and(|output| acts(output, node))
                || weighing.as_ref().is_some_and(|volumes| volumes[node] != 0.0)
        };
        let around = self.on.around_bodies(&density, level, &at)?;
        for (rho, _) in density.iter_mut().zip(&around).filter(|(_, around)| !**around) {
            *rho = 0.0;
        }
        let own = size * number..size * (number + 1);
        let load = &weight::with(&self.load[own.clone()], self.weight_on(number, weighing.as_deref()))?;
        let contact = self.contact(number).to_vec();
        self.on.set_contact(&contact);
        self.on.set_solid(cx, &density, level)?;
        let mut displacement = try_collect(self.displacement[own].iter().copied())?;
        self.on.solve(cx, tolerance, load, &mut displacement)?;
        let work = dot(cx.pool, load, &displacement);
        if !self.is_held(cx, &displacement, work)? {
            return Ok(None);
        }
        Ok(Some(Carried {
            density,
            displacement,
            weighing,
            around,
        }))
    }

    /// As [`Optimization::carry`]: a part on which the solver does not converge is not carried either.
    fn carry_if_solved(&mut self, cx: &Context<'_>, level: f64, number: usize) -> Result<Option<Carried>, JobError> {
        match self.carry(cx, self.parameters.solver_tolerance(), level, number) {
            Err(JobError::NotConverged { .. }) => Ok(None),
            carried => carried,
        }
    }

    /// As in [`Finished`]
    fn weighing_of_solid(&self, density: &[f64], level: f64) -> Result<Option<Vec<f64>>, JobError> {
        let of = |_: &Weight| self.on.solid_node_volumes(density, level);
        self.weight.as_ref().map(of).transpose()
    }

    /// Takes a finished part instead of a design: solid where `density`, one value per node, exceeds `level`. Bodies
    /// that join no load with a support are left out, as if they were void. Finds for each load which contacts hold.
    pub fn place_density(&mut self, cx: &Context<'_>, density: Vec<f64>, level: f64) -> Result<Volumes, JobError> {
        if density.len() != self.on.nodes() || !density.iter().all(|x| x.is_finite()) || !level.is_finite() {
            return Err(JobError::BadInput(
                "a finished part needs a density for each node".into(),
            ));
        }
        if !self.orbits.is_empty() {
            return Err(JobError::BadInput(
                "a finished part has to be placed without symmetry".into(),
            ));
        }
        let weighing = self.weighing_of_solid(&density, level)?;
        let mut loaded = try_vec(0.0, 3 * density.len())?;
        for load in self.load.chunks_exact(loaded.len()) {
            mark(&mut loaded, load.iter().copied());
        }
        if let Some((weight, volumes)) = self.weight.as_ref().zip(weighing.as_deref()) {
            weight
                .all_on(volumes)
                .for_each(|one| mark(&mut loaded, weight::forces(one)));
        }
        if let Some(vibration) = &self.vibration {
            let mut carries = try_vec(false, density.len())?;
            vibration.mark(&mut carries);
            for (to, _) in loaded
                .as_chunks_mut::<3>()
                .0
                .iter_mut()
                .zip(carries)
                .filter(|(_, carries)| *carries)
            {
                *to = [1.0; 3];
            }
            // Where nothing acts, all of it swings.
            if loaded.iter().all(|f| *f == 0.0) {
                loaded.fill(1.0);
            }
        }
        let volumes = self.on.solid_volumes(&density, level, &loaded)?;
        if !volumes.of_nodes.iter().any(|v| *v > 0.0) {
            return Err(JobError::BadInput(
                "the solid part does not join a load with a support".into(),
            ));
        }
        self.placed = None;
        self.evaluated = Evaluated::None;
        self.physical = density;
        for ((rho, share), idle) in self.physical.iter_mut().zip(self.on.volume_shares()).zip(&volumes.idle) {
            *rho = if *share > 0.0 && !idle { *rho } else { 0.0 };
        }
        let pieces = self.search.as_ref().map_or(self.state.contact.len(), |s| s.holds.len());
        if pieces > 0 {
            self.search = Some(Search {
                holds: try_vec(true, pieces)?,
                settled: vec![false; self.loads()],
                rounds: 0,
            });
            self.find_contacts(cx, weighing.as_deref())?;
        }
        self.placed = Some(Finished {
            level,
            load: None,
            weighing,
        });
        Ok(volumes)
    }

    /// The displacement of the part from [`Optimization::place_density`] or of the design from [`Optimization::evaluate`],
    /// whichever came later, under `force`, three values per node, in place of its loads. It is linear in the force: the contacts that hold under the load `number` hold here as well. `None` if the
    /// supports do not hold the part against it, which nobody asks of a force `in_balance` with itself: however little it moves the part,
    /// what it does to the void counts for nothing. Nor is it asked of a design, which is still half void.
    pub fn displace(
        &mut self,
        cx: &Context<'_>,
        number: usize,
        force: &[f64],
        in_balance: bool,
    ) -> Result<Option<Vec<f64>>, JobError> {
        self.stand_ready(cx, number, force)?;
        let mut displacement = try_vec(0.0, force.len())?;
        match self.on.solve(cx, TOLERANCE, force, &mut displacement) {
            Err(JobError::NotConverged { .. }) => return Ok(None),
            solved => solved?,
        };
        if in_balance || self.placed.is_none() {
            return Ok(Some(displacement));
        }
        let work = dot(cx.pool, force, &displacement);
        Ok(self.is_held(cx, &displacement, work)?.then_some(displacement))
    }

    /// The same in a fraction of the time, for a method that improves on it: the displacement under `force` without what is
    /// `left`. About `tolerance` of the displacement is missing, with a `tolerance` of 1 what a single step of the solver leaves; the forces left
    /// can be larger than `force`. Does not ask whether the supports hold the part: `None` only if there is no solution.
    pub fn displace_roughly(
        &mut self,
        cx: &Context<'_>,
        number: usize,
        force: &[f64],
        tolerance: f64,
    ) -> Result<Option<Rough>, JobError> {
        if !(tolerance > 0.0 && tolerance <= 1.0) {
            return Err(JobError::BadInput(format!(
                "the tolerance has to be above 0 and at most 1, not {tolerance}"
            )));
        }
        self.stand_ready(cx, number, force)?;
        let (mut displacement, mut left) = (try_vec(0.0, force.len())?, try_vec(0.0, force.len())?);
        match self
            .on
            .solve_roughly(cx, tolerance, force, &mut displacement, &mut left)
        {
            Err(JobError::NotConverged { .. }) => Ok(None),
            solved => solved.map(|()| Some(Rough { displacement, left })),
        }
    }

    /// Whether the supports hold the part with a movement `u` of this energy, and the void does not stand in for material that is missing
    pub(crate) fn is_held(&self, cx: &Context<'_>, u: &[f64], energy: f64) -> Result<bool, JobError> {
        Ok(self.on.void_energy(cx, u)? <= MOST_IN_VOID * energy)
    }

    /// Whether the supports hold the finished part under the load `number` with a movement `u` that is 0 beside it. `energy`: with the void around
    /// it moving along as it likes, twice
    pub(crate) fn is_carried(
        &mut self,
        cx: &Context<'_>,
        number: usize,
        u: &[f64],
        energy: f64,
    ) -> Result<bool, JobError> {
        self.take_up(cx, number)?;
        let mut force = try_vec(0.0, u.len())?;
        self.on.multiply(cx, u, &mut force);
        let by_part = dot(cx.pool, u, &force) - self.on.void_energy(cx, u)?;
        Ok(energy - by_part <= MOST_IN_VOID * energy)
    }

    /// Checks `force` as well.
    fn stand_ready(&mut self, cx: &Context<'_>, number: usize, force: &[f64]) -> Result<(), JobError> {
        let numbers = self.loads() + self.kinds.len();
        if self.placed.is_none() {
            self.check_evaluated()?;
        }
        if force.len() != 3 * self.physical.len() || !force.iter().all(|f| f.is_finite()) || number >= numbers {
            return Err(JobError::BadInput(
                "a force needs three values for each node, and one of the loads".into(),
            ));
        }
        self.take_up(cx, number)
    }
}

/// The strain where less than half of each eighth of a cell at a node lies in the part says nothing about the stress: it
/// grows without a limit as the sliver gets thinner.
fn spare_slivers(problem: &mut Problem, grid: &Grid, inside: &[[f32; 8]]) -> Result<(), JobError> {
    let mut filled = try_vec(false, grid.node_count())?;
    for (cell, eighths) in inside.iter().enumerate() {
        for (node, share) in corners(grid.cells, cell).into_iter().zip(eighths) {
            filled[node] |= *share >= 0.5;
        }
    }
    if problem.spared.is_empty() {
        problem.spared = try_vec(false, grid.node_count())?;
    }
    for (spared, filled) in problem.spared.iter_mut().zip(filled) {
        *spared |= !filled;
    }
    Ok(())
}

/// Refuses solid zones that alone need more than the volume allowed. `share` is the volume of a cell, `whole` that of the part unless it is the
/// sum of them.
fn check_solid(
    zones: &[Zone],
    share: impl Fn(usize) -> f64,
    whole: Option<f64>,
    parameters: &Parameters,
) -> Result<(), JobError> {
    let volume = |of: &dyn Fn(Zone) -> bool| (0..zones.len()).filter(|c| of(zones[*c])).map(&share).sum::<f64>();
    let whole = whole.unwrap_or_else(|| volume(&|_| true));
    check_solid_share(volume(&|zone| zone == Zone::Solid) / whole, parameters)
}

/// `solid` is the share of the volume in solid zones.
fn check_solid_share(solid: f64, parameters: &Parameters) -> Result<(), JobError> {
    // The margin is for rounding only.
    if solid > parameters.volume_fraction * (1.0 + 1e-9) {
        return Err(JobError::BadInput(format!(
            "the solid zones alone fill {:.2} % of the volume, but only {:.2} % may be filled: allow more material or make the solid zones smaller",
            100.0 * solid,
            100.0 * parameters.volume_fraction
        )));
    }
    Ok(())
}

fn check_shares(inside: &[[f32; 8]], grid: &Grid) -> Result<(), JobError> {
    if inside.len() != grid.cell_count() {
        return Err(JobError::BadInput("the shares of the cells do not fit the grid".into()));
    }
    if !inside.iter().flatten().all(|share| (0.0..=1.0).contains(share)) {
        return Err(JobError::BadInput("the share of a cell must be between 0 and 1".into()));
    }
    Ok(())
}

/// That of the load `n` in the list for all. The [kinds](Optimization::kinds) of movements after them have that of the first load.
fn contact_of(contact: &[bool], loads: usize, n: usize) -> &[bool] {
    let own = contact.len() / loads;
    let n = if n < loads { n } else { 0 };
    &contact[own * n..own * (n + 1)]
}

fn check_saved(
    from: Option<&State>,
    cells: usize,
    nodes: usize,
    problem: &Problem,
    parameters: &Parameters,
) -> Result<(), JobError> {
    let of_loads = [parameters.max_displacement, parameters.max_stress];
    let of_loads = of_loads.iter().flatten().count();
    let of_swing = usize::from(parameters.least_frequency.is_some());
    let limited = of_loads + of_swing > 0;
    let loads = problem.load.len() / (3 * nodes);
    let contacts = problem.contacts.len() * loads;
    let has_goal = !problem.output.is_empty() || limited;
    // By the method of moving asymptotes after its first iteration
    let goals = if problem.worst && !limited && problem.swinging.is_none() {
        problem.weights.len().max(1)
    } else {
        1
    };
    let moves = has_goal || problem.weighs() || goals > 1 || problem.swinging.is_some();
    let is_kept = |iterations, asymptotes: &[f64]| {
        if iterations == 0 || !moves {
            return asymptotes.is_empty();
        }
        // For load cases with a limited stress versions up to 1.10.0 went on from a run for another goal.
        if parameters.max_stress.is_some() && asymptotes.is_empty() {
            return true;
        }
        let arrays = asymptotes.len() / cells;
        asymptotes.len().is_multiple_of(cells)
            && (arrays == asymptotes::KEPT_ARRAYS || (!has_goal && arrays == asymptotes::kept_if_fitted(goals)))
            && asymptotes::enclose(asymptotes, cells)
    };
    if let Some(State {
        design,
        iterations,
        beta,
        contact,
        asymptotes,
        finished,
    }) = from
        && (design.len() != cells
            || !is_kept(*iterations, asymptotes)
            || !asymptotes.iter().all(|x| x.is_finite())
            || !(contact.len() == contacts || contact.is_empty())
            || !design.iter().all(|x| (0.0..=1.0).contains(x))
            || !(beta.is_finite() && *beta >= 1.0)
            || !(finished.len() == of_loads * loads + of_swing || finished.is_empty())
            || !finished.iter().all(|x| x.is_finite() && *x != 0.0))
    {
        return Err(JobError::BadInput("the saved design does not fit this problem".into()));
    }
    Ok(())
}

impl Job for Optimization {
    /// One iteration, or first a few steps that find which contacts hold and where a light part starts; [`Status::Done`] once the run
    /// has converged or reached its limit, where a step does no iteration. After an error, a cancel included, the run
    /// cannot go on, but [`Optimization::state`] still holds the last finished iteration.
    fn step(&mut self, cx: &Context<'_>) -> Result<Status, JobError> {
        cx.check_cancelled()?;
        if self.weights.is_empty() {
            return Err(JobError::BadInput(
                "an optimization for several loads needs a weight for each".into(),
            ));
        }
        self.hide_kept();
        if let Some(search) = self.search.take() {
            if search.rounds == 0 {
                self.find_physical(cx, self.state.beta)?;
            }
            self.search = self.find_contact(cx, search, None)?;
            return Ok(Status::Running);
        }
        if self.state.iterations >= self.parameters.max_iterations {
            if self.physical.is_empty() {
                self.find_physical(cx, self.state.beta)?;
            }
            return Ok(Status::Done);
        }
        let is_loaded = self.directions.is_some() || self.vibration.is_some() || self.load.iter().any(|f| *f != 0.0);
        if !is_loaded && !self.zones.contains(&Zone::Solid) {
            return Err(JobError::BadInput(
                "the part has nothing to carry but its own weight, so the best one is none: add a force or a zone that stays solid"
                    .into(),
            ));
        }
        if self.lightest.as_ref().is_some_and(|l| !l.started) {
            self.start_light(cx)?;
            return Ok(Status::Running);
        }
        let Parameters {
            beta_interval,
            beta_max,
            ..
        } = self.parameters;
        let number = self.state.iterations + 1;
        // The state changes at the end only, so that it holds after a cancel as well.
        let mut beta = self.state.beta;
        if number.is_multiple_of(beta_interval) && beta < beta_max {
            beta *= 2.0;
        }
        let asked = match &self.lightest {
            Some(lightest) if lightest.of_loads.is_empty() => Asked::Value,
            None if self.vibration.is_some() => Asked::Value,
            Some(_) => Asked::Product,
            None if self.worst => Asked::Weighted,
            None => Asked::Mean,
        };
        let mut analysis = self.analyze(cx, beta, asked)?;
        if !self.orbits.is_empty() {
            for (_, change) in analysis.compliances.iter_mut().filter(|(_, change)| !change.is_empty()) {
                average(&self.orbits, change)?;
            }
            if let Some(swung) = &mut analysis.swung {
                average(&self.orbits, &mut swung.change)?;
            }
            average(&self.orbits, &mut analysis.volume_change)?;
            if let Some((_, change)) = &mut analysis.movement {
                average(&self.orbits, change)?;
            }
            for (_, change) in &mut analysis.largest {
                average(&self.orbits, change)?;
            }
        }
        let finished = self.follow_finished(cx, number, beta, &mut analysis.largest)?;
        let change = self.update(cx, number, beta, &mut analysis, finished.apart)?;
        if let Some(computed) = &self.computed {
            for (x, computed) in self.state.design.iter_mut().zip(computed) {
                *x = if *computed { x.max(near::LEAST) } else { 0.0 };
            }
        }
        let own = analysis.compliances.iter().zip(&self.weights);
        let worst = own.max_by(|((a, _), _), ((b, _), _)| a.total_cmp(b));
        let compliance = match worst {
            Some(((compliance, _), weight)) if self.worst => compliance / weight,
            _ => analysis.compliances[0].0,
        };
        let contact = std::mem::replace(&mut self.state.contact, analysis.contact);
        self.state.iterations = number;
        self.state.beta = beta;
        // Of the limited values of one kind
        let highest = |is_one: fn(Limit) -> bool| {
            let (values, lightest) = (finished.values.as_ref()?, self.lightest.as_ref()?);
            let all = values.iter().zip(lightest.limits(self.loads()));
            let own = all.filter(|(_, limit)| is_one(*limit)).map(|(value, _)| *value);
            own.reduce(|a, b| if b > a { b } else { a })
        };
        let iteration = Iteration {
            number,
            compliance: self.copies * compliance,
            output: analysis.movement.map(|(output, _)| self.copies * output),
            displacement: highest(|limit| matches!(limit, Limit::Displacement(_))),
            stress: highest(|limit| matches!(limit, Limit::Stress(_))),
            frequency: analysis.slowest.map(frequency_of),
            finished_frequency: highest(|limit| matches!(limit, Limit::Swing(_))).map(frequency_of),
            volume: analysis.volume,
            change,
            beta,
            solver_iterations: analysis.solver_iterations,
        };
        self.last = Some(iteration);
        self.converged = self.rests(change, beta, &finished);
        if finished.is_measured {
            self.consider(iteration, contact)?;
        }
        Ok(if self.converged || number >= self.parameters.max_iterations {
            Status::Done
        } else {
            Status::Running
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::job::CancelWord;
    use crate::pool::Pool;
    use crate::problem::{Aim, Block, Condition, Contact, FaceSpring, Material, Turning, Zone};

    const PARAMETERS: Parameters = Parameters {
        volume_fraction: 0.5,
        penalty: 3.0,
        epsilon: 1e-6,
        filter_radius: 1.0,
        move_limit: 0.02,
        beta_interval: 50,
        beta_max: 128.0,
        max_iterations: 10,
        tolerance: 1e-5,
        max_compliance: None,
        max_displacement: None,
        max_stress: None,
        least_frequency: None,
        conservatism: None,
        bending_modes: false,
        solver_tolerance: None,
    };

    #[test]
    fn a_saved_design_must_fit_the_problem() {
        let grid = Grid {
            cells: [1; 3],
            size: [1.0; 3],
            origin: [0.0; 3],
        };
        let material = Material {
            young: 1.0,
            poisson: 0.0,
        };
        let mut problem = Problem::new(material, 1, 8).unwrap();
        problem.fixed[..3].fill(true);
        problem.load[23] = 1.0;
        let refusal = |design: &[f64], beta| {
            let from = State {
                design: design.to_vec(),
                iterations: 5,
                beta,
                contact: vec![],
                asymptotes: vec![],
                finished: vec![],
            };
            Optimization::on_grid(&grid, problem.clone(), PARAMETERS, Some(from)).err()
        };
        let unfit = |design, beta| refusal(design, beta).unwrap().to_string().contains("saved design");
        assert_eq!(refusal(&[0.5], 2.0), None);
        assert!(unfit(&[], 2.0));
        assert!(unfit(&[0.5, 0.5], 2.0));
        assert!(unfit(&[1.5], 2.0));
        assert!(unfit(&[f64::NAN], 2.0));
        assert!(unfit(&[0.5], 0.0));

        let mut mechanism = problem.clone();
        mechanism.output = problem.load.clone();
        let refusal = |iterations, asymptotes: &[f64], max_compliance| {
            let from = State {
                design: vec![0.5],
                iterations,
                beta: 1.0,
                contact: vec![],
                asymptotes: asymptotes.to_vec(),
                finished: vec![],
            };
            let parameters = Parameters {
                max_compliance,
                ..PARAMETERS
            };
            Optimization::on_grid(&grid, mechanism.clone(), parameters, Some(from))
                .err()
                .map_or(String::new(), |e| e.to_string())
        };
        assert_eq!(refusal(5, &[0.5, 0.5, 0.0, 1.0], Some(1.0)), "");
        assert_eq!(refusal(0, &[], Some(1.0)), "");
        assert!(refusal(5, &[], Some(1.0)).contains("saved design"));
        assert!(refusal(5, &[0.5, 0.5, f64::NAN, 1.0], Some(1.0)).contains("saved design"));
        // Not between its asymptotes, so saved by another optimizer
        assert!(refusal(5, &[0.5, 0.5, 0.5, 1.0], Some(1.0)).contains("saved design"));
        assert!(refusal(5, &[0.5, 0.5, 0.0, 0.4], Some(1.0)).contains("saved design"));
        assert!(refusal(0, &[], None).contains("needs a limit"));
    }

    /// Against differences, through projection, filter and pinned zones; the references have no zones.
    #[test]
    fn the_derivatives_hold_beside_zones() {
        check_derivatives(Part::Box, 3.0, [0.0; 3]);
    }

    #[test]
    fn the_derivatives_hold_with_cut_cells_and_springs() {
        check_derivatives(Part::Cut, 3.0, [0.0; 3]);
        check_derivatives(Part::Cut, 2.5, [0.0; 3]);
    }

    #[test]
    fn the_derivatives_hold_with_uncertain_directions() {
        check_derivatives(Part::Turning, 3.0, [0.0; 3]);
    }

    /// The stiffness of these springs follows the density on the face.
    #[test]
    fn the_derivatives_hold_with_springs_over_faces() {
        check_derivatives(Part::OnFace, 3.0, [0.0; 3]);
        check_derivatives(Part::OnFace, 2.5, [0.0; 3]);
    }

    #[test]
    fn the_derivatives_hold_with_contacts() {
        check_derivatives(Part::Touched, 3.0, [0.0; 3]);
    }

    /// The force is about as large as the others, so the derivative of the weight counts.
    #[test]
    fn the_derivatives_hold_with_weight() {
        for part in [Part::Box, Part::Turning, Part::Cut, Part::OnFace, Part::Touched] {
            check_derivatives(part, 3.0, [0.05, -0.2, 0.1]);
        }
    }

    #[derive(Clone, Copy, PartialEq)]
    enum Part {
        Box,
        /// A fixed load and two of uncertain direction.
        Turning,
        Cut,
        OnFace,
        Touched,
    }

    fn job(part: Part, penalty: f64, body_force: [f64; 3]) -> Optimization {
        let grid = Grid {
            cells: [8, 4, 3],
            size: [1.0; 3],
            origin: [0.0; 3],
        };
        let block = |min, max| vec![Block { min, max }];
        let material = Material {
            young: 100.0,
            poisson: 0.25,
        };
        let zone = |blocks, zone| Condition::Zone { blocks, zone };
        let conditions = [
            Condition::Fixed {
                blocks: block([0.0; 3], [0.0, 4.0, 3.0]),
                components: [true; 3],
            },
            Condition::Load {
                blocks: block([8.0, 0.0, 0.0], [8.0, 4.0, 3.0]),
                traction: [0.0, -1.0, 0.0],
            },
            zone(block([6.0, 0.0, 0.0], [8.0, 4.0, 3.0]), Zone::Solid),
            zone(block([2.0, 1.0, 0.0], [4.0, 3.0, 3.0]), Zone::Void),
        ];
        let mut problem = grid.problem(material, &conditions).unwrap();
        problem.body_force = vec![body_force];
        let parameters = Parameters {
            penalty,
            max_compliance: Some(1.0),
            ..PARAMETERS
        };
        // The edge at the top in the middle, along x and y
        let mut output = vec![0.0; problem.load.len()];
        for node in (0..4).map(|k| 5 + 9 * (4 + 5 * k)) {
            output[3 * node..3 * node + 2].copy_from_slice(&[0.25, -0.1]);
        }
        if part == Part::Turning {
            let spread = |nodes: std::ops::Range<usize>| {
                let one = |node| if nodes.contains(&node) { 0.1 } else { 0.0 };
                (0..grid.node_count()).map(one).collect()
            };
            let around = Aim::Around { normal: 0, angle: 60.0 };
            problem.turning = vec![
                Turning {
                    spread: spread(150..170),
                    force: [0.0, 3.0, -4.0],
                    aim: Aim::Any,
                },
                Turning {
                    spread: spread(30..45),
                    force: [0.0, 6.0, 8.0],
                    aim: around,
                },
            ];
            let parameters = Parameters {
                max_compliance: None,
                conservatism: Some(0.6),
                ..parameters
            };
            return Optimization::on_grid(&grid, problem, parameters, None).unwrap();
        }
        problem.output = output;
        if part != Part::Box {
            if part == Part::Cut {
                problem.springs = problem.fixed.iter().map(|f| if *f { 7.0 } else { 0.0 }).collect();
            } else {
                // One value for each pair of corners of a cell, 0.3 into the cells beside the void zone and before it
                let pairs = (0..8).flat_map(|i| (i..8).map(move |j| (i, j)));
                let along = |c: usize| [0.7, 0.3][c & 1];
                let across = |same: bool| if same { 1.0 / 3.0 } else { 1.0 / 6.0 };
                let mut shape = [0.0; 36];
                for (entry, (i, j)) in shape.iter_mut().zip(pairs) {
                    *entry = along(i) * along(j) * across(i & 2 == j & 2) * across(i & 4 == j & 4);
                }
                let cells = (0..grid.cell_count()).filter(|cell| [0, 1, 4].contains(&(cell % 8)));
                let spring = |cell| FaceSpring {
                    cell,
                    shape,
                    stiffness: [f64::INFINITY, 100.0, 2.0],
                };
                problem.face_springs = cells.map(spring).collect();
                if part == Part::Touched {
                    let push = [0.0, 1.0, 0.0];
                    let touched = problem
                        .face_springs
                        .iter()
                        .map(|spring| Contact { spring: *spring, push });
                    problem.contacts = touched.collect();
                    problem.face_springs.truncate(9);
                }
            }
            problem.fixed.fill(false);
            // Two rows of cells along an edge are empty, those next to them are cut.
            let inside: Vec<[f32; 8]> = (0..grid.cell_count())
                .map(|cell| match (cell / 8 % 4, cell / 32) {
                    (0, 0 | 1) => [0.0; 8],
                    (0, _) | (1, 0) => std::array::from_fn(|q| ((cell + 3 * q) % 7) as f32 / 6.0),
                    _ => [1.0; 8],
                })
                .collect();
            problem.load.iter_mut().zip(0..).for_each(|(f, i)| {
                // Nodes of the empty rows alone
                let (j, k) = (i / 27 % 5, i / 135);
                *f = if j == 0 && k <= 1 { 0.0 } else { *f };
            });
            Optimization::on_cut_grid(&grid, &inside, problem, parameters, None).unwrap()
        } else {
            Optimization::on_grid(&grid, problem, parameters, None).unwrap()
        }
    }

    /// Without spread and without conservatism an uncertain direction changes nothing.
    #[test]
    fn a_direction_that_does_not_turn_is_a_fixed_load() {
        let (pool, cancel) = (Pool::new(), CancelWord::new());
        let cx = Context {
            pool: &pool,
            cancel: &cancel,
            id: 1,
        };
        let grid = Grid {
            cells: [6, 3, 2],
            size: [1.0; 3],
            origin: [0.0; 3],
        };
        let material = Material {
            young: 100.0,
            poisson: 0.25,
        };
        let held = Condition::Fixed {
            blocks: vec![Block {
                min: [0.0; 3],
                max: [0.0, 3.0, 2.0],
            }],
            components: [true; 3],
        };
        let mut problem = grid.problem(material, &[held]).unwrap();
        let force = [3.0, -4.0, 0.0];
        let spread: Vec<f64> = (0..grid.node_count())
            .map(|n| if n % 7 == 6 { 0.1 } else { 0.0 })
            .collect();
        problem.load[3 * 5 + 2] = 2.0;
        let mut load: Vec<f64> = spread.iter().flat_map(|s| force.map(|f| f * s)).collect();
        load.iter_mut().zip(&problem.load).for_each(|(to, f)| *to += f);
        let compliance = |problem: Problem, conservatism| {
            let parameters = Parameters {
                conservatism,
                ..PARAMETERS
            };
            let mut job = Optimization::on_grid(&grid, problem, parameters, None).unwrap();
            job.step(&cx).unwrap();
            assert!(job.load.iter().zip(&load).all(|(a, b)| (a - b).abs() < 1e-15));
            job.last().unwrap().compliance
        };
        let mut fixed = problem.clone();
        fixed.load = load.clone();
        let expected = compliance(fixed, None);
        for conservatism in [0.0, 1.0] {
            problem.turning = vec![Turning {
                spread: spread.clone(),
                force,
                aim: Aim::Around { normal: 2, angle: 0.0 },
            }];
            let found = compliance(problem.clone(), Some(conservatism));
            assert!((found / expected - 1.0).abs() < 1e-9, "{found} {expected}");
        }
    }

    #[test]
    fn a_contact_that_never_settles_is_refused() {
        let mut job = job(Part::Touched, 3.0, [0.0; 3]);
        let (pool, cancel) = (Pool::new(), CancelWord::new());
        let cx = Context {
            pool: &pool,
            cancel: &cancel,
            id: 1,
        };
        job.find_physical(&cx, 1.0).unwrap();
        job.search.as_mut().unwrap().rounds = MOST_ROUNDS - 1;
        let message = job.step(&cx).unwrap_err().to_string();
        assert!(message.contains("still changes after 20 rounds"), "{message}");
    }

    fn check_derivatives(part: Part, penalty: f64, body_force: [f64; 3]) {
        let mut job = job(part, penalty, body_force);
        let (pool, cancel) = (Pool::new(), CancelWord::new());
        let cx = Context {
            pool: &pool,
            cancel: &cancel,
            id: 1,
        };
        if matches!(part, Part::OnFace | Part::Touched) {
            for (cell, x) in job.state.design.iter_mut().enumerate().filter(|(_, x)| **x == 0.5) {
                *x = 0.3 + 0.4 * (cell * 31 % 17) as f64 / 16.0;
            }
        }
        let some: Vec<bool> = (0..job.search.as_ref().map_or(0, |s| s.holds.len()))
            .map(|i| i % 3 == 0)
            .collect();
        job.on.set_contact(&some);
        let start = job.state.design.clone();
        let direction: Vec<f64> = (0..start.len()).map(|i| (i * 7919 % 101) as f64 / 101.0).collect();
        let slope = |change: &[f64]| change.iter().zip(&direction).map(|(a, b)| a * b).sum::<f64>();
        let at = job.analyze(&cx, 4.0, Asked::Mean).unwrap();
        let mut moved = |step: f64| {
            job.state.design = start.iter().zip(&direction).map(|(x, d)| x + step * d).collect();
            let result = job.analyze(&cx, 4.0, Asked::Mean).unwrap();
            (result.compliances[0].0, result.volume, result.movement.map(|m| m.0))
        };
        let (more, less) = (moved(1e-4), moved(-1e-4));
        let mut all = vec![
            (slope(&at.compliances[0].1), more.0, less.0),
            (slope(&at.volume_change), more.1, less.1),
        ];
        if let (Some((_, change)), Some(more), Some(less)) = (at.movement, more.2, less.2) {
            all.push((slope(&change), more, less));
        }
        for (slope, more, less) in all {
            let difference = (more - less) / 2e-4;
            assert!((slope / difference - 1.0).abs() < 1e-5, "{slope} {difference}");
        }
    }

    #[test]
    fn bending_modes_are_refused_for_cubes() {
        let grid = Grid {
            cells: [2, 1, 1],
            size: [1.0; 3],
            origin: [0.0; 3],
        };
        let material = Material {
            young: 1.0,
            poisson: 0.3,
        };
        let refusal = |bending_modes| {
            let mut problem = Problem::new(material, 2, grid.node_count()).unwrap();
            problem.fixed[..3].fill(true);
            problem.load[5] = 1.0;
            let parameters = Parameters {
                bending_modes,
                ..PARAMETERS
            };
            Optimization::on_grid(&grid, problem, parameters, None)
                .err()
                .map(|e| e.to_string())
        };
        assert_eq!(refusal(false), None);
        assert!(refusal(true).unwrap().contains("not for cubes"));
    }

    #[test]
    fn solid_zones_above_the_target_volume_are_refused() {
        // 3 of 10 cells are solid; a target one rounding error below 0.3 counts as equal.
        let start = |size: f64, volume_fraction: f64| {
            let grid = Grid {
                cells: [10, 1, 1],
                size: [size; 3],
                origin: [0.0; 3],
            };
            let material = Material {
                young: 1.0,
                poisson: 0.0,
            };
            let mut problem = Problem::new(material, 10, grid.node_count()).unwrap();
            problem.fixed[..3].fill(true);
            problem.load[5] = 1.0;
            problem.zones[7..].fill(Zone::Solid);
            problem.zones[0] = Zone::Void;
            let parameters = Parameters {
                volume_fraction,
                ..PARAMETERS
            };
            Optimization::on_grid(&grid, problem, parameters, None)
                .err()
                .map(|e| e.to_string())
        };
        for size in [1e-3, 1.0, 1e3] {
            assert_eq!(
                (start(size, 0.3), start(size, 0.3 * (1.0 - 1e-15)), start(size, 0.31)),
                (None, None, None)
            );
            let refusal = start(size, 0.299).unwrap();
            assert!(refusal.contains("30.00 %") && refusal.contains("29.90 %"), "{refusal}");
        }
    }
}
