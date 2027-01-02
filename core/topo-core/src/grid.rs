//! A box of equal cells: the operator needs no matrix, and the coarser grids come from halving the cells.

mod card;
mod coarsen;
mod elasticity;
mod filter;
mod layout;
mod multigrid;
mod others;
mod plane;
mod solid;
mod stencil;
pub mod stress_forces;
#[cfg(test)]
mod tests;

use crate::accelerator::Accelerator;
use crate::discretization::{Discretization, Grid, StressMean, VOID, Volumes, number, place, stiffness_above};
use crate::faces::{Face, Layers, Place};
use crate::gradients::{Gradients, LIMIT, Preconditioner, RAISED, RAISES};
use crate::job::{Context, JobError, try_collect, try_vec};
use crate::math;
use crate::pool::Pool;
use crate::problem::{Parameters, Problem};
use crate::stress::Fit;
use crate::symmetry::{Loads, Mirrored, of_load};
use crate::vector::{change, change_by, convert, dots, slices, slices_mut, to_single};
use card::Accelerated;
use elasticity::{Density, Elasticity, FAR, NEAR, arrange, slopes};
use filter::Filter;
use layout::{EIGHT, Field, Layout};
use multigrid::{Estimate, Held, Multigrid, field};
use others::Other;
use plane::Sheet;
use std::simd::f64x4;
use std::sync::Arc;

pub struct Cubes {
    layout: Layout,
    /// K is this times the operator, which has no unit.
    stiffness: f64,
    /// By the unit of length.
    shear: f64,
    /// By the longest edge.
    size: [f64; 3],
    edge: f64,
    poisson: f64,
    penalty: f64,
    epsilon: f64,
    elasticity: Elasticity<f64x4>,
    density: Density<f64>,
    density32: Density<f32>,
    /// For a single layer of cells whose two planes of nodes move alike
    sheet: Option<Sheet>,
    /// Whether `sheet` can solve for the current density; `None` before the first try.
    on_sheet: Option<bool>,
    multigrid: Multigrid,
    /// It has the current density.
    on_grids: bool,
    /// The graphics card has it too.
    on_card: bool,
    /// Those of the multigrid method for the design, while it has the solid part.
    estimates: Option<Vec<Estimate>>,
    held: Held<f64>,
    layers: Layers,
    filter: Filter,
    filtered: Vec<f64>,
    shares: Vec<f64>,
    /// Of the part, in cubed longest edges
    volume: f64,
    /// As [`Problem::weightless`]
    weightless: Vec<usize>,
    /// The axes at whose end the grid is mirrored, as only half of the whole is computed: under the present load…
    mirrored: Mirrored,
    /// …and under each of them, or once for all
    by_load: Vec<Mirrored>,
    others: Vec<Other>,
    /// Whether the present density is solved for again and again under each of them, as a search for movements does
    keeps_grids: bool,
    gradients: Gradients<3>,
    r32: Field<f32>,
    accelerator: Option<Accelerated>,
}

/// Iterations of a single layer of cells. Three are usual; with many more the coarser grids are faster.
const MOST_ON_SHEET: usize = 30;
/// How far the work of the loads may be from that of the forces in the part. Usually it is about 1e-9.
const WORK: f64 = 1e-3;

pub fn corners(cells: [usize; 3], cell: usize) -> [usize; 8] {
    let [i, j, k] = place(cells, cell);
    std::array::from_fn(|c| number(cells.map(|n| n + 1), [i + (c & 1), j + (c >> 1 & 1), k + (c >> 2)]))
}

/// Which nodes belong to a cell of the part.
pub fn nodes_of(grid: &Grid, part: &[f64]) -> Result<Vec<bool>, JobError> {
    let mut nodes = try_vec(false, grid.node_count())?;
    for cell in (0..part.len()).filter(|c| part[*c] > 0.0) {
        for node in corners(grid.cells, cell) {
            nodes[node] = true;
        }
    }
    Ok(nodes)
}

pub fn shares_of_cells(inside: &[[f32; 8]]) -> Result<Vec<f64>, JobError> {
    let mut shares = try_vec(0.0, inside.len())?;
    for (share, eighths) in shares.iter_mut().zip(inside) {
        *share = eighths.iter().map(|x| f64::from(*x)).sum::<f64>() / 8.0;
    }
    Ok(shares)
}

/// Whether a mirror plane across the axis `across` holds its nodes along `along`. With the loads kept they cannot leave it,
/// with the loads reversed they cannot move within it.
fn holds(like: Loads, across: usize, along: usize) -> bool {
    (across == along) == (like == Loads::Kept)
}

/// With a place for every block of cells that has a part or a spring over a face.
fn around_part(cells: [usize; 3], inside: &[[f32; 8]], problem: &Problem) -> Result<Layout, JobError> {
    let [nx, ny, nz] = cells;
    let blocks = [nx.div_ceil(EIGHT), ny, nz];
    let mut filled = try_vec(false, blocks.iter().product())?;
    let springs = problem.contacts.iter().map(|contact| &contact.spring);
    let sprung = problem.face_springs.iter().chain(springs).map(|spring| spring.cell);
    for cell in (0..inside.len()).filter(|cell| inside[*cell] != [0.0; 8]).chain(sprung) {
        let [i, j, k] = place(cells, cell);
        filled[number(blocks, [i / EIGHT, j, k])] = true;
    }
    Layout::of_blocks(cells, |block| filled[number(blocks, block)])
}

impl Cubes {
    /// `inside`: the shares of the eighths of each cell that lie in the part; `None` for a full box. `whole`: the volume of the part in cells, if
    /// `inside` has only some of it. `by_load`: how the
    /// grid goes on beyond its end, for each load or once for all.
    pub fn new(
        grid: &Grid,
        inside: Option<&[[f32; 8]]>,
        whole: Option<f64>,
        problem: &Problem,
        parameters: &Parameters,
        by_load: &[Mirrored],
    ) -> Result<Self, JobError> {
        let layout = match inside {
            Some(inside) => around_part(grid.cells, inside, problem)?,
            None => Layout::new(grid.cells)?,
        };
        Self::on_layout(layout, grid, inside, whole, problem, parameters, by_load)
    }

    fn on_layout(
        layout: Layout,
        grid: &Grid,
        inside: Option<&[[f32; 8]]>,
        whole: Option<f64>,
        problem: &Problem,
        parameters: &Parameters,
        by_load: &[Mirrored],
    ) -> Result<Self, JobError> {
        let edge = grid.size.into_iter().fold(0.0, |a, b| if b > a { b } else { a });
        let size = grid.size.map(|h| h / edge);
        let poisson = problem.material.poisson;

        let stiffness = problem.material.young * edge;
        let part = inside.map(shares_of_cells).transpose()?.unwrap_or_default();
        // Each cell gives an eighth of its volume to each corner.
        let mut shares = try_vec(0.0, grid.node_count())?;
        let volume = |cell: usize| part.get(cell).copied().unwrap_or(1.0);
        for cell in 0..grid.cell_count() {
            for node in corners(grid.cells, cell) {
                shares[node] += volume(cell);
            }
        }
        let total = 8.0 * whole.unwrap_or_else(|| (0..grid.cell_count()).map(volume).sum());
        shares.iter_mut().for_each(|share| *share /= total);

        let on = |cell: usize| {
            let cell = place(layout.cells, cell);
            let nodes = std::array::from_fn(|c| {
                layout.node(cell[0] + (c & 1), cell[1] + (c >> 1 & 1), cell[2] + (c >> 2)) as u32
            });
            Place { cell, nodes, edge }
        };
        let (layers, faces) = Layers::new(problem, parameters, edge, on)?;
        let count = grid.cells.map(|c| c + 1);
        let held_as = |mirrored: &Mirrored| -> Result<Held<f64>, JobError> {
            let by_plane = |node: usize, c: usize| {
                let at = place(count, node);
                (0..3).any(|d| at[d] + 1 == count[d] && mirrored[d].is_some_and(|like| holds(like, d, c)))
            };
            let is_fixed =
                |node: usize, c: usize| problem.fixed[3 * node + c] || shares[node] == 0.0 || by_plane(node, c);
            let mut fixed: [Vec<u32>; 3] = Default::default();
            for (c, fixed) in fixed.iter_mut().enumerate() {
                // Beside a part these are most nodes of the grid.
                *fixed = try_vec(0, layout.nodes().filter(|(node, _)| is_fixed(*node, c)).count())?;
                let places = layout.nodes().filter(|(node, _)| is_fixed(*node, c));
                fixed
                    .iter_mut()
                    .zip(places)
                    .for_each(|(to, (_, place))| *to = place as u32);
            }
            let mut springs: [Vec<(u32, f64)>; 3] = Default::default();
            for (node, place) in layout.nodes() {
                for (c, springs) in springs.iter_mut().enumerate() {
                    let spring = problem.springs.get(3 * node + c).map_or(0.0, |k| k / stiffness);
                    if spring > 0.0 && !is_fixed(node, c) {
                        springs.push((place as u32, spring));
                    }
                }
            }
            Ok(Held {
                fixed: Arc::new(fixed),
                springs,
                faces: try_collect(faces.iter().cloned())?,
            })
        };
        let mirrored = by_load[0];
        let held = held_as(&mirrored)?;
        let inside = Arc::new(match inside {
            Some(inside) => arrange(&layout, inside)?,
            None => vec![],
        });
        let multigrid = Multigrid::new(&layout, size, poisson, parameters.epsilon, &held, &inside)?;
        let mut others: Vec<Other> = vec![];
        for other in by_load {
            if *other != mirrored && others.iter().all(|known| known.mirrored != *other) {
                let held = held_as(other)?;
                others.push(Other {
                    mirrored: *other,
                    supports: multigrid.supports(&held, &inside)?,
                    held,
                    on_grids: false,
                });
            }
        }
        let len = layout.len;
        Ok(Self {
            stiffness,
            shear: problem.material.shear() / edge,
            size,
            edge,
            poisson,
            penalty: parameters.penalty,
            epsilon: parameters.epsilon,
            elasticity: Elasticity::new(size, poisson, parameters.epsilon),
            density: Density {
                nodal: try_vec(0.0, len)?,
                stored: vec![],
                inside: inside.clone(),
            },
            density32: Density {
                nodal: try_vec(0.0, len)?,
                stored: vec![],
                inside: inside.clone(),
            },
            sheet: Sheet::new(&layout, size, poisson, &held, &inside),
            on_sheet: None,
            on_grids: false,
            on_card: false,
            multigrid,
            estimates: None,
            held,
            layers,
            filter: Filter::new(
                layout.clone(),
                size,
                parameters.filter_radius / edge,
                Some(&part[..]).filter(|p| !p.is_empty()),
            )?,
            filtered: try_vec(0.0, len)?,
            shares,
            volume: total / 8.0 * size[0] * size[1] * size[2],
            weightless: try_collect(problem.weightless.iter().copied())?,
            mirrored,
            by_load: by_load.to_vec(),
            others,
            // Behind those for the loads come those for the kinds of movements.
            keeps_grids: problem.turning.is_empty() && by_load.len() > problem.load.len() / (3 * grid.node_count()),
            gradients: Gradients::new(len)?,
            r32: field(0.0, len)?,
            accelerator: None,
            layout,
        })
    }

    /// `stiffness` is as in [`Elasticity::store_stiffness`]; without it, it comes from the third power.
    fn update(
        &mut self,
        cx: &Context<'_>,
        physical: &[f64],
        stiffness: Option<&(dyn Fn(f64, f64) -> f64 + Sync)>,
    ) -> Result<(), JobError> {
        let (pool, layout) = (cx.pool, &self.layout);
        layout.gather(pool, 1, 0, 1.0, physical, &mut self.density.nodal);
        convert(pool, [&self.density.nodal], [&mut self.density32.nodal], |x| x as f32);
        let stored = stiffness.map_or(0, |_| 8 * layout.cell_len);
        if self.density.stored.len() != stored {
            (self.density.stored, self.density32.stored) = (vec![], vec![]);
            self.density.stored = try_vec(0.0, stored)?;
            self.density32.stored = try_vec(0.0, stored)?;
        }
        if let Some(stiffness) = stiffness {
            self.elasticity
                .store_stiffness(pool, layout, &mut self.density, &stiffness);
            convert(pool, [&self.density.stored], [&mut self.density32.stored], |x| x as f32);
        }
        self.layers.update(&mut self.held.faces, &self.density.nodal);
        (self.on_sheet, self.on_grids) = (None, false);
        self.others.iter_mut().for_each(|other| other.on_grids = false);
        Ok(())
    }

    fn update_grids(&mut self, cx: &Context<'_>) -> Result<(), JobError> {
        let layout = &self.layout;
        if !self.on_grids {
            self.multigrid.update(cx, &self.density32, &self.held.faces)?;
            (self.on_grids, self.on_card) = (true, false);
        }
        if let Some(accelerated) = self.accelerator.as_mut().filter(|_| !self.on_card) {
            let material = (self.size, self.poisson, self.epsilon);
            let direct = self.multigrid.inverse_of_coarsest(cx.pool)?;
            accelerated.set(
                layout,
                &self.held,
                material,
                &self.density32,
                &self.multigrid.grids(),
                &direct,
            );
        }
        self.on_card = true;
        Ok(())
    }

    fn padded(&self, pool: &Pool, u: &[f64]) -> Result<Field<f64>, JobError> {
        let mut to = field(0.0, self.layout.len)?;
        for (c, to) in to.iter_mut().enumerate() {
            self.layout.gather(pool, 3, c, 1.0, u, to);
        }
        Ok(to)
    }

    /// Solves for `gradients.b`; `NotConverged` where one plane cannot stand for both.
    fn solve_on_sheet(&mut self, cx: &Context<'_>, tolerance: f64) -> Result<usize, JobError> {
        let pool = cx.pool;
        let cannot = Err(JobError::NotConverged { iterations: 0 });
        let Some(sheet) = self.sheet.as_mut().filter(|s| s.carries(&self.gradients.b)) else {
            return cannot;
        };
        let on_sheet = match self.on_sheet {
            Some(known) => known,
            None => sheet.update(cx, &self.elasticity, &self.density, &self.held.faces)?,
        };
        self.on_sheet = Some(on_sheet);
        if !on_sheet {
            return cannot;
        }
        let multiply = |u: &Field<f64>, f: &mut Field<f64>| {
            self.elasticity.apply(pool, &self.layout, &self.density, u, f);
            self.held.apply(u, f);
        };
        self.gradients.solve(
            cx,
            Preconditioner::NearlyExact,
            tolerance,
            MOST_ON_SHEET,
            multiply,
            |r, z| {
                let size = to_single(pool, slices(r), slices_mut(&mut self.r32));
                let solution = sheet.solve(pool, &self.r32);
                convert(pool, slices(solution), slices_mut(z), |z| f64::from(z) * size);
            },
        )
    }

    /// Solves for `gradients.b` from the start vector in `gradients.x`. Returns the number of iterations.
    fn solve_padded(&mut self, cx: &Context<'_>, tolerance: f64) -> Result<usize, JobError> {
        self.held.clear(&mut self.gradients.x);
        self.held.clear(&mut self.gradients.b);
        if self.sheet.is_some() {
            match self.solve_on_sheet(cx, tolerance) {
                Err(JobError::NotConverged { iterations: 0 }) => {}
                Err(JobError::NotConverged { .. }) => self.gradients.x.iter_mut().for_each(|x| x.fill(0.0)),
                done => return done,
            }
        }
        let mut done = 0;
        for _ in 0..RAISES {
            match self.solve_on_grids(cx, Preconditioner::Estimated, tolerance) {
                Err(JobError::NotConverged { iterations }) if iterations < LIMIT => done += iterations,
                solved => return Ok(done + solved?),
            }
            self.multigrid.scale_estimates(RAISED);
            self.on_grids = false;
        }
        Ok(done + self.solve_on_grids(cx, Preconditioner::Rough, tolerance)?)
    }

    fn solve_on_grids(&mut self, cx: &Context<'_>, kind: Preconditioner, tolerance: f64) -> Result<usize, JobError> {
        let pool = cx.pool;
        self.update_grids(cx)?;
        let multiply = |u: &Field<f64>, f: &mut Field<f64>| {
            self.elasticity.apply(pool, &self.layout, &self.density, u, f);
            self.held.apply(u, f);
        };
        let residual = |b: &Field<f64>, x: &Field<f64>, r: &mut Field<f64>| {
            multiply(x, r);
            change(pool, slices_mut(r), |piece, r| {
                for (r, b) in r.into_iter().zip(b) {
                    r.iter_mut().zip(&b[piece.clone()]).for_each(|(r, b)| *r = b - *r);
                }
            });
        };
        if tolerance < 1.0 {
            let Gradients { b, x, r, .. } = &mut self.gradients;
            residual(b, x, r);
        }
        if let Some(accelerated) = self.accelerator.as_mut().filter(|a| a.ready)
            && let Some(iterations) = accelerated.solve(
                cx,
                &self.layout,
                tolerance,
                &mut self.gradients,
                &mut self.r32,
                residual,
            )?
        {
            return Ok(iterations);
        }
        self.gradients.solve(cx, kind, tolerance, LIMIT, multiply, |r, z| {
            let size = to_single(pool, slices(r), slices_mut(&mut self.r32));
            let solution = self.multigrid.solve(pool, &self.density32, &self.r32);
            convert(pool, slices(solution), slices_mut(z), |z| f64::from(z) * size);
        })
    }

    /// `NotConverged` if the work of the loads differs from that of the forces in the part. In a part about a thousand times as
    /// long as thick, even rounding in double precision is no longer small compared to the resistance to bending, and the
    /// residual does not show it.
    fn check_work(&mut self, pool: &Pool, iterations: usize) -> Result<(), JobError> {
        let Gradients { b, x, r, .. } = &mut self.gradients;
        let with = |forces: &Field<f64>| dots(pool, slices(x), slices(forces));
        let loads = with(b);
        // What rounding can change in the work, where the stiffnesses are about 1 as here: 600 was the most in trials. Mostly it is
        // far too little.
        if 1000.0 * f64::EPSILON * with(x) <= WORK * loads {
            return Ok(());
        }
        self.elasticity.apply(pool, &self.layout, &self.density, x, r);
        self.held.apply(x, r);
        if (with(r) - loads).abs() <= WORK * loads {
            Ok(())
        } else {
            Err(JobError::NotConverged { iterations })
        }
    }

    fn solve_filter(&mut self, cx: &Context<'_>, x: &mut [f64]) -> Result<(), JobError> {
        self.layout.gather(cx.pool, 1, 0, 1.0, x, &mut self.filtered);
        self.filter.solve(cx, &mut self.filtered)?;
        self.layout.scatter(cx.pool, 1, 0, 1.0, &self.filtered, x, false);
        Ok(())
    }
}

impl Discretization for Cubes {
    fn cells(&self) -> usize {
        self.layout.cell_count()
    }

    fn nodes(&self) -> usize {
        self.shares.len()
    }

    fn nodes_inside(&self, inside: &dyn Fn(usize) -> bool) -> Result<Vec<bool>, JobError> {
        let mut all = try_vec(true, self.nodes())?;
        for (all, share) in all.iter_mut().zip(&self.shares) {
            *all = *share > 0.0;
        }
        for cell in (0..self.cells()).filter(|c| !inside(*c) && self.filter.weight(*c) > 0.0) {
            for node in corners(self.layout.cells, cell) {
                all[node] = false;
            }
        }
        Ok(all)
    }

    fn filter(&mut self, cx: &Context<'_>, cell: &[f64], node: &mut [f64]) -> Result<(), JobError> {
        self.filter.collect(cx.pool, cell);
        self.solve_filter(cx, node)
    }

    fn filter_transposed(
        &mut self,
        cx: &Context<'_>,
        node: &[f64],
        between: &mut [f64],
        cell: &mut [f64],
    ) -> Result<(), JobError> {
        self.layout
            .gather(cx.pool, 1, 0, 1.0, node, self.filter.right_hand_side());
        self.solve_filter(cx, between)?;
        self.filter.spread(cx.pool, &self.filtered, cell);
        Ok(())
    }

    fn set_density(&mut self, cx: &Context<'_>, physical: &[f64]) -> Result<(), JobError> {
        let (penalty, epsilon) = (self.penalty, self.epsilon);
        self.layers.solid_above = None;
        if let Some(mut estimates) = self.estimates.take() {
            self.multigrid.swap(&mut estimates);
        }
        if penalty == 3.0 {
            self.update(cx, physical, None)
        } else {
            self.update(
                cx,
                physical,
                Some(&|rho, _| epsilon + (1.0 - epsilon) * math::pow(rho, penalty)),
            )
        }
    }

    fn set_solid(&mut self, cx: &Context<'_>, physical: &[f64], level: f64) -> Result<(), JobError> {
        self.layers.solid_above = Some(level);
        if self.estimates.is_none() {
            self.estimates = Some(self.multigrid.forget()?);
        }
        // A Gauss point stands for an eighth of its cell.
        self.update(
            cx,
            physical,
            Some(&|rho, range| stiffness_above(level, rho, 0.5 * range)),
        )
    }

    fn solid_volumes(&self, physical: &[f64], level: f64, load: &[f64]) -> Result<Volumes, JobError> {
        solid::volumes(self, physical, level, Some(load))
    }

    fn node_volumes(&self) -> Result<Vec<f64>, JobError> {
        solid::node_volumes(self)
    }

    fn solid_node_volumes(&self, physical: &[f64], level: f64) -> Result<Vec<f64>, JobError> {
        Ok(solid::volumes(self, physical, level, None)?.of_nodes)
    }

    fn around_bodies(&self, physical: &[f64], level: f64, at: &dyn Fn(usize) -> bool) -> Result<Vec<bool>, JobError> {
        solid::around_bodies(self, physical, level, at)
    }

    fn void_energy(&self, cx: &Context<'_>, u: &[f64]) -> Result<f64, JobError> {
        let len = self.layout.len;
        let void = Density {
            nodal: try_vec(0.0, len)?,
            stored: vec![],
            inside: self.density.inside.clone(),
        };
        let (u, mut change) = (self.padded(cx.pool, u)?, try_vec(0.0, len)?);
        let energy =
            self.elasticity
                .with_void(VOID)
                .energy(cx.pool, &self.layout, &void, 3.0, 0.0, &u, None, &mut change);
        Ok(self.stiffness * energy)
    }

    fn accelerate(&mut self, device: Box<dyn Accelerator>) {
        // It is only an offer: without memory for it the processor computes.
        let others = self.others.iter().map(|other| &other.held);
        let held: Vec<_> = std::iter::once(&self.held).chain(others).collect();
        self.accelerator = Accelerated::new(device, &self.layout, &held).ok();
        self.on_card = false;
    }

    fn release(&mut self) -> Option<Box<dyn Accelerator>> {
        self.accelerator.take().map(|accelerated| accelerated.device)
    }

    fn set_load(&mut self, number: usize) -> Result<(), JobError> {
        self.hold_as(*of_load(&self.by_load, number))
    }

    fn set_contact(&mut self, holds: &[bool]) {
        self.layers.set_contact(holds);
    }

    fn contact_forces(&self, u: &[f64]) -> Result<Vec<f64>, JobError> {
        let displacement = |face: &Face<f64>, c: usize, corner: usize| {
            let cells = self.layout.cells;
            u[3 * corners(cells, number(cells, face.cell))[corner] + c]
        };
        self.layers
            .contact_forces(&self.held.faces, &self.density.nodal, self.stiffness, displacement)
    }

    fn solve(&mut self, cx: &Context<'_>, tolerance: f64, f: &[f64], u: &mut [f64]) -> Result<usize, JobError> {
        let (pool, layout, size) = (cx.pool, self.layout.clone(), 3 * self.nodes());
        assert!(f.len() == u.len() && f.len().is_multiple_of(size));
        let mut most = 0;
        for (f, u) in f.chunks_exact(size).zip(u.chunks_exact_mut(size)) {
            // The operator has no unit: K u = f becomes K/s (s u) = f.
            for c in 0..3 {
                layout.gather(pool, 3, c, 1.0, f, &mut self.gradients.b[c]);
                layout.gather(pool, 3, c, self.stiffness, u, &mut self.gradients.x[c]);
            }
            let iterations = self.solve_padded(cx, tolerance)?;
            self.check_work(pool, iterations)?;
            most = most.max(iterations);
            for (c, x) in self.gradients.x.iter().enumerate() {
                layout.scatter(pool, 3, c, 1.0 / self.stiffness, x, u, false);
            }
        }
        Ok(most)
    }

    fn solve_roughly(
        &mut self,
        cx: &Context<'_>,
        tolerance: f64,
        f: &[f64],
        u: &mut [f64],
        left: &mut [f64],
    ) -> Result<(), JobError> {
        let (pool, layout) = (cx.pool, self.layout.clone());
        for c in 0..3 {
            layout.gather(pool, 3, c, 1.0, f, &mut self.gradients.b[c]);
            self.gradients.x[c].fill(0.0);
        }
        self.solve_padded(cx, tolerance)?;
        // Not every way to solve keeps the residual of its last step.
        let Gradients { b, x, r, .. } = &mut self.gradients;
        self.elasticity.apply(pool, &layout, &self.density, x, r);
        self.held.apply(x, r);
        for c in 0..3 {
            layout.scatter(pool, 3, c, 1.0 / self.stiffness, &x[c], u, false);
            layout.scatter(pool, 3, c, 1.0, &b[c], left, false);
            layout.scatter(pool, 3, c, -1.0, &r[c], left, true);
        }
        Ok(())
    }

    fn multiply(&mut self, cx: &Context<'_>, u: &[f64], f: &mut [f64]) {
        let (pool, layout) = (cx.pool, self.layout.clone());
        let Gradients { x, r, .. } = &mut self.gradients;
        for (c, x) in x.iter_mut().enumerate() {
            layout.gather(pool, 3, c, self.stiffness, u, x);
        }
        self.elasticity.apply(pool, &layout, &self.density, x, r);
        self.held.apply(x, r);
        for (c, r) in r.iter().enumerate() {
            layout.scatter(pool, 3, c, 1.0, r, f, false);
        }
    }

    fn add_energy(
        &self,
        cx: &Context<'_>,
        weight: f64,
        u: &[f64],
        v: &[f64],
        derivative: &mut [f64],
    ) -> Result<f64, JobError> {
        let (pool, layout) = (cx.pool, &self.layout);
        let first = self.padded(pool, u)?;
        let second = if std::ptr::eq(u, v) {
            None
        } else {
            Some(self.padded(pool, v)?)
        };
        let mut change = try_vec(0.0, layout.len)?;
        let mut energy = self.elasticity.energy(
            pool,
            layout,
            &self.density,
            self.penalty,
            weight * self.stiffness,
            &first,
            second.as_ref(),
            &mut change,
        );
        let second = second.as_ref().unwrap_or(&first);
        self.layers.add_energy(
            &self.held.faces,
            &self.density.nodal,
            weight * self.stiffness,
            [&|c, n| first[c][n], &|c, n| second[c][n]],
            &mut energy,
            |node, part| change[node] += part,
        );
        layout.scatter(pool, 1, 0, 1.0, &change, derivative, true);
        Ok(self.stiffness * energy)
    }

    fn von_mises(&self, cx: &Context<'_>, u: &[f64], to: &mut [f64]) -> Result<(), JobError> {
        assert!(u.len() == 3 * self.nodes() && to.len() == self.nodes());
        let (layout, size, mirrored) = (&self.layout, self.size, self.mirrored);
        let (elasticity, density, shear) = (&self.elasticity, &self.density, self.shear);
        let slopes: [_; 8] = std::array::from_fn(|q| slopes(size, q));
        let count = layout.cells.map(|c| c + 1);
        change_by(cx.pool, 256, 1, [to], |piece, [to]| {
            if cx.check_cancelled().is_err() {
                return;
            }
            for (node, to) in piece.zip(to) {
                let at = place(count, node);
                let mut fit = Fit::default();
                // The node is the opposite corner of each cell beside it.
                for side in 0..8 {
                    let mut cell: [usize; 3] = std::array::from_fn(|d| (at[d] + (side >> d & 1)).wrapping_sub(1));
                    // Beyond a mirror lies the image of the cell before it.
                    let image: [bool; 3] = std::array::from_fn(|d| mirrored[d].is_some() && cell[d] == layout.cells[d]);
                    (0..3).filter(|d| image[*d]).for_each(|d| cell[d] -= 1);
                    let reversed = (0..3).filter(|d| image[*d] && mirrored[*d] == Some(Loads::Reversed));
                    let reversed = reversed.count() % 2 == 1;
                    if (0..3).any(|d| cell[d] >= layout.cells[d]) {
                        continue;
                    }
                    let [i, j, k] = cell;
                    let lane = i % 4;
                    let Some(beam) = layout.beam(i - lane, j, k) else {
                        continue;
                    };
                    let stiffness = elasticity.stiffness(layout, density, &beam);
                    let nodes = corners(layout.cells, number(layout.cells, cell));
                    for (q, slopes) in slopes.iter().enumerate() {
                        let mut slope = [[0.0; 3]; 3];
                        for (node, along) in nodes.iter().zip(slopes) {
                            for (slope, u) in slope.iter_mut().zip(&u[3 * node..]) {
                                slope.iter_mut().zip(along).for_each(|(s, a)| *s += u * a);
                            }
                        }
                        let from = std::array::from_fn(|d| {
                            let along = if q >> d & 1 == 0 { FAR } else { NEAR };
                            let from = size[d] * (along - if side >> d & 1 == 0 || image[d] { 1.0 } else { 0.0 });
                            if image[d] { -from } else { from }
                        });
                        for (a, slope) in slope.iter_mut().enumerate() {
                            for (b, slope) in slope.iter_mut().enumerate() {
                                *slope = if (image[a] == image[b]) != reversed {
                                    *slope
                                } else {
                                    -*slope
                                };
                            }
                        }
                        fit.add(stiffness[q][lane], from, slope);
                    }
                }
                *to = shear * fit.von_mises();
            }
        });
        cx.check_cancelled()
    }

    fn cells_beside(&self, spared: &[bool]) -> Result<Vec<bool>, JobError> {
        let cells = self.layout.cells;
        try_collect((0..self.cells()).map(|cell| corners(cells, cell).iter().any(|node| !spared[*node])))
    }

    fn stress_mean(
        &self,
        cx: &Context<'_>,
        weights: &[f64],
        u: &[f64],
        by_u: &mut [f64],
        by_density: &mut [f64],
    ) -> Result<Option<StressMean>, JobError> {
        let (pool, layout) = (cx.pool, &self.layout);
        let u = self.padded(pool, u)?;
        let square = self.elasticity.largest_stress(pool, layout, &self.density, weights, &u);
        if !(square > 0.0 && square < f64::INFINITY) {
            return Ok(None);
        }
        let mut forces = field(0.0, layout.len)?;
        let mut change = try_vec(0.0, layout.len)?;
        let all = self.elasticity.stress_mean(
            pool,
            layout,
            &self.density,
            weights,
            square,
            &u,
            &mut forces,
            &mut change,
        );
        // Of (all)^(1/12)
        let factor = 1.0 / (12.0 * all);
        for (c, force) in forces.iter().enumerate() {
            layout.scatter(pool, 3, c, factor, force, by_u, true);
        }
        layout.scatter(pool, 1, 0, factor, &change, by_density, true);
        let largest = self.shear * square.sqrt();
        let mean = largest * math::pow(all / self.volume, 1.0 / 12.0);
        Ok(Some(StressMean { largest, mean }))
    }

    fn volume_shares(&self) -> &[f64] {
        &self.shares
    }
}
