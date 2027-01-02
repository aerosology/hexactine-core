//! A free mesh of tetrahedra, pyramids, prisms and hexahedra, also mixed: an assembled matrix, solved with algebraic
//! multigrid.

mod cells;
mod filter;
mod folded;
mod multigrid;
mod sheet;
mod solid;
mod sorted;
mod sparse;
mod stressed;
#[cfg(test)]
mod tests;

use crate::discretization::{CellKind, Discretization, Mesh, StressMean, Volumes};
use crate::faces::{Face, Layers, Place};
use crate::gradients::{Gradients, LIMIT, Preconditioner, RAISED, RAISES};
use crate::job::{Context, JobError, try_collect, try_vec};
use crate::math;
use crate::pool::{Parts, Pool};
use crate::problem::{Parameters, Problem};
use crate::stress::Fit;
use crate::symmetry::{Image, Images, of_load};
use crate::vector::{change, change_by, convert, slices, slices_mut, sum, to_single};
use cells::{Shapes, Stiffness, by_kind};
use filter::Filter;
use multigrid::{Estimates, Multigrid, Nodes, Smoothing};
use sheet::{Layer, Sheet};
use sorted::{NONE, Sorted};
pub(crate) use sparse::Groups;
use sparse::{Graph, Pattern};
use std::sync::Arc;

pub use folded::{Folded, Match, turns_of};
pub use sorted::used;

const SMOOTHING: Smoothing = Smoothing { degree: 2, range: 10.0 };

/// One value per node, three components.
type Vector = Vec<[f64; 3]>;
type Vector32 = Vec<[f32; 3]>;

/// Iterations with [`Sheet`] before giving up. Two or three are usual.
const MOST_ON_SHEET: usize = 30;

/// How the part is held, and the solvers for that
struct Supports {
    /// See [`Free::by_load`].
    number: usize,
    /// By place, components held at zero, in the frame of the place if it has one.
    held: Vec<[bool; 3]>,
    planes: Planes,
    /// For a single layer of cells; see [`Free::solve_on_sheet`].
    sheet: Option<Sheet<3>>,
    /// Set up where it is needed first, as a cancel can reach it there.
    multigrid: Option<Multigrid<3, 6>>,
    /// Whether it has the current density
    on_levels: bool,
    /// Those of the multigrid method for the design, while it has the solid part.
    estimates: Option<Estimates<3, 6>>,
}

pub struct Free {
    mesh: Sorted,
    shapes: Shapes,
    /// K is this times the matrix, which has no unit.
    stiffness: f64,
    /// By the unit of length.
    shear: f64,
    material: Stiffness,
    /// Without a common node.
    groups: Groups,
    graph: Arc<Graph>,
    /// Where the pairs of nodes of each cell start in `pairs`: node a with a, a + 1, …
    first_pair: Vec<u32>,
    /// As entries of [`Graph::half`].
    pairs: Vec<u32>,
    /// ∫ of the shape functions, for the places in [`Sorted::corners`].
    integrals: Vec<f64>,
    supports: Supports,
    /// What takes the place of `supports` under other loads
    others: Vec<Supports>,
    /// For each load, or once for all, the [`Supports::number`] of what holds the part under it
    by_load: Vec<usize>,
    /// With what they add to the diagonal of the matrix.
    springs: Vec<(u32, [f64; 3])>,
    faces: Vec<Face<f64>>,
    layers: Layers,
    filter: Filter,
    filtered: Vec<f64>,
    /// By node of the file.
    shares: Vec<f64>,
    volume: f64,
    /// As from [`solid::supported`]
    supported: Vec<[bool; 3]>,
    physical: Vec<f64>,
    matrix: Vec<[[f64; 3]; 3]>,
    /// Whether it is that of the current density and `supports`
    is_assembled: bool,
    /// In single precision, for `sheet`: the right-hand side and the solution
    single: [Vector32; 2],
    /// Three components per place.
    gradients: Gradients<1>,
}

/// About how many bytes the optimization takes on this mesh, rather too many than too few. The numbers are measured;
/// `tests/mesh_memory.rs` compares the result with what the allocator gives out.
pub fn memory(mesh: &Mesh) -> usize {
    // Nodes that no cell uses take nothing.
    let nodes = used(mesh).map_or(mesh.points.len(), |used| used.iter().filter(|used| **used).count()) as f64;
    let (mut entries, mut pyramids, mut uneven) = (2.0 * nodes, 0.0, 0.0);
    let mut rest = &mesh.nodes[..];
    for kind in &mesh.kinds {
        // Two nodes of a cell share an entry. Euler's formula gives the number of edges in the mesh; the diagonals of
        // the cells and of their sides come on top.
        entries += match kind {
            CellKind::Tetrahedron => 1.0,
            CellKind::Pyramid => 2.5,
            CellKind::Prism => 4.5,
            CellKind::Hexahedron => 12.0,
        };
        if *kind == CellKind::Pyramid {
            pyramids += 1.0;
        }
        // The coarse levels have more neighbors where the groups reach across the thin side only.
        let corners;
        (corners, rest) = rest.split_at(kind.nodes().min(rest.len()));
        let (mut shortest, mut longest) = (f64::INFINITY, 0.0f64);
        for (a, i) in corners.iter().enumerate() {
            for j in corners[..a].iter().filter(|j| *j != i) {
                let (Some(x), Some(y)) = (mesh.points.get(*i as usize), mesh.points.get(*j as usize)) else {
                    continue;
                };
                let distance = (0..3).map(|d| math::powi(x[d] - y[d], 2)).sum();
                (shortest, longest) = (shortest.min(distance), longest.max(distance));
            }
        }
        if longest > 0.0 {
            uneven += (1100.0 * ((longest / shortest).sqrt() - 2.0)).clamp(0.0, 4300.0);
        }
    }
    let uneven = uneven / mesh.kinds.len().max(1) as f64;
    ((2050.0 + uneven) * nodes + 130.0 * entries + 32.0 * mesh.nodes.len() as f64 + 450.0 * pyramids) as usize
}

fn cells_around(mesh: &Sorted) -> Result<(Vec<u32>, Vec<u32>), JobError> {
    let nodes = mesh.points.len();
    let mut first = try_vec(0u32, nodes + 1)?;
    for &n in &mesh.corners {
        first[n as usize + 1] += 1;
    }
    for i in 0..nodes {
        first[i + 1] += first[i];
    }
    let (mut around, mut next) = (try_vec(0, mesh.corners.len())?, first.clone());
    for cell in 0..mesh.cells() {
        for &n in mesh.corners(cell) {
            let at = &mut next[n as usize];
            around[*at as usize] = cell as u32;
            *at += 1;
        }
    }
    Ok((around, first))
}

fn neighbors(pool: &Pool, mesh: &Sorted) -> Result<Pattern, JobError> {
    let (around, first) = cells_around(mesh)?;
    Pattern::new(pool, mesh.points.len(), |i, to| {
        for &cell in &around[first[i] as usize..first[i + 1] as usize] {
            to.extend(mesh.corners(cell as usize));
        }
    })
}

/// The places on planes behind which the part goes on as its mirror image.
#[derive(Default)]
struct Planes {
    /// By place, sorted
    images: Vec<(u32, Vec<Image>)>,
    /// Rows are directions that replace x, y and z where a plane is oblique to these: some of them are held, the others
    /// free. By place, sorted
    frames: Vec<(u32, [[f64; 3]; 3])>,
}

impl Planes {
    /// Adds to `held` what a node on a plane cannot do: with the loads kept leave it, with the loads reversed move along
    /// it.
    fn new(planes: &[Images], place: &[u32], held: &mut [[bool; 3]]) -> Self {
        let mut own = Self::default();
        for Images { node, all } in planes {
            let place = place[*node as usize];
            let fixed = &mut held[place as usize];
            // The mean of all images of a displacement is what remains possible, so the rest of each unit vector is held.
            let mut directions: Vec<[f64; 3]> = vec![];
            let mut add = |v: [f64; 3]| {
                let v = directions.iter().fold(v, |v, d| {
                    let along: f64 = v.iter().zip(d).map(|(a, b)| a * b).sum();
                    std::array::from_fn(|c| v[c] - along * d[c])
                });
                let length = v.iter().map(|x| x * x).sum::<f64>().sqrt();
                if length > 1e-6 {
                    directions.push(v.map(|x| x / length));
                }
                directions.len()
            };
            let mut count = 0;
            for (c, is_fixed) in fixed.iter().enumerate() {
                let unit: [f64; 3] = std::array::from_fn(|d| if c == d { 1.0 } else { 0.0 });
                if *is_fixed {
                    count = add(unit);
                }
                let sum = all.iter().fold([0.0; 3], |sum: [f64; 3], image| {
                    let there = image.vector(unit);
                    std::array::from_fn(|d| sum[d] + there[d])
                });
                count = count.max(add(std::array::from_fn(|d| unit[d] - sum[d] / all.len() as f64)));
            }
            for c in 0..3 {
                add(std::array::from_fn(|d| if c == d { 1.0 } else { 0.0 }));
            }
            let along_axis = |d: &[f64; 3]| (0..3).find(|c| d[*c].abs() > 1.0 - 1e-6);
            let axes: Option<Vec<usize>> = directions[..count].iter().map(along_axis).collect();
            if count == 3 {
                *fixed = [true; 3];
            } else if let Some(axes) = axes {
                axes.into_iter().for_each(|c| fixed[c] = true);
            } else {
                *fixed = std::array::from_fn(|c| c < count);
                own.frames.push((place, [directions[0], directions[1], directions[2]]));
            }
            own.images.push((place, all.clone()));
        }
        own.images.sort_by_key(|i| i.0);
        own.frames.sort_by_key(|f| f.0);
        own
    }

    fn frame(&self, place: u32) -> Option<&[[f64; 3]; 3]> {
        let at = self.frames.binary_search_by_key(&place, |f| f.0).ok()?;
        Some(&self.frames[at].1)
    }

    /// How many each pair of nodes of a [`Layer`] has, and all of them. `None` where the nodes of a pair are not held
    /// alike.
    fn unknowns(&self, layer: &Layer, held: &[[bool; 3]]) -> Option<(usize, Vec<sheet::Unknown>)> {
        let mut all = vec![];
        for [low, high] in &layer.pairs {
            let frame = self.frame(*low);
            if held[*low as usize] != held[*high as usize] || frame != self.frame(*high) {
                return None;
            }
            // The one across the planes comes last.
            let across =
                (0..3).find(|c| frame.map_or(*c == layer.across, |f| f[*c][layer.across].abs() > 1.0 - 1e-6))?;
            all.push([((across + 1) % 3, false), ((across + 2) % 3, false), (across, true)]);
        }
        let flat = all
            .iter()
            .zip(&layer.pairs)
            .all(|(own, [low, _])| held[*low as usize][own[2].0]);
        let each = if flat { 2 } else { 3 };
        Some((each, all.iter().flat_map(|own| &own[..each]).copied().collect()))
    }

    fn images(&self, place: u32) -> &[Image] {
        match self.images.binary_search_by_key(&place, |i| i.0) {
            Ok(at) => &self.images[at].1,
            Err(_) => &[],
        }
    }
}

fn into_frame(frame: &[[f64; 3]; 3], v: [f64; 3]) -> [f64; 3] {
    frame.map(|row| row[0] * v[0] + row[1] * v[1] + row[2] * v[2])
}

fn out_of_frame(frame: &[[f64; 3]; 3], v: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|c| frame[0][c] * v[0] + frame[1][c] * v[1] + frame[2][c] * v[2])
}

impl Free {
    /// At the planes of `by_load` the part goes on as its image under each load, or under all of them if there is one entry;
    /// only this share of it is computed.
    pub fn new(
        mesh: &Mesh,
        problem: &Problem,
        parameters: &Parameters,
        by_load: &[Vec<Images>],
    ) -> Result<Self, JobError> {
        let file = mesh;
        // Without threads: this takes far less time than the first iteration.
        let pool = &Pool::new();
        let shapes = Shapes::new();
        let mesh = Sorted::new(mesh, &shapes)?;
        let nodes = mesh.points.len();
        let graph = Arc::new(Graph::new(pool, neighbors(pool, &mesh)?)?);
        let groups = Groups::new(mesh.cells(), nodes, |c| mesh.corners(c))?;

        let mut first_pair = try_vec(0, mesh.cells() + 1)?;
        let mut total = 0usize;
        for (cell, kind) in mesh.kinds.iter().enumerate() {
            total += kind.nodes() * (kind.nodes() + 1) / 2;
            first_pair[cell + 1] =
                u32::try_from(total).map_err(|_| JobError::BadInput("the mesh has too many cells".into()))?;
        }
        let mut pairs = try_vec(0, total)?;
        let mut at = pairs.iter_mut();
        for cell in 0..mesh.cells() {
            let corners = mesh.corners(cell);
            for (a, &i) in corners.iter().enumerate() {
                for (&j, pair) in corners[a..].iter().zip(&mut at) {
                    *pair = graph.half.find(i.min(j) as usize, i.max(j)) as u32;
                }
            }
        }

        let mut integrals = try_vec(0.0, mesh.corners.len())?;
        let mut values = try_vec([[0.0]], graph.half.entries())?;
        let radius = parameters.filter_radius / mesh.length;
        for cell in 0..mesh.cells() {
            let (corners, start) = (mesh.corners(cell), mesh.first[cell] as usize);
            let mut pairs = pairs[first_pair[cell] as usize..].iter();
            by_kind!(shapes, mesh.kinds[cell], |shape| {
                shape.integrals(&mesh.points, corners, &mut integrals[start..start + corners.len()]);
                shape.filter(&mesh.points, corners, radius, |a, b, value| {
                    if let Some(pair) = pairs.next() {
                        // A cell may have a node twice; then both sides of the diagonal meet in one entry.
                        let both = a != b && corners[a] == corners[b];
                        values[*pair as usize][0][0] += if both { 2.0 * value } else { value };
                    }
                });
            });
        }
        let volume: f64 = integrals.iter().sum();
        let mut shares = try_vec(0.0, mesh.place.len())?;
        for (corner, integral) in mesh.corners.iter().zip(&integrals) {
            shares[mesh.node[*corner as usize] as usize] += integral / volume;
        }
        let stiffness = problem.material.young * mesh.length;
        let sprung = problem.springs.chunks(3).filter(|k| **k != [0.0; 3]).count();
        let mut springs = try_vec((0, [0.0; 3]), sprung)?;
        springs.clear();
        if sprung > 0 {
            for (place, node) in mesh.node.iter().enumerate() {
                let own: [f64; 3] = std::array::from_fn(|c| {
                    let i = 3 * *node as usize + c;
                    if problem.fixed[i] {
                        0.0
                    } else {
                        problem.springs[i] / stiffness
                    }
                });
                if own != [0.0; 3] {
                    springs.push((place as u32, own));
                }
            }
        }
        // By number in the file: where the nodes of each cell begin, and the edge of a cube as large as it.
        let (mut first, mut edges) = (vec![], vec![]);
        if !(problem.face_springs.is_empty() && problem.contacts.is_empty()) {
            first = try_vec(0, file.kinds.len() + 1)?;
            for (cell, kind) in file.kinds.iter().enumerate() {
                first[cell + 1] = first[cell] + kind.nodes();
            }
            edges = try_vec(0.0, mesh.cells())?;
            for (i, cell) in mesh.cell.iter().enumerate() {
                let volume: f64 = integrals[mesh.first[i] as usize..mesh.first[i + 1] as usize]
                    .iter()
                    .sum();
                edges[*cell as usize] = mesh.length * math::pow(volume, 1.0 / 3.0);
            }
        }
        let place = |cell: usize| {
            let nodes = &file.nodes[first[cell]..first[cell + 1]];
            Place {
                cell: [0; 3],
                nodes: std::array::from_fn(|c| mesh.place[*nodes.get(c).unwrap_or(&nodes[0]) as usize]),
                edge: edges[cell],
            }
        };
        let (layers, faces) = Layers::new(problem, parameters, mesh.length, place)?;
        let mut held = try_vec([false; 3], nodes)?;
        for (held, node) in held.iter_mut().zip(&mesh.node) {
            *held = std::array::from_fn(|c| problem.fixed[3 * *node as usize + c]);
        }
        let supported = solid::supported(&held, &springs, &faces, &layers)?;
        let layer = Layer::new(&mesh, &graph).map(Arc::new);
        let supports_as = |number: usize, images: &[Images]| -> Result<Supports, JobError> {
            let mut held = try_collect(held.iter().copied())?;
            let planes = Planes::new(images, &mesh.place, &mut held);
            let sheet = layer.as_ref().and_then(|layer| {
                let (each, unknowns) = planes.unknowns(layer, &held)?;
                Sheet::new(layer.clone(), &graph, each, unknowns)
            });
            Ok(Supports {
                number,
                held,
                planes,
                sheet,
                multigrid: None,
                on_levels: false,
                estimates: None,
            })
        };
        let supports = supports_as(0, by_load.first().map_or(&[], |images| images))?;
        let mut others: Vec<Supports> = vec![];
        let mut numbers = vec![];
        for (number, images) in by_load.iter().enumerate() {
            let first = by_load[..number].iter().position(|known| known == images);
            numbers.push(first.unwrap_or(number));
            if number > 0 && first.is_none() {
                others.push(supports_as(number, images)?);
            }
        }
        let has_sheet = others.iter().chain([&supports]).any(|own| own.sheet.is_some());
        let of_sheet = if has_sheet { nodes } else { 0 };
        Ok(Self {
            supports,
            others,
            by_load: numbers,
            single: [try_vec([0.0; 3], of_sheet)?, try_vec([0.0; 3], of_sheet)?],
            is_assembled: false,
            stiffness,
            shear: problem.material.shear() / mesh.length,
            faces,
            layers,
            material: Stiffness::new(
                problem.material.poisson,
                parameters.epsilon,
                parameters.penalty,
                parameters.bending_modes,
            ),
            springs,
            filter: Filter::new(graph.clone(), values, layer)?,
            filtered: try_vec(0.0, nodes)?,
            physical: try_vec(0.0, nodes)?,
            matrix: try_vec([[0.0; 3]; 3], graph.half.entries())?,
            gradients: Gradients::new(3 * nodes)?,
            shapes,
            mesh,
            groups,
            graph,
            first_pair,
            pairs,
            integrals,
            shares,
            volume,
            supported,
        })
    }

    pub fn volume_of(&self, inside: impl Fn(usize) -> bool) -> f64 {
        let mesh = &self.mesh;
        let cells = (0..mesh.cells()).filter(|c| inside(mesh.cell[*c] as usize));
        let volume: f64 = cells
            .flat_map(|c| &self.integrals[mesh.first[c] as usize..mesh.first[c + 1] as usize])
            .sum();
        volume / self.volume
    }

    /// The six rigid motions of the free components, about the middle of the part.
    fn motions(&self) -> Result<Vec<[[f64; 3]; 6]>, JobError> {
        let mut motions = try_vec([[0.0; 3]; 6], self.mesh.points.len())?;
        for (place, ((motions, [x, y, z]), held)) in
            (0..).zip(motions.iter_mut().zip(&self.mesh.points).zip(&self.supports.held))
        {
            *motions = [
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
                [0.0, -z, *y],
                [*z, 0.0, -x],
                [-y, *x, 0.0],
            ];
            for motion in motions {
                if let Some(frame) = self.supports.planes.frame(place) {
                    *motion = into_frame(frame, *motion);
                }
                for (value, held) in motion.iter_mut().zip(held) {
                    *value = if *held { 0.0 } else { *value };
                }
            }
        }
        Ok(motions)
    }

    fn assemble(&mut self, pool: &Pool) {
        self.is_assembled = true;
        change(pool, [&mut self.matrix], |_, [matrix]| matrix.fill([[0.0; 3]; 3]));
        let matrix = Parts::new(&mut self.matrix);
        let mesh = &self.mesh;
        self.groups.run(pool, &|cells| {
            for cell in cells {
                let corners = mesh.corners(cell);
                let mut pairs = self.pairs[self.first_pair[cell] as usize..self.first_pair[cell + 1] as usize].iter();
                by_kind!(self.shapes, mesh.kinds[cell], |shape| {
                    shape.stiffness(&self.material, &mesh.points, corners, &self.physical, |a, b, block| {
                        let Some(pair) = pairs.next() else { return };
                        // SAFETY: an entry belongs to its two nodes, and no other item of the group touches them.
                        let to = unsafe { &mut matrix.part(*pair as usize, 1)[0] };
                        // The stored block has its row at the node with the smaller number. Of a node that the cell has
                        // twice both sides meet in one block.
                        let (i, j) = (corners[a], corners[b]);
                        for c in 0..3 {
                            for r in 0..3 {
                                if i <= j {
                                    to[c][r] += block[c][r];
                                }
                                if i > j || (i == j && a != b) {
                                    to[c][r] += block[r][c];
                                }
                            }
                        }
                    });
                });
            }
        });
        let half = &self.graph.half;
        for (node, springs) in &self.springs {
            // SAFETY: nothing else uses the matrix any more.
            let block = unsafe { &mut matrix.part(half.find(*node as usize, *node), 1)[0] };
            for (c, spring) in springs.iter().enumerate() {
                block[c][c] += spring;
            }
        }
        self.layers.update(&mut self.faces, &self.physical);
        for face in &self.faces {
            for (i, row) in face.nodes.iter().zip(&face.shape) {
                for (j, share) in face
                    .nodes
                    .iter()
                    .zip(row)
                    .filter(|(j, share)| i <= *j && **share != 0.0)
                {
                    // SAFETY: nothing else uses the matrix any more.
                    let block = unsafe { &mut matrix.part(half.find(*i as usize, *j), 1)[0] };
                    for (c, stiffness) in face.stiffness.iter().enumerate() {
                        block[c][c] += stiffness * share;
                    }
                }
            }
        }
        if !self.supports.planes.frames.is_empty() {
            for i in 0..self.supports.held.len() {
                // SAFETY: nothing else uses the matrix any more.
                let row = unsafe { matrix.part(half.row(i).start, half.row(i).len()) };
                let own = self.supports.planes.frame(i as u32);
                for (&j, block) in half.columns(i).iter().zip(row) {
                    // The block has a column for each component at `j`.
                    if let Some(frame) = own {
                        *block = block.map(|column| into_frame(frame, column));
                    }
                    if let Some(frame) = self.supports.planes.frame(j) {
                        let columns = *block;
                        *block = std::array::from_fn(|c| {
                            std::array::from_fn(|r| (0..3).map(|k| frame[c][k] * columns[k][r]).sum())
                        });
                    }
                }
            }
        }
        // A held component keeps only its entry on the diagonal.
        for (i, held) in self.supports.held.iter().enumerate() {
            // SAFETY: nothing else uses the matrix any more.
            let row = unsafe { matrix.part(half.row(i).start, half.row(i).len()) };
            for (&j, block) in half.columns(i).iter().zip(row) {
                let other = self.supports.held[j as usize];
                if held.iter().chain(&other).any(|h| *h) {
                    for c in 0..3 {
                        for r in 0..3 {
                            if (held[r] || other[c]) && (r != c || i != j as usize) {
                                block[c][r] = 0.0;
                            }
                        }
                    }
                }
            }
        }
    }

    /// The material is solid where the density exceeds `solid_above`.
    fn update(&mut self, cx: &Context<'_>, physical: &[f64], solid_above: Option<f64>) -> Result<(), JobError> {
        (self.material.solid_above, self.layers.solid_above) = (solid_above, solid_above);
        let mut own = std::mem::take(&mut self.physical);
        self.gather(cx.pool, physical, &mut own);
        self.physical = own;
        self.assemble(cx.pool);
        cx.check_cancelled()?;
        for own in self.others.iter_mut().chain([&mut self.supports]) {
            own.sheet.iter_mut().for_each(Sheet::forget);
            own.on_levels = false;
        }
        Ok(())
    }

    fn update_levels(&mut self, cx: &Context<'_>) -> Result<(), JobError> {
        if self.supports.multigrid.is_none() {
            let held: Vec<bool> = self.supports.held.iter().map(|h| *h == [true; 3]).collect();
            let graph = self.graph.clone();
            let nodes = Nodes {
                points: self.mesh.points.clone(),
                motions: self.motions()?,
            };
            self.supports.multigrid = Some(Multigrid::new(cx, graph, SMOOTHING, &held, &nodes)?);
        }
        let (own, is_solid) = (&mut self.supports, self.material.solid_above.is_some());
        if let Some(multigrid) = &mut own.multigrid {
            if is_solid && own.estimates.is_none() {
                own.estimates = Some(multigrid.forget()?);
            } else if let Some(mut estimates) = own.estimates.take_if(|_| !is_solid) {
                multigrid.swap(&mut estimates);
            }
            multigrid.update(cx, &self.matrix)?;
        }
        own.on_levels = true;
        Ok(())
    }

    /// Solves for `gradients.b`; `NotConverged` where that is not possible.
    fn solve_on_sheet(&mut self, cx: &Context<'_>, tolerance: f64) -> Result<usize, JobError> {
        let (pool, load) = (cx.pool, self.gradients.b[0].as_chunks().0);
        let Some(sheet) = &mut self.supports.sheet else {
            return Err(JobError::NotConverged { iterations: 0 });
        };
        if !sheet.prepare(cx, &self.matrix, load)? {
            return Err(JobError::NotConverged { iterations: 0 });
        }
        let [from, to] = &mut self.single;
        self.gradients.solve(
            cx,
            Preconditioner::NearlyExact,
            tolerance,
            MOST_ON_SHEET,
            |p, q| {
                change(pool, slices_mut(q), |_, [q]| q.fill(0.0));
                let (p, q) = (p[0].as_chunks().0, q[0].as_chunks_mut().0);
                self.graph.add_product(pool, 1.0, &self.matrix, p, q);
            },
            |r, z| {
                let size = to_single(pool, slices(r), [from.as_flattened_mut()]);
                sheet.solve(pool, from, to);
                convert(pool, [to.as_flattened()], slices_mut(z), |z| f64::from(z) * size);
            },
        )
    }

    fn solve_by_place(&mut self, cx: &Context<'_>, tolerance: f64) -> Result<usize, JobError> {
        if self.supports.sheet.is_some() {
            match self.solve_on_sheet(cx, tolerance) {
                Err(JobError::NotConverged { iterations: 0 }) => {}
                Err(JobError::NotConverged { .. }) => self.gradients.x[0].fill(0.0),
                done => return done,
            }
        }
        let mut done = 0;
        for _ in 0..RAISES {
            match self.solve_on_levels(cx, Preconditioner::Estimated, tolerance) {
                Err(JobError::NotConverged { iterations }) if iterations < LIMIT => done += iterations,
                solved => return Ok(done + solved?),
            }
            if let Some(multigrid) = &mut self.supports.multigrid {
                multigrid.scale_estimates(RAISED);
            }
            self.supports.on_levels = false;
        }
        Ok(done + self.solve_on_levels(cx, Preconditioner::Rough, tolerance)?)
    }

    fn solve_on_levels(&mut self, cx: &Context<'_>, kind: Preconditioner, tolerance: f64) -> Result<usize, JobError> {
        let pool = cx.pool;
        if !self.supports.on_levels {
            self.update_levels(cx)?;
        }
        let Some(multigrid) = &mut self.supports.multigrid else {
            return Err(JobError::BadInput("the density comes before the load".into()));
        };
        // In double precision: rounded to single, a bent slender part loses more digits than the tolerance allows.
        let add_product = |factor: f64, [x]: &[Vec<f64>; 1], [y]: &mut [Vec<f64>; 1]| {
            let (x, y) = (x.as_chunks::<3>().0, y.as_chunks_mut::<3>().0);
            self.graph.add_product(pool, factor, &self.matrix, x, y);
        };
        if tolerance < 1.0 {
            let Gradients { b, x, r, .. } = &mut self.gradients;
            r[0].copy_from_slice(&b[0]);
            add_product(-1.0, x, r);
        }
        self.gradients.solve(
            cx,
            kind,
            tolerance,
            LIMIT,
            |p, q| {
                change(pool, slices_mut(q), |_, [q]| q.fill(0.0));
                add_product(1.0, p, q);
            },
            |r, z| {
                let size = to_single(pool, slices(r), [multigrid.right_hand_side().as_flattened_mut()]);
                let solution = multigrid.solve(pool).as_flattened();
                convert(pool, [solution], slices_mut(z), |z| f64::from(z) * size);
            },
        )
    }

    /// The load and the start into `gradients`, by place, in the frames and without unit, and the matrix if others held the part before
    fn take_in(&mut self, pool: &Pool, f: &[f64], u: &[f64]) {
        if !self.is_assembled {
            self.assemble(pool);
        }
        let (stiffness, held, planes) = (self.stiffness, &self.supports.held, &self.supports.planes);
        let node = &self.mesh.node;
        for (to, from, factor) in [(&mut self.gradients.b, f, 1.0), (&mut self.gradients.x, u, stiffness)] {
            change(pool, [to[0].as_chunks_mut::<3>().0], |piece, [to]| {
                let own = to.iter_mut().zip(&node[piece.clone()]).zip(&held[piece.clone()]);
                for (place, ((to, node), held)) in piece.zip(own) {
                    let mut from: [f64; 3] = std::array::from_fn(|c| from[3 * *node as usize + c]);
                    if let Some(frame) = planes.frame(place as u32) {
                        from = into_frame(frame, from);
                    }
                    *to = std::array::from_fn(|c| if held[c] { 0.0 } else { factor * from[c] });
                }
            });
        }
    }

    /// One of the vectors of `gradients` divided by `unit`, in the numbering of the file
    fn give_back(&mut self, pool: &Pool, unit: f64, of: fn(&mut Gradients<1>) -> &mut Vec<f64>, to: &mut [f64]) {
        let mut found = std::mem::take(of(&mut self.gradients));
        for (place, frame) in &self.supports.planes.frames {
            let own = &mut found.as_chunks_mut::<3>().0[*place as usize];
            *own = out_of_frame(frame, *own);
        }
        self.scatter(pool, found.as_chunks::<3>().0, to.as_chunks_mut::<3>().0);
        *of(&mut self.gradients) = found;
        change(pool, [to], |_, [to]| to.iter_mut().for_each(|x| *x /= unit));
    }

    /// From the numbering of the file to places.
    fn gather<T: Copy + Send + Sync>(&self, pool: &Pool, from: &[T], to: &mut [T]) {
        assert_eq!(from.len(), self.mesh.place.len());
        change(pool, [to], |piece, [to]| {
            for (to, node) in to.iter_mut().zip(&self.mesh.node[piece]) {
                *to = from[*node as usize];
            }
        });
    }

    /// From places to the numbering of the file; 0 for nodes without a cell.
    fn scatter<T: Copy + Default + Send + Sync>(&self, pool: &Pool, from: &[T], to: &mut [T]) {
        change(pool, [to], |piece, [to]| {
            for (to, place) in to.iter_mut().zip(&self.mesh.place[piece]) {
                *to = if *place == NONE {
                    T::default()
                } else {
                    from[*place as usize]
                };
            }
        });
    }

    fn solve_filter(&mut self, cx: &Context<'_>, x: &mut [f64]) -> Result<(), JobError> {
        let mut filtered = std::mem::take(&mut self.filtered);
        self.gather(cx.pool, x, &mut filtered);
        let solved = self.filter.solve(cx, &self.mesh.points, &mut filtered);
        self.scatter(cx.pool, &filtered, x);
        self.filtered = filtered;
        solved
    }
}

impl Discretization for Free {
    fn cells(&self) -> usize {
        self.mesh.cells()
    }

    fn nodes(&self) -> usize {
        self.mesh.place.len()
    }

    /// A node without a cell lies in no zone.
    fn nodes_inside(&self, inside: &dyn Fn(usize) -> bool) -> Result<Vec<bool>, JobError> {
        let mut all = try_vec(false, self.nodes())?;
        self.mesh.node.iter().for_each(|n| all[*n as usize] = true);
        for cell in (0..self.cells()).filter(|c| !inside(self.mesh.cell[*c] as usize)) {
            for corner in self.mesh.corners(cell) {
                all[self.mesh.node[*corner as usize] as usize] = false;
            }
        }
        Ok(all)
    }

    fn filter(&mut self, cx: &Context<'_>, cell: &[f64], node: &mut [f64]) -> Result<(), JobError> {
        assert_eq!(cell.len(), self.cells());
        change(cx.pool, [&mut self.filter.b], |_, [b]| b.fill(0.0));
        let (mesh, integrals) = (&self.mesh, &self.integrals);
        let b = Parts::new(&mut self.filter.b);
        self.groups.run(cx.pool, &|cells| {
            for i in cells {
                let density = cell[mesh.cell[i] as usize];
                for (corner, integral) in mesh.corners(i).iter().zip(&integrals[mesh.first[i] as usize..]) {
                    // SAFETY: no other item of the group touches this node.
                    unsafe { b.part(*corner as usize, 1)[0] += integral * density };
                }
            }
        });
        self.solve_filter(cx, node)
    }

    fn filter_transposed(
        &mut self,
        cx: &Context<'_>,
        node: &[f64],
        between: &mut [f64],
        cell: &mut [f64],
    ) -> Result<(), JobError> {
        assert_eq!(cell.len(), self.cells());
        let mut b = std::mem::take(&mut self.filter.b);
        self.gather(cx.pool, node, &mut b);
        self.filter.b = b;
        self.solve_filter(cx, between)?;
        let mesh = &self.mesh;
        let to = Parts::new(cell);
        cx.pool.run(mesh.cells(), 1024, &|i| {
            let parts = mesh.corners(i).iter().zip(&self.integrals[mesh.first[i] as usize..]);
            let value = parts
                .map(|(corner, integral)| integral * self.filtered[*corner as usize])
                .sum();
            // SAFETY: every cell has its own element.
            unsafe { to.part(mesh.cell[i] as usize, 1)[0] = value };
        });
        Ok(())
    }

    fn set_density(&mut self, cx: &Context<'_>, physical: &[f64]) -> Result<(), JobError> {
        self.update(cx, physical, None)
    }

    fn set_solid(&mut self, cx: &Context<'_>, physical: &[f64], level: f64) -> Result<(), JobError> {
        self.update(cx, physical, Some(level))
    }

    fn node_volumes(&self) -> Result<Vec<f64>, JobError> {
        Ok(solid::volumes(self, &try_vec(1.0, self.nodes())?, 0.5, None)?.of_nodes)
    }

    fn solid_node_volumes(&self, physical: &[f64], level: f64) -> Result<Vec<f64>, JobError> {
        Ok(solid::volumes(self, physical, level, None)?.of_nodes)
    }

    fn solid_volumes(&self, physical: &[f64], level: f64, load: &[f64]) -> Result<Volumes, JobError> {
        solid::volumes(self, physical, level, Some(load))
    }

    fn around_bodies(&self, physical: &[f64], level: f64, at: &dyn Fn(usize) -> bool) -> Result<Vec<bool>, JobError> {
        solid::around_bodies(self, physical, level, at)
    }

    fn void_energy(&self, cx: &Context<'_>, u: &[f64]) -> Result<f64, JobError> {
        let mesh = &self.mesh;
        let mut own = try_vec([0.0; 3], mesh.node.len())?;
        self.gather(cx.pool, u.as_chunks::<3>().0, &mut own);
        let void = Stiffness {
            solid_above: Some(f64::INFINITY),
            ..self.material
        };
        let energy = sum(cx.pool, mesh.cells(), |cells| {
            let of = |cell: usize| {
                by_kind!(self.shapes, mesh.kinds[cell], |shape| {
                    let (points, corners) = (&mesh.points, mesh.corners(cell));
                    shape.energy(&void, points, corners, &self.physical, 0.0, &own, &own, &mut [])
                })
            };
            cells.map(of).sum::<f64>()
        });
        Ok(self.stiffness * energy)
    }

    fn set_load(&mut self, number: usize) -> Result<(), JobError> {
        if !self.others.is_empty() {
            let wanted = *of_load(&self.by_load, number);
            if let Some(other) = self.others.iter_mut().find(|other| other.number == wanted) {
                std::mem::swap(&mut self.supports, other);
                self.is_assembled = false;
            }
        }
        Ok(())
    }

    fn set_contact(&mut self, holds: &[bool]) {
        self.layers.set_contact(holds);
    }

    fn contact_forces(&self, u: &[f64]) -> Result<Vec<f64>, JobError> {
        let displacement = |face: &Face<f64>, c: usize, corner: usize| {
            let node = self.mesh.node[face.nodes[corner] as usize] as usize;
            u[3 * node + c]
        };
        self.layers
            .contact_forces(&self.faces, &self.physical, self.stiffness, displacement)
    }

    fn solve(&mut self, cx: &Context<'_>, tolerance: f64, f: &[f64], u: &mut [f64]) -> Result<usize, JobError> {
        let size = 3 * self.nodes();
        assert!(f.len() == u.len() && f.len().is_multiple_of(size));
        let mut most = 0;
        for (f, u) in f.chunks_exact(size).zip(u.chunks_exact_mut(size)) {
            self.take_in(cx.pool, f, u);
            most = most.max(self.solve_by_place(cx, tolerance)?);
            self.give_back(cx.pool, self.stiffness, |gradients| &mut gradients.x[0], u);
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
        u.fill(0.0);
        self.take_in(cx.pool, f, u);
        self.solve_by_place(cx, tolerance)?;
        // Not every way to solve keeps the residual of its last step.
        let Gradients { b, x, r, .. } = &mut self.gradients;
        r[0].copy_from_slice(&b[0]);
        let (from, to) = (x[0].as_chunks::<3>().0, r[0].as_chunks_mut::<3>().0);
        self.graph.add_product(cx.pool, -1.0, &self.matrix, from, to);
        for (left, held) in to.iter_mut().zip(&self.supports.held) {
            *left = std::array::from_fn(|c| if held[c] { 0.0 } else { left[c] });
        }
        self.give_back(cx.pool, 1.0, |gradients| &mut gradients.r[0], left);
        self.give_back(cx.pool, self.stiffness, |gradients| &mut gradients.x[0], u);
        Ok(())
    }

    fn multiply(&mut self, cx: &Context<'_>, u: &[f64], f: &mut [f64]) {
        self.take_in(cx.pool, f, u);
        let Gradients { x, r, .. } = &mut self.gradients;
        r[0].fill(0.0);
        let (from, to) = (x[0].as_chunks::<3>().0, r[0].as_chunks_mut::<3>().0);
        self.graph.add_product(cx.pool, 1.0, &self.matrix, from, to);
        for (to, held) in to.iter_mut().zip(&self.supports.held) {
            *to = std::array::from_fn(|c| if held[c] { 0.0 } else { to[c] });
        }
        self.give_back(cx.pool, 1.0, |gradients| &mut gradients.r[0], f);
    }

    fn add_energy(
        &self,
        cx: &Context<'_>,
        weight: f64,
        u: &[f64],
        v: &[f64],
        derivative: &mut [f64],
    ) -> Result<f64, JobError> {
        let (pool, mesh) = (cx.pool, &self.mesh);
        let by_place = |u: &[f64]| -> Result<Vector, JobError> {
            let mut to = try_vec([0.0; 3], mesh.node.len())?;
            self.gather(pool, u.as_chunks::<3>().0, &mut to);
            Ok(to)
        };
        let first = by_place(u)?;
        let second = if std::ptr::eq(u, v) { None } else { Some(by_place(v)?) };
        let (u, v) = (&first[..], second.as_deref().unwrap_or(&first));
        let mut energies = try_vec(0.0, mesh.cells())?;
        let (each, to) = (Parts::new(&mut energies), Parts::new(derivative));
        self.groups.run(pool, &|cells| {
            for cell in cells {
                let (corners, mut parts) = (mesh.corners(cell), [0.0; 8]);
                let (material, weight) = (&self.material, weight * self.stiffness);
                let energy = by_kind!(self.shapes, mesh.kinds[cell], |shape| {
                    shape.energy(
                        material,
                        &mesh.points,
                        corners,
                        &self.physical,
                        weight,
                        u,
                        v,
                        &mut parts,
                    )
                });
                // SAFETY: every cell has its own element.
                unsafe { each.part(cell, 1)[0] = energy };
                for (corner, part) in corners.iter().zip(parts) {
                    // SAFETY: no other item of the group touches this node.
                    unsafe { to.part(mesh.node[*corner as usize] as usize, 1)[0] += part };
                }
            }
        });
        let mut energy = sum(pool, energies.len(), |piece| energies[piece].iter().sum::<f64>());
        self.layers.add_energy(
            &self.faces,
            &self.physical,
            weight * self.stiffness,
            [&|c, n| u[n][c], &|c, n| v[n][c]],
            &mut energy,
            |place, part| derivative[mesh.node[place] as usize] += part,
        );
        Ok(self.stiffness * energy)
    }

    fn answer(&self, u: &[f64]) -> Result<Vec<f64>, JobError> {
        let (mesh, u) = (&self.mesh, u.as_chunks::<3>().0);
        let mut forces = try_vec([0.0; 3], self.nodes())?;
        for cell in 0..mesh.cells() {
            let corners = mesh.corners(cell);
            if !corners.iter().any(|n| self.supports.held[*n as usize].contains(&true)) {
                continue;
            }
            by_kind!(self.shapes, mesh.kinds[cell], |shape| {
                shape.answer(
                    &self.material,
                    &mesh.points,
                    corners,
                    &self.physical,
                    |place| u[mesh.node[place] as usize],
                    |a, force| {
                        let to = &mut forces[mesh.node[corners[a] as usize] as usize];
                        (0..3).for_each(|c| to[c] += self.stiffness * force[c]);
                    },
                )
            });
        }
        Ok(forces.into_flattened())
    }

    fn von_mises(&self, cx: &Context<'_>, u: &[f64], to: &mut [f64]) -> Result<(), JobError> {
        assert!(u.len() == 3 * self.nodes() && to.len() == self.nodes());
        let (mesh, u) = (&self.mesh, u.as_chunks::<3>().0);
        let (around, first) = cells_around(mesh)?;
        let mut stress = try_vec(0.0, mesh.points.len())?;
        change_by(cx.pool, 256, 1, [&mut stress], |piece, [to]| {
            if cx.check_cancelled().is_err() {
                return;
            }
            for (node, to) in piece.zip(to) {
                let (at, mut fit) = (mesh.points[node], Fit::default());
                let images = self.supports.planes.images(node as u32);
                for cell in &around[first[node] as usize..first[node + 1] as usize] {
                    let cell = *cell as usize;
                    by_kind!(self.shapes, mesh.kinds[cell], |shape| {
                        shape.strain(
                            &self.material,
                            &mesh.points,
                            mesh.corners(cell),
                            &self.physical,
                            |place| u[mesh.node[place] as usize],
                            |weight, place, slopes| {
                                let from = std::array::from_fn(|d| place[d] - at[d]);
                                if images.is_empty() {
                                    fit.add(weight, from, slopes);
                                }
                                // The cells beyond the planes
                                for image in images {
                                    let along = slopes.map(|of_component| image.turn.vector(of_component));
                                    let there: [[f64; 3]; 3] =
                                        std::array::from_fn(|d| image.vector(std::array::from_fn(|c| along[c][d])));
                                    let turned = std::array::from_fn(|c| std::array::from_fn(|d| there[d][c]));
                                    fit.add(weight, image.turn.vector(from), turned);
                                }
                            },
                        )
                    });
                }
                *to = self.shear * fit.von_mises();
            }
        });
        cx.check_cancelled()?;
        self.scatter(cx.pool, &stress, to);
        Ok(())
    }

    fn cells_beside(&self, spared: &[bool]) -> Result<Vec<bool>, JobError> {
        stressed::cells_beside(self, spared)
    }

    fn stress_mean(
        &self,
        cx: &Context<'_>,
        weights: &[f64],
        u: &[f64],
        by_u: &mut [f64],
        by_density: &mut [f64],
    ) -> Result<Option<StressMean>, JobError> {
        stressed::stress_mean(self, cx, weights, u, by_u, by_density)
    }

    fn volume_shares(&self) -> &[f64] {
        &self.shares
    }
}
