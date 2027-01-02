//! Every kind of cell against mechanics, and the whole optimization on a mesh of all four kinds.

use super::*;
use crate::gradients::TOLERANCE;
use crate::job::{CancelWord, Job, Status};
use crate::opt::{Optimization, State};
use crate::pool::NativePool;
use crate::problem::{Contact, FaceSpring, Material, Zone};
use std::time::{Duration, Instant};

const YOUNG: f64 = 70.0;
const POISSON: f64 = 0.3;

const PARAMETERS: Parameters = Parameters {
    volume_fraction: 0.4,
    penalty: 3.0,
    epsilon: 1e-6,
    filter_radius: 0.6,
    move_limit: 0.05,
    beta_interval: 5,
    beta_max: 8.0,
    max_iterations: 12,
    tolerance: 1e-9,
    max_compliance: None,
    max_displacement: None,
    max_stress: None,
    least_frequency: None,
    conservatism: None,
    bending_modes: false,
    solver_tolerance: None,
};

const BENDING: Parameters = Parameters {
    bending_modes: true,
    ..PARAMETERS
};

#[derive(Clone, Copy, Debug, PartialEq)]
enum Cut {
    Hexahedra,
    /// Two each, with the axis along z.
    Prisms,
    /// Six each, around a node in the middle.
    Pyramids,
    /// Six each, around a diagonal.
    Tetrahedra,
    /// Along x a quarter each of prisms, hexahedra and tetrahedra, with a layer of pyramids and tetrahedra that joins
    /// the last two.
    Mixed,
}

const CUTS: [Cut; 5] = [Cut::Hexahedra, Cut::Prisms, Cut::Pyramids, Cut::Tetrahedra, Cut::Mixed];

fn cut_box(cells: [usize; 3], size: [f64; 3], cut: Cut) -> Mesh {
    let [nx, ny, nz] = cells;
    let mut mesh = Mesh::default();
    for k in 0..=nz {
        for j in 0..=ny {
            for i in 0..=nx {
                mesh.points
                    .push([(i, size[0]), (j, size[1]), (k, size[2])].map(|(i, h)| i as f64 * h));
            }
        }
    }
    let add = |mesh: &mut Mesh, kind: CellKind, nodes: &[u32]| {
        mesh.kinds.push(kind);
        mesh.nodes.extend(nodes);
    };
    // In the order of the contract, for the sides of a brick as seen from inside; the last one looks to larger x.
    const SIDES: [[usize; 4]; 6] = [
        [0, 1, 2, 3],
        [4, 7, 6, 5],
        [0, 4, 5, 1],
        [3, 2, 6, 7],
        [0, 3, 7, 4],
        [1, 5, 6, 2],
    ];
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let node = |a: usize, b: usize, c: usize| (i + a + (nx + 1) * (j + b + (ny + 1) * (k + c))) as u32;
                let v = [
                    node(0, 0, 0),
                    node(1, 0, 0),
                    node(1, 1, 0),
                    node(0, 1, 0),
                    node(0, 0, 1),
                    node(1, 0, 1),
                    node(1, 1, 1),
                    node(0, 1, 1),
                ];
                let here = match cut {
                    Cut::Mixed if i < nx / 4 => Cut::Prisms,
                    Cut::Mixed if i < nx / 2 => Cut::Hexahedra,
                    Cut::Mixed if i > nx / 2 => Cut::Tetrahedra,
                    other => other,
                };
                match here {
                    Cut::Hexahedra => add(&mut mesh, CellKind::Hexahedron, &v),
                    Cut::Prisms => {
                        add(&mut mesh, CellKind::Prism, &[v[0], v[1], v[2], v[4], v[5], v[6]]);
                        add(&mut mesh, CellKind::Prism, &[v[0], v[2], v[3], v[4], v[6], v[7]]);
                    }
                    Cut::Tetrahedra => {
                        for [a, b] in [[1, 2], [2, 3], [3, 7], [7, 4], [4, 5], [5, 1]] {
                            add(&mut mesh, CellKind::Tetrahedron, &[v[0], v[a], v[b], v[6]]);
                        }
                    }
                    Cut::Pyramids | Cut::Mixed => {
                        let middle = mesh.points.len() as u32;
                        mesh.points
                            .push([(i, size[0]), (j, size[1]), (k, size[2])].map(|(i, h)| (i as f64 + 0.5) * h));
                        for (s, side) in SIDES.iter().enumerate() {
                            let [a, b, c, d] = side.map(|n| v[n]);
                            if s == 5 && here == Cut::Mixed {
                                // The side of the tetrahedra next door is cut from node 1 to node 6.
                                add(&mut mesh, CellKind::Tetrahedron, &[a, b, c, middle]);
                                add(&mut mesh, CellKind::Tetrahedron, &[a, c, d, middle]);
                            } else {
                                add(&mut mesh, CellKind::Pyramid, &[a, b, c, d, middle]);
                            }
                        }
                    }
                }
            }
        }
    }
    mesh
}

fn noise(count: usize, seed: usize) -> Vec<f64> {
    (0..count)
        .map(|i| ((i * 7919 + seed * 104_729) % 1009) as f64 / 1008.0)
        .collect()
}

/// So that sides are no longer flat.
fn warp(mesh: &mut Mesh, by: f64) {
    let moves = noise(3 * mesh.points.len(), 3);
    for (x, by_node) in mesh.points.iter_mut().zip(moves.as_chunks::<3>().0) {
        (0..3).for_each(|d| x[d] += by * (by_node[d] - 0.5));
    }
}

/// Returns the old number of each new node and cell.
fn shuffled(mesh: &Mesh) -> (Mesh, Vec<usize>, Vec<usize>) {
    let mix = |count: usize| {
        let mut order: Vec<usize> = (0..count).collect();
        order.sort_by_key(|i| (i * 7919 % 10_007, *i));
        order
    };
    let (nodes, cells) = (mix(mesh.points.len()), mix(mesh.kinds.len()));
    let mut new = vec![0; nodes.len()];
    nodes.iter().enumerate().for_each(|(i, n)| new[*n] = i as u32);
    let mut starts = vec![0];
    mesh.kinds
        .iter()
        .for_each(|k| starts.push(starts[starts.len() - 1] + k.nodes()));
    let result = Mesh {
        points: nodes.iter().map(|n| mesh.points[*n]).collect(),
        kinds: cells.iter().map(|c| mesh.kinds[*c]).collect(),
        nodes: cells
            .iter()
            .flat_map(|c| &mesh.nodes[starts[*c]..starts[c + 1]])
            .map(|n| new[*n as usize])
            .collect(),
    };
    (result, nodes, cells)
}

fn problem(mesh: &Mesh) -> Problem {
    let material = Material {
        young: YOUNG,
        poisson: POISSON,
    };
    Problem::new(material, mesh.kinds.len(), mesh.points.len()).unwrap()
}

fn clamp(problem: &mut Problem, mesh: &Mesh) {
    for (fixed, x) in problem.fixed.as_chunks_mut::<3>().0.iter_mut().zip(&mesh.points) {
        *fixed = [x[0] == 0.0; 3];
    }
}

fn with_threads<T>(threads: usize, run: impl FnOnce(&Context<'_>) -> T) -> T {
    let pool = NativePool::new(threads).unwrap();
    let cancel = CancelWord::new();
    run(&Context {
        pool: &pool,
        cancel: &cancel,
        id: 1,
    })
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

fn largest_difference(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len());
    assert!(a.iter().chain(b).all(|x| x.is_finite()));
    a.iter().zip(b).fold(0.0, |most, (a, b)| most.max((a - b).abs()))
}

fn forces(on: &Free, cx: &Context<'_>, u: &[f64]) -> Vec<f64> {
    let mut by_place = vec![[0.0; 3]; on.mesh.points.len()];
    on.gather(cx.pool, u.as_chunks::<3>().0, &mut by_place);
    let mut f = vec![[0.0; 3]; by_place.len()];
    on.graph
        .add_product(cx.pool, on.stiffness, &on.matrix, &by_place, &mut f);
    let mut out = vec![[0.0; 3]; u.len() / 3];
    on.scatter(cx.pool, &f, &mut out);
    out.as_flattened().to_vec()
}

const STRAINS: [[[f64; 3]; 3]; 3] = [
    [[1e-3, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
    [[0.0, 2e-3, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
    [[1e-3, 3e-3, -1e-3], [2e-3, -2e-3, 4e-3], [5e-3, 1e-3, 3e-3]],
];

fn linear(mesh: &Mesh, a: &[[f64; 3]; 3]) -> Vec<f64> {
    mesh.points
        .iter()
        .flat_map(|x| a.map(|row| 7e-4 + dot(&row, x)))
        .collect()
}

/// Twice the energy per volume of the strain in A at full stiffness, by Hooke's law.
fn energy_of(a: &[[f64; 3]; 3]) -> f64 {
    let lambda = YOUNG * POISSON / ((1.0 + POISSON) * (1.0 - 2.0 * POISSON));
    let mu = YOUNG / (2.0 * (1.0 + POISSON));
    let trace = a[0][0] + a[1][1] + a[2][2];
    let strain = |r: usize, c: usize| (a[r][c] + a[c][r]) / 2.0;
    let squares: f64 = (0..9).map(|i| strain(i / 3, i % 3).powi(2)).sum();
    lambda * trace * trace + 2.0 * mu * squares
}

/// The patch test: a constant strain leaves the inner nodes without force, also through warped sides.
#[test]
fn a_constant_strain_passes_through_every_mesh() {
    for (cut, parameters) in CUTS
        .map(|cut| (cut, PARAMETERS))
        .into_iter()
        .chain(CUTS.map(|cut| (cut, BENDING)))
    {
        let (cells, size) = ([8, 3, 4], [0.5, 0.7, 0.4]);
        let mut mesh = cut_box(cells, size, cut);
        let extent: [f64; 3] = std::array::from_fn(|d| cells[d] as f64 * size[d]);
        let inner: Vec<bool> = mesh
            .points
            .iter()
            .map(|x| (0..3).all(|d| x[d] > 0.01 && x[d] < extent[d] - 0.01))
            .collect();
        warp(&mut mesh, 0.12);
        let mut on = Free::new(&mesh, &problem(&mesh), &parameters, &[]).unwrap();
        with_threads(2, |cx| {
            on.set_density(cx, &vec![1.0; mesh.points.len()]).unwrap();
            for a in STRAINS {
                let u = linear(&mesh, &a);
                let f = forces(&on, cx, &u);
                let largest = f.iter().fold(0.0, |m: f64, f| m.max(f.abs()));
                for (n, f) in f.as_chunks::<3>().0.iter().enumerate().filter(|(n, _)| inner[*n]) {
                    assert!(
                        f.iter().all(|f| f.abs() < 1e-11 * largest),
                        "{cut:?} {n} {f:?} {largest}"
                    );
                }
                assert!(inner.iter().filter(|i| **i).count() >= 7 * 2 * 3);
                // The strain is the same everywhere, so the energy is that of Hooke's law times the volume.
                let volume = on.volume * on.mesh.length.powi(3);
                let energy = on
                    .add_energy(cx, 0.0, &u, &u, &mut vec![0.0; mesh.points.len()])
                    .unwrap();
                assert!((energy / (energy_of(&a) * volume) - 1.0).abs() < 1e-12, "{cut:?}");
                assert!((dot(&f, &u) / energy - 1.0).abs() < 1e-10, "{cut:?}");
            }
        });
    }
}

/// The density varies from node to node, but a constant strain has the same stress everywhere.
#[test]
fn a_constant_strain_has_the_same_stress_at_every_node() {
    for cut in CUTS {
        let mut mesh = cut_box([8, 3, 4], [0.5, 0.7, 0.4], cut);
        warp(&mut mesh, 0.12);
        // Belongs to no cell.
        mesh.points.push([0.0; 3]);
        let mut on = Free::new(&mesh, &problem(&mesh), &PARAMETERS, &[]).unwrap();
        with_threads(2, |cx| {
            on.set_density(cx, &noise(mesh.points.len(), 5)).unwrap();
            for a in STRAINS {
                let mut stress = vec![-1.0; mesh.points.len()];
                on.von_mises(cx, &linear(&mesh, &a), &mut stress).unwrap();
                assert_eq!(stress.pop(), Some(0.0));
                // √(3/2 s:s) for the stress deviator s = 2 μ dev ε
                let mu = YOUNG / (2.0 * (1.0 + POISSON));
                let trace = a[0][0] + a[1][1] + a[2][2];
                let strain = |i: usize| (a[i / 3][i % 3] + a[i % 3][i / 3]) / 2.0;
                let squares: f64 = (0..9).map(|i| strain(i).powi(2)).sum();
                let exact = 2.0 * mu * (1.5 * (squares - trace * trace / 3.0)).sqrt();
                for (node, stress) in stress.iter().enumerate() {
                    assert!((stress / exact - 1.0).abs() < 1e-9, "{cut:?} {node}: {stress} {exact}");
                }
            }
        });
    }
}

/// At a constant strain the stiffness ρ³ of a linear density is integrated exactly.
#[test]
fn a_linear_density_is_integrated_exactly() {
    for cut in [Cut::Hexahedra, Cut::Prisms, Cut::Pyramids] {
        let mesh = cut_box([4, 3, 2], [0.5, 1.0, 1.5], cut);
        let mut on = Free::new(&mesh, &problem(&mesh), &PARAMETERS, &[]).unwrap();
        // ρ = (a + b + c) / 3 with a = x/2, b = y/3, c = z/3 even between 0 and 1: their sum has the mean 3/2 and the
        // variance 3/12, and the mean of its cube is 27/8 + 3 · 3/2 · 3/12.
        let density: Vec<f64> = mesh
            .points
            .iter()
            .map(|x| (x[0] / 2.0 + x[1] / 3.0 + x[2] / 3.0) / 3.0)
            .collect();
        let mean = (27.0 / 8.0 + 3.0 * 1.5 * 3.0 / 12.0) / 27.0;
        with_threads(1, |cx| {
            on.set_density(cx, &density).unwrap();
            let u = linear(&mesh, &STRAINS[2]);
            let energy = on
                .add_energy(cx, 0.0, &u, &u, &mut vec![0.0; mesh.points.len()])
                .unwrap();
            let exact = energy_of(&STRAINS[2]) * 18.0 * (1e-6 + (1.0 - 1e-6) * mean);
            assert!((energy / exact - 1.0).abs() < 1e-12, "{cut:?}: {energy} {exact}");
        });
    }
}

/// Of full material under its own weight.
fn cantilever(cut: Cut, refine: usize) -> f64 {
    let mesh = cut_box([8, 2, 2].map(|n| n * refine), [0.5 / refine as f64; 3], cut);
    let mut problem = problem(&mesh);
    clamp(&mut problem, &mesh);
    let mut on = Free::new(&mesh, &problem, &PARAMETERS, &[]).unwrap();
    let load: Vec<f64> = on.volume_shares().iter().flat_map(|share| [0.0, 0.0, -share]).collect();
    with_threads(4, |cx| {
        on.set_density(cx, &vec![1.0; mesh.points.len()]).unwrap();
        let mut u = vec![0.0; load.len()];
        on.solve(cx, TOLERANCE, &load, &mut u).unwrap();
        dot(&load, &u)
    })
}

#[test]
fn every_mesh_converges_to_the_same_cantilever() {
    let [coarse, fine] = [4, 8].map(|refine| cantilever(Cut::Hexahedra, refine));
    // The error falls with the square of the size of the cells.
    let exact = fine + (fine - coarse) / 3.0;
    for cut in CUTS {
        let [one, two, four] = [1, 2, 4].map(|refine| 1.0 - cantilever(cut, refine) / exact);
        println!("{cut:?}: {one:.4} {two:.4} {four:.4}");
        assert!(one > 2.0 * two && two > 2.5 * four, "{cut:?}: {one} {two} {four}");
        // Linear tetrahedra are known to be stiffer.
        let limit = if matches!(cut, Cut::Tetrahedra | Cut::Mixed) {
            0.07
        } else {
            0.02
        };
        assert!(four > 0.0 && four < limit, "{cut:?}: {four}");
    }
}

/// A strip of 20 × 1 with the thickness 1, clamped at one end and pushed across at the other, with `through` cells
/// through the thickness, twice as long as thick: the movement of the end and the stress at the surface halfway, both as
/// shares of those in the book.
fn strip(through: usize, parameters: &Parameters, unit: f64) -> [f64; 2] {
    let size = unit / through as f64;
    let mesh = cut_box(
        [10 * through, through, through],
        [2.0 * size, size, size],
        Cut::Hexahedra,
    );
    let problem = {
        let mut problem = problem(&mesh);
        for (fixed, x) in problem.fixed.as_chunks_mut::<3>().0.iter_mut().zip(&mesh.points) {
            // Free to become thinner, so that the clamp leaves no stress of its own.
            *fixed = [x[0] == 0.0, x[0] == 0.0 && x[1] == 0.0, x[0] == 0.0 && x[2] == 0.0];
        }
        problem
    };
    let mut on = Free::new(&mesh, &problem, parameters, &[]).unwrap();
    let at_end = |x: &[f64; 3]| (x[0] / unit - 20.0).abs() < 1e-9;
    // The share of the end that belongs to a node
    let side = |x: f64| if x == 0.0 || (x / unit - 1.0).abs() < 1e-9 { 0.5 } else { 1.0 } / through as f64;
    let load: Vec<f64> = mesh
        .points
        .iter()
        .flat_map(|x| [0.0, 0.0, if at_end(x) { side(x[1]) * side(x[2]) } else { 0.0 }])
        .collect();
    let mut u = vec![0.0; load.len()];
    let mut stress = vec![0.0; mesh.points.len()];
    with_threads(4, |cx| {
        on.set_density(cx, &vec![1.0; mesh.points.len()]).unwrap();
        on.solve(cx, TOLERANCE, &load, &mut u).unwrap();
        on.von_mises(cx, &u, &mut stress).unwrap();
    });
    // Of a force 1: F l³ / 3 E I with the share of shear, and 6 F (l / 2) / (width · thickness²)
    let book = (4.0 * 20f64.powi(3) + 2.4 * (1.0 + POISSON) * 20.0) / (YOUNG * unit);
    let halfway = (0..mesh.points.len())
        .filter(|n| (mesh.points[*n][0] / unit - 10.0).abs() < 1e-9 && mesh.points[*n][2] == 0.0)
        .map(|n| stress[n])
        .sum::<f64>()
        / (through + 1) as f64;
    [dot(&load, &u) / book, halfway * unit * unit / 60.0]
}

#[test]
fn a_thin_wall_bends_as_in_the_book_with_one_cell() {
    let plain = [1, 2, 4, 8].map(|through| strip(through, &PARAMETERS, 1.0));
    let bending = [1, 2, 4].map(|through| strip(through, &BENDING, 1.0));
    println!("plain {plain:.4?}\nbending {bending:.4?}");
    assert!(plain[0].iter().all(|share| *share < 0.5), "{plain:?}");
    for share in bending.into_iter().flatten() {
        assert!((share - 1.0).abs() < 0.01, "{bending:?}");
    }
    // Finer cells without the modes go to the same value.
    let off = plain.map(|share| (share[0] - bending[2][0]).abs());
    assert!(off[3] < 0.3 * off[2] && off[3] < 0.03, "{plain:?} {bending:?}");
}

#[test]
fn bending_modes_do_not_depend_on_units() {
    let one = strip(1, &BENDING, 1.0);
    for unit in [1e-3, 1e3] {
        let other = strip(1, &BENDING, unit);
        (0..2).for_each(|i| assert!((other[i] / one[i] - 1.0).abs() < 1e-7, "{unit}: {other:?} {one:?}"));
    }
}

/// As in files that write a prism as a hexahedron.
#[test]
fn a_collapsed_hexahedron_is_a_prism() {
    let prisms = cut_box([4, 2, 2], [0.5; 3], Cut::Prisms);
    let collapsed = Mesh {
        points: prisms.points.clone(),
        kinds: vec![CellKind::Hexahedron; prisms.kinds.len()],
        nodes: prisms
            .nodes
            .as_chunks::<6>()
            .0
            .iter()
            .flat_map(|&[a, b, c, d, e, f]| [a, b, c, c, d, e, f, f])
            .collect(),
    };
    let u = linear(&prisms, &STRAINS[2]);
    let results = [&prisms, &collapsed].map(|mesh| {
        let mut on = Free::new(mesh, &problem(mesh), &PARAMETERS, &[]).unwrap();
        with_threads(2, |cx| {
            on.set_density(cx, &vec![1.0; mesh.points.len()]).unwrap();
            let mut node = vec![0.0; mesh.points.len()];
            on.filter(cx, &vec![0.3; mesh.kinds.len()], &mut node).unwrap();
            assert!(node.iter().all(|x| (x - 0.3).abs() < 1e-8));
            forces(&on, cx, &u)
        })
    });
    let largest = results[0].iter().fold(0.0, |m: f64, f| m.max(f.abs()));
    assert!(largest_difference(&results[0], &results[1]) < 1e-12 * largest);
}

#[test]
fn the_filter_keeps_constants_and_volume_and_is_symmetric() {
    for cut in CUTS {
        let mut mesh = cut_box([12, 6, 5], [0.5; 3], cut);
        warp(&mut mesh, 0.1);
        let (cells, nodes) = (mesh.kinds.len(), mesh.points.len());
        // The second radius spans so many cells that multigrid takes over.
        for radius in [0.4, 8.0] {
            let parameters = Parameters {
                filter_radius: radius,
                ..PARAMETERS
            };
            let mut on = Free::new(&mesh, &problem(&mesh), &parameters, &[]).unwrap();
            with_threads(3, |cx| {
                let mut first = vec![0.0; nodes];
                let a = noise(cells, 1);
                on.filter(cx, &a, &mut first).unwrap();
                assert_eq!(on.filter.uses_multigrid(), radius > 1.0, "{cut:?} {radius}");
                let mut again = vec![0.0; nodes];
                on.filter(cx, &a, &mut again).unwrap();
                assert!(largest_difference(&first, &again) < 1e-7, "{cut:?} {radius}");

                let mut constant = vec![0.0; nodes];
                on.filter(cx, &vec![0.4; cells], &mut constant).unwrap();
                assert!(constant.iter().all(|x| (x - 0.4).abs() < 1e-8), "{cut:?} {radius}");
                let volume = |cells: &[f64]| {
                    (0..cells.len())
                        .map(|c| cells[c] * on.volume_of(|other| other == c))
                        .sum::<f64>()
                };
                let mean = dot(on.volume_shares(), &first);
                assert!((mean - volume(&a)).abs() < 1e-8, "{cut:?} {radius}: {mean}");

                let b = noise(nodes, 2);
                let (mut between, mut back) = (vec![0.0; nodes], vec![0.0; cells]);
                on.filter_transposed(cx, &b, &mut between, &mut back).unwrap();
                assert!(
                    (dot(&first, &b) / dot(&a, &back) - 1.0).abs() < 1e-8,
                    "{cut:?} {radius}"
                );
            });
        }
    }
}

/// The diagonal alone does not solve this one, so multigrid takes over in the first solve.
#[test]
fn the_filter_works_on_flat_cells() {
    let mesh = cut_box([24, 12, 16], [1.0, 1.0, 0.05], Cut::Hexahedra);
    let parameters = Parameters {
        filter_radius: 7.2,
        ..PARAMETERS
    };
    let mut on = Free::new(&mesh, &problem(&mesh), &parameters, &[]).unwrap();
    let cells = noise(mesh.kinds.len(), 1);
    let mut density = vec![0.0; mesh.points.len()];
    with_threads(2, |cx| on.filter(cx, &cells, &mut density)).unwrap();
    assert!(on.filter.uses_multigrid());
    let mean = cells.iter().sum::<f64>() / cells.len() as f64;
    assert!((dot(on.volume_shares(), &density) - mean).abs() < 1e-7);
}

#[test]
fn the_filter_solves_a_single_layer_directly() {
    let mesh = layer(2, Cut::Hexahedra);
    let mut on = Free::new(&mesh, &problem(&mesh), &PARAMETERS, &[]).unwrap();
    assert!(on.filter.is_direct());
    with_threads(2, |cx| {
        // Also for values that differ between the planes
        let b = noise(mesh.points.len(), 1);
        let mut found = [vec![0.0; mesh.points.len()], vec![0.0; mesh.points.len()]];
        let mut cells = vec![0.0; mesh.kinds.len()];
        on.filter_transposed(cx, &b, &mut found[0], &mut cells).unwrap();
        on.filter.solve_without_sheet();
        on.filter_transposed(cx, &b, &mut found[1], &mut cells).unwrap();
        let [direct, other] = found;
        assert!(largest_difference(&direct, &other) < 1e-7 * other.iter().fold(0.0, |a: f64, b| a.max(b.abs())));
    });
}

fn corner_spring(cell: usize) -> FaceSpring {
    let pairs = (0..8).flat_map(|i| (i..8).map(move |j| (i, j)));
    let mut entries = pairs.map(|(i, j)| match (i < 3 && j < 3, i == j) {
        (true, true) => 0.1 / 6.0,
        (true, false) => 0.1 / 12.0,
        _ => 0.0,
    });
    FaceSpring {
        cell,
        shape: std::array::from_fn(|_| entries.next().unwrap()),
        stiffness: [f64::INFINITY, 300.0, 0.0],
    }
}

#[test]
fn the_derivative_of_the_energy_is_its_slope() {
    for (cut, penalty, bending_modes) in [
        (Cut::Mixed, 3.0, false),
        (Cut::Mixed, 2.5, false),
        (Cut::Hexahedra, 3.0, true),
        (Cut::Mixed, 2.5, true),
    ] {
        let mut mesh = cut_box([8, 2, 2], [0.5; 3], cut);
        warp(&mut mesh, 0.1);
        let nodes = mesh.points.len();
        let parameters = Parameters {
            penalty,
            bending_modes,
            ..PARAMETERS
        };
        let mut problem = problem(&mesh);
        // Some spring on every third cell, and contacts on others, of which every second holds.
        let on_cells = |start| (start..mesh.kinds.len()).step_by(3).map(corner_spring);
        problem.face_springs = on_cells(0).collect();
        problem.contacts = on_cells(1)
            .map(|spring| Contact {
                spring,
                push: [0.0, 1.0, 0.0],
            })
            .collect();
        let mut on = Free::new(&mesh, &problem, &parameters, &[]).unwrap();
        on.set_contact(&(0..problem.contacts.len()).map(|i| i % 2 == 0).collect::<Vec<_>>());
        with_threads(2, |cx| {
            let (u, v) = (noise(3 * nodes, 1), noise(3 * nodes, 2));
            let (density, direction) = (noise(nodes, 3), noise(nodes, 4));
            let mut derivative = vec![0.0; nodes];
            on.set_density(cx, &density).unwrap();
            let energy = on.add_energy(cx, 2.0, &u, &v, &mut derivative).unwrap();
            assert!((dot(&u, &forces(&on, cx, &v)) / energy - 1.0).abs() < 1e-11);
            let mut moved = |step: f64| {
                let density: Vec<f64> = density.iter().zip(&direction).map(|(x, d)| x + step * d).collect();
                on.set_density(cx, &density).unwrap();
                on.add_energy(cx, 0.0, &u, &v, &mut vec![0.0; nodes]).unwrap()
            };
            let slope = (moved(1e-5) - moved(-1e-5)) / 2e-5;
            assert!(
                (dot(&derivative, &direction) / 2.0 / slope - 1.0).abs() < 1e-6,
                "{penalty}"
            );
        });
    }
}

#[test]
fn what_moves_the_part_is_known_from_its_movement() {
    for (cut, unit) in [(Cut::Mixed, 1.0), (Cut::Mixed, 1e3), (Cut::Hexahedra, 1.0)] {
        let mut mesh = cut_box([8, 2, 2], [0.5 * unit; 3], cut);
        warp(&mut mesh, 0.1 * unit);
        let mut problem = problem(&mesh);
        clamp(&mut problem, &mesh);
        problem.face_springs = (0..mesh.kinds.len()).step_by(3).map(corner_spring).collect();
        let mut on = Free::new(&mesh, &problem, &PARAMETERS, &[]).unwrap();
        with_threads(4, |cx| {
            on.set_density(cx, &noise(mesh.points.len(), 1)).unwrap();
            let load = noise(problem.fixed.len(), 3);
            let [mut u, mut left, mut force] = [(); 3].map(|()| vec![0.0; load.len()]);
            on.solve_roughly(cx, 1.0, &load, &mut u, &mut left).unwrap();
            on.multiply(cx, &u, &mut force);
            for (i, force) in force.iter().enumerate().filter(|(i, _)| !problem.fixed[*i]) {
                let known = load[i] - left[i];
                assert!((force - known).abs() < 1e-9, "{cut:?} {unit} {i} {force} {known}");
            }
        });
    }
}

/// For a part clamped at x = 0 under its own weight: the iterations, and the error of the compliance as the share of
/// the work that the forces left over do.
fn bent(mesh: &Mesh, parameters: &Parameters, density: impl Fn([f64; 3]) -> f64) -> (usize, f64) {
    bent_within(TOLERANCE, mesh, parameters, density)
}

fn bent_within(
    tolerance: f64,
    mesh: &Mesh,
    parameters: &Parameters,
    density: impl Fn([f64; 3]) -> f64,
) -> (usize, f64) {
    let mut problem = problem(mesh);
    clamp(&mut problem, mesh);
    let mut on = Free::new(mesh, &problem, parameters, &[]).unwrap();
    let load: Vec<f64> = on.volume_shares().iter().flat_map(|share| [0.0, 0.0, -share]).collect();
    let physical: Vec<f64> = mesh.points.iter().map(|x| density(*x)).collect();
    with_threads(4, |cx| {
        on.set_density(cx, &physical).unwrap();
        let mut u = vec![0.0; load.len()];
        let iterations = on.solve(cx, tolerance, &load, &mut u).unwrap();
        let off = dot(&u, &forces(&on, cx, &u)) / dot(&u, &load) - 1.0;
        (iterations, off.abs())
    })
}

#[test]
fn a_larger_tolerance_ends_earlier() {
    // By multigrid, and a single layer by its direct solver
    for cells in [[8, 4, 4], [16, 8, 1]] {
        let mesh = cut_box(cells, [0.25; 3], CUTS[0]);
        let iterations = |tolerance| bent_within(tolerance, &mesh, &PARAMETERS, |_| 1.0).0;
        let (few, many) = (iterations(1e-2), iterations(TOLERANCE));
        assert!(few < many, "{cells:?}: {few} {many}");
    }
}

/// Two bodies in a plane problem, of which one is clamped
#[test]
fn what_only_its_plane_holds_is_loose() {
    let mesh = cut_box([6, 2, 1], [1.0; 3], CUTS[0]);
    let mut problem = problem(&mesh);
    clamp(&mut problem, &mesh);
    problem
        .fixed
        .as_chunks_mut::<3>()
        .0
        .iter_mut()
        .for_each(|held| held[2] = true);
    let on = Free::new(&mesh, &problem, &PARAMETERS, &[]).unwrap();
    let physical: Vec<f64> = mesh.points.iter().map(|x| f64::from(x[0] != 3.0)).collect();
    let carries = |at: f64| {
        let load: Vec<f64> = mesh
            .points
            .iter()
            .flat_map(|x| [0.0, f64::from(x[0] == at), 0.0])
            .collect();
        let Volumes {
            of_nodes: volumes,
            idle,
            ..
        } = on.solid_volumes(&physical, 0.5, &load).unwrap();
        let left_out: Vec<bool> = volumes
            .iter()
            .zip(&physical)
            .map(|(v, rho)| *v == 0.0 && *rho > 0.5)
            .collect();
        assert_eq!(idle, left_out);
        let of = |right: bool| {
            mesh.points
                .iter()
                .zip(&volumes)
                .filter(move |(x, _)| (x[0] > 3.0) == right)
        };
        [false, true].map(|right| of(right).any(|(_, volume)| *volume > 0.0))
    };
    assert_eq!(carries(2.0), [true, false]);
    assert_eq!(carries(6.0), [false, false]);
}

/// As a part with thin struts gave: then the method smooths too much, and no longer comes closer.
#[test]
fn estimates_that_are_too_low_are_raised() {
    let mesh = cut_box([8, 4, 4], [0.25; 3], CUTS[0]);
    let mut problem = problem(&mesh);
    clamp(&mut problem, &mesh);
    let mut on = Free::new(&mesh, &problem, &PARAMETERS, &[]).unwrap();
    let load: Vec<f64> = on.volume_shares().iter().flat_map(|share| [0.0, 0.0, -share]).collect();
    with_threads(4, |cx| {
        on.set_density(cx, &vec![1.0; mesh.points.len()]).unwrap();
        let (mut before, mut after) = (vec![0.0; load.len()], vec![0.0; load.len()]);
        let known = on.solve(cx, TOLERANCE, &load, &mut before).unwrap();
        on.supports.multigrid.as_mut().unwrap().scale_estimates(0.3);
        let iterations = on.solve(cx, TOLERANCE, &load, &mut after).unwrap();
        assert!(iterations <= 3 * known, "{known} {iterations}");
        let size = largest_difference(&before, &vec![0.0; before.len()]);
        assert!(largest_difference(&before, &after) < 1e-6 * size);
    });
}

fn iterations(n: usize, cut: Cut, density: impl Fn([f64; 3]) -> f64) -> usize {
    bent(&cut_box([2 * n, n, n], [1.0 / n as f64; 3], cut), &PARAMETERS, density).0
}

#[test]
fn the_solver_needs_few_iterations() {
    for cut in CUTS {
        let [coarse, fine] = [8, 16].map(|n| iterations(n, cut, |_| 1.0));
        // Two beams in a void a million times softer
        let beams = iterations(16, cut, |x| if (x[2] - 0.5).abs() > 0.3 { 1.0 } else { 0.0 });
        println!("{cut:?}: {coarse} {fine}, beams {beams}");
        assert!(
            coarse <= 20 && fine <= coarse + 5 && beams <= 60,
            "{cut:?}: {coarse} {fine} {beams}"
        );
    }
}

/// A single layer whose nodes all moved within their plane, normal to `axis`
fn layer(axis: usize, cut: Cut) -> Mesh {
    let mut mesh = cut_box([24, 14, 1], [0.5, 0.5, 0.7], cut);
    let count = mesh.points.len() / 2;
    let moves = noise(2 * count, 3);
    for (i, x) in mesh.points.iter_mut().enumerate() {
        let inside = x[0] > 0.0;
        for d in 0..2 {
            x[d] += if inside {
                0.2 * (moves[2 * (i % count) + d] - 0.5)
            } else {
                0.0
            };
        }
        x.rotate_left(2 - axis);
    }
    shuffled(&mesh).0
}

/// The direct solver for a single layer against multigrid, also where the planes are loaded or supported differently.
#[test]
fn a_single_layer_needs_hardly_any_iterations() {
    for (axis, cut) in [(2, Cut::Hexahedra), (2, Cut::Prisms), (0, Cut::Hexahedra)] {
        for (flat, even, sprung) in [
            (true, true, false),
            (true, false, false),
            (false, false, false),
            (false, true, true),
        ] {
            let mesh = layer(axis, cut);
            let mut problem = problem(&mesh);
            // Before the axes were turned
            let own = |x: &[f64; 3]| {
                let mut x = *x;
                x.rotate_right(2 - axis);
                x
            };
            for (fixed, x) in problem.fixed.as_chunks_mut::<3>().0.iter_mut().zip(&mesh.points) {
                let clamped = own(x)[0] == 0.0;
                *fixed = std::array::from_fn(|d| clamped || (flat && d == axis));
            }
            if sprung {
                problem.face_springs.push(corner_spring(5));
            }
            let mut on = Free::new(&mesh, &problem, &PARAMETERS, &[]).unwrap();
            let load: Vec<f64> = mesh
                .points
                .iter()
                .zip(on.volume_shares())
                .flat_map(|(x, share)| {
                    let acts = even || own(x)[2] > 0.0;
                    let mut f = [0.3, 1.0, if even { 0.0 } else { 0.5 }].map(|f| if acts { f * share } else { 0.0 });
                    f.rotate_left(2 - axis);
                    f
                })
                .collect();
            // Two beams in a void a million times softer
            let is_solid = |x: &[f64; 3]| (own(x)[1] - 3.5).abs() > 1.5;
            let physical: Vec<f64> = mesh.points.iter().map(|x| f64::from(is_solid(x))).collect();
            with_threads(3, |cx| {
                on.set_density(cx, &physical).unwrap();
                let (mut u, mut other) = (vec![0.0; load.len()], vec![0.0; load.len()]);
                let iterations = on.solve(cx, TOLERANCE, &load, &mut u).unwrap();
                let name = format!("{axis} {cut:?} {flat} {even} {sprung}: {iterations}");
                println!("{name}");
                assert!(!on.supports.on_levels && iterations <= 10, "{name}");
                on.supports.sheet = None;
                on.solve(cx, TOLERANCE, &load, &mut other).unwrap();
                let most = other.iter().fold(0.0, |most: f64, u| most.max(u.abs()));
                assert!(largest_difference(&u, &other) < 1e-5 * most, "{name}");
            });
        }
    }
}

/// The energy of bending is tiny here, and rounding to single precision must not hide it from the coarse levels.
#[test]
fn slender_parts_need_few_iterations() {
    for (cells, cut) in [
        ([400, 3, 3], Cut::Hexahedra),
        ([400, 3, 3], Cut::Tetrahedra),
        ([200, 2, 2], Cut::Mixed),
        ([400, 2, 2], Cut::Prisms),
    ] {
        let (iterations, off) = bent(&cut_box(cells, [1.0; 3], cut), &PARAMETERS, |_| 1.0);
        println!("{cells:?} {cut:?}: {iterations}, off {off:.1e}");
        assert!(iterations <= 35 && off < 1e-7, "{cells:?} {cut:?}: {iterations} {off}");
    }
}

#[test]
fn flat_and_long_cells_need_few_iterations() {
    for cut in CUTS {
        for height in [0.3, 0.1, 0.02, 5.0, 50.0] {
            let (iterations, off) = bent(&cut_box([24, 12, 12], [1.0, 1.0, height], cut), &PARAMETERS, |_| 1.0);
            // The nodes in the middle of flat pyramids have no neighbor across the thin side.
            let limit = if matches!(cut, Cut::Pyramids | Cut::Mixed) {
                250
            } else {
                40
            };
            println!("{cut:?} {height}: {iterations}, off {off:.1e}");
            assert!(
                iterations <= limit && off < 1e-6,
                "{cut:?} {height}: {iterations} {off}"
            );
        }
    }
}

#[test]
fn bending_modes_need_few_iterations() {
    let beams = |x: [f64; 3]| if (x[2] - 0.5).abs() > 0.3 { 1.0 } else { 0.0 };
    let box_of = |cells, size| cut_box(cells, size, Cut::Hexahedra);
    for (name, limit, (iterations, off)) in [
        (
            "block",
            25,
            bent(&box_of([32, 16, 16], [1.0 / 16.0; 3]), &BENDING, |_| 1.0),
        ),
        (
            "beams in a void",
            60,
            bent(&box_of([32, 16, 16], [1.0 / 16.0; 3]), &BENDING, beams),
        ),
        (
            "thin plate",
            60,
            bent(&box_of([48, 24, 1], [1.0; 3]), &BENDING, |_| 1.0),
        ),
        (
            "flat cells",
            40,
            bent(&box_of([24, 12, 12], [1.0, 1.0, 0.1]), &BENDING, |_| 1.0),
        ),
        (
            "long cells",
            40,
            bent(&box_of([24, 12, 12], [1.0, 1.0, 5.0]), &BENDING, |_| 1.0),
        ),
    ] {
        println!("{name}: {iterations}, off {off:.1e}");
        assert!(iterations <= limit && off < 1e-6, "{name}: {iterations} {off}");
    }
}

/// On a few nodes the first estimate of the largest eigenvalue is hard to get.
#[test]
fn a_single_cube_needs_few_iterations() {
    let (iterations, _) = bent(&cut_box([1; 3], [1.0; 3], Cut::Tetrahedra), &PARAMETERS, |_| 1.0);
    assert!(iterations <= 10, "{iterations}");
}

/// Supports that hold single components, and three components spread over nodes.
#[test]
fn a_bar_on_rollers_stretches_as_in_the_book() {
    for cut in CUTS {
        let mesh = cut_box([8, 3, 3], [0.5; 3], cut);
        let mut problem = problem(&mesh);
        for (fixed, x) in problem.fixed.as_chunks_mut::<3>().0.iter_mut().zip(&mesh.points) {
            *fixed = x.map(|x| x == 0.0);
        }
        let mut on = Free::new(&mesh, &problem, &PARAMETERS, &[]).unwrap();
        // The forces of a stretch by a thousandth without support at the sides, from a free body
        let a = [
            [1e-3, 0.0, 0.0],
            [0.0, -POISSON * 1e-3, 0.0],
            [0.0, 0.0, -POISSON * 1e-3],
        ];
        let exact: Vec<f64> = mesh.points.iter().flat_map(|x| a.map(|row| dot(&row, x))).collect();
        with_threads(2, |cx| {
            let full = vec![1.0; mesh.points.len()];
            let mut free = Free::new(&mesh, &self::problem(&mesh), &PARAMETERS, &[]).unwrap();
            free.set_density(cx, &full).unwrap();
            let load = forces(&free, cx, &exact);
            on.set_density(cx, &full).unwrap();
            let both = [load.clone(), load.iter().map(|f| 2.0 * f).collect()].concat();
            let mut u = vec![0.0; both.len()];
            let needed = on.solve(cx, TOLERANCE, &both, &mut u).unwrap();
            assert!(needed <= 20, "{cut:?}: {needed} iterations");
            let (one, two) = u.split_at(exact.len());
            assert!(largest_difference(one, &exact) < 1e-7 * 4e-3, "{cut:?}");
            let twice: Vec<f64> = exact.iter().map(|x| 2.0 * x).collect();
            assert!(largest_difference(two, &twice) < 2e-7 * 4e-3, "{cut:?}");
            // From its own solution there is nothing left to do.
            assert!(on.solve(cx, TOLERANCE, &both, &mut u).unwrap() <= 1);
        });
    }
}

/// Pulled at one end and held by springs at the other: u = p / k + p x / E, whatever the cells and the springs.
#[test]
fn a_bar_on_springs_moves_as_in_the_book() {
    for cut in CUTS {
        let mesh = cut_box([8, 3, 3], [0.5; 3], cut);
        let full = vec![1.0; mesh.points.len()];
        let pressure = YOUNG * 1e-3;
        let stretch = |along: f64| -> Vec<f64> {
            let place = |x: &[f64; 3]| [along + 1e-3 * x[0], -POISSON * 1e-3 * x[1], -POISSON * 1e-3 * x[2]];
            mesh.points.iter().flat_map(place).collect()
        };
        with_threads(2, |cx| {
            let mut free = Free::new(&mesh, &problem(&mesh), &PARAMETERS, &[]).unwrap();
            free.set_density(cx, &full).unwrap();
            // At x = 0 the area of each node times the pressure, away from the bar
            let load = forces(&free, cx, &stretch(0.0));
            for stiffness in [1e-3, 1.0, 1e3, 1e9].map(|k| k * YOUNG) {
                let mut problem = problem(&mesh);
                problem.springs = vec![0.0; load.len()];
                for (i, x) in mesh.points.iter().enumerate() {
                    problem.fixed[3 * i + 1] = x[1] == 0.0;
                    problem.fixed[3 * i + 2] = x[2] == 0.0;
                    if x[0] == 0.0 {
                        problem.springs[3 * i] = -load[3 * i] / pressure * stiffness;
                        // A spring on a held component does nothing.
                        problem.springs[3 * i + 1] = if x[1] == 0.0 { 7.0 } else { 0.0 };
                    } else {
                        problem.load[3 * i] = load[3 * i];
                    }
                }
                let exact = stretch(pressure / stiffness);
                let mut on = Free::new(&mesh, &problem, &PARAMETERS, &[]).unwrap();
                on.set_density(cx, &full).unwrap();
                let mut u = vec![0.0; load.len()];
                let needed = on.solve(cx, TOLERANCE, &problem.load, &mut u).unwrap();
                assert!(needed <= 40, "{cut:?} {stiffness}: {needed} iterations");
                let largest = exact.iter().fold(0.0, |a: f64, b| a.max(b.abs()));
                assert!(largest_difference(&u, &exact) < 1e-6 * largest, "{cut:?} {stiffness}");

                // Force² × (one over the springs, one over the bar); the area is 1.5².
                let compliance = 2.25 * pressure * (pressure / stiffness + 4.0 * 1e-3);
                let solid = State {
                    design: vec![1.0; mesh.kinds.len()],
                    iterations: 0,
                    beta: 1.0,
                    contact: vec![],
                    asymptotes: vec![],
                    finished: vec![],
                };
                let parameters = Parameters {
                    volume_fraction: 1.0,
                    ..PARAMETERS
                };
                let mut job = Optimization::on_mesh(&mesh, problem, parameters, Some(solid)).unwrap();
                job.step(cx).unwrap();
                let found = job.last().unwrap().compliance;
                assert!(
                    (found / compliance - 1.0).abs() < 1e-6,
                    "{cut:?} {stiffness}: {found} {compliance}"
                );
            }
        });
    }
}

/// Springs do not follow the density, so they may hold places without material.
#[test]
fn stiff_springs_beside_void_do_not_disturb_the_solver() {
    let mesh = cut_box([16, 6, 6], [0.5; 3], Cut::Mixed);
    let mut problem = problem(&mesh);
    problem.springs = mesh
        .points
        .iter()
        .flat_map(|x| [if x[0] == 0.0 { 1e6 * YOUNG } else { 0.0 }; 3])
        .collect();
    let density: Vec<f64> = mesh.points.iter().map(|x| f64::from(u8::from(x[2] < 1.6))).collect();
    let load: Vec<f64> = mesh
        .points
        .iter()
        .flat_map(|x| [0.0, if x[0] == 8.0 && x[2] == 0.0 { 1.0 } else { 0.0 }, 0.0])
        .collect();
    let run = |problem: &Problem| {
        with_threads(2, |cx| {
            let mut on = Free::new(&mesh, problem, &PARAMETERS, &[]).unwrap();
            on.set_density(cx, &density).unwrap();
            let mut u = vec![0.0; load.len()];
            (on.solve(cx, TOLERANCE, &load, &mut u).unwrap(), dot(&u, &load))
        })
    };
    let (on_springs, first) = run(&problem);
    problem.springs = vec![];
    clamp(&mut problem, &mesh);
    let (clamped, second) = run(&problem);
    println!("{on_springs} iterations on springs, {clamped} clamped");
    assert!(on_springs <= clamped + clamped / 4 + 2, "{on_springs} and {clamped}");
    assert!((first / second - 1.0).abs() < 1e-4, "{first} {second}");
}

#[test]
fn what_nothing_holds_is_reported() {
    let mesh = cut_box([4, 2, 2], [0.5; 3], Cut::Tetrahedra);
    let mut on = Free::new(&mesh, &problem(&mesh), &PARAMETERS, &[]).unwrap();
    with_threads(1, |cx| {
        on.set_density(cx, &vec![1.0; mesh.points.len()]).unwrap();
        let mut load = vec![0.0; 3 * mesh.points.len()];
        load[2] = 1.0;
        let result = on.solve(cx, TOLERANCE, &load, &mut vec![0.0; load.len()]);
        assert!(matches!(result, Err(JobError::NotConverged { .. })), "{result:?}");
    });
}

/// A cantilever of 8 × 2 × 3 of all four kinds with a solid end and a hole, in any units.
struct Case {
    length: f64,
    young: f64,
    load: f64,
    refine: usize,
    bending_modes: bool,
}

const CASE: Case = Case {
    length: 1.0,
    young: 100.0,
    load: 0.4,
    refine: 1,
    bending_modes: false,
};

const BENT: Case = Case {
    bending_modes: true,
    ..CASE
};

impl Case {
    fn build(&self) -> (Mesh, Problem) {
        let size = 0.5 / self.refine as f64;
        let mesh = cut_box([16, 4, 6].map(|n| n * self.refine), [size; 3], Cut::Mixed);
        let mut problem = problem(&mesh);
        problem.material.young = self.young;
        clamp(&mut problem, &mesh);
        let end: Vec<usize> = (0..mesh.points.len())
            .filter(|n| mesh.points[*n][0] > 8.0 - 1e-9)
            .collect();
        // The same force per node of the end; its edges get too much, which does not matter here.
        end.iter()
            .for_each(|n| problem.load[3 * n + 1] = -self.load / end.len() as f64);
        // Springs across there, together a hundredth as stiff as E times the length
        problem.springs = vec![0.0; problem.load.len()];
        end.iter()
            .for_each(|n| problem.springs[3 * n + 2] = 0.01 * self.young * self.length / end.len() as f64);
        let mut first = 0;
        for (kind, zone) in mesh.kinds.iter().zip(&mut problem.zones) {
            let nodes = &mesh.nodes[first..first + kind.nodes()];
            first += kind.nodes();
            let center: [f64; 3] = std::array::from_fn(|d| {
                nodes.iter().map(|n| mesh.points[*n as usize][d]).sum::<f64>() / nodes.len() as f64
            });
            if center[0] > 7.0 {
                *zone = Zone::Solid;
            } else if (3.0..5.0).contains(&center[0]) && (1.0..2.0).contains(&center[2]) {
                *zone = Zone::Void;
            }
        }
        let points = mesh.points.iter().map(|x| x.map(|x| x * self.length)).collect();
        (Mesh { points, ..mesh }, problem)
    }

    fn parameters(&self) -> Parameters {
        Parameters {
            filter_radius: PARAMETERS.filter_radius * self.length,
            bending_modes: self.bending_modes,
            ..PARAMETERS
        }
    }

    fn start(&self, from: Option<State>) -> Optimization {
        let (mesh, problem) = self.build();
        Optimization::on_mesh(&mesh, problem, self.parameters(), from).unwrap()
    }
}

fn finish(mut job: Optimization, threads: usize) -> Optimization {
    with_threads(threads, |cx| while job.step(cx).unwrap() == Status::Running {});
    job
}

#[test]
fn the_number_of_threads_changes_nothing() {
    for case in [CASE, BENT] {
        let one = finish(case.start(None), 1);
        for threads in [2, 8] {
            let other = finish(case.start(None), threads);
            assert_eq!(other.state(), one.state());
            assert_eq!(other.physical(), one.physical());
            assert_eq!(other.last(), one.last());
        }
    }
}

#[test]
fn units_change_nothing() {
    for of in [CASE, BENT] {
        let one = finish(of.start(None), 4);
        let compliance = |job: &Optimization| job.last().unwrap().compliance;
        for (length, young, load) in [(1.0, 1.0, 1e6), (1.0, 1e-6, 1.0), (1e3, 1.0, 1.0), (1e-3, 2.1e9, 1e3)] {
            let case = Case {
                length: of.length * length,
                young: of.young * young,
                load: of.load * load,
                ..of
            };
            let other = finish(case.start(None), 4);
            let difference = largest_difference(&other.state().design, &one.state().design);
            assert!(difference < 1e-5, "{length} {young} {load}: {difference}");
            // Force² / (E · length)
            let expected = compliance(&one) * load * load / (young * length);
            assert!((compliance(&other) / expected - 1.0).abs() < 1e-6);
            assert!((other.last().unwrap().volume - one.last().unwrap().volume).abs() < 1e-6);
        }
    }
}

#[test]
fn the_design_hardly_depends_on_the_mesh() {
    for case in [CASE, BENT] {
        let results = [1, 2, 3].map(|refine| {
            let last = finish(Case { refine, ..case }.start(None), 4).last().unwrap();
            (last.compliance, last.volume)
        });
        println!("{results:?}");
        let step = |i: usize| (results[i + 1].0 / results[i].0 - 1.0).abs();
        assert!(step(0) < 0.15 && step(1) < 0.6 * step(0), "{results:?}");
        assert!(results.iter().all(|r| (r.1 - 0.4).abs() < 0.02), "{results:?}");
    }
}

#[test]
fn numbers_and_loose_nodes_change_nothing() {
    let (mesh, problem) = CASE.build();
    let one = finish(CASE.start(None), 2);
    let (mut other, nodes, cells) = shuffled(&mesh);
    let mut moved = Problem {
        load: nodes
            .iter()
            .flat_map(|n| &problem.load[3 * n..3 * n + 3])
            .copied()
            .collect(),
        fixed: nodes
            .iter()
            .flat_map(|n| &problem.fixed[3 * n..3 * n + 3])
            .copied()
            .collect(),
        springs: nodes
            .iter()
            .flat_map(|n| &problem.springs[3 * n..3 * n + 3])
            .copied()
            .collect(),
        zones: cells.iter().map(|c| problem.zones[*c]).collect(),
        ..problem
    };
    // Far away, not even a number, and held
    other.points.extend([[1e6; 3], [f64::NAN; 3]]);
    moved.load.extend([0.0; 6]);
    moved.fixed.extend([true; 6]);
    moved.springs.extend([1.0; 6]);
    let job = finish(Optimization::on_mesh(&other, moved, PARAMETERS, None).unwrap(), 2);
    let design: Vec<f64> = cells.iter().map(|c| one.state().design[*c]).collect();
    let mut physical: Vec<f64> = nodes.iter().map(|n| one.physical()[*n]).collect();
    physical.extend([0.0; 2]);
    assert!(largest_difference(&job.state().design, &design) < 1e-5);
    assert!(largest_difference(job.physical(), &physical) < 1e-5);
    assert_eq!(job.physical()[nodes.len()..], [0.0; 2]);
}

#[test]
fn a_saved_run_goes_on() {
    let whole = finish(CASE.start(None), 3);
    let mut job = CASE.start(None);
    job.set_max_iterations(7);
    let saved = finish(job, 3).state().clone();
    let rest = finish(CASE.start(Some(saved)), 3);
    assert_eq!(rest.state().iterations, 12);
    assert!(largest_difference(&rest.state().design, &whole.state().design) < 1e-5);
}

#[test]
fn what_cannot_be_computed_is_refused() {
    let refusal = |change: fn(&mut Mesh, &mut Problem, &mut Parameters)| {
        let (mut mesh, mut problem) = CASE.build();
        let mut parameters = PARAMETERS;
        change(&mut mesh, &mut problem, &mut parameters);
        let refused = Optimization::on_mesh(&mesh, problem, parameters, None).err();
        refused.map_or(String::new(), |e| e.to_string())
    };
    let says = |text: &str, change: fn(&mut Mesh, &mut Problem, &mut Parameters)| {
        let message = refusal(change);
        assert!(message.contains(text), "{message:?} does not contain {text:?}");
    };
    fn loose(mesh: &mut Mesh, problem: &mut Problem) -> usize {
        mesh.points.push([0.0; 3]);
        problem.load.extend([0.0; 3]);
        problem.fixed.extend([false; 3]);
        problem.springs.extend([0.0; 3]);
        problem.load.len() - 3
    }
    assert_eq!(refusal(|_, _, _| ()), "");
    says("no cells", |m, _, _| *m = Mesh::default());
    says("nodes for the cells", |m, _, _| m.nodes.truncate(9));
    says("a cell has the node 99999", |m, _, _| m.nodes[9] = 99_999);
    says("not a number", |m, _, _| m.points[7][1] = f64::NAN);
    says(
        "1 cells of the mesh are flat or turned inside out; the first is number 3",
        |m, _, _| {
            // The third cell is a prism; its base changes places with its top.
            assert_eq!(m.kinds[2], CellKind::Prism);
            let (base, top) = m.nodes[12..18].split_at_mut(3);
            base.swap_with_slice(top);
        },
    );
    says("no size", |m, _, _| m.points.fill([1.0; 3]));
    says("belongs to no cell", |m, p, _| {
        let at = loose(m, p);
        p.load[at] = 1.0;
    });
    says("nothing holds the part in the x direction", |m, p, _| {
        let at = loose(m, p);
        p.fixed.fill(false);
        p.fixed[at..].fill(true);
    });
    says("Young", |_, p, _| p.material.young = 0.0);
    says("filter radius", |_, _, p| p.filter_radius = 0.0);
}

/// An eighth of the cells is a quarter of the volume here.
#[test]
fn solid_zones_above_the_target_volume_are_refused() {
    let mut mesh = cut_box([8, 1, 1], [1.0; 3], Cut::Hexahedra);
    for x in &mut mesh.points {
        x[0] = if x[0] == 8.0 { 7.0 + 7.0 / 3.0 } else { x[0] };
    }
    let mut problem = problem(&mesh);
    clamp(&mut problem, &mesh);
    problem.load[5] = 1.0;
    problem.zones[7] = Zone::Solid;
    let refusal = |volume_fraction: f64| {
        let parameters = Parameters {
            volume_fraction,
            ..PARAMETERS
        };
        let refused = Optimization::on_mesh(&mesh, problem.clone(), parameters, None).err();
        refused.map(|e| e.to_string())
    };
    assert_eq!((refusal(0.25), refusal(0.3)), (None, None));
    assert!(refusal(0.249).unwrap().contains("25.00 %"));
}

#[test]
fn a_saved_design_must_fit_the_mesh() {
    let (mesh, problem) = CASE.build();
    let unfit = |cells: usize| {
        let from = State {
            design: vec![0.5; cells],
            iterations: 3,
            beta: 1.0,
            contact: vec![],
            asymptotes: vec![],
            finished: vec![],
        };
        Optimization::on_mesh(&mesh, problem.clone(), PARAMETERS, Some(from)).is_err()
    };
    assert!(!unfit(mesh.kinds.len()) && unfit(mesh.kinds.len() - 1));
}

/// A cancel has to take effect within a second, wherever in the first iteration it comes.
#[test]
#[ignore = "takes half a minute"]
fn a_cancel_during_a_large_solve_is_quick() {
    let mesh = cut_box([144, 48, 48], [10.0 / 48.0; 3], Cut::Hexahedra);
    let mut problem = problem(&mesh);
    clamp(&mut problem, &mesh);
    let last = problem.load.len() - 1;
    problem.load[last] = 1.0;
    let pool = NativePool::new(4).unwrap();
    for (id, delay) in (1..).zip([20, 300, 700, 1200, 2000, 3000]) {
        let mut job = Optimization::on_mesh(&mesh, problem.clone(), PARAMETERS, None).unwrap();
        let cancel = CancelWord::new();
        let cx = Context {
            pool: &pool,
            cancel: &cancel,
            id,
        };
        let took = std::thread::scope(|scope| {
            let asked = scope.spawn(|| {
                std::thread::sleep(Duration::from_millis(delay));
                cancel.request(id);
                Instant::now()
            });
            assert_eq!(job.step(&cx), Err(JobError::Cancelled), "after {delay} ms");
            asked.join().unwrap().elapsed()
        });
        println!("cancel after {delay} ms took {took:?}");
        assert!(took < Duration::from_secs(1), "{took:?}");
    }
}
