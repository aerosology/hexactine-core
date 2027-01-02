//! A share of a part that its mirror plane holds in another way under each load, where the density stays while the loads change.

use super::{CellKind, Discretization, Grid, Mesh};
use crate::accelerator::{Accelerator, Answer, System};
use crate::grid::{Cubes, corners};
use crate::job::{CancelWord, Context};
use crate::mesh::Free;
use crate::pool::NativePool;
use crate::problem::{FaceSpring, Material, Parameters, Problem};
use crate::symmetry::{Image, Images, Loads, Turn};
use std::sync::{Arc, Mutex};

const CELLS: [usize; 3] = [20, 8, 10];
const WAYS: [Loads; 2] = [Loads::Kept, Loads::Reversed];
/// By number in a hexahedron of a mesh, its corners as in a cell of a grid
const CORNERS: [usize; 8] = [0, 1, 3, 2, 4, 5, 7, 6];

fn grid() -> Grid {
    Grid {
        cells: CELLS,
        size: [0.5; 3],
        origin: [0.0; 3],
    }
}

fn parameters() -> Parameters {
    Parameters {
        volume_fraction: 1.0,
        penalty: 3.0,
        epsilon: 1e-6,
        filter_radius: 1.0,
        move_limit: 0.1,
        beta_interval: 1,
        beta_max: 1.0,
        max_iterations: 1,
        tolerance: 1e-5,
        max_compliance: None,
        max_displacement: None,
        max_stress: None,
        least_frequency: None,
        conservatism: None,
        bending_modes: false,
        solver_tolerance: None,
    }
}

/// On springs over the faces at x = 0, for as many loads, which are beside the point here. `corner`: the one of a grid for each of a cell
fn problem(loads: usize, corner: impl Fn(usize) -> usize) -> Problem {
    let grid = grid();
    let material = Material {
        young: 70.0,
        poisson: 0.3,
    };
    let n: [f64; 8] = std::array::from_fn(|c| if corner(c) & 1 == 0 { 0.25 } else { 0.0 });
    let mut shape = [0.0; 36];
    let pairs = (0..8).flat_map(|a| (a..8).map(move |b| (a, b)));
    pairs.zip(&mut shape).for_each(|((a, b), to)| *to = 0.25 * n[a] * n[b]);
    let at_end = (0..grid.cell_count()).filter(|cell| cell % CELLS[0] == 0);
    let springs = at_end.map(|cell| FaceSpring {
        cell,
        shape,
        stiffness: [90.0, 40.0, 40.0],
    });
    Problem {
        load: vec![0.0; 3 * loads * grid.node_count()],
        face_springs: springs.collect(),
        ..Problem::new(material, grid.cell_count(), grid.node_count()).unwrap()
    }
}

fn cubes(loads: usize) -> Cubes {
    let by_load = WAYS.map(|way| [None, Some(way), None]);
    Cubes::new(&grid(), None, None, &problem(loads, |c| c), &parameters(), &by_load).unwrap()
}

fn free() -> Free {
    let grid = grid();
    let mesh = Mesh {
        points: grid.places().unwrap(),
        kinds: vec![CellKind::Hexahedron; grid.cell_count()],
        nodes: (0..grid.cell_count())
            .flat_map(|cell| CORNERS.map(|corner| corners(CELLS, cell)[corner] as u32))
            .collect(),
    };
    let on_plane = || (0..grid.node_count()).filter(|node| node / (CELLS[0] + 1) % (CELLS[1] + 1) == CELLS[1]);
    let by_load = WAYS.map(|way| {
        let all = Image::all(&[Image {
            turn: Turn::mirror(1),
            loads: Some(way),
        }]);
        let of = |node: usize| Images {
            node: node as u32,
            all: all.clone(),
        };
        on_plane().map(of).collect()
    });
    Free::new(&mesh, &problem(2, |c| CORNERS[c]), &parameters(), &by_load).unwrap()
}

#[derive(Clone, Copy)]
enum Step<'a> {
    Density(&'a [f64]),
    Solid(&'a [f64]),
    Load(usize),
}

fn solved(on: &mut dyn Discretization, cx: &Context<'_>) -> (usize, Vec<f64>) {
    let load: Vec<f64> = (0..3 * on.nodes()).map(|i| (i * 7919 % 1009) as f64 / 1008.0).collect();
    let mut u = vec![0.0; load.len()];
    (on.solve(cx, 1e-10, &load, &mut u).unwrap(), u)
}

fn take(on: &mut dyn Discretization, cx: &Context<'_>, step: Step<'_>) {
    match step {
        Step::Density(density) => on.set_density(cx, density),
        Step::Solid(density) => on.set_solid(cx, density, 0.5),
        Step::Load(number) => on.set_load(number),
    }
    .unwrap();
}

/// After each step the part moves as one that knew nothing else before, and the solver is as fast.
#[test]
fn a_part_that_is_held_in_another_way_keeps_its_density() {
    let even = vec![0.3; grid().node_count()];
    let thick = |at: [f64; 3]| {
        if (at[2] - 2.5).abs() < 1.1 || at[0] < 1.0 {
            1.0
        } else {
            0.0
        }
    };
    let strut: Vec<f64> = grid().places().unwrap().into_iter().map(thick).collect();
    let steps = [
        Step::Density(&even),
        Step::Load(1),
        Step::Load(0),
        Step::Density(&strut),
        Step::Load(1),
        Step::Density(&even),
        Step::Load(0),
        Step::Solid(&strut),
        Step::Load(1),
        Step::Load(0),
        Step::Density(&strut),
        Step::Load(1),
    ];
    type Make = fn() -> Box<dyn Discretization>;
    let kinds: [(&str, Make); 3] = [
        ("cubes, for kinds of movements", || Box::new(cubes(0))),
        ("cubes, for loads", || Box::new(cubes(2))),
        ("a mesh", || Box::new(free())),
    ];
    let (pool, cancel) = (NativePool::new(3).unwrap(), CancelWord::new());
    let cx = &Context {
        pool: &pool,
        cancel: &cancel,
        id: 1,
    };
    for (name, make) in kinds {
        let mut on = make();
        let (mut density, mut number) = (steps[0], 0);
        for (n, step) in steps.into_iter().enumerate() {
            take(&mut *on, cx, step);
            match step {
                Step::Load(other) => number = other,
                other => density = other,
            }
            let mut fresh = make();
            take(&mut *fresh, cx, Step::Load(number));
            take(&mut *fresh, cx, density);
            let ((most, known), (iterations, found)) = (solved(&mut *fresh, cx), solved(&mut *on, cx));
            let largest = known.iter().fold(0.0, |most: f64, u| most.max(u.abs()));
            let apart = known.iter().zip(&found).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
            assert!(apart < 1e-6 * largest, "{name}, step {n}: {apart} of {largest}");
            assert!(
                iterations <= most + most / 5 + 1,
                "{name}, step {n}: {iterations} {most}"
            );
        }
    }
}

/// Keeps of the last system what depends on the load.
struct Card(Arc<Mutex<(Vec<u32>, Vec<f32>)>>);

impl Accelerator for Card {
    fn set(&mut self, system: &System<'_>) -> bool {
        *self.0.lock().unwrap() = (system.fixed.to_vec(), system.direct.to_vec());
        true
    }

    /// The processor solves in its place.
    fn solve(&mut self, _: &[Vec<f32>; 3], _: &mut [Vec<f32>; 3], _: f64, _: f64) -> Option<Answer> {
        None
    }
}

#[test]
fn a_graphics_card_gets_the_system_of_the_present_load() {
    let density = vec![0.3; grid().node_count()];
    let (pool, cancel) = (NativePool::new(3).unwrap(), CancelWord::new());
    let cx = &Context {
        pool: &pool,
        cancel: &cancel,
        id: 1,
    };
    for loads in [0, 2] {
        let with_card = || {
            let (mut on, seen) = (cubes(loads), Arc::default());
            on.accelerate(Box::new(Card(Arc::clone(&seen))));
            on.set_density(cx, &density).unwrap();
            (on, seen)
        };
        let (mut on, seen) = with_card();
        for number in [0, 1, 0, 1] {
            let (mut fresh, known) = with_card();
            for on in [&mut on, &mut fresh] {
                on.set_load(number).unwrap();
                solved(on, cx);
            }
            assert!(
                *seen.lock().unwrap() == *known.lock().unwrap(),
                "{loads} loads, {number}"
            );
        }
    }
}
