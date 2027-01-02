//! Buckling and natural frequencies of finished parts as they come from a file, against struts and rods of which they are known: buckling after
//! Euler with the shear after Engesser, bending after Timoshenko, stretching from the speed of sound.

mod support;

use std::f64::consts::PI;
use support::*;
use topo_core::discretization::{Grid, place as place_of};
use topo_core::job::{CancelWord, Context, JobError};
use topo_core::pool::NativePool;
use topo_core::problem::Material;
use topo_geom::Surface;
use topo_geom::finished::{Bucklings, FinishedPart, Vibration};
use topo_geom::place::{FaceCondition, Mass, Per, Swinging, plan};
use topo_geom::run::PartInGrid;

/// In mm, N and t
const LENGTH: f64 = 100.0;
const YOUNG: f64 = 210_000.0;
const DENSITY: f64 = 7.85e-9;
const FORCE: f64 = 1000.0;

/// With its conditions, in any unit
struct Case {
    surface: Surface,
    conditions: Vec<FaceCondition>,
    together: Vec<Vec<usize>>,
    load: usize,
    cell: f64,
    material: Material,
    swinging: Option<Swinging>,
    /// Of a place on a grid with cells of this size
    density: Box<dyn Fn([f64; 3]) -> f64 + Sync>,
    /// Whether it differs a little at one corner, so that nothing is symmetric
    uneven: bool,
    /// So many cells more on one side along y
    beside: usize,
    threads: usize,
}

fn case(surface: Surface, conditions: Vec<FaceCondition>, cell: f64) -> Case {
    Case {
        surface,
        conditions,
        together: vec![],
        load: 0,
        cell,
        material: Material {
            young: YOUNG,
            poisson: 0.0,
        },
        swinging: Some(Swinging {
            density: DENSITY,
            masses: vec![],
        }),
        density: Box::new(|_| 1.0),
        uneven: false,
        beside: 0,
        threads: 4,
    }
}

fn with<T>(threads: usize, run: impl FnOnce(&Context<'_>) -> T) -> T {
    let (pool, cancel) = (NativePool::new(threads).unwrap(), CancelWord::new());
    run(&Context {
        pool: &pool,
        cancel: &cancel,
        id: 1,
    })
}

impl Case {
    fn finished(&self, cx: &Context<'_>) -> (FinishedPart, Grid) {
        let mut grid = plan(&self.surface, self.cell, &[], false, cx).unwrap().grid;
        grid.cells[1] += self.beside;
        let mut density: Vec<f64> = grid.places().unwrap().into_iter().map(&self.density).collect();
        if self.uneven {
            density[0] += 1e-3;
        }
        let part = PartInGrid {
            surface: Surface {
                points: self.surface.points.clone(),
                triangles: self.surface.triangles.clone(),
            },
            volume: None,
            grid,
            material: self.material,
            conditions: self.conditions.clone(),
            together: self.together.clone(),
            weights: vec![],
            worst: false,
            swinging: self.swinging.clone(),
            chosen: vec![],
            mirror_each: false,
            half: [None; 3],
        };
        let finished = FinishedPart {
            part,
            load: self.load,
            density,
            level: 0.5,
        };
        (finished, grid)
    }

    fn buckling(&self) -> Result<Bucklings, JobError> {
        with(self.threads, |cx| {
            let mut search = self.finished(cx).0.buckling(None, cx)?;
            for _ in 0..500 {
                assert!((0.0..1.0).contains(&search.fraction()));
                if let Some(found) = search.step(cx)? {
                    return Ok(found);
                }
            }
            panic!("no end")
        })
    }

    fn factors(&self) -> Vec<f64> {
        self.buckling().unwrap().all.iter().map(|one| one.factor).collect()
    }

    fn vibrations(&self) -> Result<Vec<Vibration>, JobError> {
        with(self.threads, |cx| {
            let mut search = self.finished(cx).0.vibrations(None, cx)?;
            loop {
                assert!((0.0..1.0).contains(&search.fraction()));
                if let Some(found) = search.step(cx)? {
                    return Ok(found);
                }
            }
        })
    }

    fn frequencies(&self) -> Vec<f64> {
        self.vibrations().unwrap().iter().map(|one| one.frequency).collect()
    }

    /// Along which axes the movement on one side of the middle is exactly that on the other one, or the opposite: only if it was made from that.
    fn mirrored(&self, shape: &[[f32; 3]]) -> [bool; 3] {
        let (_, grid) = with(1, |cx| self.finished(cx));
        let count = grid.cells.map(|n| n + 1);
        [0, 1, 2].map(|d| {
            let both = |like: f32| {
                (0..shape.len()).all(|node| {
                    let mut at = place_of(count, node);
                    at[d] = count[d] - 1 - at[d];
                    let image = shape[at[0] + count[0] * (at[1] + count[1] * at[2])];
                    (0..3).all(|c| shape[node][c] == if c == d { -like } else { like } * image[c])
                })
            };
            both(1.0) || both(-1.0)
        })
    }
}

fn end(surface: &Surface, axis: [f64; 3], at: f64) -> Vec<u32> {
    let along = |p: [f64; 3]| (0..3).map(|c| p[c] * axis[c]).sum::<f64>();
    where_all(surface, |p| (along(p) - at).abs() < 1e-3)
}

fn pull(triangles: Vec<u32>, force: [f64; 3]) -> FaceCondition {
    FaceCondition::Force {
        triangles,
        force,
        per: Per::Total,
        aim: None,
    }
}

fn held(triangles: Vec<u32>) -> FaceCondition {
    FaceCondition::Fixed {
        triangles,
        components: [true; 3],
    }
}

fn block(size: [f64; 3]) -> Surface {
    open("", &text(&cuboid([0.0; 3], size, 1))).unwrap().surface
}

const ALONG: [f64; 3] = [1.0, 0.0, 0.0];

/// Held at one end and pushed at the other
fn strut(width: f64, height: f64, cell: f64) -> Case {
    let surface = block([LENGTH, width, height]);
    let conditions = vec![
        held(end(&surface, ALONG, 0.0)),
        pull(end(&surface, ALONG, LENGTH), [-FORCE, 0.0, 0.0]),
    ];
    case(surface, conditions, cell)
}

fn all_close(found: &[f64], known: &[f64], by: f64) {
    assert_eq!(found.len(), known.len());
    for (found, known) in found.iter().zip(known) {
        assert!((found / known - 1.0).abs() < by, "{found} {known}");
    }
}

/// Bending across `height`: so many `quarters` of a wave, an odd number as one end is free
fn known(width: f64, height: f64, poisson: f64, quarters: f64) -> f64 {
    let euler = (quarters * PI).powi(2) / 4.0 * YOUNG * width * height.powi(3) / 12.0 / LENGTH.powi(2);
    euler / (1.0 + euler * 2.0 * (1.0 + poisson) / (YOUNG * width * height * 5.0 / 6.0)) / FORCE
}

#[test]
fn a_strut_buckles_first_across_its_thin_side_and_as_a_whole_like_its_quarter() {
    let quarter = strut(20.0, 10.0, 2.5);
    let found = quarter.buckling().unwrap();
    all_close(
        &quarter.factors()[..2],
        &[known(20.0, 10.0, 0.0, 1.0), known(10.0, 20.0, 0.0, 1.0)],
        0.015,
    );
    assert!(found.at_most.is_none());
    let whole = Case {
        uneven: true,
        ..strut(20.0, 10.0, 2.5)
    };
    all_close(&whole.factors(), &quarter.factors(), 1e-4);
    for one in &found.all {
        assert_eq!(quarter.mirrored(&one.shape), [false, true, true]);
    }
    assert_eq!(whole.mirrored(&whole.buckling().unwrap().all[0].shape), [false; 3]);
    // It gives way at the end that is held, and the other one moves the farthest.
    let first = &found.all[0];
    let most = (0..first.strain.len()).max_by(|a, b| first.strain[*a].total_cmp(&first.strain[*b]));
    assert!(most.unwrap() % 41 <= 1);
    let farthest = first.shape.iter().map(|u| u[2].abs()).fold(0.0, f32::max);
    assert!(farthest > 0.99 && first.shape[40][2].abs() > 0.99);
}

#[test]
fn a_strut_buckles_as_is_known_even_with_a_single_layer_of_cells() {
    for cell in [10.0, 5.0, 2.5, 1.25] {
        let mut strut = strut(10.0, 10.0, cell);
        strut.material.poisson = 0.3;
        let found = strut.buckling().unwrap().all;
        assert_eq!(found.len(), 3);
        // Both ways alike
        let once = known(10.0, 10.0, 0.3, 1.0);
        all_close(&[found[0].factor, found[1].factor], &[once; 2], 0.015);
        let by = if cell == 10.0 { 0.05 } else { 0.02 };
        all_close(&[found[2].factor], &[known(10.0, 10.0, 0.3, 3.0)], by);
        assert!(found[0].thickness.is_none(), "it ends on the borders of cells");
    }
}

/// Its borders cut through cells, of which only the share in the strut counts.
#[test]
fn a_strut_askew_in_the_grid_buckles_at_nearly_the_same_load() {
    let (a, b) = (0.6f64, 0.4f64);
    let turn = |[x, y, z]: [f64; 3]| {
        let along = a.cos() * x - a.sin() * y;
        [
            b.cos() * along - b.sin() * z,
            a.sin() * x + a.cos() * y,
            b.sin() * along + b.cos() * z,
        ]
    };
    let mut triangles = cuboid([0.0; 3], [LENGTH, 10.0, 10.0], 1);
    triangles.iter_mut().flatten().for_each(|p| *p = turn(*p));
    let surface = open("", &text(&triangles)).unwrap().surface;
    let axis = turn(ALONG);
    let conditions = vec![
        held(end(&surface, axis, 0.0)),
        pull(end(&surface, axis, LENGTH), axis.map(|x| -FORCE * x)),
    ];
    let askew = Case {
        material: Material {
            young: YOUNG,
            poisson: 0.3,
        },
        ..case(surface, conditions, 2.5)
    };
    let first = &askew.buckling().unwrap().all[0];
    all_close(&[first.factor], &[known(10.0, 10.0, 0.3, 1.0)], 0.03);
    // Its four cells count along the axes of the grid, and across them as well.
    let thick = first.thickness.unwrap();
    assert!((2.0..4.5).contains(&thick), "{thick}");
}

/// Pushed in its plane at its end, a thin plate gives way to its side and turns: after Prandtl. The stress on one side of its middle is the
/// opposite of that on the other one.
#[test]
fn a_plate_gives_way_to_its_side_as_is_known_and_as_a_whole_like_its_half() {
    let of = |uneven| {
        let surface = block([LENGTH, 20.0, 5.0]);
        let conditions = vec![
            held(end(&surface, ALONG, 0.0)),
            pull(end(&surface, ALONG, LENGTH), [0.0, FORCE, 0.0]),
        ];
        Case {
            uneven,
            ..case(surface, conditions, 1.25)
        }
    };
    let (half, whole) = (of(false), of(true));
    let bends = YOUNG * 20.0 * 5.0f64.powi(3) / 12.0;
    let twists = YOUNG / 2.0 * 20.0 * 5.0f64.powi(3) / 3.0 * (1.0 - 0.63 * 5.0 / 20.0);
    // That it bends in its plane before makes it a little stronger.
    let known = 4.013 * (bends * twists / (1.0 - 0.25f64.powi(2))).sqrt() / LENGTH.powi(2) / FORCE;
    all_close(&half.factors()[..1], &[known], 0.05);
    all_close(&half.factors(), &whole.factors(), 1e-4);
    assert_eq!(
        half.mirrored(&half.buckling().unwrap().all[0].shape),
        [false, false, true]
    );
}

#[test]
fn a_part_beside_the_middle_of_its_grid_is_computed_as_a_whole() {
    let of = |uneven| Case {
        beside: 2,
        uneven,
        ..strut(20.0, 10.0, 2.5)
    };
    let (even, uneven) = (of(false), of(true));
    all_close(&even.frequencies(), &uneven.frequencies(), 1e-5);
    all_close(&even.factors(), &uneven.factors(), 1e-4);
}

#[test]
fn only_the_chosen_load_buckles_a_part() {
    let mut part = strut(20.0, 10.0, 2.5);
    let at_end = end(&part.surface, ALONG, LENGTH);
    part.conditions.push(pull(at_end.clone(), [-2.0 * FORCE, 0.0, 0.0]));
    part.conditions.push(pull(at_end, [FORCE, 0.0, 0.0]));
    part.together = vec![vec![1], vec![2], vec![3]];
    let first = part.factors()[0];
    part.load = 1;
    all_close(&part.factors()[..1], &[first / 2.0], 1e-6);
    part.load = 2;
    assert!(part.factors().is_empty());
}

/// Bending to both sides twice, torsion between them, and along the rod
const OF_ROD: [f64; 6] = [830.1, 1629.0, 5012.0, 6777.0, 8972.0, 12_930.0];

#[test]
fn a_rod_swings_as_is_known_and_as_a_whole_like_its_quarter() {
    let quarter = strut(20.0, 10.0, 2.5);
    let found = quarter.vibrations().unwrap();
    all_close(&quarter.frequencies(), &OF_ROD, 0.015);
    all_close(&strut(20.0, 10.0, 1.25).frequencies(), &OF_ROD, 0.015);
    // 0.613 and 0.188 for the first two bendings to each side, 8/π² along it, and none for torsion
    let known = [
        [0.0, 0.0, 0.613],
        [0.0, 0.613, 0.0],
        [0.0, 0.0, 0.188],
        [0.0; 3],
        [0.0, 0.188, 0.0],
        [8.0 / PI.powi(2), 0.0, 0.0],
    ];
    let whole = Case {
        uneven: true,
        ..strut(20.0, 10.0, 2.5)
    };
    all_close(&whole.frequencies(), &quarter.frequencies(), 1e-5);
    let of_whole = whole.vibrations().unwrap();
    for ((one, other), known) in found.iter().zip(&of_whole).zip(known) {
        for d in 0..3 {
            assert!((one.moving[d] - known[d]).abs() < 0.02, "{:?} {known:?}", one.moving);
            assert!(
                (one.moving[d] - other.moving[d]).abs() < 1e-4,
                "{:?} {:?}",
                one.moving,
                other.moving
            );
        }
        assert_eq!(quarter.mirrored(&one.shape), [false, true, true]);
        assert_eq!(whole.mirrored(&other.shape), [false; 3]);
        let apart = one.shape.as_flattened().iter().zip(other.shape.as_flattened());
        assert!(apart.fold(0.0, |most: f32, (a, b)| most.max((a - b).abs())) < 1e-3);
    }
}

#[test]
fn a_square_rod_has_each_bending_twice() {
    let found = strut(10.0, 10.0, 2.5).vibrations().unwrap();
    for (n, known) in [(0, [830.1, 0.613]), (2, [5012.0, 0.188])] {
        for d in [1, 2] {
            let along = found[n].moving[d] + found[n + 1].moving[d];
            assert!((along - known[1]).abs() < 0.02, "{along}");
        }
        all_close(&[found[n].frequency, found[n + 1].frequency], &[known[0]; 2], 0.015);
    }
}

#[test]
fn a_part_buckles_and_swings_alike_in_every_unit_and_with_any_number_of_threads() {
    let of = |unit: f64, threads| {
        let size = [LENGTH, 20.0, 10.0].map(|x| x / unit);
        let surface = block(size);
        // N are t mm / s², so in another unit of length the mass is in t mm for each of them.
        let mut device = pull(end(&surface, ALONG, size[0]), ALONG);
        if let FaceCondition::Force { force, .. } = &mut device {
            *force = ALONG;
        }
        let conditions = vec![
            held(end(&surface, ALONG, 0.0)),
            pull(end(&surface, ALONG, size[0]), [-FORCE, 0.0, 0.0]),
        ];
        Case {
            material: Material {
                young: YOUNG * unit.powi(2),
                poisson: 0.3,
            },
            swinging: Some(Swinging {
                density: DENSITY * unit.powi(4),
                masses: vec![Mass {
                    mass: 1e-4 * unit,
                    at: [1.1 * size[0], 0.5 * size[1], 0.5 * size[2]],
                    pull: device,
                }],
            }),
            threads,
            ..case(surface, conditions, 2.5 / unit)
        }
    };
    let (one, alone, in_cm) = (of(1.0, 4), of(1.0, 1), of(10.0, 4));
    all_close(&in_cm.frequencies(), &one.frequencies(), 1e-5);
    all_close(&in_cm.factors(), &one.factors(), 1e-5);
    let bits = |part: &Case| {
        let (swings, buckles) = (part.vibrations().unwrap(), part.buckling().unwrap().all);
        let of_swings = swings
            .iter()
            .flat_map(|one| [one.frequency, one.moving[1], one.moving[2]]);
        let all: Vec<u64> = of_swings
            .chain(buckles.iter().map(|one| one.factor))
            .map(f64::to_bits)
            .collect();
        let shapes = swings
            .iter()
            .map(|one| &one.shape)
            .chain(buckles.iter().map(|one| &one.shape));
        (
            all,
            shapes.flatten().flatten().map(|x| x.to_bits()).collect::<Vec<u32>>(),
        )
    };
    assert!(bits(&one) == bits(&alone));
}

/// Devices far heavier than the rod, which bends and shears: δ = ((L + d)³ - d³) / 3 E I + L / κ G A
#[test]
fn devices_swing_with_the_half_of_a_part_as_with_the_whole() {
    let (mass, beyond, side) = (5e-3, 30.0f64, 10.0f64);
    let bends = ((LENGTH + beyond).powi(3) - beyond.powi(3)) / (3.0 * YOUNG * side.powi(4) / 12.0);
    let gives = bends + LENGTH / (5.0 / 6.0 * (YOUNG / 2.0) * side * side);
    let known = 0.5 / PI / (gives * (mass + 0.2357 * DENSITY * side * side * LENGTH)).sqrt();
    let with_devices = |devices: &[[f64; 2]], uneven| {
        let mut part = strut(side, side, 2.5);
        let on = end(&part.surface, ALONG, LENGTH);
        let masses = devices.iter().map(|[y, z]| Mass {
            mass: mass / devices.len() as f64,
            at: [LENGTH + beyond, *y, *z],
            pull: pull(on.clone(), ALONG),
        });
        part.swinging = Some(Swinging {
            density: DENSITY,
            masses: masses.collect(),
        });
        // What swings does not need a force.
        part.conditions.truncate(1);
        part.uneven = uneven;
        part
    };
    for (devices, planes) in [
        (&[[5.0, 5.0]][..], [false, true, true]),
        (&[[5.0, 2.0], [5.0, 8.0]], [false, true, true]),
        (&[[5.0, 9.0]], [false, true, false]),
        (&[[3.0, 9.0]], [false; 3]),
    ] {
        let (part, whole) = (with_devices(devices, false), with_devices(devices, true));
        let found = part.vibrations().unwrap();
        assert_eq!(part.mirrored(&found[0].shape), planes, "{devices:?}");
        all_close(&part.frequencies(), &whole.frequencies(), 1e-4);
        for (one, other) in found.iter().zip(whole.vibrations().unwrap()).skip(2) {
            for d in 0..3 {
                assert!(
                    (one.moving[d] - other.moving[d]).abs() < 1e-3,
                    "{devices:?} {:?} {:?}",
                    one.moving,
                    other.moving
                );
            }
        }
        if devices.len() == 1 && planes[2] {
            all_close(&part.frequencies()[..2], &[known; 2], 0.02);
        }
    }
}

/// A plate with a hole in the middle, bolted, with a force at one of its sides
#[test]
fn a_bolt_touches_the_half_of_a_part_as_it_does_the_whole() {
    let of = |force: [f64; 3], uneven| {
        let surface = open("", &text(&finer_tile(10.0, 3.0, 5.0, 64))).unwrap().surface;
        let wall = where_all(&surface, |p| ((p[0] - 10.0).hypot(p[1] - 10.0) - 3.0).abs() < 1e-3);
        let side = end(&surface, ALONG, 20.0);
        let bolt = FaceCondition::Bolt {
            triangles: wall,
            head: Some(9.0),
            ends: [true; 2],
        };
        Case {
            uneven,
            ..case(surface, vec![bolt, pull(side, force)], 1.25)
        }
    };
    for (force, kept) in [
        ([0.0, 0.0, -FORCE], true),
        ([-FORCE, 0.0, 0.0], true),
        ([0.0, FORCE, 0.0], false),
    ] {
        let (part, whole) = (of(force, false), of(force, true));
        all_close(&part.frequencies(), &whole.frequencies(), 1e-4);
        // Pushed aside, the part touches the bolt on one side only.
        assert_eq!(
            part.mirrored(&part.vibrations().unwrap()[0].shape)[1],
            kept,
            "{force:?}"
        );
        all_close(&part.factors(), &whole.factors(), 1e-3);
        if let Some(first) = part.buckling().unwrap().all.first() {
            assert_eq!(part.mirrored(&first.shape)[1], kept, "{force:?}");
        }
    }
    let mut both = of([0.0, 0.0, -FORCE], false);
    let mut other = both.conditions[1].clone();
    if let FaceCondition::Force { force, .. } = &mut other {
        *force = [0.0, FORCE, 0.0];
    }
    both.conditions.push(other);
    both.together = vec![vec![1], vec![2]];
    both.load = 1;
    all_close(&both.frequencies(), &of([0.0, FORCE, 0.0], false).frequencies(), 1e-4);
}

#[test]
fn only_what_carries_something_swings() {
    let part = strut(20.0, 10.0, 2.5);
    let frequencies = part.frequencies();
    // Without a force, and with only its weight, all of it does.
    let free = strut(20.0, 10.0, 2.5);
    let weight = FaceCondition::BodyForce {
        force: [0.0, 0.0, -9810.0 * DENSITY],
    };
    for more in [vec![], vec![weight]] {
        let conditions = [&free.conditions[..1], &more].concat();
        let free = Case {
            conditions,
            ..strut(20.0, 10.0, 2.5)
        };
        all_close(&free.frequencies(), &frequencies, 1e-6);
    }
    // A piece that hangs on the support beside the rod, and one that hangs on nothing
    let with = |more: fn(f64) -> bool| Case {
        density: Box::new(move |[x, _, z]| f64::from(u8::from(z < 2.6 || (z > 7.4 && more(x))))),
        ..strut(20.0, 10.0, 2.5)
    };
    let thin = with(|_| false).frequencies();
    all_close(&with(|x| x < 50.0).frequencies(), &thin, 1e-4);
    let afloat = with(|x| x > 60.0);
    all_close(&afloat.frequencies(), &thin, 1e-4);
}

/// On soft springs a part moves far more than it bends, and the void beside it a little.
#[test]
fn a_part_on_soft_springs_is_held() {
    let of = |cell: f64| {
        let surface = block([40.0, 16.0, 12.0]);
        let conditions = vec![
            FaceCondition::Spring {
                triangles: end(&surface, ALONG, 0.0),
                stiffness: [30_000.0; 3],
                per: Per::Total,
            },
            pull(end(&surface, ALONG, 40.0), [-100.0, 0.0, 0.0]),
        ];
        Case {
            density: Box::new(move |[x, y, z]| {
                let from = ((y - 8.0) / 1.3).hypot(z - 6.0);
                if x > 34.0 {
                    1.0
                } else {
                    (0.5 + (2.7 - from) / cell).clamp(0.0, 1.0)
                }
            }),
            ..case(surface, conditions, cell)
        }
    };
    // With the thinnest place of a few cells only
    let found = [0.8, 0.6].map(|cell| of(cell).frequencies());
    assert_eq!(found[0].len(), 6);
    all_close(&found[1], &found[0], 0.06);
}

#[test]
fn what_cannot_swing_or_buckle_is_refused() {
    let refused = |part: &Case, what: &str| {
        let swings = part.vibrations().map(|_| ());
        let buckles = part.buckling().map(|_| ());
        for result in [swings, buckles] {
            let Err(JobError::BadInput(why)) = &result else {
                panic!("{result:?}");
            };
            assert!(why.contains(what), "{why}");
        }
    };
    // It can turn about the edge between its end, which stays at its height, and its bottom, which does not slide.
    let mut hinge = strut(20.0, 10.0, 2.5);
    let on = |triangles, components| FaceCondition::Fixed { triangles, components };
    let bottom = end(&hinge.surface, [0.0, 0.0, 1.0], 0.0);
    hinge.conditions[0] = on(end(&hinge.surface, ALONG, 0.0), [false, true, true]);
    hinge.conditions.push(on(bottom, [true, false, false]));
    refused(&hinge, "can still move on its supports");
    with(4, |cx| {
        let mut search = hinge.finished(cx).0.vibrations(None, cx).unwrap();
        let steps = (0..1000).take_while(|_| search.step(cx).is_ok()).count();
        assert!(steps < 200, "{steps}");
    });
    refused(
        &Case {
            load: 1,
            ..strut(20.0, 10.0, 2.5)
        },
        "there is no load 1",
    );
    let apart = Case {
        density: Box::new(|[x, ..]| f64::from(u8::from(!(40.0..60.0).contains(&x)))),
        ..strut(20.0, 10.0, 2.5)
    };
    refused(&apart, "does not join a load with a support");
    let without = Case {
        swinging: None,
        ..strut(20.0, 10.0, 2.5)
    };
    assert!(matches!(without.vibrations(), Err(JobError::BadInput(why)) if why.contains("mass per volume")));
    with(1, |cx| {
        let (mut part, _) = strut(20.0, 10.0, 2.5).finished(cx);
        part.density.pop();
        assert!(matches!(part.buckling(None, cx), Err(JobError::BadInput(why)) if why.contains("density")));
    });
}
