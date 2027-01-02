//! Frames against exact solutions, and their derivatives against differences.

use super::frame::{Case, Frame, Layout, Limits, Load, Pad, Values};
use super::inner_edges::Free;
use super::region::Region;
use super::space::Space;
use crate::place::Body;
use std::f64::consts::PI;
use std::sync::Arc;

fn open() -> Space {
    Space {
        part: None,
        at_pads: vec![],
        empty: vec![],
        ends: vec![],
        touching: 0.0,
        grace: 0.0,
        solid: vec![],
        plates: vec![],
        faces: vec![],
        inner_edges: vec![],
        free: Free::default(),
    }
}

fn pad(center: [f64; 3], held: bool) -> Pad {
    Pad {
        center,
        on: [false; 3],
        held: [held; 6],
        faces: vec![],
    }
}

/// A bar of length 10 and diameter 1 that is clamped at its start
fn cantilever(force: [f64; 3]) -> (Case, Layout) {
    let case = Case {
        planes: [false; 3],
        pads: vec![pad([0.0; 3], true), pad([6.0, 0.0, 8.0], false)],
        loads: vec![Load {
            kind: 0,
            forces: vec![(1, force, [0.0; 3])],
            body_force: [0.0; 3],
        }],
        poisson: 0.3,
        space: open(),
    };
    let layout = Layout {
        joints: vec![[0.0; 3], [6.0, 0.0, 8.0]],
        pads: vec![Some(0), Some(1)],
        bars: vec![[0, 1]],
        diameters: vec![1.0],
        added: vec![false],
    };
    (case, layout)
}

fn values(case: &Case, layout: &Layout, stress: f64) -> Values {
    let stress = vec![stress; layout.bars.len()];
    let limits = Limits {
        stress: &stress,
        buckling: 1.0,
        unit: 1.0,
    };
    Frame::new(case, layout)
        .evaluate(&layout.joints, &layout.diameters, &limits, false)
        .unwrap()
        .0
}

#[test]
fn a_clamped_bar_bends_twists_and_buckles_as_euler_says() {
    let (area, inertia) = (PI / 4.0, PI / 64.0);
    let (case, layout) = cantilever([0.0, 1e-6, 0.0]);
    let bent = values(&case, &layout, 1.0);
    assert!((bent.stress / (1e-5 * 0.5 / inertia) - 1.0).abs() < 1e-9);
    assert!((bent.volume / (10.0 * area) - 1.0).abs() < 1e-12);

    let (case, layout) = cantilever([-0.6e-6, 0.0, -0.8e-6]);
    let pushed = values(&case, &layout, 1.0);
    assert!((pushed.stress / (1e-6 / area) - 1.0).abs() < 1e-9);
    // Two cubic beams are 0.05 % too stiff here.
    let euler = PI * PI * inertia / (4.0 * 100.0) / 1e-6;
    assert!((pushed.buckling[0] / euler - 1.0).abs() < 1e-3);

    let (case, layout) = cantilever([0.6e-6, 0.0, 0.8e-6]);
    assert!(values(&case, &layout, 1.0).buckling[0] > 1e6);

    // Turned about its axis
    let (mut case, layout) = cantilever([0.0; 3]);
    let moment = 1e-6;
    case.loads[0].forces[0].2 = [0.6 * moment, 0.0, 0.8 * moment];
    let twisted = values(&case, &layout, 1.0);
    let shear = moment * 0.5 / (2.0 * inertia);
    assert!((twisted.stress / (3f64.sqrt() * shear) - 1.0).abs() < 1e-9);
    // A place on the pad beside the axis shows the angle.
    let angle = moment * 10.0 * 2.0 * 1.3 / (2.0 * inertia);
    let beside = Layout {
        joints: vec![[0.0; 3], [6.0, 0.0, 8.0], [6.0, 2.0, 8.0]],
        pads: vec![Some(0), Some(1), Some(1)],
        ..layout
    };
    let moved = Frame::new(&case, &beside).displacement(&beside.joints, &beside.diameters, 0)[2];
    let far = moved.iter().map(|x| x * x).sum::<f64>().sqrt();
    assert!((far / (2.0 * angle) - 1.0).abs() < 1e-9, "{far} {angle}");
}

/// Two loads that are each other's reverse are computed once, but the bar buckles under the one that pushes.
#[test]
fn the_reverse_of_a_load_buckles_by_itself() {
    let (mut case, layout) = cantilever([0.6e-6, 0.0, 0.8e-6]);
    let pushes = cantilever([-0.6e-6, 0.0, -0.8e-6]).0;
    let alone = values(&pushes, &layout, 1.0).buckling[0];
    case.loads.extend(pushes.loads);
    let both = values(&case, &layout, 1.0).buckling;
    let least = both.iter().fold(f64::INFINITY, |a, b| a.min(*b));
    assert!((least / alone - 1.0).abs() < 1e-9, "{both:?}, {alone}");
}

/// A part of two sides, and the share of it. Its loads are kept, reversed, and a body force.
fn mirrored(body: bool) -> [(Case, Layout); 2] {
    let along = |force: [f64; 3], body_force| Load {
        kind: 0,
        forces: vec![(1, force, [0.0; 3])],
        body_force,
    };
    let light = if body { [0.0, 0.0, -2e-8] } else { [0.0; 3] };
    let feet = |x: f64| [[x, 0.0, 0.0], [x, 8.0, 0.0]];
    let knee = |x: f64| [0.5 * x, 4.0, 9.0];
    let whole = Case {
        planes: [false; 3],
        pads: vec![
            pad(feet(10.0)[0], true),
            pad([0.0, 4.0, 12.0], false),
            pad(feet(10.0)[1], true),
            pad(feet(-10.0)[0], true),
            pad(feet(-10.0)[1], true),
        ],
        loads: vec![along([0.0, 1e-5, -4e-5], light), along([3e-5, 0.0, 0.0], [0.0; 3])],
        poisson: 0.3,
        space: open(),
    };
    let layout = Layout {
        joints: vec![
            feet(10.0)[0],
            feet(10.0)[1],
            knee(10.0),
            [0.0, 5.0, 12.0],
            feet(-10.0)[0],
            feet(-10.0)[1],
            knee(-10.0),
            [0.0, 3.0, 5.0],
        ],
        pads: vec![Some(0), Some(2), None, Some(1), Some(3), Some(4), None, None],
        bars: vec![[0, 2], [1, 2], [2, 3], [2, 7], [3, 7], [4, 6], [5, 6], [6, 3], [6, 7]],
        diameters: vec![0.9, 1.0, 1.1, 0.7, 0.8, 0.9, 1.0, 1.1, 0.7],
        added: vec![false; 9],
    };
    let mut loads = whole.loads.clone();
    loads[1].kind = 1;
    let mut pads = whole.pads[..3].to_vec();
    pads[1].on = [true, false, false];
    let half = Case {
        planes: [true, false, false],
        pads,
        loads,
        poisson: 0.3,
        space: open(),
    };
    let share = Layout {
        joints: vec![
            feet(10.0)[0],
            feet(10.0)[1],
            knee(10.0),
            [0.0, 5.0, 12.0],
            [0.0, 3.0, 5.0],
        ],
        pads: vec![Some(0), Some(2), None, Some(1), None],
        bars: vec![[0, 2], [1, 2], [2, 3], [2, 4], [3, 4]],
        diameters: vec![0.9, 1.0, 1.1, 0.7, 0.8],
        added: vec![false; 5],
    };
    [(whole, layout), (half, share)]
}

#[test]
fn half_of_a_part_gives_what_the_whole_does() {
    let [(whole, a), (half, b)] = mirrored(true);
    let (all, one) = (values(&whole, &a, 1.0), values(&half, &b, 1.0));
    let same = |a: f64, b: f64| assert!((a / b - 1.0).abs() < 1e-6, "{a} is not {b}");
    same(all.volume, one.volume);
    same(all.stress, one.stress);
    // The whole part has the same factor for a reversed load in both directions, and so has its half.
    same(all.buckling[0], one.buckling[0]);
    same(all.buckling[1], one.buckling[1]);
    let moved = |case: &Case, layout: &Layout, load| {
        Frame::new(case, layout).displacement(&layout.joints, &layout.diameters, load)[2]
    };
    for load in 0..2 {
        for (a, b) in moved(&whole, &a, load).iter().zip(moved(&half, &b, load)) {
            assert!((a - b).abs() < 1e-9 * a.abs().max(1e-3));
        }
    }
}

#[test]
fn slopes_agree_with_differences() {
    for (number, (mut case, mut layout)) in mirrored(true).into_iter().enumerate() {
        if number == 0 {
            // A pull of exactly 0 has no slope.
            layout.joints[2][0] += 0.3;
        }
        case.space.empty = vec![Arc::new(Region::Body(Body::Box {
            min: [4.0, 5.0, 2.0],
            max: [5.0, 9.0, 3.0],
        }))];
        let frame = Frame::new(&case, &layout);
        let stress = vec![1e-4; layout.bars.len()];
        let limits = Limits {
            stress: &stress,
            buckling: 50.0,
            unit: 2.0,
        };
        let (_, slopes) = frame
            .evaluate(&layout.joints, &layout.diameters, &limits, true)
            .unwrap();
        let slopes = slopes.unwrap();
        let n = frame.variables();
        assert!(slopes.near.len() > 10 && slopes.limits.len() == n * slopes.near.len());
        let at = |x: usize, by: f64| {
            let (mut joints, mut diameters) = (layout.joints.clone(), layout.diameters.clone());
            for (j, free) in frame.free().iter().enumerate() {
                (0..3).filter(|d| free[*d] == Some(x)).for_each(|d| joints[j][d] += by);
            }
            if x >= n - diameters.len() {
                diameters[x + layout.bars.len() - n] += by;
            }
            frame.evaluate(&joints, &diameters, &limits, false).unwrap().0
        };
        for x in 0..n {
            let (after, before) = (at(x, 1e-5), at(x, -1e-5));
            let check = |found: f64, a: f64, b: f64, what: &str| {
                let real = (a - b) / 2e-5;
                assert!(
                    (found - real).abs() < 1e-3 * (1.0 + real.abs()),
                    "{number} {what} by {x}: {found} is not {real}"
                );
            };
            check(slopes.volume[x], after.volume, before.volume, "volume");
            for (i, limit) in slopes.near.iter().enumerate() {
                check(
                    slopes.limits[i * n + x],
                    after.limits[*limit],
                    before.limits[*limit],
                    &format!("limit {limit}"),
                );
            }
        }
    }
}
