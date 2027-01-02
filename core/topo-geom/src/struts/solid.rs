//! The struts as a smooth solid: round bars that flow into each other at the joints and into what stays solid.

use super::exact::Exact;
use super::form::whole;
use super::frame::{Case, Layout};
use super::region::Region;
use super::shape::{Acute, ROUND, Rod, Shape, images, is_in};
use crate::Surface;
use crate::iso::iso_surface_of;
use crate::scan::bad;
use crate::vector::{Vec3, add, bounds, length, scale, sub};
use std::sync::{Arc, Mutex};
use topo_core::discretization::Grid;
use topo_core::job::{Context, JobError};

/// Cells in the thinnest strut
const CELLS: f64 = 5.0;
/// How far zones go on beyond the sides of the part, in cells. Enough for the surface not to come back to them.
const BESIDE: f64 = 4.0;
/// How thick a strut is at least where a side of the part or an empty zone cuts it, in diameters of the thinnest strut. A thinner rim would
/// be sharp, carry nothing, and no mesh could follow it.
const RIM: f64 = 0.35;
/// What is farther away than this, in units of the rounding, no longer counts.
pub const FAR: f64 = 3.0;

/// How far from a joint its strut ends, which begins with the radius `wide` there. If the joint lies right below the surface of what stays solid and
/// the strut goes all the way through, it ends where it is deepest: it would only bulge that surface, and go into it twice. `depth`: how far a place
/// is below this surface
fn ends_at([joint, other]: [Vec3; 2], d: f64, wide: f64, depth: impl Fn(Vec3) -> f64) -> f64 {
    let way = sub(other, joint);
    let (long, step) = (length(way), 0.1 * d);
    let depth = |far: f64| depth(add(joint, scale(way, far / long)));
    let (mut end, mut deepest) = (0.0, 0.5 * d);
    if !(0.0..wide).contains(&depth(0.0)) {
        return 0.0;
    }
    for k in 1.. {
        let far = f64::from(k) * step;
        if far >= long {
            break;
        }
        let here = depth(far);
        if here < 0.0 {
            return end;
        }
        if here > deepest {
            (end, deepest) = (far, here);
        }
    }
    0.0
}

/// The struts of the computed share, and what leads from them to the supports and loads. `thicker`: for each joint, how many times as thick as its
/// thickest strut it is.
pub fn rods(case: &Case, layout: &Layout, thicker: &[f64]) -> Vec<Rod> {
    let mut radii = vec![0.0f64; layout.joints.len()];
    for ([a, b], d) in layout.bars.iter().zip(&layout.diameters) {
        for j in [*a, *b] {
            radii[j] = radii[j].max(0.5 * d);
        }
    }
    // Only joints that were made thicker widen their thinner struts as well.
    let end = |j: usize, own: f64| if thicker[j] > 1.0 { radii[j] * thicker[j] } else { own };
    // Zones go on beyond the sides of the part: there is no surface of theirs.
    let part = case.space.part.as_ref();
    let thickest = layout.diameters.iter().fold(0.0, |a: f64, b| a.max(*b));
    let zones = case
        .space
        .solid
        .iter()
        .map(|zone| Exact::of(whole(zone).0, part, 3.0 * thickest));
    let zones: Vec<Exact> = zones.flatten().flatten().map(|zone| zone.beyond()).collect();
    let depth = |p: Vec3| {
        zones
            .iter()
            .map(|zone| -zone.outside(p, 0.0).0)
            .fold(f64::NEG_INFINITY, f64::max)
    };
    let mut rods = vec![];
    for (bar, d) in layout.bars.iter().zip(&layout.diameters) {
        let places = bar.map(|j| layout.joints[j]);
        let mut wide = bar.map(|j| end(j, 0.5 * d));
        let mut from = places;
        for (k, [here, there]) in [places, [places[1], places[0]]].into_iter().enumerate() {
            let far = ends_at([here, there], *d, wide[k], depth);
            if far > 0.0 {
                let way = sub(there, here);
                (from[k], wide[k]) = (add(here, scale(way, far / length(way))), 0.5 * d);
            }
        }
        rods.push(Rod::new(from[0], from[1], 0.5 * d, wide));
    }
    for (j, pad) in layout.pads.iter().enumerate() {
        let Some(pad) = pad else { continue };
        let mut feet: Vec<Vec3> = vec![];
        for face in &case.pads[*pad].faces {
            let foot = case.space.faces[*face].0.foot(layout.joints[j]);
            // The same face in several load cases counts once: each bar at a place makes it thicker.
            if feet.iter().any(|other| length(sub(*other, foot)) < case.space.touching) {
                continue;
            }
            feet.push(foot);
            let way = sub(foot, layout.joints[j]);
            let far = length(way);
            if far < 4.0 * radii[j] {
                // Through the face, as it is cut there
                let beyond = add(foot, scale(way, radii[j] / far.max(f64::MIN_POSITIVE)));
                rods.push(Rod::new(layout.joints[j], beyond, radii[j], [radii[j]; 2]));
            }
        }
    }
    rods
}

/// How far a place is from what stays solid, with the slope of that
pub fn to_kept(case: &Case, p: Vec3) -> (f64, Vec3) {
    let space = &case.space;
    let all = space.solid.iter().map(|zone| zone.outside(p));
    let all = all.chain(space.plates.iter().map(|plate| plate.region.outside(p)));
    all.fold((f64::INFINITY, [0.0; 3]), |a, b| if b.0 < a.0 { b } else { a })
}

/// Of the whole part. `thicker`: as for [`rods`]
pub fn shape(case: &Case, layout: &Layout, thicker: &[f64]) -> Shape {
    let thinnest = layout.diameters.iter().fold(f64::INFINITY, |a, b| a.min(*b));
    let all = images(&rods(case, layout, thicker), case.planes);
    Shape::new(&all, layout.bars.len(), thinnest, &|p| to_kept(case, p))
}

/// Seen from the middle of the part, without the sides of the part: it still has to be cut with it. `thicker`: as for
/// [`rods`]
pub fn solid(case: &Case, layout: &Layout, thicker: &[f64], cx: &Context<'_>) -> Result<Surface, JobError> {
    let thinnest = layout.diameters.iter().fold(f64::INFINITY, |a, b| a.min(*b));
    if !(thinnest > 0.0 && thinnest.is_finite()) {
        return bad("there are no struts");
    }
    let (size, round, rim) = (thinnest / CELLS, ROUND * thinnest, RIM * thinnest);
    let touching = case.space.touching;
    let kept: Vec<&Region> = case
        .space
        .solid
        .iter()
        .map(Arc::as_ref)
        .chain(case.space.plates.iter().map(|plate| &plate.region))
        .collect();
    // From there on what is free at an edge changes nothing.
    let more = rim.max(2.0 * size);
    let edges = case.space.free.zones.iter().map(|free| {
        let (min, max) = free.bounds();
        (free, (min.map(|x| x - more), max.map(|x| x + more)))
    });
    let edges: Vec<(&Exact, (Vec3, Vec3))> = edges.collect();
    let shape = shape(case, layout, thicker);
    let margin = FAR * round;
    let boxes = shape.boxes(margin);
    // What goes on beyond the part is cut off anyway.
    let sides = case.space.part.as_ref().map(|part| {
        let (min, max) = part.bounds();
        let more = BESIDE * size + margin;
        (min.map(|x| x - more), max.map(|x| x + more))
    });
    let zones = kept.iter().map(|zone| {
        let (min, max) = zone.bounds(margin);
        sides.map_or((min, max), |(from, to)| {
            let inside = |p: Vec3| [0, 1, 2].map(|d| p[d].clamp(from[d], to[d]));
            (inside(min), inside(max))
        })
    });
    let zones: Vec<(Vec3, Vec3)> = zones.collect();
    let corners: Vec<Vec3> = boxes.iter().chain(&zones).flat_map(|(min, max)| [*min, *max]).collect();
    let (min, max) = bounds(&corners);
    // Its middle stays that of the part, so that a symmetric part stays symmetric.
    let half = [0, 1, 2].map(|d| (min[d].abs().max(max[d].abs()) / size).ceil());
    let count = half.map(|n| 2.0 * n);
    if count.iter().product::<f64>() > 4e9 {
        return bad("the struts are too thin for the size of the part");
    }
    let grid = Grid {
        cells: count.map(|n| n as usize),
        size: [size; 3],
        origin: half.map(|n| -n * size),
    };
    let [nx, ny, _] = grid.cells.map(|c| c + 1);
    let node = |d: usize, n: usize| grid.origin[d] + size * n as f64;
    // Outside of the surface the density goes to 0 within two cells.
    let density = |distance: f64| (1.0 - 0.5 * distance / size).clamp(0.0, 2.0);
    iso_surface_of(&grid, 1.0, cx, &mut |k, values| {
        let z = node(2, k);
        let passes = |(min, max): &(Vec3, Vec3)| min[2] <= z && z <= max[2];
        let here: Vec<usize> = (0..boxes.len()).filter(|r| passes(&boxes[*r])).collect();
        let acute_here: Vec<Acute> = shape
            .acute
            .iter()
            .filter(|(both, _)| both.iter().all(|r| passes(&boxes[*r])))
            .copied()
            .collect();
        let zones_here: Vec<usize> = (0..zones.len()).filter(|n| passes(&zones[*n])).collect();
        let edges_here: Vec<_> = edges.iter().filter(|(_, around)| passes(around)).collect();
        let rows: Vec<Mutex<&mut [f64]>> = values.chunks_mut(nx).map(Mutex::new).collect();
        cx.pool.run(ny, 8, &|j| {
            let Ok(mut row) = rows[j].lock() else { return };
            row.fill(0.0);
            if cx.check_cancelled().is_err() {
                return;
            }
            let y = node(1, j);
            let part = case.space.part.as_ref();
            let zone_at = |p: Vec3| part.map_or(p, |part| part.image_within(p, BESIDE * size, touching));
            let columns = |(min, max): &(Vec3, Vec3)| {
                let at = |x: f64| ((x - grid.origin[0]) / size).clamp(0.0, (nx - 1) as f64);
                let is_here = min[1] <= y && y <= max[1];
                is_here.then(|| at(min[0]).ceil() as usize..at(max[0]) as usize + 1)
            };
            let mut sums = vec![0.0; nx];
            for r in &here {
                for i in columns(&boxes[*r]).into_iter().flatten() {
                    let (off, _) = shape.rods[*r].outside([node(0, i), y, z]);
                    if off < margin {
                        sums[i] += shape.part_of(off);
                    }
                }
            }
            for acute in &acute_here {
                let [a, b] = acute.0.map(|r| columns(&boxes[r]).unwrap_or(0..0));
                let both = a.start.max(b.start)..a.end.min(b.end);
                for (i, sum) in sums.iter_mut().enumerate().take(both.end).skip(both.start) {
                    *sum += shape.throat_of(*acute, [node(0, i), y, z]);
                }
            }
            // Zones side by side or over each other are one body, which must neither swell nor come apart where they meet.
            let mut nearest = vec![margin; nx];
            for n in &zones_here {
                for i in columns(&zones[*n]).into_iter().flatten() {
                    let off = kept[*n].outside(zone_at([node(0, i), y, z])).0 - touching;
                    nearest[i] = nearest[i].min(off);
                }
            }
            for (sum, off) in sums.iter_mut().zip(&nearest).filter(|(_, off)| **off < margin) {
                *sum += shape.part_of(*off);
            }
            for at in shape.at_zone.iter().filter(|at| here.contains(&at.rod)) {
                for i in columns(&boxes[at.rod])
                    .into_iter()
                    .flatten()
                    .filter(|i| nearest[*i] < margin)
                {
                    sums[i] += shape.throat_at_zone(at, nearest[i], [node(0, i), y, z]);
                }
            }
            let distance_at = |p: Vec3| {
                let rods = shape.rods.iter().zip(&boxes).filter(|(_, around)| is_in(p, around));
                let sum = rods
                    .map(|(rod, _)| shape.part_of(rod.outside(p).0))
                    .fold(0.0, |a, b| a + b);
                let acute = shape
                    .acute
                    .iter()
                    .filter(|(both, _)| both.iter().all(|r| is_in(p, &boxes[*r])));
                let sum = acute.fold(sum, |sum, acute| sum + shape.throat_of(*acute, p));
                let at = zone_at(p);
                let zones = kept.iter().zip(&zones).filter(|(_, around)| is_in(p, around));
                let nearest = zones
                    .map(|(zone, _)| zone.outside(at).0 - touching)
                    .fold(margin, f64::min);
                if nearest >= margin {
                    return shape.distance_of(sum);
                }
                let at_zone = shape.at_zone.iter().filter(|at| is_in(p, &boxes[at.rod]));
                let throats = at_zone.map(|at| shape.throat_at_zone(at, nearest, p));
                shape.distance_of(throats.fold(sum + shape.part_of(nearest), |a, b| a + b))
            };
            // At most `rim`. So deep behind a side, it is less in a wall that is not twice as thick: there, half of the wall is enough.
            let room_at = |p: Vec3| {
                let to_side = part.and_then(|part| part.inside(p, &[], rim));
                let zones = case.space.empty.iter().map(|zone| zone.outside(zone_at(p)).0);
                zones.fold(to_side.map_or(rim, |(room, _)| room), f64::min).min(rim)
            };
            for (i, (to, sum)) in row
                .iter_mut()
                .zip(&sums)
                .enumerate()
                .filter(|(_, (_, sum))| **sum > 0.0)
            {
                let mut distance = shape.distance_of(*sum);
                if distance < 2.0 * size {
                    let p = [node(0, i), y, z];
                    let at = zone_at(p);
                    let mut cuts = vec![];
                    for zone in &case.space.empty {
                        let (off, slope) = zone.outside(at);
                        distance = distance.max(touching - off);
                        cuts.push((at, off, slope));
                    }
                    for (free, _) in edges_here.iter().filter(|(_, around)| is_in(p, around)) {
                        let (off, slope) = free.outside(p, 0.0);
                        distance = distance.max((-off).min(nearest[i]));
                        cuts.push((p, off, slope));
                    }
                    let sides = part.and_then(|part| part.inwards(p, rim.max(BESIDE * size), touching));
                    if let Some((room, ways)) = sides {
                        cuts.extend(ways.into_iter().map(|way| (p, room, way)));
                    }
                    // What stays solid may be as thin as it likes.
                    for (p, room, inwards) in cuts {
                        if room < rim && distance < nearest[i] {
                            let depth = 0.5 * (rim + room_at(add(p, scale(inwards, rim - room))));
                            if room < depth {
                                let behind = add(p, scale(inwards, depth - room));
                                distance = distance.max(distance_at(behind).min(nearest[i]));
                            }
                        }
                    }
                }
                *to = density(distance);
            }
        });
    })
}

#[cfg(test)]
mod tests {
    use super::super::frame::Pad;
    use super::super::inner_edges::{Free, inner_edges, tests::turned};
    use super::super::space::Space;
    use super::super::triangles::Triangles;
    use super::*;
    use crate::place::Body;
    use topo_core::job::CancelWord;
    use topo_core::pool::NativePool;

    fn with_context<T>(run: impl FnOnce(&Context<'_>) -> T) -> T {
        let (pool, cancel) = (NativePool::new(1).unwrap(), CancelWord::new());
        run(&Context {
            pool: &pool,
            cancel: &cancel,
            id: 1,
        })
    }

    /// A box with its middle at the origin, and an empty zone
    fn block(wide: Vec3, planes: [bool; 3], (min, max): (Vec3, Vec3)) -> Case {
        let corner = |n: usize| [0, 1, 2].map(|d| if n >> d & 1 == 1 { 0.5 } else { -0.5 } * wide[d]);
        let sides = [
            [0, 2, 3, 1],
            [4, 5, 7, 6],
            [0, 1, 5, 4],
            [2, 6, 7, 3],
            [0, 4, 6, 2],
            [1, 3, 7, 5],
        ];
        let sides = sides.iter().flat_map(|[a, b, c, d]| [[*a, *b, *c], [*a, *c, *d]]);
        let sides: Vec<[Vec3; 3]> = sides.map(|t| t.map(corner)).collect();
        Case {
            planes,
            pads: vec![],
            loads: vec![],
            poisson: 0.3,
            space: Space {
                part: with_context(|cx| Triangles::new(sides, (0..12).collect(), cx)).unwrap(),
                at_pads: vec![],
                ends: vec![],
                empty: vec![Arc::new(Region::Body(Body::Box { min, max }))],
                touching: 1e-6,
                grace: 0.0,
                solid: vec![],
                plates: vec![],
                faces: vec![],
                inner_edges: vec![],
                free: Free::default(),
            },
        }
    }

    /// Upright struts at these places, 1 thick
    fn upright(at: &[[f64; 2]]) -> Layout {
        Layout {
            joints: at.iter().flat_map(|[x, y]| [[*x, *y, -9.0], [*x, *y, 9.0]]).collect(),
            pads: vec![None; 2 * at.len()],
            bars: (0..at.len()).map(|n| [2 * n, 2 * n + 1]).collect(),
            diameters: vec![1.0; at.len()],
            added: vec![false; at.len()],
        }
    }

    /// Such struts in such a box
    fn points(wide: Vec3, planes: [bool; 3], empty: (Vec3, Vec3), at: &[[f64; 2]]) -> Vec<Vec3> {
        let case = block(wide, planes, empty);
        let all = with_context(|cx| solid(&case, &upright(at), &vec![1.0; 2 * at.len()], cx)).unwrap();
        all.points.into_iter().filter(|p| p[2].abs() < 2.0).collect()
    }

    /// Of the places that are in the part: how far they go along x and y
    fn extent(points: &[Vec3], wide: Vec3) -> [f64; 2] {
        let inside: Vec<Vec3> = points
            .iter()
            .filter(|p| (0..2).all(|d| p[d].abs() <= 0.5 * wide[d] + 1e-9))
            .copied()
            .collect();
        if inside.is_empty() {
            return [0.0; 2];
        }
        let (min, max) = bounds(&inside);
        [max[0] - min[0], max[1] - min[1]]
    }

    const NOWHERE: (Vec3, Vec3) = ([50.0; 3], [51.0; 3]);

    #[test]
    fn no_thin_rim_of_a_strut_stays_at_a_side_or_an_empty_zone() {
        let wide = [20.0; 3];
        let empty = ([-20.0; 3], [-5.0, 20.0, 20.0]);
        for (x, left) in [
            (10.2, 0.0),
            (10.0, 0.5),
            (9.8, 0.7),
            (0.0, 1.0),
            (-4.8, 0.7),
            (-5.2, 0.0),
        ] {
            let found = extent(&points(wide, [false; 3], empty, &[[x, 0.0]]), wide)[0];
            assert!((found - left).abs() < 0.05, "{x}: {found}");
        }
    }

    #[test]
    fn a_strut_in_a_wall_thinner_than_itself_fills_it() {
        for thick in [0.2, 0.4, 0.8] {
            let wide = [thick, 20.0, 20.0];
            let found = extent(&points(wide, [false; 3], NOWHERE, &[[0.0; 2]]), wide)[1];
            assert!(found > 0.9, "{thick}: {found}");
        }
    }

    /// Across a pocket of radius 3 that is 2 deep: where its wall begins, a round edge goes into it. A strut upright behind the wall has to keep away.
    #[test]
    fn a_strut_over_a_pocket_has_no_sharp_inner_edge() {
        let line = [
            [0.0, -3.0],
            [10.0, -3.0],
            [10.0, 2.0],
            [3.0, 2.0],
            [3.0, 0.0],
            [0.0, 0.0],
        ];
        for scaled in [1.0, 1e-3] {
            let mut case = block([20.0; 3], [false; 3], NOWHERE);
            let part = turned(&line.map(|p| p.map(|x| x * scaled)), [0.0; 3], [0.0, 0.0, 1.0]);
            case.space.inner_edges = inner_edges(&part);
            case.space.part = Some(part);
            case.space.touching *= scaled;
            with_context(|cx| case.round_inner_edges(scaled, cx)).unwrap();
            let mut layout = upright(&[[0.0; 2]]);
            layout.joints = vec![[-8.0 * scaled, 0.0, 0.0], [8.0 * scaled, 0.0, 0.0]];
            layout.diameters = vec![2.0 * scaled];
            let all = with_context(|cx| solid(&case, &layout, &[1.0; 2], cx)).unwrap();
            // A radius of 1, and cells of 0.4
            let at = |p: &Vec3| [(p[0] * p[0] + p[1] * p[1]).sqrt() / scaled, p[2] / scaled];
            let within = || {
                all.points
                    .iter()
                    .map(at)
                    .filter(|[r, z]| *z > 0.05 && *r > 2.95 && *r < 5.0)
            };
            assert!(within().count() > 20);
            let off = |[r, z]: [f64; 2]| 1.0 - ((r - 3.0) * (r - 3.0) + (z - 0.97) * (z - 0.97)).sqrt();
            let most = within().map(off).fold(f64::NEG_INFINITY, f64::max);
            assert!(most < 0.05, "{most} too close to the edge");
            let [low, high] = [-2.0, 1.9].map(|z| [3.6 * scaled, 0.0, z * scaled]);
            let room = case.space.around(low, high, [None; 2], scaled).0 / scaled;
            assert!((room + 0.4).abs() < 0.01, "{room}");
            // A strut that ends at the wall of the pocket goes through what is free there, but not one that only ends at the bottom of the part.
            let [from, to] = [3.3, 9.0].map(|x| [x * scaled, 0.0, 0.97 * scaled]);
            // Triangles of each line: 64 for those from or to the axis, twice as many for the others
            let wall: Vec<u32> = (64 + 2 * 128..64 + 3 * 128 + 64).collect();
            case.space.ends = vec![vec![]];
            for (side, wanted) in [(vec![0], -0.45), (wall, 1.0)] {
                case.space.at_pads = vec![side];
                let room = case.space.around(from, to, [Some(0), None], scaled).0 / scaled;
                assert!((room - wanted).abs() < 0.05, "{room}");
            }
        }
    }

    /// Cut at an edge, where places are as far from one side as from the other
    #[test]
    fn a_symmetric_part_gets_a_symmetric_solid() {
        let all = points([20.0; 3], [true, true, false], NOWHERE, &[[9.4, 9.8]]);
        assert!(!all.is_empty());
        for p in &all {
            for image in [[-p[0], p[1], p[2]], [p[0], -p[1], p[2]], [-p[0], -p[1], p[2]]] {
                let off = all.iter().fold(f64::INFINITY, |off, q| off.min(length(sub(image, *q))));
                assert!(off < 1e-9, "{p:?}: {off}");
            }
        }
    }

    /// Through a solid layer from -2 to `top`, as wide as the part, close to a side of it: below its surface a strut ends where it is deepest, unless the layer is too thin for it.
    #[test]
    fn a_strut_through_a_solid_zone_ends_in_it() {
        for scaled in [1.0, 1e-3] {
            for (top, joint, end) in [
                (2.0, 1.9, 0.0),
                (2.0, 1.0, 1.0),
                (2.0, 2.1, 2.1),
                (-1.2, -1.3, -1.3),
                (12.0, 8.9, 8.9),
            ] {
                let mut case = block([20.0 * scaled; 3], [false; 3], NOWHERE);
                let [min, max] = [[-10.0, -10.0, -2.0], [10.0, 10.0, top]].map(|p: Vec3| p.map(|x| x * scaled));
                case.space.solid = vec![Arc::new(Region::Body(Body::Box { min, max }))];
                let mut layout = upright(&[[0.0; 2]]);
                layout.joints = [-9.0, joint].map(|z| [9.8 * scaled, 0.0, z * scaled]).to_vec();
                layout.diameters = vec![scaled];
                for bar in [[0, 1], [1, 0]] {
                    layout.bars = vec![bar];
                    let rod = rods(&case, &layout, &[1.0, 1.5])[0];
                    let ends = [rod.from, rod.to()].map(|p| p[2] / scaled);
                    let (low, high) = if bar[0] == 0 {
                        (ends[0], ends[1])
                    } else {
                        (ends[1], ends[0])
                    };
                    assert!(
                        (low + 9.0).abs() < 1e-9 && (high - end).abs() < 1e-9,
                        "{top} {joint}: {low} {high}"
                    );
                    let wide = rod.ends[usize::from(bar[0] == 0)] / scaled;
                    assert!((wide - if end == joint { 0.75 } else { 0.5 }).abs() < 1e-9, "{wide}");
                }
            }
        }
    }

    #[test]
    fn a_face_of_several_loads_is_reached_once() {
        let mut case = block([20.0; 3], [false; 3], NOWHERE);
        let top = |x: f64| {
            let corners = vec![[[x, -3.0, 10.0], [x + 3.0, 0.0, 10.0], [x, 3.0, 10.0]]];
            let face = with_context(|cx| Triangles::new(corners, vec![0], cx))
                .unwrap()
                .unwrap();
            (Arc::new(face), true)
        };
        case.space.faces = vec![top(0.0), top(0.0), top(2.0)];
        case.pads = vec![Pad {
            center: [0.0, 0.0, 10.0],
            on: [false; 3],
            held: [false; 6],
            faces: vec![0, 1, 2],
        }];
        let mut layout = upright(&[[1.0, 0.0]]);
        layout.pads[1] = Some(0);
        // The strut, and one bar through each face
        let all = rods(&case, &layout, &[1.0; 2]);
        let ends: Vec<Vec3> = all[1..].iter().map(Rod::to).collect();
        assert_eq!(ends.len(), 2, "{ends:?}");
        assert_eq!(ends[0], [1.0, 0.0, 10.5]);
        assert!(ends[1][0] > 2.0 && ends[1][2] > 10.0, "{ends:?}");
    }
}
