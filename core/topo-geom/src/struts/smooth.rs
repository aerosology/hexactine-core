//! A part made of struts with exact and smooth faces: cylinders, a few faces around each joint, and its zones.

use super::divide::{Divided, Part, Run};
use super::exact::{Exact, write_zone};
use super::form::Form;
use super::joint::{Face, Faces, Side};
use super::joints::{End, Joints, Link, Same};
use super::shape::turned;
use super::spline::DEGREE;
use crate::vector::{Vec3, length, sub};
use std::sync::Mutex;
use topo_core::job::{Context, JobError};

/// How deep in a zone a joint ends, in [`SUNK`](super::near::SUNK). The less deep, the smoother its faces go over into the zone; the deeper, the less
/// they have to go around its edges.
const DEPTHS: [f64; 3] = [1.0, 2.0, 4.0];

/// A cylinder between two joints
#[derive(Clone, Debug)]
pub struct Tube {
    /// The middles of its circles
    pub ends: [Vec3; 2],
    pub radius: f64,
    /// Around each circle, counterclockwise as seen from the other one. Empty for a flat end
    pub rings: [Vec<Side>; 2],
}

/// Where two joints are so close to each other that there is no cylinder between them: they meet in a closed curve.
#[derive(Clone, Debug)]
pub struct Meeting {
    /// A place on the axis of the strut, and its way
    pub center: Vec3,
    pub way: Vec3,
    /// Of the joint before it, counterclockwise as seen from the one behind it, and of that one as seen from the first. Edges divide the curve at
    /// even steps of the angle.
    pub rings: [Vec<Side>; 2],
}

#[derive(Clone, Debug, Default)]
pub struct Smooth {
    /// Everything else is seen from there.
    pub middle: Vec3,
    /// Curves, by their poles
    pub edges: Vec<Vec<Vec3>>,
    pub faces: Vec<Face>,
    pub tubes: Vec<Tube>,
    pub meetings: Vec<Meeting>,
    /// As in [`Form`], and so far beyond the sides of the part that it can be cut with it
    pub zones: Vec<Vec<Exact>>,
}

impl Smooth {
    /// Everything in the order of its fields, each list after its length, as `module/src/strut-shape.ts` reads it. Edges are counted from 1 on, and
    /// negative if they run the other way around.
    pub fn numbers(&self) -> Vec<f64> {
        let side = |(edge, back): &Side| (*edge as f64 + 1.0) * if *back { -1.0 } else { 1.0 };
        let mut all = self.middle.to_vec();
        all.extend([DEGREE as f64, self.edges.len() as f64]);
        for poles in &self.edges {
            all.push(poles.len() as f64);
            all.extend(poles.as_flattened());
        }
        all.push(self.faces.len() as f64);
        for Face { count, poles, sides } in &self.faces {
            all.extend(count.map(|n| n as f64));
            all.extend(sides.iter().map(side));
            all.extend(poles.as_flattened());
        }
        let add_rings = |rings: &[Vec<Side>; 2], all: &mut Vec<f64>| {
            for ring in rings {
                all.push(ring.len() as f64);
                all.extend(ring.iter().map(side));
            }
        };
        all.push(self.tubes.len() as f64);
        for Tube { ends, radius, rings } in &self.tubes {
            all.extend(ends.as_flattened());
            all.push(*radius);
            add_rings(rings, &mut all);
        }
        all.push(self.meetings.len() as f64);
        for Meeting { center, way, rings } in &self.meetings {
            all.extend(center.iter().chain(way));
            add_rings(rings, &mut all);
        }
        all.push(self.zones.len() as f64);
        for zones in &self.zones {
            all.push(zones.len() as f64);
            zones.iter().for_each(|zone| write_zone(zone, false, &mut all));
        }
        all
    }
}

/// By the image across these planes. Edges come after so many others.
fn mirrored(of: &Faces, across: usize, before: usize) -> Faces {
    let is_turned = across.count_ones() % 2 == 1;
    let all = |poles: &Vec<Vec3>| -> Vec<Vec3> { poles.iter().map(|p| turned(*p, across)).collect() };
    let later = |(edge, back): Side| (edge + before, back);
    let faces = of.faces.iter().map(|face| {
        let ([m, n], poles, [a, b, c, d]) = (face.count, all(&face.poles), face.sides.map(later));
        if is_turned {
            // The parameters change places, for the normal to look outwards again.
            Face {
                count: [n, m],
                poles: (0..m * n).map(|k| poles[(k % m) * n + k / m]).collect(),
                sides: [d, c, b, a],
            }
        } else {
            Face {
                count: [m, n],
                poles,
                sides: [a, b, c, d],
            }
        }
    });
    let circles = of.circles.iter().map(|(far, ring)| {
        let mut ring: Vec<Side> = ring.iter().map(|side| later(*side)).collect();
        if is_turned {
            ring.reverse();
            ring.iter_mut().for_each(|(_, back)| *back = !*back);
        }
        (*far, ring)
    });
    Faces {
        edges: of.edges.iter().map(all).collect(),
        faces: faces.collect(),
        circles: circles.collect(),
    }
}

/// Computes each of them on one of the threads. `None` for what has no result
fn each<T: Send>(
    count: usize,
    cx: &Context<'_>,
    one: impl Fn(usize) -> Option<T> + Sync,
) -> Result<Vec<Option<T>>, JobError> {
    let all: Vec<Mutex<Option<T>>> = (0..count).map(|_| Mutex::new(None)).collect();
    cx.pool.run(count, 1, &|n| {
        if cx.check_cancelled().is_ok() {
            let of = one(n);
            if let Ok(mut to) = all[n].lock() {
                *to = of;
            }
        }
    });
    cx.check_cancelled()?;
    Ok(all.into_iter().map(|of| of.into_inner().ok().flatten()).collect())
}

/// `None` if such faces do not fit somewhere.
pub fn smooth(form: &Form, cx: &Context<'_>) -> Result<Option<Smooth>, JobError> {
    let beyond = |zones: &Vec<Exact>| zones.iter().map(Exact::beyond).collect();
    let zones: Vec<Vec<Exact>> = form.zones.iter().map(beyond).collect();
    let part = Part::new(form, &zones);
    let divided = each(part.share, cx, |r| Some(part.divided(r)))?;
    let divided: Option<Vec<Divided>> = divided.into_iter().collect();
    let Some(joints) = divided.and_then(|divided| Joints::new(&part, &divided)) else {
        return Ok(None);
    };
    let made = each(joints.once.len(), cx, |n| {
        let joint = &joints.all[joints.once[n]].0;
        let far = joint.arms.iter().map(|arm| {
            let rod = part.rod(arm.rod);
            let along = if arm.end == 0 { arm.from } else { rod.long - arm.from };
            length(sub(part.on_axis(arm.rod, along), joint.middle)) + rod.widest()
        });
        let within = far.fold(0.0, f64::max) + 2.0 * part.thinnest;
        let mut near = part.near(joint.middle, within);
        let (sunk, depths) = (near.sunk, if joint.in_zone { DEPTHS.len() } else { 1 });
        DEPTHS[..depths].iter().find_map(|deeper| {
            near.sunk = deeper * sunk;
            joint.faces(&near)
        })
    })?;
    let made: Option<Vec<Faces>> = made.into_iter().collect();
    Ok(made.and_then(|made| assembled(&part, &joints, &made, form.middle, zones)))
}

/// `made`: the faces of the joints that were computed
fn assembled(part: &Part, joints: &Joints, made: &[Faces], middle: Vec3, zones: Vec<Vec<Exact>>) -> Option<Smooth> {
    let mut of = Smooth {
        middle,
        zones,
        ..Smooth::default()
    };
    // Of each link, how far from the ends of the strut it begins and ends, and the edges there
    let start = |Link { rod, run, .. }: &Link| ([run.from, part.rod(*rod).long - run.to], [vec![], vec![]]);
    let mut links: Vec<([f64; 2], [Vec<Side>; 2])> = joints.links.iter().map(start).collect();
    for (j, Same { once, across }) in joints.same.iter().enumerate() {
        let faces = mirrored(&made[*once], *across, of.edges.len());
        // In the order of the arms of the joint that was computed
        for (end, (far, ring)) in joints.all[joints.once[*once]].1.iter().zip(faces.circles) {
            let End { link, arm, .. } = joints.image_of(part, j, *end)?;
            let (ends, rings) = &mut links[*link];
            (ends[arm.end], rings[arm.end]) = (far, ring);
        }
        of.edges.extend(faces.edges);
        of.faces.extend(faces.faces);
    }
    for (Link { rod, run, is_out }, ([from, to], rings)) in joints.links.iter().zip(links) {
        if rings[0].is_empty() || rings[1].is_empty() != *is_out {
            return None;
        }
        let strut = part.rod(*rod);
        if let Run {
            from, is_round: false, ..
        } = *run
        {
            of.meetings.push(Meeting {
                center: part.on_axis(*rod, from),
                way: strut.way,
                rings,
            });
            continue;
        }
        let to = strut.long - to;
        if to <= from {
            return None;
        }
        of.tubes.push(Tube {
            ends: [from, to].map(|at| part.on_axis(*rod, at)),
            radius: strut.radius,
            rings,
        });
    }
    Some(of)
}

#[cfg(test)]
mod tests {
    use super::super::joint::Side;
    use super::super::shape::{Image, Rod, images};
    use super::*;
    use crate::vector::{dot, scale};
    use topo_core::job::CancelWord;
    use topo_core::pool::NativePool;

    fn with_threads(form: &Form, threads: usize) -> Option<Smooth> {
        let (pool, cancel) = (NativePool::new(threads).unwrap(), CancelWord::new());
        let cx = Context {
            pool: &pool,
            cancel: &cancel,
            id: 1,
        };
        smooth(form, &cx).unwrap()
    }

    /// Each edge once in each direction, and the same poles in every face as in the edge itself
    fn check_closed(of: &Smooth) {
        let mut uses = vec![vec![]; of.edges.len()];
        for Face {
            count: [m, n],
            poles,
            sides,
        } in &of.faces
        {
            let rows: [Vec<usize>; 4] = [
                (0..*m).map(|i| i * n).collect(),
                (0..*n).map(|j| (m - 1) * n + j).collect(),
                (0..*m).map(|i| i * n + n - 1).collect(),
                (0..*n).collect(),
            ];
            for (k, (row, (edge, back))) in rows.into_iter().zip(sides).enumerate() {
                uses[*edge].push(*back == (k < 2));
                let mut side: Vec<Vec3> = row.into_iter().map(|at| poles[at]).collect();
                if *back {
                    side.reverse();
                }
                assert_eq!(side, of.edges[*edge]);
            }
        }
        let rings = of
            .tubes
            .iter()
            .map(|tube| &tube.rings)
            .chain(of.meetings.iter().map(|at| &at.rings));
        rings
            .flatten()
            .flatten()
            .for_each(|(edge, back): &Side| uses[*edge].push(*back));
        for (edge, mut uses) in uses.into_iter().enumerate() {
            uses.sort_unstable();
            assert_eq!(uses, [false, true], "edge {edge}");
        }
        for Tube { ends, radius, rings } in &of.tubes {
            let way = sub(ends[1], ends[0]);
            for (end, (edge, _)) in rings
                .iter()
                .enumerate()
                .flat_map(|(end, ring)| ring.iter().map(move |side| (end, side)))
            {
                for p in [of.edges[*edge][0], *of.edges[*edge].last().unwrap()] {
                    let off = sub(p, ends[end]);
                    assert!(
                        (length(off) - radius).abs() < 1e-9 * radius
                            && dot(off, way).abs() < 1e-9 * radius * length(way)
                    );
                }
            }
        }
    }

    /// A strut between two joints with two others each, one of them into a zone and one through a face, and a short one
    fn form(size: f64) -> Form {
        let at = |p: Vec3| p.map(|x| x * size);
        let rod = |from: Vec3, to: Vec3, radius: f64| Rod::new(at(from), at(to), radius * size, [radius * size; 2]);
        let zone = Exact::Box {
            min: at([6.0, -4.0, -3.0]),
            max: at([12.0, 4.0, 0.0]),
            open: [0.0, 0.0, size, 0.0, 0.0, 0.0],
        };
        Form {
            middle: at([1.0, 2.0, 3.0]),
            planes: [true, false, false],
            struts: 5,
            rods: vec![
                rod([0.0, 0.0, 6.0], [4.0, 0.0, 6.0], 0.5),
                rod([4.0, 0.0, 6.0], [9.0, 1.0, -1.0], 0.6),
                rod([4.0, 0.0, 6.0], [7.0, 6.0, 9.0], 0.5),
                // Into the zone beside the second one, and from there on to a third joint close to it
                rod([9.0, -2.0, -1.0], [9.0, -3.0, 2.2], 0.5),
                rod([9.0, -3.0, 2.2], [4.0, 0.0, 6.0], 0.5),
                rod([7.0, 6.0, 9.0], [7.5, 7.0, 9.5], 0.5),
            ],
            zones: vec![vec![zone]],
        }
    }

    #[test]
    fn a_part_is_closed_and_the_same_with_any_number_of_threads_and_in_any_unit() {
        let all = [(1.0, 1), (1.0, 3), (1e-3, 2)].map(|(size, threads)| with_threads(&form(size), threads).unwrap());
        all.iter().for_each(check_closed);
        assert_eq!(all[0].numbers(), all[1].numbers());
        let counts = all.each_ref().map(|of| {
            (
                of.tubes.len(),
                of.meetings.len(),
                of.faces.iter().map(|face| face.count).collect::<Vec<_>>(),
            )
        });
        assert_eq!(counts[0], counts[2]);
        for (one, other) in all[0].edges.iter().flatten().zip(all[2].edges.iter().flatten()) {
            assert!(length(sub(*one, scale(*other, 1e3))) < 1e-6, "{one:?} {other:?}");
        }
    }

    /// Two struts across each other, both between two blocks. Close to each other they bulge, and closer they become one.
    #[test]
    fn struts_that_pass_by_each_other_become_one_only_where_they_touch() {
        let made = |apart: f64| {
            let block = |x: f64, y: f64, z: f64| Exact::Box {
                min: [x - 1.0, y - 1.0, z - 1.0],
                max: [x + 1.0, y + 1.0, z + 1.0],
                open: [0.0; 6],
            };
            let rod = |from: Vec3, to: Vec3| Rod::new(from, to, 0.5, [0.5; 2]);
            let form = Form {
                middle: [0.0; 3],
                planes: [false; 3],
                struts: 2,
                rods: vec![
                    rod([-6.0, 0.0, 0.0], [6.0, 0.0, 0.0]),
                    rod([0.0, -6.0, apart], [0.0, 6.0, apart]),
                ],
                zones: vec![vec![
                    block(-6.0, 0.0, 0.0),
                    block(6.0, 0.0, 0.0),
                    block(0.0, -6.0, apart),
                    block(0.0, 6.0, apart),
                ]],
            };
            let of = with_threads(&form, 1).unwrap();
            check_closed(&of);
            // Faces that share an edge, one after the other, are of one joint.
            let mut joints: Vec<Vec<usize>> = vec![];
            for face in &of.faces {
                let own: Vec<usize> = face.sides.iter().map(|(edge, _)| *edge).collect();
                let (with, others): (Vec<_>, Vec<_>) = joints
                    .into_iter()
                    .partition(|edges| own.iter().any(|e| edges.contains(e)));
                joints = others;
                joints.push(with.into_iter().flatten().chain(own).collect());
            }
            (of.tubes.len(), joints.len())
        };
        // Four at the blocks
        assert_eq!(made(2.5), (2, 4));
        assert_eq!(made(1.6), (4, 6));
        assert_eq!(made(0.9), (4, 5));
    }

    #[test]
    fn a_symmetric_part_is_that_of_all_its_struts() {
        let share = form(1.0);
        let all = images(&share.rods, share.planes);
        let (struts, through): (Vec<Image>, Vec<Image>) = all.into_iter().partition(|image| image.of < share.struts);
        let mirrored = |zone: &Exact| match zone {
            Exact::Box { min, max, open } => Exact::Box {
                min: [-max[0], min[1], min[2]],
                max: [-min[0], max[1], max[2]],
                open: [open[3], open[1], open[2], open[0], open[4], open[5]],
            },
            _ => panic!(),
        };
        let whole = Form {
            planes: [false; 3],
            struts: struts.len(),
            rods: struts.iter().chain(&through).map(|image| image.rod).collect(),
            zones: vec![
                share.zones[0]
                    .iter()
                    .flat_map(|zone| [zone.clone(), mirrored(zone)])
                    .collect(),
            ],
            ..share.clone()
        };
        let [one, other] = [&share, &whole].map(|form| with_threads(form, 2).unwrap());
        check_closed(&other);
        let counts = |of: &Smooth| (of.tubes.len(), of.meetings.len(), of.faces.len(), of.edges.len());
        assert_eq!(counts(&one), counts(&other));
        for tube in &one.tubes {
            let is_it = |own: &&Tube| {
                let off = |a: usize, b: usize| length(sub(own.ends[a], tube.ends[b]));
                (off(0, 0) + off(1, 1)).min(off(0, 1) + off(1, 0)) < 1e-6
            };
            assert_eq!(other.tubes.iter().filter(is_it).count(), 1, "{tube:?}");
        }
    }
}
