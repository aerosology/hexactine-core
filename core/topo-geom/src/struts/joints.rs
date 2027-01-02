//! Which struts of a part meet in a joint, and which joints are images of each other.

use super::divide::{Center, Divided, Part, Run};
use super::joint::{Arm, Joint};
use super::shape::turned;
use crate::vector::{Vec3, add, dot, length, scale, sub};
use crate::weld::{join, root};

// In diameters of the thinnest strut
/// A joint that is so close to a zone ends in it.
const BESIDE: f64 = 0.3;
/// How deep in a zone the middle of a joint lies. Its faces have to be seen from there.
const DEEP: f64 = 0.25;
/// Struts that go into a zone side by side need this room between them to end there on their own.
const ROOM: f64 = 1.25;

/// A run of a strut from one joint to another, or out of the part
#[derive(Clone, Copy, Debug)]
pub struct Link {
    pub rod: usize,
    pub run: Run,
    /// Whether its second end is a flat one beyond a face
    pub is_out: bool,
}

/// One end of a link, as an arm of a joint
#[derive(Clone, Copy, Debug)]
pub struct End {
    pub link: usize,
    /// The knot of its strut that it belongs to
    knot: usize,
    pub arm: Arm,
}

/// Of which computed joint one is the image
#[derive(Clone, Copy, Debug)]
pub struct Same {
    /// Its number in [`Joints::once`]
    pub once: usize,
    /// The planes in between
    pub across: usize,
}

pub struct Joints {
    pub links: Vec<Link>,
    pub ends: Vec<End>,
    /// Each with its ends, in the order of its arms
    pub all: Vec<(Joint, Vec<usize>)>,
    /// Those to compute
    pub once: Vec<usize>,
    pub same: Vec<Same>,
}

/// An arm that goes into a zone: where, and the slope of the zone there
type Into = (Arm, Vec3, Vec3);

/// The members of each group, both in order
fn groups(group: &mut [u32]) -> Vec<Vec<usize>> {
    let mut all: Vec<(u32, usize)> = (0..group.len()).map(|n| (root(group, n as u32), n)).collect();
    all.sort_unstable();
    all.chunk_by(|a, b| a.0 == b.0)
        .map(|own| own.iter().map(|(_, n)| *n).collect())
        .collect()
}

impl Part {
    fn way(&self, arm: &Arm) -> Vec3 {
        scale(self.rod(arm.rod).way, if arm.end == 0 { 1.0 } else { -1.0 })
    }

    /// Whether a strut that passes by a place on the axis of another one has become one with it. Otherwise both only bulge a little there.
    fn is_solid_between(&self, r: usize, p: Vec3) -> bool {
        const PLACES: usize = 24;
        let rod = self.rod(r);
        let own = self.on_axis(r, dot(sub(p, rod.from), rod.way).clamp(0.0, rod.long));
        let between = sub(p, own);
        let near = self.near(own, length(between));
        (1..PLACES).all(|k| near.outside(add(own, scale(between, k as f64 / PLACES as f64))) < 0.0)
    }

    /// Into what an arm goes in a zone if its joint is at this place beside it
    fn beside(&self, arm: &Arm, node: Vec3) -> Into {
        let (off, way) = self.to_zones(node);
        (*arm, sub(node, scale(way, off.max(0.0) + 1e-6 * self.thinnest)), way)
    }

    /// Those that go into a zone side by side, with a place in it from which all of them can be seen
    fn feet(&self, arms: &[Into]) -> Vec<(Joint, Vec<usize>)> {
        let mut group: Vec<u32> = (0..arms.len() as u32).collect();
        for (i, (a, at, way)) in arms.iter().enumerate() {
            for (j, (b, other, normal)) in arms.iter().enumerate().take(i) {
                let room = self.rod(a.rod).widest() + self.rod(b.rod).widest() + ROOM * self.thinnest;
                if dot(*way, *normal) > 0.3 && length(sub(*at, *other)) < room {
                    join(&mut group, i as u32, j as u32);
                }
            }
        }
        let each = groups(&mut group).into_iter().map(|own| {
            let deep = own.iter().map(|n| {
                let (arm, at, _) = &arms[*n];
                let inwards = scale(self.way(arm), -1.0);
                let place = |k: u32| add(*at, scale(inwards, f64::from(k) * 0.02 * self.thinnest));
                let depth = |k: u32| -self.to_zones(place(k)).0;
                let mut k = 0;
                while depth(k) < DEEP * self.thinnest && depth(k + 1) > depth(k) && k < 100 {
                    k += 1;
                }
                place(k)
            });
            let middle = scale(deep.fold([0.0; 3], add), 1.0 / own.len() as f64);
            let joint = Joint {
                middle,
                arms: own.iter().map(|n| arms[*n].0).collect(),
                in_zone: true,
            };
            (joint, own)
        });
        each.collect()
    }
}

impl Joints {
    /// `divided`: the struts of the computed share. `None` if a joint has no such faces.
    pub fn new(part: &Part, divided: &[Divided]) -> Option<Self> {
        let of = |r: usize| &divided[part.all[r].of];
        let mut first = vec![0];
        for r in 0..part.all.len() {
            first.push(first[r] + of(r).knots.len());
        }
        let (mut links, mut ends) = (vec![], vec![]);
        for r in 0..part.all.len() {
            let (long, knots) = (part.rod(r).long, &of(r).knots);
            for (k, run) in of(r).runs.iter().enumerate() {
                let Some(run) = *run else { continue };
                // Both circles stay a little apart.
                let half = if run.is_round {
                    0.5 * (run.to - run.from) - 1e-3 * part.thinnest
                } else {
                    0.0
                };
                let link = links.len();
                let is_out = knots[k + 1].centers == [Center::Beyond];
                links.push(Link { rod: r, run, is_out });
                let mut add_end = |end: usize, from: f64| {
                    let arm = Arm {
                        rod: r,
                        end,
                        from,
                        most: from + half,
                        radius: run.is_round.then_some(part.rod(r).radius),
                    };
                    ends.push(End {
                        link,
                        knot: k + end,
                        arm,
                    });
                };
                add_end(0, run.from);
                if !is_out {
                    add_end(1, long - run.to);
                }
            }
        }

        let mut group = together(part, divided, &first);
        let mut all: Vec<(Joint, Vec<usize>)> = vec![];
        let mut in_zones: Vec<(usize, Into)> = vec![];
        for knots in groups(&mut group) {
            let is_mine = |end: &End| knots.contains(&(first[end.arm.rod] + end.knot));
            let mine: Vec<usize> = (0..ends.len()).filter(|n| is_mine(&ends[*n])).collect();
            if mine.is_empty() {
                continue;
            }
            let knots = knots.iter().map(|n| {
                let r = first.partition_point(|other| other <= n) - 1;
                (r, &of(r).knots[n - first[r]])
            });
            let (mut nodes, mut is_at_zone): (Vec<Vec3>, bool) = (vec![], false);
            for (r, center) in knots
                .clone()
                .flat_map(|(r, knot)| knot.centers.iter().map(move |center| (r, center)))
            {
                match center {
                    Center::Node(p) => {
                        let p = turned(*p, part.all[r].across);
                        if !nodes.iter().any(|q| length(sub(*q, p)) < 1e-9 * part.thinnest) {
                            nodes.push(p);
                        }
                    }
                    Center::Zone(..) => is_at_zone = true,
                    Center::Beyond => {}
                }
            }
            let middle_of =
                |all: &[Vec3]| scale(all.iter().fold([0.0; 3], |sum, p| add(sum, *p)), 1.0 / all.len() as f64);
            let is_beside = |p: &Vec3| is_at_zone || part.to_zones(*p).0 < BESIDE * part.thinnest;
            if nodes.iter().any(is_beside) {
                let node = middle_of(&nodes);
                in_zones.extend(mine.iter().map(|n| (*n, part.beside(&ends[*n].arm, node))));
                continue;
            }
            if is_at_zone {
                for n in mine {
                    let End { arm, knot, .. } = ends[n];
                    let into = of(arm.rod).knots[knot].centers.iter().find_map(|center| match center {
                        Center::Zone(p, way) => Some([*p, *way].map(|p| turned(p, part.all[arm.rod].across))),
                        _ => None,
                    });
                    let [p, way] = into?;
                    in_zones.push((n, (arm, p, way)));
                }
                continue;
            }
            if nodes.is_empty() {
                // Struts that only pass by each other
                nodes = knots
                    .map(|(r, knot)| part.on_axis(r, 0.5 * (knot.from + knot.to)))
                    .collect();
            }
            let joint = Joint {
                middle: scale(
                    nodes.iter().fold([0.0; 3], |sum, p| add(sum, *p)),
                    1.0 / nodes.len() as f64,
                ),
                arms: mine.iter().map(|n| ends[*n].arm).collect(),
                in_zone: false,
            };
            all.push((joint, mine));
        }
        let into: Vec<Into> = in_zones.iter().map(|(_, into)| *into).collect();
        for (joint, own) in part.feet(&into) {
            all.push((joint, own.into_iter().map(|n| in_zones[n].0).collect()));
        }
        let (once, same) = images(part, &ends, &all)?;
        Some(Self {
            links,
            ends,
            all,
            once,
            same,
        })
    }

    /// The end of joint `j` of which this one of the joint that is computed for it is the image
    pub fn image_of(&self, part: &Part, j: usize, end: usize) -> Option<&End> {
        let End { knot, arm, .. } = &self.ends[end];
        let rod = part.image_of(arm.rod, self.same[j].across);
        let mut own = self.all[j].1.iter().map(|n| &self.ends[*n]);
        own.find(|other| other.arm.rod == rod && other.arm.end == arm.end && other.knot == *knot)
    }
}

/// Which knots belong to the same joint. `first`: the number of the first one of each strut
fn together(part: &Part, divided: &[Divided], first: &[usize]) -> Vec<u32> {
    let of = |r: usize| &divided[part.all[r].of];
    let mut group: Vec<u32> = (0..first[part.all.len()] as u32).collect();
    let mut nodes: Vec<(Vec3, usize)> = vec![];
    for (r, image) in part.all.iter().enumerate() {
        for (k, knot) in of(r).knots.iter().enumerate() {
            for center in &knot.centers {
                let Center::Node(p) = center else { continue };
                let (p, k) = (turned(*p, image.across), first[r] + k);
                match nodes.iter().find(|(q, _)| length(sub(*q, p)) < 0.5 * part.thinnest) {
                    Some((_, other)) => join(&mut group, k as u32, *other as u32),
                    None => nodes.push((p, k)),
                }
            }
        }
        for (k, other, at) in &of(r).beside {
            let other = part.image_of(*other, image.across);
            if !part.is_solid_between(r, part.on_axis(other, *at)) {
                continue;
            }
            let all = &of(other).knots;
            let far = |k: &usize| (all[*k].from - at).max(at - all[*k].to);
            if let Some(nearest) = (0..all.len()).min_by(|a, b| far(a).total_cmp(&far(b))) {
                join(&mut group, (first[r] + k) as u32, (first[other] + nearest) as u32);
            }
        }
    }
    group
}

/// The joints to compute, and of which of them each one is the image
fn images(part: &Part, ends: &[End], all: &[(Joint, Vec<usize>)]) -> Option<(Vec<usize>, Vec<Same>)> {
    let key = |own: &[usize], across: usize| {
        let key = own.iter().map(|n| {
            let End { knot, arm, .. } = &ends[*n];
            (part.image_of(arm.rod, across), arm.end, *knot)
        });
        let mut key: Vec<(usize, usize, usize)> = key.collect();
        key.sort_unstable();
        key
    };
    let keys: Vec<_> = all.iter().map(|(_, own)| key(own, 0)).collect();
    let is_plane = |across: &usize| (0..3).all(|d| part.planes[d] || across >> d & 1 == 0);
    let (mut once, mut same) = (vec![], vec![None; all.len()]);
    for (j, (_, own)) in all.iter().enumerate() {
        if same[j].is_some() {
            continue;
        }
        for across in (0..8).filter(is_plane) {
            let turned = key(own, across);
            if let Some(image) = keys.iter().position(|key| *key == turned)
                && same[image].is_none()
            {
                same[image] = Some(Same {
                    once: once.len(),
                    across,
                });
            }
        }
        once.push(j);
    }
    Some((once, same.into_iter().collect::<Option<_>>()?))
}
