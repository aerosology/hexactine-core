//! Sharp inner edges of the part, as around the seat of the head of a screw. Where they cut a strut, its stress has no limit there: the finer the mesh,
//! the higher it is. So struts leave a little more free around them, and get a round edge.

use super::exact::{Exact, circle, is_around};
use super::frame::Case;
use super::shares::{across, unit};
use super::triangles::Triangles;
use crate::angle::{cos, sin};
use crate::place::tree::Tree;
use crate::vector::{Vec3, add, cross, dot, length, scale, sub};
use std::cell::Cell;
use std::collections::HashMap;
use topo_core::job::{Context, JobError};

/// Sides that are square to each other or in one plane, up to this
const EVEN: f64 = 1e-3;
/// How far the middle of the free channel along a straight edge is from it, in its radii. At 1 the channel would only just touch the edge.
pub(super) const AWAY: f64 = 0.8;
/// How deep the free ring around the floor of a pocket goes into it, in its radii. If it only touched the floor, no cut would find the line.
pub(super) const DEEP: f64 = 0.03;
/// What is free above the ring as well, which would leave a sharp lip there where a strut is not much higher: from about where the ring is steep up to
/// the wall, seen from the middle of the ring, outward and out of the pocket, in the same unit. It begins a little within the ring.
pub(super) const ROOF: [[f64; 2]; 2] = [[0.87, 0.46], [0.0, 2.0]];
/// How thick a wall or a floor has to be, in the same unit: as much stays as is taken away.
pub(super) const BEHIND: f64 = 2.0;
/// An edge is looked at once for each radius along it, but in no more and, around a floor, no fewer places than these.
pub(super) const PLACES: [f64; 2] = [16.0, 1024.0];
/// Off a side to know what is before and behind it, in the same unit
pub(super) const SLIGHT: f64 = 0.1;

#[derive(Clone, Debug, PartialEq)]
pub enum InnerEdge {
    /// Around the flat floor of a round pocket. `way`: out of it, as long as one
    Around { center: Vec3, way: Vec3, radius: f64 },
    /// Between two flat sides, with their normals
    Along { ends: [Vec3; 2], sides: [Vec3; 2] },
}

/// A piece of an inner edge where one side is a floor and the other one a wall that is square to it. Seen from above, the floor is on the left.
struct Edge {
    from: Vec3,
    to: Vec3,
    /// The triangles on both sides, by their numbers in the surface of the part
    beside: [u32; 2],
    floor: Vec3,
    wall: Vec3,
}

pub(super) type Key = [u64; 3];

/// Triangles side by side have the same corners, bit for bit.
pub(super) fn key(p: Vec3) -> Key {
    p.map(|x| (x + 0.0).to_bits())
}

/// Each twice, one after the other, since either side may be the floor
fn square_edges(part: &Triangles) -> Vec<Edge> {
    let normal = |t: usize| {
        let [a, b, c] = part.corners[t];
        unit(cross(sub(b, a), sub(c, a)))
    };
    let (mut single, mut edges) = (HashMap::<[Key; 2], usize>::new(), vec![]);
    for (t, corners) in part.corners.iter().enumerate() {
        for k in 0..3 {
            let [a, b, c] = [0, 1, 2].map(|n| corners[(k + n) % 3]);
            let Some(other) = single.remove(&[key(b), key(a)]) else {
                single.insert([key(a), key(b)], t);
                continue;
            };
            let (own, its) = (normal(t), normal(other));
            // At an inner edge each side rises in front of the other one.
            if dot(own, its).abs() < EVEN && dot(sub(c, a), its) > 0.0 {
                let beside = [t, other].map(|t| part.ids[t]);
                edges.push(Edge {
                    from: a,
                    to: b,
                    beside,
                    floor: own,
                    wall: its,
                });
                edges.push(Edge {
                    from: b,
                    to: a,
                    beside,
                    floor: its,
                    wall: own,
                });
            }
        }
    }
    edges
}

/// Those of a closed surface between sides that are square to each other, each with the triangles beside it
pub fn inner_edges(part: &Triangles) -> Vec<(InnerEdge, Vec<u32>)> {
    let edges = square_edges(part);
    let twin = |n: usize| n ^ 1;
    let beside = |all: &[usize]| all.iter().flat_map(|n| edges[*n].beside).collect();
    let mut after: HashMap<Key, Vec<usize>> = HashMap::new();
    for (n, edge) in edges.iter().enumerate() {
        after.entry(key(edge.from)).or_default().push(n);
    }
    let is_same = |a: Vec3, b: Vec3| dot(a, b) > 1.0 - EVEN;
    // From a piece on, and whether that leads back to it
    let line = |first: usize, goes_on: &dyn Fn(usize) -> bool| {
        let mut line = vec![first];
        while line.len() <= edges.len() {
            let last = &edges[line[line.len() - 1]];
            let next = after.get(&key(last.to)).into_iter().flatten().copied();
            match next.into_iter().find(|n| goes_on(*n)) {
                Some(next) if next == first => return (line, true),
                Some(next) => line.push(next),
                None => break,
            }
        }
        (line, false)
    };
    let (mut is_done, mut found) = (vec![false; edges.len()], vec![]);
    // What leads from one of these around a floor leads on from all others behind it.
    let mut is_known = vec![false; edges.len()];
    for (n, Edge { from, floor, .. }) in edges.iter().enumerate() {
        if is_done[n] || is_known[n] {
            continue;
        }
        let (around, is_closed) = line(n, &|next| !is_known[next] && is_same(edges[next].floor, *floor));
        around.iter().for_each(|n| is_known[*n] = true);
        if !is_closed {
            continue;
        }
        let axes = across(*floor);
        let flat: Vec<[f64; 2]> = around
            .iter()
            .map(|n| axes.map(|axis| dot(sub(edges[*n].from, *from), axis)))
            .collect();
        let Some((middle, radius)) = circle(&flat).filter(|(middle, _)| is_around(&flat, *middle)) else {
            continue;
        };
        for n in &around {
            (is_done[*n], is_done[twin(*n)]) = (true, true);
        }
        let center = add(*from, add(scale(axes[0], middle[0]), scale(axes[1], middle[1])));
        // Around a pin that stands on a floor the walls look away from the middle.
        if around
            .iter()
            .all(|n| dot(edges[*n].wall, sub(center, edges[*n].from)) > 0.0)
        {
            let edge = InnerEdge::Around {
                center,
                way: *floor,
                radius,
            };
            found.push((edge, beside(&around)));
        }
    }
    for (n, Edge { floor, wall, .. }) in edges.iter().enumerate() {
        if is_done[n] {
            continue;
        }
        let (back, _) = line(twin(n), &|next| {
            is_same(edges[next].floor, *wall) && is_same(edges[next].wall, *floor)
        });
        let first = twin(back[back.len() - 1]);
        let (along, _) = line(first, &|next| {
            is_same(edges[next].floor, *floor) && is_same(edges[next].wall, *wall)
        });
        for n in &along {
            (is_done[*n], is_done[twin(*n)]) = (true, true);
        }
        let edge = InnerEdge::Along {
            ends: [edges[first].from, edges[along[along.len() - 1]].to],
            sides: [*floor, *wall],
        };
        found.push((edge, beside(&along)));
    }
    found
}

impl InnerEdge {
    /// The ring around the floor of a pocket, and the cone above it
    pub(super) fn ring(&self, round: f64, has_roof: bool) -> Vec<Exact> {
        let Self::Around { center, way, radius } = self else {
            return vec![];
        };
        let middle = add(*center, scale(*way, (1.0 - DEEP) * round));
        let ring = Exact::Ring {
            center: middle,
            way: *way,
            radius: *radius,
            round,
        };
        let roof = Exact::Round {
            ends: ROOF.map(|[_, up]| add(middle, scale(*way, up * round))),
            radii: ROOF.map(|[out, _]| radius + out * round),
            inner: radius - round,
            open: [0.0; 2],
        };
        if has_roof { vec![ring, roof] } else { vec![ring] }
    }

    /// Along a straight edge. `open`: whether it goes on a little beyond each end
    pub(super) fn channel(&self, round: f64, open: [bool; 2]) -> Option<Exact> {
        let Self::Along { ends, sides: [a, b] } = self else {
            return None;
        };
        let out = unit(add(*a, *b));
        let way = scale(unit(sub(ends[1], ends[0])), round);
        let ends = [(ends[0], -1.0, open[0]), (ends[1], 1.0, open[1])].map(|(end, sign, is_open)| {
            let more = if is_open { sign } else { 0.0 };
            add(add(end, scale(way, more)), scale(out, AWAY * round))
        });
        Some(Exact::Round {
            ends,
            radii: [round; 2],
            inner: 0.0,
            open: [0.0; 2],
        })
    }

    /// What struts leave free there, for an edge of this radius. `None` where the sides are narrower than that, something else is in the way, or a support
    /// or a load is on them: `is_taken` tells where one is.
    pub(super) fn free(&self, part: &Triangles, round: f64, is_taken: &dyn Fn(Vec3) -> bool) -> Option<Vec<Exact>> {
        match self {
            Self::Around { center, way, radius } => {
                let axes = across(*way);
                let places = (std::f64::consts::TAU * radius / round)
                    .ceil()
                    .clamp(PLACES[0], PLACES[1]);
                // Out from the wall and up from the floor, in radii of the edge
                let at = |k: usize, beside: f64, above: f64| {
                    let angle = std::f64::consts::TAU * k as f64 / places;
                    let out = add(scale(axes[0], cos(angle)), scale(axes[1], sin(angle)));
                    let off = add(scale(out, radius + beside * round), scale(*way, above * round));
                    add(*center, off)
                };
                // Over the next radius up the wall
                let is_wall_taken = |k: usize, from: f64| {
                    let mut up = (0..=10).map(|n| from + 0.1 * f64::from(n));
                    up.any(|above| is_taken(at(k, 0.0, above)))
                };
                let has_room = |k: usize| {
                    let free = [(-1.0 - SLIGHT, 1.0), (-SLIGHT, 1.0), (-SLIGHT, 2.0 + SLIGHT)];
                    let mut wall = [1.0 + SLIGHT, BEHIND].into_iter();
                    wall.all(|beside| part.contains(at(k, beside, 1.0)))
                        && !free
                            .into_iter()
                            .any(|(beside, above)| part.contains(at(k, beside, above)))
                        && !is_wall_taken(k, 1.0)
                };
                let has_roof =
                    |k: usize| !part.contains(at(k, -SLIGHT, 1.0 + ROOF[1][1])) && !is_wall_taken(k, ROOF[1][1]);
                (*radius > (1.0 + SLIGHT) * round && (0..places as usize).all(has_room)).then(|| {
                    let has_roof = (0..places as usize).all(has_roof);
                    self.ring(round, has_roof)
                })
            }
            Self::Along { ends, sides } => {
                let long = sub(ends[1], ends[0]);
                let at = |t: f64| add(ends[0], scale(long, t));
                let is_wide = |own: Vec3, other: Vec3| {
                    let is_in = |by: f64| part.contains(add(at(0.5), add(scale(other, round), scale(own, by * round))));
                    is_in(-BEHIND) && is_in(-SLIGHT) && !is_in(SLIGHT)
                };
                let [a, b] = *sides;
                if length(long) < 2.0 * round || !is_wide(a, b) || !is_wide(b, a) {
                    return None;
                }
                let places = (length(long) / round).ceil().min(PLACES[1]);
                let on_side =
                    |k: usize| sides.map(|side| add(at((k as f64 + 0.5) / places), scale(side, 2.0 * SLIGHT * round)));
                if (0..places as usize).flat_map(on_side).any(is_taken) {
                    return None;
                }
                // Where it ends at another wall the edges of that one go on.
                let open = [(ends[0], -0.5), (ends[1], 0.5)].map(|(end, along)| {
                    let beyond = add(scale(unit(long), along), scale(unit(add(a, b)), SLIGHT));
                    !part.contains(add(end, scale(beyond, round)))
                });
                self.channel(round, open).map(|channel| vec![channel])
            }
        }
    }
}

/// What struts leave free at the inner edges of the whole part, so that these become round where they cut a strut
#[derive(Default)]
pub struct Free {
    pub zones: Vec<Exact>,
    /// The triangles beside the edge of each
    beside: Vec<Vec<u32>>,
    /// `None` without zones
    tree: Option<Tree>,
    /// Radius of the edges
    pub round: f64,
}

impl Free {
    /// The distance from the nearest zone if it is less than `limit`, with its slope. Zones beside triangles in `without`, sorted by number, do not count.
    pub fn outside(&self, p: Vec3, without: &[u32], limit: f64) -> Option<(f64, Vec3)> {
        let best = Cell::new((limit, [0.0; 3]));
        self.tree
            .as_ref()?
            .nearest_within(p, limit.max(f64::MIN_POSITIVE), &|n| {
                let mut beside = self.beside[n as usize].iter();
                if !without.is_empty() && beside.any(|t| without.binary_search(t).is_ok()) {
                    return f64::INFINITY;
                }
                let own = self.zones[n as usize].outside(p, 0.0);
                if own.0 < best.get().0 {
                    best.set(own);
                }
                own.0
            });
        Some(best.get()).filter(|(off, _)| *off < limit)
    }
}

impl Case {
    /// From now on struts leave free what makes the inner edges round with this radius.
    pub fn round_inner_edges(&mut self, round: f64, cx: &Context<'_>) -> Result<(), JobError> {
        let Some(part) = self.space.part.as_ref().filter(|_| self.space.free.round != round) else {
            return Ok(());
        };
        // The supports and loads of the share stand for their images.
        let faces = self.space.faces.iter();
        let is_taken = |p: Vec3| {
            faces
                .clone()
                .any(|(face, _)| face.within(self.folded(p), SLIGHT * round))
        };
        let all = self.space.inner_edges.iter();
        let found = all.flat_map(|(edge, beside)| {
            let zones = edge.free(part, round, &is_taken).unwrap_or_default();
            zones.into_iter().map(|zone| (zone, beside.clone()))
        });
        let (zones, beside): (Vec<Exact>, Vec<Vec<u32>>) = found.unzip();
        let boxes: Vec<(Vec3, Vec3)> = zones.iter().map(Exact::bounds).collect();
        let corners = |n: u32| {
            let (min, max) = boxes[n as usize];
            [min, max, max]
        };
        let tree = (!zones.is_empty())
            .then(|| Tree::new(zones.len(), &corners, cx))
            .transpose()?;
        self.space.free = Free {
            zones,
            beside,
            tree,
            round,
        };
        Ok(())
    }
}

#[cfg(test)]
pub mod tests {
    use super::*;
    use crate::Surface;
    use topo_core::job::{CancelWord, Context};
    use topo_core::pool::NativePool;

    /// What a line of distances from an axis and places along it surrounds, turned around the axis, which begins at `from`. Its first and last points lie
    /// on the axis.
    pub fn turned(line: &[[f64; 2]], from: Vec3, way: Vec3) -> Triangles {
        const SIDES: usize = 64;
        let axes = across(way);
        let mut surface = Surface {
            points: vec![],
            triangles: vec![],
        };
        for [r, z] in line {
            for k in 0..SIDES {
                let angle = std::f64::consts::TAU * k as f64 / SIDES as f64;
                let out = add(scale(axes[0], r * cos(angle)), scale(axes[1], r * sin(angle)));
                surface.points.push(add(from, add(scale(way, *z), out)));
            }
        }
        for ring in 0..line.len() - 1 {
            for k in 0..SIDES {
                let [a, b] = [k, (k + 1) % SIDES].map(|k| (ring * SIDES + k) as u32);
                let [c, d] = [a, b].map(|p| p + SIDES as u32);
                let is_first = ring == 0;
                let is_last = ring == line.len() - 2;
                let corners = [[a, b, d], [a, d, c]];
                let own = corners.into_iter().zip([!is_first, !is_last]).filter(|(_, is)| *is);
                surface.triangles.extend(own.map(|(t, _)| t));
            }
        }
        closed(&surface)
    }

    fn closed(surface: &Surface) -> Triangles {
        let (pool, cancel) = (NativePool::new(1).unwrap(), CancelWord::new());
        let cx = Context {
            pool: &pool,
            cancel: &cancel,
            id: 1,
        };
        Triangles::closed(surface, [0.0; 3], &cx).unwrap().unwrap()
    }

    const POCKET: [[f64; 2]; 6] = [[0.0, 0.0], [10.0, 0.0], [10.0, 5.0], [3.0, 5.0], [3.0, 2.0], [0.0, 2.0]];
    const PIN: [[f64; 2]; 6] = [[0.0, 0.0], [10.0, 0.0], [10.0, 2.0], [3.0, 2.0], [3.0, 5.0], [0.0, 5.0]];

    fn places(edges: &[InnerEdge]) -> Vec<f64> {
        let of = |edge: &InnerEdge| match edge {
            InnerEdge::Around { center, way, radius } => vec![*center, *way, [*radius; 3]],
            InnerEdge::Along { ends, sides } => vec![ends[0], ends[1], sides[0], sides[1]],
        };
        edges.iter().flat_map(of).flatten().collect()
    }

    #[test]
    fn a_pocket_has_one_inner_edge_however_it_lies_and_in_every_unit() {
        for (scaled, way) in [
            (1.0, [0.0, 0.0, 1.0]),
            (1e-3, unit([1.0, 2.0, 3.0])),
            (1e3, unit([-3.0, 1.0, 0.5])),
        ] {
            let from = [7.0 * scaled, -2.0 * scaled, 0.3 * scaled];
            let part = |line: [[f64; 2]; 6]| turned(&line.map(|p| p.map(|x| x * scaled)), from, way);
            let found = inner_edges(&part(POCKET));
            let wanted = InnerEdge::Around {
                center: add(from, scale(way, 2.0 * scaled)),
                way,
                radius: 3.0 * scaled,
            };
            assert_eq!(found.len(), 1, "{found:?}");
            assert_eq!(found[0].1.len(), 128);
            let [found, wanted] = [&found[0].0, &wanted].map(|edge| places(std::slice::from_ref(edge)));
            let is_it = found.len() == wanted.len()
                && found
                    .iter()
                    .zip(&wanted)
                    .all(|(a, b)| (a - b).abs() < 1e-9 * scaled.max(1.0));
            assert!(is_it, "{found:?} {wanted:?}");
            assert_eq!(inner_edges(&part(PIN)), []);
        }
    }

    const ANYWHERE: fn(Vec3) -> bool = |_| false;

    #[test]
    fn a_ring_around_the_floor_of_a_pocket_stays_free() {
        for scaled in [1.0, 1e-3, 1e3] {
            let part = turned(&POCKET.map(|p| p.map(|x| x * scaled)), [0.0; 3], [0.0, 0.0, 1.0]);
            let free = |round: f64| inner_edges(&part)[0].0.free(&part, round * scaled, &ANYWHERE);
            let [ring, roof] = &free(0.5).unwrap()[..] else {
                panic!("no roof")
            };
            // Along its middle, which goes along the wall, and around that
            let middle = 2.0 + 0.97 * 0.5;
            for (p, off) in [
                ([3.0, 0.0, middle], -0.5),
                ([0.0, -3.5, middle], 0.0),
                ([-3.0, 0.0, middle - 0.5], 0.0),
                ([0.0, 3.0 + 0.5 * 0.8, middle - 0.5 * 0.6], 0.0),
                ([3.0, 0.0, 2.0], -0.015),
                ([0.0, 0.0, middle], 2.5),
                ([0.0, 3.0, middle + 1.5], 1.0),
            ] {
                let (found, slope) = ring.outside(p.map(|x| x * scaled), 0.0);
                assert!((found / scaled - off).abs() < 1e-9, "{p:?}: {found}");
                assert!(off == -0.5 || (length(slope) - 1.0).abs() < 1e-9, "{p:?}: {slope:?}");
            }
            // Above the ring the wall comes back to where it was.
            let up = |beside: f64, above: f64| {
                let p = [3.0 + 0.5 * beside, 0.0, middle + 0.5 * above];
                [ring, roof].map(|zone| zone.outside(p.map(|x| x * scaled), 0.0).0 < 0.0)
            };
            assert_eq!([up(0.9, 0.3), up(0.9, 0.5)], [[true, false], [false; 2]]);
            assert_eq!(
                [up(0.3, 1.0), up(0.1, 1.7), up(0.3, 1.7)],
                [[false, true], [false, true], [false; 2]]
            );
            let Exact::Ring { center, .. } = *ring else {
                panic!("{ring:?}")
            };
            assert!((ring.outside(center, 0.0).0 / scaled - 2.5).abs() < 1e-9);
            // The pocket is 3 deep and 3 wide to all sides.
            assert!(free(1.4).is_some());
            assert_eq!(free(3.1), None);
        }
    }

    /// From the axis outward and up again: pockets whose walls are too thin or too low, or with something else in the way
    #[test]
    fn an_inner_edge_stays_sharp_where_something_is_in_the_way() {
        let rings = |line: &[[f64; 2]], round: f64, is_taken: &dyn Fn(Vec3) -> bool| {
            let part = turned(line, [0.0; 3], [0.0, 0.0, 1.0]);
            let all = inner_edges(&part);
            assert!(!all.is_empty());
            all.iter()
                .filter(|(edge, _)| edge.free(&part, round, is_taken).is_some())
                .count()
        };
        // Around a pin of radius 1 in the pocket, and a groove 4 high and 2 deep around a bore of radius 3, with an edge at both of its sides
        let pin = [
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 5.0],
            [3.0, 5.0],
            [3.0, 2.0],
            [1.0, 2.0],
            [1.0, 5.0],
            [0.0, 5.0],
        ];
        let groove = [
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 20.0],
            [3.0, 20.0],
            [3.0, 14.0],
            [5.0, 14.0],
            [5.0, 10.0],
            [3.0, 10.0],
            [3.0, 2.0],
            [0.0, 2.0],
        ];
        let boss = |wall: f64, high: f64| {
            [
                [0.0, 0.0],
                [wall, 0.0],
                [wall, high],
                [3.0, high],
                [3.0, 2.0],
                [0.0, 2.0],
            ]
        };
        for (line, round, count) in [
            (&pin[..], 0.5, 1),
            (&pin[..], 1.9, 0),
            (&groove[..], 0.5, 3),
            (&groove[..], 1.5, 3),
            (&groove[..], 2.0, 1),
            (&groove[..], 2.5, 1),
            (&boss(4.1, 5.0), 0.5, 1),
            (&boss(3.9, 5.0), 0.5, 0),
            (&boss(10.0, 2.4), 0.5, 0),
        ] {
            assert_eq!(rings(line, round, &ANYWHERE), count, "{line:?} {round}");
        }
        // No higher than the pocket: between the sides of the groove there is none
        let part = turned(&groove, [0.0; 3], [0.0, 0.0, 1.0]);
        for (round, zones) in [(1.3, 2), (1.4, 1)] {
            let all = inner_edges(&part);
            let free = all.iter().filter_map(|(edge, _)| edge.free(&part, round, &ANYWHERE));
            assert_eq!(free.map(|zones| zones.len()).min(), Some(zones), "{round}");
        }
        // Held at its wall on one side
        let is_held = |p: Vec3| p[0] > 2.5 && p[2] > 2.2;
        assert_eq!(rings(&POCKET, 0.5, &is_held), 0);
        assert_eq!(rings(&POCKET, 0.5, &|p| p[2] < 2.2), 1);
        // A wider pocket above, held at its floor: a load or support keeps its whole face.
        let seat = |high: f64| {
            let all = [
                [3.0, 2.0],
                [3.0, high],
                [7.0, high],
                [7.0, 9.0],
                [10.0, 9.0],
                [10.0, 0.0],
            ];
            let mut line = vec![[0.0, 0.0]];
            line.extend(all.into_iter().rev());
            line.push([0.0, 2.0]);
            let part = turned(&line, [0.0; 3], [0.0, 0.0, 1.0]);
            let is_held = |p: Vec3| (p[2] - high).abs() < 0.1 && length([p[0], p[1], 0.0]) > 2.99;
            let is_lower = |edge: &InnerEdge| matches!(edge, InnerEdge::Around { radius, .. } if *radius < 4.0);
            let all = inner_edges(&part);
            let (lower, _) = all.iter().find(|(edge, _)| is_lower(edge)).unwrap();
            let free = lower.free(&part, 1.0, &is_held);
            free.map_or(0, |zones| zones.len())
        };
        assert_eq!([3.5, 4.2, 4.5, 5.3].map(seat), [0, 1, 1, 2]);
        // A small support on the wall of a wide pocket, wherever it is
        let wide = [
            [0.0, 0.0],
            [30.0, 0.0],
            [30.0, 9.0],
            [20.0, 9.0],
            [20.0, 2.0],
            [0.0, 2.0],
        ];
        for angle in [0.0, 0.1, 0.2, 0.3] {
            let spot = [20.0 * cos(angle), 20.0 * sin(angle), 3.0];
            assert_eq!(rings(&wide, 1.0, &|p| length(sub(p, spot)) < 1.0), 0, "{angle}");
        }
    }

    /// A plate with a wall on it, a step that is lower than the edge is wide, and a groove between two walls
    #[test]
    fn a_straight_inner_edge_gets_a_channel_if_its_sides_are_wide_enough() {
        for scaled in [1.0, 1e-3, 1e3] {
            let part = |line: &[[f64; 2]]| {
                let corners = |y: f64| line.iter().map(move |p| [p[0], y, p[1]].map(|x| x * scaled));
                let count = line.len() as u32;
                let mut triangles = vec![];
                for a in 0..count {
                    let b = (a + 1) % count;
                    triangles.extend([[a, b, b + count], [a, b + count, a + count]]);
                }
                // Each line can be seen whole from its first point.
                for a in 1..count - 1 {
                    triangles.extend([[0, a + 1, a], [count, count + a, count + a + 1]]);
                }
                let points = corners(0.0).chain(corners(20.0)).collect();
                closed(&Surface { points, triangles })
            };
            let wall = part(&[[0.0, 0.0], [20.0, 0.0], [20.0, 4.0], [5.0, 4.0], [5.0, 9.0], [0.0, 9.0]]);
            let found = inner_edges(&wall);
            let [(InnerEdge::Along { ends, .. }, _)] = &found[..] else {
                panic!("{found:?}")
            };
            assert!((length(sub(ends[1], ends[0])) / scaled - 20.0).abs() < 1e-9);
            let free = &found[0].0.free(&wall, scaled, &ANYWHERE).unwrap()[0];
            // Its middle is 0.8 in front of the edge and it goes on beyond both ends.
            let off = 0.8 * 0.5f64.sqrt();
            for (p, wanted) in [
                ([5.0 + off, 10.0, 4.0 + off], -1.0),
                ([5.0, 10.0, 4.0], -0.2),
                ([5.0 + off - 1.0, 10.0, 4.0 + off], 0.0),
                ([5.0 + off, 10.0, 4.0 + off - 1.0], 0.0),
                ([5.0 + off, 21.0, 4.0 + off], 0.0),
                ([5.0 + off, -1.0, 4.0 + off], 0.0),
            ] {
                let found = free.outside(p.map(|x| x * scaled), 0.0).0 / scaled;
                assert!((found - wanted).abs() < 1e-9, "{p:?}: {found}");
            }
            // A support on the wall from y = 15 on
            let is_held = |p: Vec3| p[2] > 4.1 * scaled && p[1] > 15.0 * scaled;
            assert_eq!(found[0].0.free(&wall, scaled, &is_held), None);
            // A low step, and a thin sheet
            for line in [
                [[0.0, 0.0], [20.0, 0.0], [20.0, 4.0], [5.0, 4.0], [5.0, 4.5], [0.0, 4.5]],
                [[0.0, 0.0], [20.0, 0.0], [20.0, 4.0], [1.9, 4.0], [1.9, 9.0], [0.0, 9.0]],
            ] {
                let narrow = part(&line);
                let found = inner_edges(&narrow);
                assert_eq!((found.len(), found[0].0.free(&narrow, scaled, &ANYWHERE)), (1, None));
            }
        }
    }
}
