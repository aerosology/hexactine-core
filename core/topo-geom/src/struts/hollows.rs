//! What is cut out of the part so that the sharp inner edges of a result of any shape become round.

use super::exact::{Exact, write_zone};
use super::inner_edges::{BEHIND, InnerEdge, Key, PLACES, SLIGHT, inner_edges, key};
use super::shares::{across, unit};
use super::triangles::Triangles;
use crate::Surface;
use crate::angle::{cos, sin};
use crate::scan::bad;
use crate::vector::{Vec3, add, length, scale, sub};
use std::collections::HashMap;
use topo_core::job::{Context, JobError};

/// Where an edge has no room for the radius that is asked for, it may have some for these shares of it.
const SMALLER: [f64; 3] = [1.0, 0.5, 0.25];
/// At so many of its places a result may be too thin behind the edge: its own surface ends there somewhere.
const THIN: f64 = 0.25;
/// To see whether the result has an edge, in sizes of the part
const CLOSE: f64 = 1e-3;

#[derive(Default)]
pub struct Hollows {
    zones: Vec<Exact>,
    /// Inner edges of the result with these, and without
    pub rounded: u32,
    pub sharp: u32,
}

impl Hollows {
    pub fn numbers(&self) -> Vec<f64> {
        let mut all = vec![];
        self.zones.iter().for_each(|zone| write_zone(zone, false, &mut all));
        all
    }

    pub fn count(&self) -> usize {
        self.zones.len()
    }
}

impl InnerEdge {
    /// Places on it about `round` apart, each with the ways into what is behind its two sides
    fn places(&self, round: f64) -> Vec<(Vec3, [Vec3; 2])> {
        match self {
            Self::Around { center, way, radius } => {
                let count = (std::f64::consts::TAU * radius / round)
                    .ceil()
                    .clamp(PLACES[0], PLACES[1]);
                let axes = across(*way);
                let at = |k: usize| {
                    let angle = std::f64::consts::TAU * k as f64 / count;
                    let out = add(scale(axes[0], cos(angle)), scale(axes[1], sin(angle)));
                    (add(*center, scale(out, *radius)), [out, scale(*way, -1.0)])
                };
                (0..count as usize).map(at).collect()
            }
            Self::Along { ends, sides } => {
                let long = sub(ends[1], ends[0]);
                let count = (length(long) / round).ceil().clamp(1.0, PLACES[1]);
                let into = sides.map(|side| scale(unit(side), -1.0));
                let at = |k: usize| (add(ends[0], scale(long, (k as f64 + 0.5) / count)), into);
                (0..count as usize).map(at).collect()
            }
        }
    }

    /// Whether the result has this edge anywhere, seen from so `close` to it, and whether it is thick enough there for the radius
    fn is_in(&self, result: &Triangles, close: f64, round: f64) -> (bool, bool) {
        let (mut all, mut thin) = (0, 0);
        for (place, [a, b]) in self.places(round) {
            let at = |by: [f64; 2]| result.contains(add(place, add(scale(a, by[0]), scale(b, by[1]))));
            // Behind the edge and behind each side alone. Where one is missing, the result is flat or rounded there.
            if ![[1.0, 1.0], [1.0, -1.0], [-1.0, 1.0]]
                .iter()
                .all(|by: &[f64; 2]| at(by.map(|x| x * close)))
            {
                continue;
            }
            all += 1;
            // Beside the edge, as high above the one side as the radius, behind the other one
            let is_thin = |before: f64, behind: f64| at([-before, close]) && !at([-before, behind]);
            let is_thin_across = |before: f64, behind: f64| at([close, -before]) && !at([behind, -before]);
            if is_thin(round, BEHIND * round) || is_thin_across(round, BEHIND * round) {
                thin += 1;
            }
        }
        (all > 0, f64::from(thin) <= THIN * f64::from(all))
    }
}

/// Edges that meet at open ends, such as those around a rib on a plate. All of a group get the same radius: a channel that goes on beyond its end would
/// otherwise end as a notch beside a smaller one.
fn meeting(edges: &[InnerEdge], part: &Triangles, round: f64) -> Vec<Vec<usize>> {
    let open_ends = |edge: &InnerEdge| -> Vec<Key> {
        let InnerEdge::Along { ends, .. } = edge else {
            return vec![];
        };
        let open = edge.open(part, SMALLER[2] * round);
        ends.iter()
            .zip(open)
            .filter(|(_, is_open)| *is_open)
            .map(|(end, _)| key(*end))
            .collect()
    };
    let ends: Vec<Vec<Key>> = edges.iter().map(open_ends).collect();
    let mut at: HashMap<Key, Vec<usize>> = HashMap::new();
    for (n, ends) in ends.iter().enumerate() {
        ends.iter().for_each(|end| at.entry(*end).or_default().push(n));
    }
    let (mut is_known, mut groups) = (vec![false; edges.len()], vec![]);
    for first in 0..edges.len() {
        if is_known[first] {
            continue;
        }
        is_known[first] = true;
        let (mut group, mut next) = (vec![first], 0);
        while next < group.len() {
            for n in ends[group[next]].iter().flat_map(|end| &at[end]) {
                if !is_known[*n] {
                    is_known[*n] = true;
                    group.push(*n);
                }
            }
            next += 1;
        }
        groups.push(group);
    }
    groups
}

/// `part`: closed, its bodies joined and its pockets cut out. `result`: closed, may go on beyond the part. `taken`: where supports and loads are, which
/// keep their place
pub fn hollows(
    part: &Surface,
    result: &Surface,
    taken: Vec<[Vec3; 3]>,
    round: f64,
    cx: &Context<'_>,
) -> Result<Hollows, JobError> {
    if !(round.is_finite() && round > 0.0) {
        return bad("the radius of inner edges has to be above zero");
    }
    let middle = [0.0; 3];
    let Some(part) = Triangles::closed(part, middle, cx)? else {
        return Ok(Hollows::default());
    };
    let edges = inner_edges(&part);
    if edges.is_empty() {
        return Ok(Hollows::default());
    }
    let Some(result) = Triangles::closed(result, middle, cx)? else {
        return Ok(Hollows::default());
    };
    let numbers = (0..taken.len() as u32).collect();
    let taken = Triangles::new(taken, numbers, cx)?;
    // However large the radius is
    let (least, most) = part.bounds();
    let close = (SLIGHT * SMALLER[2] * round).min(CLOSE * length(sub(most, least)));
    let mut found = Hollows::default();
    let edges: Vec<InnerEdge> = edges
        .into_iter()
        .map(|(edge, _)| edge)
        .filter(|edge| edge.is_in(&result, close, round).0)
        .collect();
    for group in meeting(&edges, &part, round) {
        cx.check_cancelled()?;
        let zones = SMALLER.iter().find_map(|share| {
            let round = share * round;
            let of = |n: &usize| {
                let is_thick = edges[*n].is_in(&result, close, round).1;
                is_thick
                    .then(|| edges[*n].hollow(&part, taken.as_ref(), round))
                    .flatten()
            };
            group.iter().map(of).collect::<Option<Vec<_>>>()
        });
        match zones {
            Some(zones) => {
                found.zones.extend(zones.into_iter().flatten());
                found.rounded += group.len() as u32;
            }
            None => found.sharp += group.len() as u32,
        }
    }
    Ok(found)
}

#[cfg(test)]
mod tests {
    use super::*;
    use topo_core::job::CancelWord;
    use topo_core::pool::NativePool;

    /// An angle with legs 8 thick, whose inner edge lies at x = z = 8 along y
    fn angle(long: f64, wide: [f64; 2], scaled: f64) -> Surface {
        let line = [
            [0.0, 0.0],
            [long, 0.0],
            [long, 8.0],
            [8.0, 8.0],
            [8.0, long],
            [0.0, long],
        ];
        let at = |y: f64| line.map(|[x, z]| [x, y, z].map(|x| x * scaled));
        let mut triangles = vec![];
        for [a, b, c] in [[0, 1, 2], [0, 2, 3], [0, 3, 4], [0, 4, 5]] {
            triangles.extend([[a, b, c], [a + 6, c + 6, b + 6]]);
        }
        for k in 0..6 {
            let next = (k + 1) % 6;
            triangles.extend([[k, k + 6, next + 6], [k, next + 6, next]]);
        }
        Surface {
            points: [at(wide[0]), at(wide[1])].concat(),
            triangles,
        }
    }

    fn found(
        part: &Surface,
        result: &Surface,
        taken: Vec<[Vec3; 3]>,
        round: f64,
        threads: usize,
    ) -> Result<Hollows, JobError> {
        let (pool, cancel) = (NativePool::new(threads).unwrap(), CancelWord::new());
        let cx = Context {
            pool: &pool,
            cancel: &cancel,
            id: 1,
        };
        hollows(part, result, taken, round, &cx)
    }

    #[test]
    fn a_straight_edge_becomes_round_in_every_unit_and_on_any_number_of_threads() {
        let all = [(1.0, 1), (1.0, 3), (1e-3, 1), (1e3, 2)].map(|(scaled, threads)| {
            let [part, result] = [[0.0, 10.0], [-1.0, 11.0]].map(|wide| angle(30.0, wide, scaled));
            let of = found(&part, &result, vec![], 2.0 * scaled, threads).unwrap();
            assert_eq!((of.rounded, of.sharp, of.count()), (1, 0, 1));
            let Exact::Round { ends, radii, .. } = &of.zones[0] else {
                panic!("{:?}", of.zones)
            };
            (
                ends.map(|p| p.map(|x| x / scaled)),
                radii.map(|r| r / scaled),
                of.numbers(),
            )
        });
        assert_eq!(all[0].2, all[1].2);
        for (ends, radii, _) in &all {
            assert!(radii.iter().all(|r| (r - 2.0).abs() < 1e-9), "{radii:?}");
            for (p, q) in ends.iter().zip(&all[0].0) {
                assert!(length(sub(*p, *q)) < 1e-9, "{p:?} {q:?}");
                // The channel is no deeper than its radius.
                assert!([p[0], p[2]].iter().all(|x| (8.0..10.0).contains(x)), "{p:?}");
            }
        }
    }

    #[test]
    fn only_an_edge_that_the_result_has_and_that_is_thick_enough_becomes_round() {
        let part = angle(30.0, [0.0, 10.0], 1.0);
        let counts = |result: &Surface, taken: &[[Vec3; 3]], round: f64| {
            let of = found(&part, result, taken.to_vec(), round, 1).unwrap();
            (of.rounded, of.sharp)
        };
        // Legs of the result that end below the edge: moved down by 1, it does not reach it.
        let mut below = angle(30.0, [0.0, 10.0], 1.0);
        below.points.iter_mut().for_each(|p| p[2] -= 1.0);
        assert_eq!(counts(&below, &[], 1.0), (0, 0));
        // Without most of what is behind: 1.5 are left of 8
        let mut thin = angle(30.0, [0.0, 10.0], 1.0);
        for p in &mut thin.points {
            *p = [p[0].max(6.5), p[1], p[2].max(6.5)];
        }
        assert_eq!(counts(&thin, &[], 8.0 / 3.0), (1, 0));
        assert_eq!(counts(&thin, &[], 3.9), (0, 1));
        let corners = part.triangles.iter().map(|t| t.map(|p| part.points[p as usize]));
        let on_leg: Vec<[Vec3; 3]> = corners.filter(|t| t.iter().all(|p| p[2] == 8.0)).collect();
        assert_eq!(on_leg.len(), 2);
        assert_eq!(counts(&part, &on_leg, 1.0), (0, 1));
    }

    #[test]
    fn a_wrong_radius_is_refused() {
        let part = angle(30.0, [0.0, 10.0], 1.0);
        for round in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert!(found(&part, &part, vec![], round, 1).is_err());
        }
    }
}
