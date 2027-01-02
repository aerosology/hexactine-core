//! Where struts may be: in the part and outside of its empty zones. Distances are positive there.

use super::inner_edges::{Free, InnerEdge};
use super::region::{Plate, Region};
use super::triangles::Triangles;
use crate::vector::{Vec3, add, length, scale, sub};
use std::sync::Arc;

/// Places along a strut at which the distance counts, beside its start
const PLACES: usize = 24;

/// How long the sides at the pad of a strut do not count, in its diameters: one that leaves them at a slight angle has to end at them, but
/// one that goes on along them would lose half of itself.
const AT_PAD: f64 = 2.0;
/// How much of a strut may be missing there because an inner edge nearby is round, in its diameters: its joint cannot move out of the way, and the
/// calculation of the solid shows what that means.
const LESS: f64 = 0.25;

pub struct Space {
    /// `None`: no part is in the way.
    pub part: Option<Triangles>,
    /// The sides of the part that a strut at each pad may come close to, sorted
    pub at_pads: Vec<Vec<u32>>,
    /// For each pad the solid zones and, counted on after these, the plates that it consists of
    pub ends: Vec<Vec<usize>>,
    pub empty: Vec<Arc<Region>>,
    /// Zones of one kind that are less than this apart are one body: coordinates of files are in single precision, and places often lie
    /// exactly where two zones meet.
    pub touching: f64,
    /// How much of a strut may be cut off right beside the solid zone that it ends in
    pub grace: f64,
    /// What stays solid. Like the empty zones of the whole part, and not only of the computed share
    pub solid: Vec<Arc<Region>>,
    /// Under the loads, so that struts that end there hold each other
    pub plates: Vec<Plate>,
    /// Of the supports and loads, and whether it is a load
    pub faces: Vec<(Arc<Triangles>, bool)>,
    /// Sharp ones of the whole part, and what struts leave free there, after [`Case::round_inner_edges`](super::frame::Case::round_inner_edges)
    pub inner_edges: Vec<(InnerEdge, Vec<u32>)>,
    pub free: Free,
}

impl Space {
    /// In what the struts at a pad may end in
    pub fn is_in_end(&self, p: Vec3, pad: usize, near: f64) -> bool {
        self.ends_at(p, pad).any(|(off, _)| off <= near)
    }

    fn ends_at(&self, p: Vec3, pad: usize) -> impl Iterator<Item = (f64, Vec3)> {
        let outside = move |n: usize| match self.solid.get(n) {
            Some(zone) => Some(zone.outside(p)),
            None => self
                .plates
                .get(n - self.solid.len())
                .map(|plate| plate.region.outside(p)),
        };
        self.ends
            .get(pad)
            .into_iter()
            .flatten()
            .filter_map(move |n| outside(*n))
    }

    /// To the sides of the part, also those at pads
    pub fn to_sides(&self, p: Vec3) -> f64 {
        let part = self.part.as_ref().and_then(|part| part.inside(p, &[], f64::INFINITY));
        part.map_or(f64::INFINITY, |(room, _)| room)
    }

    /// The sides at the pad do not count.
    pub fn at(&self, p: Vec3, pad: Option<usize>) -> (f64, Vec3) {
        self.at_within(p, pad, Some(0.0), &mut { f64::INFINITY })
    }

    /// `less`: how much may be missing at inner edges; only where the sides at the pad do not count. `limit`: the sides of the part are at most so
    /// far away. Becomes how far they are.
    fn at_within(&self, p: Vec3, pad: Option<usize>, less: Option<f64>, limit: &mut f64) -> (f64, Vec3) {
        let without = pad.filter(|_| less.is_some()).and_then(|pad| self.at_pads.get(pad));
        let without = without.map_or(&[][..], Vec::as_slice);
        let part = self.part.as_ref().and_then(|part| part.inside(p, without, *limit));
        *limit = part.map_or(f64::INFINITY, |(room, _)| room.abs());
        let all = self.empty.iter().map(|region| region.outside(p));
        let (room, slope) = all.fold(
            part.unwrap_or((f64::INFINITY, [0.0; 3])),
            |a, b| if b.0 < a.0 { b } else { a },
        );
        let less = pad.and(less).unwrap_or(0.0);
        let free = self.free.outside(p, without, room - less);
        let (room, slope) = free.map_or((room, slope), |(room, slope)| (room + less, slope));
        let Some(pad) = pad else {
            return (room, slope);
        };
        // In what stays solid the end of a strut may be cut: all around it there is material. Right beside it a little may be missing.
        let (off, way) = self
            .ends_at(p, pad)
            .fold((self.grace, [0.0; 3]), |a, b| if b.0 < a.0 { b } else { a });
        (room + self.grace - off, sub(slope, way))
    }

    /// The least distance along the middle of a strut of diameter `thick`, and how it changes with both ends.
    pub fn around(&self, from: Vec3, to: Vec3, pads: [Option<usize>; 2], thick: f64) -> (f64, [Vec3; 2]) {
        let mut least = (f64::INFINITY, [0.0; 3], 0.0);
        let long = length(sub(to, from));
        let step = 1.0 / PLACES as f64;
        let at_sides = AT_PAD * thick / long;
        // What counts changes at these places, or after them.
        let turns = [at_sides, 0.5, 0.5 + step, 1.0 - at_sides, 1.0];
        let (mut t, mut limit, mut before) = (0.0, f64::INFINITY, None);
        loop {
            let p = add(scale(from, 1.0 - t), scale(to, t));
            let (own, is_at_sides) = (pads[usize::from(t > 0.5)], t < at_sides || t > 1.0 - at_sides);
            if before.replace((own, is_at_sides)) != Some((own, is_at_sides)) {
                limit = f64::INFINITY;
            }
            let (room, slope) = self.at_within(p, own, is_at_sides.then_some(LESS * thick), &mut limit);
            if room < least.0 {
                least = (room, slope, t);
            }
            if t >= 1.0 {
                break;
            }
            // The distance changes at most as much as the place, twice as much on the way out of a pad.
            let change = if own.is_some() { 2.0 * step } else { step };
            let over = ((room - least.0) / (change * long)).floor().max(1.0); // also where there is nothing around
            let next = turns
                .into_iter()
                .filter(|turn| *turn > t)
                .fold(t + over * step, f64::min);
            // It changes at most as much as the place.
            limit = (limit + (next - t) * long) * (1.0 + 1e-6);
            t = next;
        }
        let (room, slope, t) = least;
        // Far enough away from everything; the number has to stay finite.
        (room.min(1e9), [scale(slope, 1.0 - t), scale(slope, t)])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::place::Body;
    use topo_core::job::{CancelWord, Context};
    use topo_core::pool::NativePool;

    /// A strut that ends on a pad which may touch every side of the part: in its second half nothing is beside it.
    #[test]
    fn a_strut_with_nothing_beside_it_ends_the_search() {
        let (pool, cancel) = (NativePool::new(1).unwrap(), CancelWord::new());
        let cx = Context {
            pool: &pool,
            cancel: &cancel,
            id: 1,
        };
        // A corner cut off a box
        let corners = [[0.0; 3], [9.0, 0.0, 0.0], [0.0, 9.0, 0.0], [0.0, 0.0, 9.0]];
        let sides = [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]].map(|t: [usize; 3]| t.map(|p| corners[p]));
        let space = Space {
            part: Triangles::new(sides.to_vec(), (0..4).collect(), &cx).unwrap(),
            at_pads: vec![(0..4).collect()],
            ends: vec![vec![]],
            empty: vec![],
            touching: 0.0,
            grace: 0.0,
            solid: vec![],
            plates: vec![],
            faces: vec![],
            inner_edges: vec![],
            free: Free::default(),
        };
        let (from, to) = ([1.0, 2.0, 2.0], [3.0, 2.0, 2.0]);
        assert!((space.around(from, to, [None, Some(0)], 1.0).0 - 1.0).abs() < 1e-12);
    }

    /// Between two pads at the same side of the part
    #[test]
    fn a_strut_along_the_side_of_its_pads_is_in_its_way() {
        let (pool, cancel) = (NativePool::new(1).unwrap(), CancelWord::new());
        let cx = Context {
            pool: &pool,
            cancel: &cancel,
            id: 1,
        };
        let corners = [[0.0; 3], [99.0, 0.0, 0.0], [0.0, 99.0, 0.0], [0.0, 0.0, 99.0]];
        let sides = [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]].map(|t: [usize; 3]| t.map(|p| corners[p]));
        let space = Space {
            part: Triangles::new(sides.to_vec(), (0..4).collect(), &cx).unwrap(),
            at_pads: vec![vec![0]],
            ends: vec![vec![]],
            empty: vec![],
            touching: 0.0,
            grace: 0.0,
            solid: vec![],
            plates: vec![],
            faces: vec![],
            inner_edges: vec![],
            free: Free::default(),
        };
        let least = |to: Vec3, pads| space.around([10.0, 10.0, 0.5], to, pads, 2.0);
        let (room, slopes) = least([34.0, 10.0, 0.5], [Some(0), Some(0)]);
        assert!((room - 0.5).abs() < 1e-12, "{room}");
        assert!(slopes.iter().all(|slope| slope[2] > 0.0), "{slopes:?}");
        // At 30 degrees it has left the side before it counts.
        let room = least([30.0, 10.0, 12.0], [Some(0), None]).0;
        assert!(room > 1.0, "{room}");
    }

    /// A strut that leaves a solid zone towards an empty one, which ends where the next place would be if the distance changed slowly
    #[test]
    fn the_narrowest_place_on_the_way_out_of_a_solid_zone_is_found() {
        let body = |min: Vec3, max: Vec3| Arc::new(Region::Body(Body::Box { min, max }));
        let space = Space {
            part: None,
            at_pads: vec![vec![]],
            ends: vec![vec![0]],
            empty: vec![
                body([-5.0, -3.0, -1.0], [0.0, -1.0, 1.0]),
                body([11.8, -3.0, -1.0], [12.1, -0.2, 1.0]),
            ],
            touching: 0.0,
            grace: 0.0,
            solid: vec![body([0.0, -50.0, -50.0], [12.0, 50.0, 50.0])],
            plates: vec![],
            faces: vec![],
            inner_edges: vec![],
            free: Free::default(),
        };
        let least = space.around([0.0; 3], [24.0, 0.0, 0.0], [Some(0), None], 1.0).0;
        assert!((least - 0.2).abs() < 1e-12, "{least}");
    }
}
