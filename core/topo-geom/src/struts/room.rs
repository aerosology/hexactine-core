//! Whether the part has room for a hollow that is cut out of it along an inner edge. Looks at every triangle of the part that comes near, not at places.

use super::exact::Exact;
use super::inner_edges::{AWAY, DEEP, InnerEdge, ROOF};
use super::shares::{across, unit};
use super::triangles::Triangles;
use crate::angle::{cos, sin};
use crate::place::zone::closest;
use crate::vector::{Vec3, add, cross, dot, length, scale, sub};
use std::f64::consts::{FRAC_1_SQRT_2, TAU};

/// All lengths here are in radii of the hollow. What is closer than this to a side of the edge lies on that side.
const ON: f64 = 0.03;
/// How thick what is behind a side stays, from that side on
const THICK: f64 = 2.0 - ON;
/// How far anything else of the part, a support or a load is from the middle of the hollow
const CLEAR: f64 = 1.05;
/// So far beyond an open end it looks: a channel goes on by one, and no hole may begin right behind it.
const PAST: f64 = 1.5;
/// The sine of an angle below which a point lies on a line
const STRAIGHT: f64 = 1e-9;
/// Pieces of a round edge for each radius of the hollow along it
const PIECES: f64 = 8.0;
/// Of corners from a cylinder, in its radii: coordinates of files are in single precision.
const ROUND: f64 = 1e-3;
/// How far the flat sides of a round hole of triangles may lie inside of it: the ring would otherwise miss the edge at the middle of a side.
const COARSE: f64 = 0.1;
/// A channel that goes on by a radius still ends outside of an end that is as oblique as this: the cosine of 32 degrees.
const OBLIQUE: f64 = 0.85;

/// A straight piece of an edge. Places are seen from there as how far they are along it, before its one side and before its other one.
struct Piece {
    from: Vec3,
    axes: [Vec3; 3],
    /// Along it
    long: [f64; 2],
}

/// A corner in a piece
type Seen = [f64; 3];

/// What is left of a flat polygon where `sign` times this coordinate is at most `most`
fn clipped(polygon: &[Seen], axis: usize, sign: f64, most: f64) -> Vec<Seen> {
    let off = |p: &Seen| sign * p[axis] - most;
    let mut left = Vec::with_capacity(polygon.len() + 1);
    for (n, p) in polygon.iter().enumerate() {
        let next = &polygon[(n + 1) % polygon.len()];
        let (a, b) = (off(p), off(next));
        if a <= 0.0 {
            left.push(*p);
        }
        if (a < 0.0 && b > 0.0) || (a > 0.0 && b < 0.0) {
            left.push(add(*p, scale(sub(*next, *p), a / (a - b))));
        }
    }
    left
}

/// How far a polygon is from a line along the piece
fn off(polygon: &[Seen], middle: [f64; 2]) -> f64 {
    let flat = polygon.iter().map(|[_, a, b]| [a - middle[0], b - middle[1]]);
    let flat: Vec<[f64; 2]> = flat.collect();
    let (mut least, mut left, mut right) = (f64::INFINITY, false, false);
    for (n, p) in flat.iter().enumerate() {
        let q = flat[(n + 1) % flat.len()];
        let way = [q[0] - p[0], q[1] - p[1]];
        let long = way[0] * way[0] + way[1] * way[1];
        let t = if long > 0.0 {
            (-(p[0] * way[0] + p[1] * way[1]) / long).clamp(0.0, 1.0)
        } else {
            0.0
        };
        least = least.min(length([p[0] + t * way[0], p[1] + t * way[1], 0.0]));
        let side = p[0] * way[1] - p[1] * way[0];
        let slight = STRAIGHT * length([p[0], p[1], 0.0]) * long.sqrt();
        (left, right) = (left || side > slight, right || side < -slight);
    }
    // All around it, unless it is seen from its edge
    if left != right { 0.0 } else { least }
}

impl Piece {
    fn see(&self, corners: &[Vec3; 3], round: f64) -> [Seen; 3] {
        corners.map(|p| self.axes.map(|axis| dot(sub(p, self.from), axis) / round))
    }

    /// Whether a triangle of the part leaves the hollow around `middle` its place, and enough behind both sides
    fn is_clear(&self, t: &[Vec3; 3], round: f64, middle: [f64; 2]) -> bool {
        let seen = self.see(t, round);
        let along = clipped(&clipped(&seen, 0, 1.0, self.long[1] - ON), 0, -1.0, -self.long[0] - ON);
        // The back of a wall so thin that it seems to lie on the side
        let is_back =
            |side: usize| dot(normal(t), self.axes[side]) < -FRAC_1_SQRT_2 && along.iter().all(|p| p[side].abs() < ON);
        if !along.is_empty() && (is_back(1) || is_back(2)) {
            return false;
        }
        let before = clipped(&clipped(&along, 1, -1.0, -ON), 2, -1.0, -ON);
        off(&before, middle) >= CLEAR
            && [1, 2]
                .into_iter()
                .all(|side| off(&clipped(&along, side, 1.0, -ON), middle) >= middle[side - 1] + THICK)
    }

    /// Whether a triangle is clear of a channel that goes on beyond the end of the edge towards `sign`, where the sides may go on as well.
    fn is_clear_beyond(&self, seen: &[Seen; 3], middle: [f64; 2]) -> bool {
        let is_side = |side: usize| seen.iter().all(|p| p[side].abs() < ON);
        if is_side(1) || is_side(2) {
            return true;
        }
        let along = clipped(&clipped(seen, 0, 1.0, self.long[1]), 0, -1.0, -self.long[0]);
        off(&along, middle) >= CLEAR
            && [1, 2]
                .into_iter()
                .all(|side| off(&clipped(&along, side, 1.0, -ON), middle) >= middle[side - 1] + THICK)
    }

    /// Whether a support or a load is clear of it, which may also lie on the sides
    fn is_free(&self, seen: &[Seen; 3], middle: [f64; 2]) -> bool {
        let along = clipped(&clipped(seen, 0, 1.0, self.long[1]), 0, -1.0, -self.long[0]);
        off(&along, middle) >= CLEAR
    }
}

fn normal([a, b, c]: &[Vec3; 3]) -> Vec3 {
    unit(cross(sub(*b, *a), sub(*c, *a)))
}

impl InnerEdge {
    /// Whether a straight edge ends where no wall begins, at each end
    pub(super) fn open(&self, part: &Triangles, round: f64) -> [bool; 2] {
        let Self::Along { ends, sides } = self else {
            return [false; 2];
        };
        let way = unit(sub(ends[1], ends[0]));
        // A wall that the edge ends at stands right behind the whole end of the channel.
        let inside = scale(unit(add(sides[0], sides[1])), AWAY * round);
        [(ends[0], -2.0), (ends[1], 2.0)]
            .map(|(end, along)| !part.contains(add(add(end, inside), scale(way, along * ON * round))))
    }

    /// What is cut out of the part so that this edge gets the radius, `None` where there is no room. `taken`: supports and loads, which keep their place.
    /// Only the floor of a pocket may be one, since the hollow leaves it as it is, and a side that a channel runs out of.
    pub(super) fn hollow(&self, part: &Triangles, taken: Option<&Triangles>, round: f64) -> Option<Vec<Exact>> {
        match self {
            Self::Around { center, way, radius } => {
                if *radius < CLEAR * round {
                    return None;
                }
                let count = (TAU * radius * PIECES / round).ceil().clamp(64.0, 4096.0);
                let axes = across(*way);
                let reach = radius + 4.0 * round;
                let half = {
                    let angle = TAU / 2.0 / count;
                    reach * sin(angle) / cos(angle) / round
                };
                let pieces = (0..count as usize).map(|k| {
                    let angle = TAU * k as f64 / count;
                    let out = add(scale(axes[0], cos(angle)), scale(axes[1], sin(angle)));
                    Piece {
                        from: add(*center, scale(out, *radius)),
                        axes: [cross(*way, out), scale(out, -1.0), *way],
                        long: [-half, half],
                    }
                });
                let pieces: Vec<Piece> = pieces.collect();
                let is_near = |t: &[Vec3; 3]| {
                    let high = t.map(|p| dot(sub(p, *center), *way) / round);
                    let is_high = high.iter().all(|h| *h > 5.0) || high.iter().all(|h| *h < -3.0);
                    !is_high && closest(*center, *t).0 < reach + 5.0 * round
                };
                let is_wall = |t: &[Vec3; 3]| {
                    let normal = normal(t);
                    let inner = radius - COARSE * round;
                    dot(normal, *way).abs() < ROUND
                        && dot(normal, sub(t[0], *center)).abs() > inner
                        && t.iter().all(|p| {
                            let from = sub(*p, *center);
                            let out = length(sub(from, scale(*way, dot(from, *way))));
                            (inner..(1.0 + ROUND) * radius).contains(&out)
                        })
                };
                let is_floor = |t: &[Vec3; 3]| t.iter().all(|p| dot(sub(*p, *center), *way).abs() < ON * round);
                let is_back = |t: &[Vec3; 3]| dot(normal(t), *way) < 0.0;
                let sides: Vec<_> = part
                    .corners
                    .iter()
                    .filter(|t| is_near(t) && !is_wall(t) && (!is_floor(t) || is_back(t)))
                    .collect();
                let taken: Vec<_> = taken
                    .iter()
                    .flat_map(|t| &t.corners)
                    .filter(|t| is_near(t) && !is_floor(t))
                    .collect();
                let has_room = |middle: [f64; 2]| {
                    pieces.iter().all(|piece| {
                        sides.iter().all(|t| piece.is_clear(t, round, middle))
                            && taken.iter().all(|t| piece.is_free(&piece.see(t, round), middle))
                    })
                };
                let middle = 1.0 - DEEP;
                // The roof goes from the ring to the wall, and the ring itself up to where the roof begins to matter.
                has_room([0.0, middle]).then(|| self.ring(round, has_room([0.0, middle + ROOF[1][1] / 2.0])))
            }
            Self::Along { ends, sides } => {
                let long = sub(ends[1], ends[0]);
                let way = unit(long);
                let to = length(long) / round;
                let middle = [AWAY * FRAC_1_SQRT_2; 2];
                let open = self.open(part, round);
                let piece = |long: [f64; 2]| Piece {
                    from: ends[0],
                    axes: [way, sides[1], sides[0]],
                    long,
                };
                let own = piece([0.0, to]);
                let beyond = [piece([-PAST, -ON]), piece([to + ON, to + PAST])];
                // The side of the part that an open end lies in, which the channel runs out of
                let is_end = |t: &[Vec3; 3]| {
                    let along = dot(normal(t), way);
                    [-1.0, 1.0].into_iter().enumerate().any(|(n, sign)| {
                        open[n] && sign * along > OBLIQUE && dot(normal(t), sub(t[0], ends[n])).abs() < ON * round
                    })
                };
                let has_room = |t: &[Vec3; 3]| {
                    let seen = own.see(t, round);
                    let is_out = |axis: usize, least: f64, most: f64| {
                        seen.iter().all(|p| p[axis] < least) || seen.iter().all(|p| p[axis] > most)
                    };
                    if is_out(0, -PAST, to + PAST) || is_out(1, -3.0, 4.0) || is_out(2, -3.0, 4.0) {
                        return true;
                    }
                    (is_end(t) || own.is_clear(t, round, middle))
                        && beyond
                            .iter()
                            .zip(open)
                            .all(|(piece, is_open)| !is_open || is_end(t) || piece.is_clear_beyond(&seen, middle))
                };
                let all = piece([
                    if open[0] { -CLEAR } else { 0.0 },
                    if open[1] { to + CLEAR } else { to },
                ]);
                let is_free = |t: &[Vec3; 3]| is_end(t) || all.is_free(&all.see(t, round), middle);
                if !part.corners.iter().all(has_room) || !taken.iter().flat_map(|t| &t.corners).all(is_free) {
                    return None;
                }
                self.channel(round, open).map(|channel| vec![channel])
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_triangle_on_a_line_through_the_middle_is_as_far_away_as_its_end() {
        let middle = [0.57, 0.57];
        for k in 1..500 {
            let angle = 0.01 * f64::from(k);
            let at = |far: f64| [far, middle[0] + far * cos(angle), middle[1] + far * sin(angle)];
            let far = off(&[at(2.0), at(3.1), at(5.3)], middle);
            assert!((far - 2.0).abs() < 1e-9, "{k}: {far}");
        }
        assert_eq!(off(&[[0.0; 3], [0.0, 3.0, 0.0], [0.0, 0.0, 3.0]], middle), 0.0);
    }
}
