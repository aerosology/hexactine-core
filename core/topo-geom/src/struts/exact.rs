//! Zones as bodies that a CAD file can have with exact faces.

use super::region::Region;
use super::shares::{across, unit};
use super::triangles::Triangles;
use crate::angle::{cos, sin};
use crate::place::Body;
use crate::vector::{Vec3, add, bounds, cross, dot, length, scale, sub};
use std::collections::HashMap;

/// How far points may be from a plane or a cylinder, as a share of the size of the face: coordinates of files are in single precision.
const FLAT: f64 = 1e-5;
const ROUND: f64 = 1e-3;
/// A circle has at least this many sides, as in `module/src/round-holes.ts`.
const SIDES: usize = 12;
/// What is left of the part behind the end of a zone is none of it if it is thinner than this share of how far the zone would go on.
const FILM: f64 = 0.02;

/// A closed line in a plane
#[derive(Clone, Debug, PartialEq)]
pub enum Line {
    Circle { center: [f64; 2], radius: f64 },
    Corners(Vec<[f64; 2]>),
}

/// Within lines: what an odd number of them surrounds
#[derive(Clone, Debug, PartialEq)]
pub struct Outline {
    pub origin: Vec3,
    pub axes: [Vec3; 2],
    pub lines: Vec<Line>,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Exact {
    /// `open`: how far it may go on beyond each side, those towards negative coordinates first: 0 unless the part ends there and cuts it. The same
    /// holds for the ends of what follows.
    Box { min: Vec3, max: Vec3, open: [f64; 6] },
    /// A cylinder or a cone, without what is nearer to its axis than `inner`
    Round {
        ends: [Vec3; 2],
        radii: [f64; 2],
        inner: f64,
        open: [f64; 2],
    },
    /// Behind a flat side of the part, as deep as this
    Behind { outline: Outline, depth: f64 },
    /// A round bar bent to a ring. `way`: of its axis, as long as one. `radius`: of the middle of the bar, `round`: of the bar
    Ring {
        center: Vec3,
        way: Vec3,
        radius: f64,
        round: f64,
    },
}

impl Line {
    /// How far a place is from it, and the slope of that; whether the line surrounds the place
    fn from(&self, p: [f64; 2]) -> (f64, [f64; 2], bool) {
        let way = |from: [f64; 2]| {
            let [x, y] = [p[0] - from[0], p[1] - from[1]];
            let far = (x * x + y * y).sqrt();
            (far, [x, y].map(|x| x / far.max(f64::MIN_POSITIVE)))
        };
        match self {
            Self::Circle { center, radius } => {
                let (far, out) = way(*center);
                if far < *radius {
                    (radius - far, out.map(|x| -x), true)
                } else {
                    (far - radius, out, false)
                }
            }
            Self::Corners(corners) => {
                let (mut best, mut inside) = ((f64::INFINITY, [0.0; 2]), false);
                for (k, a) in corners.iter().enumerate() {
                    let b = corners[(k + 1) % corners.len()];
                    let side = [b[0] - a[0], b[1] - a[1]];
                    let along = (p[0] - a[0]) * side[0] + (p[1] - a[1]) * side[1];
                    let t = (along / (side[0] * side[0] + side[1] * side[1]).max(f64::MIN_POSITIVE)).clamp(0.0, 1.0);
                    let here = way([a[0] + t * side[0], a[1] + t * side[1]]);
                    if here.0 < best.0 {
                        best = here;
                    }
                    if (a[1] > p[1]) != (b[1] > p[1]) && p[0] < a[0] + (p[1] - a[1]) / (b[1] - a[1]) * side[0] {
                        inside = !inside;
                    }
                }
                (best.0, best.1, inside)
            }
        }
    }
}

impl Outline {
    pub fn normal(&self) -> Vec3 {
        cross(self.axes[0], self.axes[1])
    }

    /// Positive outside, with its slope
    fn outside(&self, p: Vec3) -> (f64, Vec3) {
        let off = sub(p, self.origin);
        let at = self.axes.map(|axis| dot(off, axis));
        let (mut best, mut inside) = ((f64::INFINITY, [0.0; 2]), false);
        for line in &self.lines {
            let (far, way, surrounds) = line.from(at);
            if far < best.0 {
                best = (far, way);
            }
            inside ^= surrounds;
        }
        let sign = if inside { -1.0 } else { 1.0 };
        let way = add(scale(self.axes[0], best.1[0]), scale(self.axes[1], best.1[1]));
        (sign * best.0, scale(way, sign))
    }
}

/// Within all of several things, which are square to each other, each with its slope. Their edges are rounded with this radius.
fn within<const N: usize>(all: [(f64, Vec3); N], radius: f64) -> (f64, Vec3) {
    let highest = all.iter().fold(all[0], |a, b| if b.0 > a.0 { *b } else { a });
    if highest.0 <= -radius {
        return highest;
    }
    let way = all.iter().fold([0.0; 3], |way, (off, slope)| {
        add(way, scale(*slope, (off + radius).max(0.0)))
    });
    let square = |(off, _): &(f64, Vec3)| (off + radius).max(0.0) * (off + radius).max(0.0);
    let far = all.iter().map(square).sum::<f64>().sqrt();
    (far - radius, scale(way, 1.0 / far.max(f64::MIN_POSITIVE)))
}

impl Exact {
    /// Zones with such a form, in the order in which they count: `None` if one of them has none. `far`: as far as they have to go on beyond the part
    pub fn of(region: &Region, part: Option<&Triangles>, far: f64) -> Option<Vec<Self>> {
        let is_open = |at: &[Vec3], way: Vec3| {
            // As far as nothing behind this end is in the part, except for a film. Behind a gap it may begin again.
            let is_free = |by: f64| part.is_some_and(|part| !at.iter().any(|p| part.contains(add(*p, scale(way, by)))));
            let steps = [FILM * far, 0.1 * far, 0.2 * far, 0.4 * far, 0.7 * far, far];
            steps.into_iter().take_while(|by| is_free(*by)).last().unwrap_or(0.0)
        };
        match region {
            Region::Body(Body::Box { min, max }) => {
                let open = std::array::from_fn(|side| {
                    let (d, is_high) = (side % 3, side >= 3);
                    let places = (0..9).map(|k| {
                        let mut p = [0.0; 3];
                        p[d] = if is_high { max[d] } else { min[d] };
                        for (other, step) in [((d + 1) % 3, k % 3), ((d + 2) % 3, k / 3)] {
                            p[other] = min[other] + (0.1 + 0.4 * f64::from(step)) * (max[other] - min[other]);
                        }
                        p
                    });
                    let mut way = [0.0; 3];
                    way[d] = if is_high { 1.0 } else { -1.0 };
                    is_open(&places.collect::<Vec<Vec3>>(), way)
                });
                Some(vec![Self::Box {
                    min: *min,
                    max: *max,
                    open,
                }])
            }
            Region::Body(Body::Cylinder { from, to, radius }) => {
                Some(vec![Self::round([*from, *to], [*radius; 2], 0.0, &is_open)])
            }
            Region::Body(Body::Cone { from, to, radii }) => {
                Some(vec![Self::round([*from, *to], *radii, 0.0, &is_open)])
            }
            Region::Straight { triangles, depth, .. } => {
                let of = behind_flat(triangles, *depth).or_else(|| around(triangles, *depth, &is_open))?;
                Some(vec![of])
            }
            Region::Several(all) => {
                let all: Option<Vec<Vec<Self>>> = all.iter().map(|(_, region)| Self::of(region, part, far)).collect();
                Some(all?.concat())
            }
            Region::Behind(..) | Region::Inside(_) | Region::Less(..) => None,
        }
    }

    fn round(ends: [Vec3; 2], radii: [f64; 2], inner: f64, is_open: &dyn Fn(&[Vec3], Vec3) -> f64) -> Self {
        Self::Round {
            open: ends_open(ends, radii, is_open),
            ends,
            radii,
            inner,
        }
    }

    /// The same, going on beyond its open ends and sides
    pub fn beyond(&self) -> Self {
        let mut of = self.clone();
        match &mut of {
            Self::Box { min, max, open } => {
                for d in 0..3 {
                    min[d] -= open[d];
                    max[d] += open[d + 3];
                }
            }
            Self::Round { ends, radii, open, .. } => {
                let way = sub(ends[1], ends[0]);
                let steps = [-open[0], open[1]].map(|by| by / length(way));
                let wider = radii[1] - radii[0];
                for (n, step) in steps.into_iter().enumerate() {
                    ends[n] = add(ends[n], scale(way, step));
                    radii[n] = (radii[n] + wider * step).max(0.0);
                }
            }
            // Its flat side has to stay where it is: what is in front of it is for the one who draws it.
            Self::Behind { .. } | Self::Ring { .. } => {}
        }
        of
    }

    /// Of a body that surrounds it, if the circles are divided finely
    fn corners(&self) -> Vec<Vec3> {
        const AROUND: usize = 256;
        let round = |center: Vec3, [x, y]: [Vec3; 2], radius: f64| -> Vec<Vec3> {
            let turn = |k| std::f64::consts::TAU * k as f64 / AROUND as f64;
            let out = |angle| add(scale(x, cos(angle)), scale(y, sin(angle)));
            (0..AROUND).map(|k| add(center, scale(out(turn(k)), radius))).collect()
        };
        match self {
            Self::Box { min, max, .. } => (0..8)
                .map(|k| [0, 1, 2].map(|d| if k >> d & 1 == 0 { min[d] } else { max[d] }))
                .collect(),
            Self::Round { ends, radii, .. } => {
                let axes = across(unit(sub(ends[1], ends[0])));
                [round(ends[0], axes, radii[0]), round(ends[1], axes, radii[1])].concat()
            }
            Self::Ring {
                center,
                way,
                radius,
                round: thick,
            } => {
                let end = |by: f64| round(add(*center, scale(*way, by)), across(*way), radius + thick);
                [end(-thick), end(*thick)].concat()
            }
            Self::Behind { outline, depth } => {
                let Outline { origin, axes, lines } = outline;
                let place = |[x, y]: [f64; 2]| add(*origin, add(scale(axes[0], x), scale(axes[1], y)));
                let on_line = |line: &Line| match line {
                    Line::Circle { center, radius } => round(place(*center), *axes, *radius),
                    Line::Corners(corners) => corners.iter().map(|p| place(*p)).collect(),
                };
                let inwards = scale(outline.normal(), -depth);
                let top: Vec<Vec3> = lines.iter().flat_map(on_line).collect();
                top.iter().flat_map(|p| [*p, add(*p, inwards)]).collect()
            }
        }
    }

    pub fn bounds(&self) -> (Vec3, Vec3) {
        bounds(&self.corners())
    }

    /// Whether another one surrounds it, or all but this much of it, by its corners. Not found out if that one has a hole or a dent
    fn surrounds(&self, corners: &[Vec3], off: f64) -> bool {
        let is_bulging = match self {
            Self::Box { .. } => true,
            Self::Round { inner, .. } => *inner == 0.0,
            Self::Behind { .. } | Self::Ring { .. } => false,
        };
        is_bulging && corners.iter().all(|p| self.outside(*p, 0.0).0 <= off)
    }

    /// Without those that others surround, all but this much of them: faces that almost lie in each other are what cuts fail at.
    pub fn without_hidden(zones: Vec<Self>, off: f64) -> Vec<Self> {
        let long: Vec<Self> = zones.iter().map(Self::beyond).collect();
        let corners: Vec<Vec<Vec3>> = long.iter().map(Self::corners).collect();
        let is_in = |n: usize, m: usize| long[m].surrounds(&corners[n], off);
        // Of two that are the same the first one stays.
        let is_hidden = |n: usize| (0..long.len()).any(|m| m != n && is_in(n, m) && (m < n || !is_in(m, n)));
        let hidden: Vec<bool> = (0..long.len()).map(is_hidden).collect();
        zones
            .into_iter()
            .zip(hidden)
            .filter(|(_, is)| !is)
            .map(|(zone, _)| zone)
            .collect()
    }

    /// Positive outside, with its slope. `rounded`: with edges of this radius, or less where it is thin
    pub fn outside(&self, p: Vec3, rounded: f64) -> (f64, Vec3) {
        // Of a quarter of each thickness
        let radius = |least: f64| rounded.min(0.25 * least);
        match self {
            Self::Box { min, max, .. } => {
                let sides = [0, 1, 2].map(|d| {
                    let is_low = min[d] - p[d] > p[d] - max[d];
                    let mut way = [0.0; 3];
                    way[d] = if is_low { -1.0 } else { 1.0 };
                    (if is_low { min[d] - p[d] } else { p[d] - max[d] }, way)
                });
                let least = (0..3).map(|d| max[d] - min[d]).fold(f64::INFINITY, f64::min);
                within(sides, radius(least))
            }
            Self::Round {
                ends: [from, to],
                radii,
                inner,
                ..
            } => {
                let (way, long) = (unit(sub(*to, *from)), length(sub(*to, *from)));
                let off = sub(p, *from);
                let along = dot(off, way);
                let beside = sub(off, scale(way, along));
                let far = length(beside);
                let out = scale(beside, 1.0 / far.max(f64::MIN_POSITIVE));
                let narrower = radii[0] - radii[1];
                let slant = (long * long + narrower * narrower).sqrt();
                let side = (
                    ((far - radii[0]) * long + along * narrower) / slant,
                    scale(add(scale(out, long), scale(way, narrower)), 1.0 / slant),
                );
                let end = if 2.0 * along < long {
                    (-along, scale(way, -1.0))
                } else {
                    (along - long, way)
                };
                let thick = 2.0 * (radii[0].max(radii[1]) - inner);
                if *inner > 0.0 {
                    within([side, end, (inner - far, scale(out, -1.0))], radius(long.min(thick)))
                } else {
                    within([side, end], radius(long.min(thick)))
                }
            }
            Self::Ring {
                center,
                way,
                radius,
                round,
            } => {
                let off = sub(p, *center);
                let above = dot(off, *way);
                let beside = sub(off, scale(*way, above));
                let far = length(beside);
                // On the axis all places of its middle are as near.
                let out = if far > 1e-9 * radius {
                    scale(beside, 1.0 / far)
                } else {
                    across(*way)[0]
                };
                // From the nearest place of its middle
                let from = add(scale(out, far - radius), scale(*way, above));
                let off = length(from);
                (off - round, scale(from, 1.0 / off.max(f64::MIN_POSITIVE)))
            }
            Self::Behind { outline, depth } => {
                let normal = outline.normal();
                let below = (-dot(sub(p, outline.origin), normal) - depth, scale(normal, -1.0));
                within([below, outline.outside(p)], radius(*depth))
            }
        }
    }
}

/// As numbers. `with_open`: with how far it may go on
pub fn write_zone(zone: &Exact, with_open: bool, to: &mut Vec<f64>) {
    match zone {
        Exact::Box { min, max, open } => {
            to.push(0.0);
            to.extend(min.iter().chain(max));
            to.extend(open.iter().filter(|_| with_open));
        }
        Exact::Round {
            ends,
            radii,
            inner,
            open,
        } => {
            to.push(1.0);
            to.extend(ends.as_flattened().iter().chain(radii));
            to.push(*inner);
            to.extend(open.iter().filter(|_| with_open));
        }
        Exact::Ring {
            center,
            way,
            radius,
            round,
        } => {
            to.push(3.0);
            to.extend(center.iter().chain(way));
            to.extend([*radius, *round]);
        }
        Exact::Behind { outline, depth } => {
            to.push(2.0);
            to.extend(outline.origin.iter().chain(outline.axes.as_flattened()));
            to.extend([*depth, outline.lines.len() as f64]);
            for line in &outline.lines {
                match line {
                    Line::Circle { center, radius } => to.extend([0.0, center[0], center[1], *radius]),
                    Line::Corners(corners) => {
                        to.push(corners.len() as f64);
                        to.extend(corners.as_flattened());
                    }
                }
            }
        }
    }
}

fn ends_open([from, to]: [Vec3; 2], radii: [f64; 2], is_open: &dyn Fn(&[Vec3], Vec3) -> f64) -> [f64; 2] {
    let way = unit(sub(to, from));
    let [x, y] = across(way);
    [(from, radii[0], scale(way, -1.0)), (to, radii[1], way)].map(|(center, radius, way)| {
        let mut places = vec![center];
        for [a, b] in [
            [1.0, 0.0],
            [0.0, 1.0],
            [-1.0, 0.0],
            [0.0, -1.0],
            [0.7, 0.7],
            [-0.7, 0.7],
            [-0.7, -0.7],
            [0.7, -0.7],
        ] {
            places.push(add(center, scale(add(scale(x, a), scale(y, b)), 0.9 * radius)));
        }
        is_open(&places, way)
    })
}

/// The closed lines around triangles, by points that are the same up to rounding
fn lines_around(triangles: &Triangles, size: f64) -> Option<Vec<Vec<Vec3>>> {
    let mut number: HashMap<[i64; 3], usize> = HashMap::new();
    let mut points: Vec<Vec3> = vec![];
    let mut name = |p: Vec3| {
        // Two cells apart at most, if they are the same
        let key = p.map(|x| (x / (FLAT * size)).round() as i64);
        for n in 0..27 {
            let beside = [key[0] + n % 3 - 1, key[1] + n / 3 % 3 - 1, key[2] + n / 9 - 1];
            if let Some(known) = number.get(&beside) {
                return *known;
            }
        }
        number.insert(key, points.len());
        points.push(p);
        points.len() - 1
    };
    let mut next: HashMap<usize, usize> = HashMap::new();
    let mut edges: HashMap<[usize; 2], ()> = HashMap::new();
    for corners in &triangles.corners {
        let [a, b, c] = corners.map(&mut name);
        for edge in [[a, b], [b, c], [c, a]].into_iter().filter(|[p, q]| p != q) {
            if edges.remove(&[edge[1], edge[0]]).is_none() && edges.insert(edge, ()).is_some() {
                return None;
            }
        }
    }
    for [p, q] in edges.into_keys() {
        // Where two lines touch nobody knows which goes on.
        if next.insert(p, q).is_some() {
            return None;
        }
    }
    let mut lines = vec![];
    while let Some(first) = next.keys().min().copied() {
        let (mut line, mut at) = (vec![], first);
        while let Some(to) = next.remove(&at) {
            line.push(points[at]);
            at = to;
        }
        if at != first {
            return None;
        }
        lines.push(line);
    }
    Some(lines)
}

/// The circle through points in a plane, if there is one
pub fn circle(points: &[[f64; 2]]) -> Option<([f64; 2], f64)> {
    if points.len() < SIDES {
        return None;
    }
    let count = points.len() as f64;
    let mean = points
        .iter()
        .fold([0.0; 2], |s, p| [s[0] + p[0] / count, s[1] + p[1] / count]);
    // Least squares for x² + y² = 2ax + 2by + c around the mean
    let (mut xx, mut xy, mut yy, mut xs, mut ys) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for p in points {
        let [x, y] = [p[0] - mean[0], p[1] - mean[1]];
        let square = x * x + y * y;
        xx += x * x;
        xy += x * y;
        yy += y * y;
        xs += x * square;
        ys += y * square;
    }
    let all = 2.0 * (xx * yy - xy * xy);
    if all <= 1e-9 * (xx + yy) * (xx + yy) {
        return None;
    }
    let center = [mean[0] + (xs * yy - ys * xy) / all, mean[1] + (ys * xx - xs * xy) / all];
    let far = |p: &[f64; 2]| ((p[0] - center[0]) * (p[0] - center[0]) + (p[1] - center[1]) * (p[1] - center[1])).sqrt();
    let radius = points.iter().map(far).sum::<f64>() / count;
    points
        .iter()
        .all(|p| (far(p) - radius).abs() < ROUND * radius)
        .then_some((center, radius))
}

fn size_of(triangles: &Triangles) -> f64 {
    let (min, max) = triangles.bounds();
    length(sub(max, min))
}

fn behind_flat(triangles: &Triangles, depth: f64) -> Option<Exact> {
    let size = size_of(triangles);
    let normals = triangles
        .corners
        .iter()
        .map(|[a, b, c]| cross(sub(*b, *a), sub(*c, *a)));
    let (all, area) = normals.fold(([0.0; 3], 0.0), |(all, area), n| (add(all, n), area + length(n)));
    // Around a hole they cancel each other out.
    if length(all) < 0.9 * area {
        return None;
    }
    let normal = unit(all);
    let origin = triangles.corners[0][0];
    let is_flat = |p: &Vec3| dot(sub(*p, origin), normal).abs() < 10.0 * FLAT * size;
    if !triangles.corners.iter().flatten().all(is_flat) {
        return None;
    }
    let axes = across(normal);
    let lines = lines_around(triangles, size)?.into_iter().map(|line| {
        let flat: Vec<[f64; 2]> = line
            .iter()
            .map(|p| axes.map(|axis| dot(sub(*p, origin), axis)))
            .collect();
        match circle(&flat) {
            // All the way around: no side is much longer than it has to be.
            Some((center, radius)) if is_around(&flat, center) => Line::Circle { center, radius },
            _ => Line::Corners(flat),
        }
    });
    Some(Exact::Behind {
        outline: Outline {
            origin,
            axes,
            lines: lines.collect(),
        },
        depth,
    })
}

/// Whether a closed line on a circle goes around it in short steps
pub fn is_around(line: &[[f64; 2]], center: [f64; 2]) -> bool {
    (0..line.len()).all(|k| {
        let [a, b] = [line[k], line[(k + 1) % line.len()]].map(|p| [p[0] - center[0], p[1] - center[1]]);
        let size = ((a[0] * a[0] + a[1] * a[1]) * (b[0] * b[0] + b[1] * b[1])).sqrt();
        // Up to 31 degrees
        (a[0] * b[0] + a[1] * b[1]) > 0.857 * size
    })
}

fn around(triangles: &Triangles, depth: f64, is_open: &dyn Fn(&[Vec3], Vec3) -> f64) -> Option<Exact> {
    let size = size_of(triangles);
    let normal_of = |[a, b, c]: &[Vec3; 3]| cross(sub(*b, *a), sub(*c, *a));
    let normals: Vec<Vec3> = triangles
        .corners
        .iter()
        .map(normal_of)
        .filter(|n| length(*n) > 1e-9 * size * size)
        .map(unit)
        .collect();
    // The axis is square to all normals.
    let first = *normals.first()?;
    let crossed = normals
        .iter()
        .map(|n| cross(first, *n))
        .max_by(|a, b| length(*a).total_cmp(&length(*b)))?;
    if length(crossed) < 0.5 {
        return None;
    }
    let way = unit(crossed);
    if normals.iter().any(|n| dot(*n, way).abs() > ROUND) {
        return None;
    }
    let axes = across(way);
    let origin = triangles.corners[0][0];
    let flat = |p: &Vec3| axes.map(|axis| dot(sub(*p, origin), axis));
    let points: Vec<[f64; 2]> = triangles.corners.iter().flatten().map(flat).collect();
    let (center, radius) = circle(&points)?;
    let lines = lines_around(triangles, size)?;
    if lines.len() != 2
        || !lines
            .iter()
            .all(|line| is_around(&line.iter().map(flat).collect::<Vec<_>>(), center))
    {
        return None;
    }
    let middle = add(origin, add(scale(axes[0], center[0]), scale(axes[1], center[1])));
    let [a, b, c] = triangles.corners[0];
    let out = sub(scale(add(add(a, b), c), 1.0 / 3.0), middle);
    let is_hole = dot(sub(out, scale(way, dot(out, way))), first) < 0.0;
    let mut ends: Vec<(f64, f64)> = lines
        .iter()
        .map(|line| {
            let along = line.iter().map(|p| dot(sub(*p, middle), way));
            along.fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), x| {
                (low.min(x), high.max(x))
            })
        })
        .collect();
    ends.sort_by(|a, b| a.0.total_cmp(&b.0));
    let [low, high] = ends[..] else { return None };
    let [from, to] = [low.0, high.1].map(|x| add(middle, scale(way, x)));
    let (radius, inner) = if is_hole {
        (radius + depth, 0.0)
    } else {
        (radius, (radius - depth).max(0.0))
    };
    let of = Exact::round([from, to], [radius; 2], inner, is_open);
    // A slanted rim is no end of a round body, unless the part ends there.
    let is_even = |(low, high): (f64, f64)| high - low < 10.0 * ROUND * radius;
    let Exact::Round { open, .. } = &of else { return None };
    ((open[0] > 0.0 || is_even(low)) && (open[1] > 0.0 || is_even(high))).then_some(of)
}

#[cfg(test)]
mod tests {
    use super::*;
    use topo_core::job::{CancelWord, Context};
    use topo_core::pool::NativePool;

    fn triangles(corners: Vec<[Vec3; 3]>) -> Triangles {
        let (pool, cancel) = (NativePool::new(1).unwrap(), CancelWord::new());
        let cx = Context {
            pool: &pool,
            cancel: &cancel,
            id: 1,
        };
        let ids = (0..corners.len() as u32).collect();
        Triangles::new(corners, ids, &cx).unwrap().unwrap()
    }

    /// The sides of boxes
    fn blocks(all: &[(Vec3, Vec3)]) -> Triangles {
        let sides = [
            [0, 2, 3, 1],
            [4, 5, 7, 6],
            [0, 1, 5, 4],
            [2, 6, 7, 3],
            [0, 4, 6, 2],
            [1, 3, 7, 5],
        ];
        let of = |(min, max): &(Vec3, Vec3)| {
            let corner = |n: usize| [0, 1, 2].map(|d| if n >> d & 1 == 1 { max[d] } else { min[d] });
            sides
                .map(|[a, b, c, d]| [[a, b, c], [a, c, d]].map(|t| t.map(corner)))
                .concat()
        };
        triangles(all.iter().flat_map(of).collect())
    }

    fn round(ends: [Vec3; 2], radii: [f64; 2], inner: f64) -> Exact {
        Exact::Round {
            ends,
            radii,
            inner,
            open: [0.0; 2],
        }
    }

    fn block(min: Vec3, max: Vec3) -> Exact {
        Exact::Box {
            min,
            max,
            open: [0.0; 6],
        }
    }

    #[test]
    fn slopes_are_those_of_the_distances_and_rounding_keeps_the_sides() {
        let square = vec![[-2.0, -2.0], [2.0, -2.0], [2.0, 2.0], [-2.0, 2.0]];
        let outline = Outline {
            origin: [0.0, 0.0, 2.0],
            axes: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            lines: vec![
                Line::Corners(square),
                Line::Circle {
                    center: [0.0; 2],
                    radius: 1.0,
                },
            ],
        };
        let all = [
            block([-2.0, -1.5, -2.0], [2.0, 1.0, 2.0]),
            round([[0.0, -0.5, -2.0], [0.0, 0.5, 2.0]], [2.0, 1.0], 0.0),
            round([[0.0, 0.0, -2.0], [0.0, 0.0, 2.0]], [2.0, 2.0], 0.8),
            Exact::Behind { outline, depth: 3.0 },
        ];
        for (k, zone) in all.iter().enumerate() {
            for n in 0..500 {
                let p = [5, 7, 11].map(|m| f64::from(n * m % 43) / 43.0 * 6.0 - 3.0);
                let (sharp, _) = zone.outside(p, 0.0);
                for radius in [0.0, 0.2] {
                    let (off, slope) = zone.outside(p, radius);
                    // A rounded edge lies less deep inside than a sharp one, by the corner of a cube at most.
                    assert!(
                        off >= sharp - 1e-12 && off < sharp.max(-radius) + 0.74 * radius + 1e-9,
                        "{k} {p:?}"
                    );
                    for d in 0..3 {
                        let [before, after] = [-1e-6, 1e-6].map(|by| {
                            let mut at = p;
                            at[d] += by;
                            zone.outside(at, radius).0
                        });
                        assert!((slope[d] - (after - before) / 2e-6).abs() < 1e-5, "{k} {p:?} {radius}");
                    }
                }
            }
        }
    }

    #[test]
    fn a_zone_goes_on_where_the_part_ends_until_it_begins_again() {
        let part = blocks(&[([0.0; 3], [10.0, 10.0, 2.0]), ([0.0, 0.0, 3.0], [10.0, 10.0, 5.0])]);
        let pin = |from: f64, to: f64| {
            let body = Body::Cylinder {
                from: [5.0, 5.0, from],
                to: [5.0, 5.0, to],
                radius: 1.0,
            };
            let all = Exact::of(&Region::Body(body), Some(&part), 2.0).unwrap();
            let Exact::Round { ends, .. } = all[0].beyond() else {
                panic!()
            };
            ends.map(|p| p[2])
        };
        // Through the lower plate, the other one 1 above it; into it from below; and through both
        let [low, high] = pin(0.0, 2.0);
        assert!(low == -2.0 && high > 2.5 && high < 3.0, "{low} {high}");
        assert_eq!(pin(0.0, 1.0), [-2.0, 1.0]);
        assert_eq!(pin(0.03, 1.0), [-1.97, 1.0], "a film below it");
        assert_eq!(pin(0.0, 5.0), [-2.0, 7.0]);

        let slab = Body::Box {
            min: [0.0; 3],
            max: [4.0, 10.0, 2.0],
        };
        let all = Exact::of(&Region::Body(slab), Some(&part), 0.5).unwrap();
        assert_eq!(
            all[0].beyond(),
            match &all[0] {
                Exact::Box { open, .. } => Exact::Box {
                    min: [-0.5; 3],
                    max: [4.0, 10.5, 2.5],
                    open: *open,
                },
                _ => panic!(),
            }
        );
    }

    #[test]
    fn what_other_zones_surround_is_left_out_once() {
        let (wide, thin) = (
            round([[0.0; 3], [0.0, 0.0, 4.0]], [2.0; 2], 0.0),
            round([[0.0; 3], [0.0, 0.0, 3.0]], [2.004; 2], 0.0),
        );
        let (ring, far) = (
            round([[0.0; 3], [0.0, 0.0, 9.0]], [3.0; 2], 2.5),
            block([5.0; 3], [6.0; 3]),
        );
        let all = vec![thin, wide.clone(), ring.clone(), far.clone(), wide.clone()];
        assert_eq!(Exact::without_hidden(all.clone(), 0.005), [wide, ring, far]);
        assert_eq!(Exact::without_hidden(all, 0.003).len(), 4);
    }

    #[test]
    fn flat_and_round_faces_become_planes_and_cylinders() {
        let (pool, cancel) = (NativePool::new(1).unwrap(), CancelWord::new());
        let cx = Context {
            pool: &pool,
            cancel: &cancel,
            id: 1,
        };
        let turn = |n: u32| std::f64::consts::TAU * f64::from(n) / 48.0;
        for size in [1.0, 1e-3] {
            let on = |n: u32, z: f64| [2.0 * cos(turn(n)), 2.0 * sin(turn(n)), z].map(|x| x * size);
            let sides = |top: &dyn Fn(u32) -> f64| -> Vec<[Vec3; 3]> {
                let of = |n: u32| {
                    let [a, b, c, d] = [on(n, 0.0), on(n + 1, 0.0), on(n + 1, top(n + 1)), on(n, top(n))];
                    [[a, c, b], [a, d, c]]
                };
                (0..48).flat_map(of).collect()
            };
            let exact = |corners: Vec<[Vec3; 3]>| {
                let region = Region::straight(&triangles(corners), size, 20.0 * size, &cx).unwrap();
                Exact::of(&region, None, size)
            };
            // A hole that looks at its axis, with a straight end and with a slanted one
            let hole = exact(sides(&|_| 3.0)).unwrap();
            let Exact::Round { ends, radii, inner, .. } = &hole[0] else {
                panic!("{hole:?}")
            };
            assert!((length(sub(ends[1], ends[0])) - 3.0 * size).abs() < 1e-9 * size);
            assert!((radii[0] - 3.0 * size).abs() < 1e-9 * size && *inner == 0.0);
            assert_eq!(exact(sides(&|n| 3.0 + cos(turn(n)))), None);
            // A disk that looks up, and half of one
            let disk = |count: u32| {
                exact(
                    (0..count)
                        .map(|n| [[0.0, 0.0, size], on(n, 1.0), on(n + 1, 1.0)])
                        .collect(),
                )
                .unwrap()
            };
            let Exact::Behind { outline, depth } = &disk(48)[0] else {
                panic!()
            };
            assert!(
                matches!(outline.lines[..], [Line::Circle { radius, .. }] if (radius - 2.0 * size).abs() < 1e-9 * size)
            );
            assert!((dot(outline.normal(), [0.0, 0.0, 1.0]) - 1.0).abs() < 1e-12 && *depth == size);
            let Exact::Behind { outline, .. } = &disk(24)[0] else {
                panic!()
            };
            assert!(matches!(&outline.lines[..], [Line::Corners(corners)] if corners.len() == 26));
        }
    }
}
