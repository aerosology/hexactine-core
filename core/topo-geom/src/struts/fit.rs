//! The poles of the faces of a joint, as many as they need.

use super::borders::{Even, PARTS, on_surface, steps};
use super::flat::{Flat, angle, turned};
use super::joint::{Face, Faces, Laid, Reach};
use super::near::{Near, SUNK, leaves};
use super::shares::{square_to, unit};
use super::spline::{DEGREE, Spline};
use crate::vector::{Vec3, add, cross, dot, length, scale, sub};
use std::collections::HashMap;

/// Numbers of spans along a border and away from it
const SPANS: [[usize; 2]; 7] = [[3, 4], [4, 6], [6, 8], [8, 12], [12, 18], [18, 27], [26, 38]];
/// How far the faces may be from the formula, in diameters of the thinnest strut, and by which sine their normals may differ: a degree
const OFF: f64 = 0.002;
const TILT: f64 = 0.0175;
/// The same for the finest faces, where only a small place is still off, and for the finest at a zone: where a joint goes around an edge of it, its
/// curvature changes suddenly.
const FINEST: [f64; 2] = [0.01, 0.07];
const AT_EDGE: [f64; 2] = [0.01, 0.17];
/// So near to a corner of a lid within the rim its normal says nothing, as a share of its sides.
const AT_RIM: f64 = 0.2;
/// At so many places in each direction, less one
const CHECKS: usize = 12;

/// Poles by rows along the second parameter
struct Net {
    count: [usize; 2],
    poles: Vec<Vec3>,
}

impl Net {
    fn at(&self, i: usize, j: usize) -> usize {
        i * self.count[1] + j
    }

    /// The numbers of the poles on one side and beside it, in the order of `Face::sides`
    fn side(&self, side: usize, k: usize) -> [usize; 2] {
        let [m, n] = self.count;
        match side {
            0 => [self.at(k, 0), self.at(k, 1)],
            1 => [self.at(m - 1, k), self.at(m - 2, k)],
            2 => [self.at(k, n - 1), self.at(k, n - 2)],
            _ => [self.at(0, k), self.at(1, k)],
        }
    }

    fn along(&self, side: usize) -> usize {
        self.count[side % 2]
    }

    /// A place and the normal there
    fn place(&self, [u, v]: [&Spline; 2], [s, t]: [f64; 2]) -> (Vec3, Vec3) {
        let ((i, a, da), (j, b, db)) = (u.values(s), v.values(t));
        let (mut p, mut ds, mut dt) = ([0.0; 3], [0.0; 3], [0.0; 3]);
        for k in 0..=DEGREE {
            for l in 0..=DEGREE {
                let pole = self.poles[(i + k) * self.count[1] + j + l];
                p = add(p, scale(pole, a[k] * b[l]));
                ds = add(ds, scale(pole, da[k] * b[l]));
                dt = add(dt, scale(pole, a[k] * db[l]));
            }
        }
        (p, unit(cross(ds, dt)))
    }
}

fn curve(spline: &Spline, poles: &[Vec3], t: f64) -> Vec3 {
    let (first, values, _) = spline.values(t);
    let all = values.iter().zip(&poles[first..]);
    all.fold([0.0; 3], |sum, (w, p)| add(sum, scale(*p, *w)))
}

/// A face of a joint by its arm and its number around it, and how fine it is along the border and away from it, as numbers in [`SPANS`]
type Key = [usize; 4];

/// Poles of a face, and whether it follows the formula
struct Made {
    net: Net,
    fits: bool,
}

/// Poles for a joint. What was computed once stays: another level changes only the faces that have it.
struct Fit<'a> {
    of: &'a Laid<'a>,
    near: &'a Near<'a>,
    splines: [[Spline; 2]; SPANS.len()],
    /// Where each border begins and ends: the same point for all that meet there
    ends: Vec<[Vec3; 2]>,
    /// By the border and its level
    borders: HashMap<[usize; 2], Vec<Vec3>>,
    faces: HashMap<Key, Made>,
}

impl<'a> Fit<'a> {
    fn new(of: &'a Laid<'a>, near: &'a Near<'a>) -> Option<Self> {
        let mut known: Vec<Vec3> = vec![];
        let mut end = |border: usize, t: f64| {
            let p = on_border(of, near, border, t)?;
            let same = known
                .iter()
                .find(|other| length(sub(**other, p)) < 1e-6 * of.widest)
                .copied();
            if same.is_none() {
                known.push(p);
            }
            Some(same.unwrap_or(p))
        };
        let ends = (0..of.borders.all.len()).map(|border| Some([end(border, 0.0)?, end(border, 1.0)?]));
        Some(Self {
            ends: ends.collect::<Option<_>>()?,
            of,
            near,
            splines: SPANS.map(|spans| spans.map(Spline::new)),
            borders: HashMap::new(),
            faces: HashMap::new(),
        })
    }

    fn border(&mut self, border: usize, level: usize) -> Option<&Vec<Vec3>> {
        if !self.borders.contains_key(&[border, level]) {
            let along = &self.splines[level][0];
            let points = along.at.iter().map(|t| on_border(self.of, self.near, border, *t));
            let mut poles = along.through(&points.collect::<Option<Vec<Vec3>>>()?);
            let last = poles.len() - 1;
            [poles[0], poles[last]] = self.ends[border];
            lean(&mut poles, |p| self.near.normal(p));
            self.borders.insert([border, level], poles);
        }
        self.borders.get(&[border, level])
    }

    /// From the start of the border on this side of an arm to the circle
    fn line(&self, arm: usize, side: usize, level: usize) -> Option<Vec<Vec3>> {
        let (reach, away) = (&self.of.reaches[arm], &self.splines[level][1]);
        let (border, back) = self.of.borders.loops[arm][side];
        let points: Option<Vec<Vec3>> = self.of.points(self.near, [arm, side], &[0.0], &away.at);
        let mut line = away.through(&points?);
        let last = line.len() - 1;
        line[0] = self.ends[border][usize::from(back)];
        line[last] = reach.on_circle(self.of.rings[arm][side])?;
        lean(&mut line, |p| reach.normal(p));
        Some(line)
    }

    /// The part of the circle across from a border
    fn arc(&self, arm: usize, side: usize, level: usize) -> Option<Vec<Vec3>> {
        let (reach, along) = (&self.of.reaches[arm], &self.splines[level][0]);
        let points: Option<Vec<Vec3>> = along.at.iter().map(|s| self.of.on_circle(arm, side, *s)).collect();
        let mut arc = along.through(&points?);
        let (last, ring) = (arc.len() - 1, &self.of.rings[arm]);
        arc[0] = reach.on_circle(ring[side])?;
        arc[last] = reach.on_circle(ring[(side + 1) % ring.len()])?;
        lean(&mut arc, |p| reach.normal(p));
        Some(arc)
    }

    fn face(&mut self, key: Key) -> Option<&Made> {
        if !self.faces.contains_key(&key) {
            let made = self.make(key)?;
            self.faces.insert(key, made);
        }
        self.faces.get(&key)
    }

    fn make(&mut self, [arm, side, u, v]: Key) -> Option<Made> {
        let (border, back) = self.of.borders.loops[arm][side];
        let mut low = self.border(border, u)?.clone();
        if back {
            low.reverse();
        }
        let next = (side + 1) % self.of.rings[arm].len();
        // What two faces share is the same to the last digit.
        let sides = [
            low,
            self.line(arm, next, v)?,
            self.arc(arm, side, u)?,
            self.line(arm, side, v)?,
        ];
        let (along, away) = (&self.splines[u][0], &self.splines[v][1]);
        let (m, n) = (along.count(), away.count());
        let points = self.of.points(self.near, [arm, side], &along.at, &away.at)?;
        let rows: Vec<Vec3> = points.chunks(n).flat_map(|row| away.through(row)).collect();
        let mut net = Net {
            count: [m, n],
            poles: vec![[0.0; 3]; m * n],
        };
        for j in 0..n {
            let column: Vec<Vec3> = (0..m).map(|i| rows[i * n + j]).collect();
            for (i, pole) in along.through(&column).into_iter().enumerate() {
                net.poles[i * n + j] = pole;
            }
        }
        for (side, poles) in sides.iter().enumerate() {
            for (k, pole) in poles.iter().enumerate() {
                let at = net.side(side, k)[0];
                net.poles[at] = *pole;
            }
        }
        let reach = &self.of.reaches[arm];
        touch(&mut net, [along, away], &|p| reach.normal(p));
        Some(Made {
            fits: self.fits(reach, &net, [u, v]),
            net,
        })
    }

    /// Whether a face is close to the formula and has its direction
    fn fits(&self, reach: &Reach<'_>, net: &Net, [u, v]: [usize; 2]) -> bool {
        let in_zone = self.of.joint.in_zone;
        let [most_off, tilt] = match u.max(v) + 1 == SPANS.len() {
            true if in_zone => AT_EDGE,
            true => FINEST,
            false => [OFF, TILT],
        };
        let place = |k: usize| (k as f64 + 0.03) / (CHECKS as f64 + 0.06);
        (0..=CHECKS).flat_map(|i| (0..=CHECKS).map(move |j| [i, j])).all(|at| {
            let (p, normal) = net.place([&self.splines[u][0], &self.splines[v][1]], at.map(place));
            let above = self.near.to_zones(p).0;
            if in_zone && above < 0.0 {
                return true;
            }
            // Where it goes into a side of a zone at a slight angle, nobody sees how slight.
            let is_covered = in_zone && above < SUNK * self.near.thinnest;
            let tilt = if is_covered { 1.0 } else { tilt };
            let way = reach.normal(p);
            reach.outside(p).abs() < most_off * self.near.thinnest
                && length(cross(normal, way)) < tilt
                && dot(normal, way) > 0.0
        })
    }
}

/// A place on a border, `t` from 0 to 1
fn on_border(of: &Laid<'_>, near: &Near<'_>, border: usize, t: f64) -> Option<Vec3> {
    let way = of.borders.at(near, of.joint, of.widest, (border, false), t)?;
    on_surface(near, of.joint.middle, way, of.widest)
}

impl Laid<'_> {
    /// As fine as they have to be
    pub fn faces(&self, near: &Near<'_>) -> Option<Faces> {
        let mut fit = Fit::new(self, near)?;
        let borders = self.borders.all.len();
        let arms = self.borders.loops.iter().enumerate();
        let sides = arms.flat_map(|(arm, sides)| {
            sides
                .iter()
                .enumerate()
                .map(move |(side, (border, _))| [arm, side, *border])
        });
        let sides: Vec<[usize; 3]> = sides.collect();
        // Levels along each border, then away from the borders of each arm
        let mut fine = vec![0; borders + self.reaches.len()];
        let key = |fine: &[usize], [arm, side, border]: [usize; 3]| [arm, side, fine[border], fine[borders + arm]];
        // All parts of a rim are as fine as each other, for the lid within them.
        let rim: Vec<usize> = self.borders.rim.iter().map(|(border, _)| *border).collect();
        loop {
            let mut next = fine.clone();
            for side in &sides {
                if !fit.face(key(&fine, *side))?.fits {
                    let [arm, _, border] = *side;
                    (next[border], next[borders + arm]) = (fine[border] + 1, fine[borders + arm] + 1);
                }
            }
            if next == fine {
                break;
            }
            let finest = rim.iter().map(|n| next[*n]).max().unwrap_or(0);
            rim.iter().for_each(|n| next[*n] = finest);
            if next.iter().any(|level| *level >= SPANS.len()) {
                return None;
            }
            fine = next;
        }
        // What does not fit says nothing about the direction that needs more: each of them gets as few again as it can.
        let others = (0..fine.len()).rev().filter(|n| !rim.contains(n)).map(|n| vec![n]);
        for own in [rim.clone()].into_iter().chain(others).filter(|own| !own.is_empty()) {
            while own.iter().all(|n| fine[*n] > 0) {
                let mut next = fine.clone();
                own.iter().for_each(|n| next[*n] -= 1);
                if !sides
                    .iter()
                    .all(|side| fit.face(key(&next, *side)).is_some_and(|made| made.fits))
                {
                    break;
                }
                fine = next;
            }
        }

        let mut of = Faces::default();
        for (border, level) in fine[..borders].iter().enumerate() {
            of.edges.push(fit.border(border, *level)?.clone());
        }
        for (arm, (reach, own)) in self.reaches.iter().zip(&self.borders.loops).enumerate() {
            let (first, count) = (of.edges.len(), own.len());
            for side in 0..count {
                of.edges.push(fit.line(arm, side, fine[borders + arm])?);
            }
            for (side, border) in own.iter().enumerate() {
                of.edges.push(fit.arc(arm, side, fine[border.0])?);
                let Net { count: size, poles } = &fit.face(key(&fine, [arm, side, border.0]))?.net;
                of.faces.push(Face {
                    count: *size,
                    poles: poles.clone(),
                    sides: [
                        *border,
                        (first + (side + 1) % count, false),
                        (first + count + side, false),
                        (first + side, false),
                    ],
                });
            }
            of.circles.push((
                reach.circle,
                (0..count).map(|side| (first + count + side, false)).collect(),
            ));
        }
        if let Some(part) = rim.first() {
            self.close(&mut of, &fit.splines[fine[*part]][0])?;
        }
        Some(of)
    }

    /// On the circle of an arm, across from a place on a border
    fn on_circle(&self, arm: usize, side: usize, s: f64) -> Option<Vec3> {
        let ring = &self.rings[arm];
        let (from, to) = (ring[side], ring[(side + 1) % ring.len()]);
        self.reaches[arm].on_circle(turned(from, s * angle(from, to)))
    }

    /// The line from a place on a border of an arm to its circle, drawn in its plane, and where it ends on the circle
    fn line(&self, near: &Near<'_>, [arm, side]: [usize; 2], s: f64) -> Option<([Flat; 2], Vec3)> {
        let (plane, border) = (&self.planes[arm], self.borders.loops[arm][side]);
        let from = plane.of(self.borders.at(near, self.joint, self.widest, border, s)?);
        let on_circle = self.on_circle(arm, side, s)?;
        Some(([from, plane.of(unit(sub(on_circle, self.joint.middle)))], on_circle))
    }

    /// On the surface
    fn on_line(&self, arm: usize, [from, to]: [Flat; 2], t: f64) -> Option<Vec3> {
        let (reach, middle) = (&self.reaches[arm], self.joint.middle);
        let way = self.planes[arm].back([0, 1].map(|d| from[d] + t * (to[d] - from[d])));
        let straight = dot(way, reach.way).max(0.0);
        let slant = straight / (1.0 - straight * straight).max(1e-9).sqrt();
        let guess = (1.3 * self.widest * (1.0 + slant * slant).sqrt()).min(reach.circle + self.widest);
        let far = leaves(&|p| reach.outside(p), middle, way, guess)?;
        Some(add(middle, scale(way, far)))
    }

    /// Of the lines from the corners of an arm to its circle, all together
    pub fn even(&self, near: &Near<'_>, arm: usize) -> Option<Even> {
        let mut all = [0.0; PARTS];
        for side in 0..self.rings[arm].len() {
            let (line, _) = self.line(near, [arm, side], 0.0)?;
            let own = steps(&|t| self.on_line(arm, line, t))?;
            let whole = own.iter().sum::<f64>();
            all.iter_mut().zip(own).for_each(|(sum, step)| *sum += step / whole);
        }
        Even::new(&all)
    }

    /// Places between a border of an arm and its circle, those for each of `along` side by side
    fn points(&self, near: &Near<'_>, [arm, side]: [usize; 2], along: &[f64], away: &[f64]) -> Option<Vec<Vec3>> {
        let mut points = vec![];
        for s in along {
            let (line, on_circle) = self.line(near, [arm, side], *s)?;
            for t in away {
                points.push(if *t == 1.0 {
                    on_circle
                } else {
                    self.on_line(arm, line, self.away[arm].at(*t))?
                });
            }
        }
        Some(points)
    }

    /// Closes the joint inside of its zone, with a face for each two parts of the rim and the middle between them. `None` if one of them folds
    fn close(&self, of: &mut Faces, along: &Spline) -> Option<()> {
        let rim = &self.borders.rim;
        let starts = rim.iter().map(|(n, _)| of.edges[*n][0]);
        let middle = scale(starts.fold([0.0; 3], add), 1.0 / rim.len() as f64);
        let first = of.edges.len();
        let count = rim.len() / 2;
        let m = along.count();
        for k in 0..count {
            let from = of.edges[rim[2 * k].0][0];
            let on = |t: &f64| add(scale(from, 1.0 - t), scale(middle, *t));
            of.edges.push(along.at.iter().map(on).collect());
        }
        for k in 0..count {
            // Along the first part of the rim, then along the second; the other two sides lead from the middle to the same corners.
            let (a, b) = (rim[2 * k].0, rim[2 * k + 1].0);
            let (start, end) = (first + k, first + (k + 1) % count);
            let (low, right) = (&of.edges[a], &of.edges[b]);
            let (left, high) = (&of.edges[start], &of.edges[end]);
            let mut poles = vec![];
            for i in 0..m {
                let s = along.at[i];
                for j in 0..m {
                    let t = along.at[j];
                    // `high` runs from the last corner to the middle.
                    let sides = add(
                        add(scale(low[i], 1.0 - t), scale(high[m - 1 - i], t)),
                        add(scale(left[j], 1.0 - s), scale(right[j], s)),
                    );
                    let ends = add(
                        add(scale(low[0], (1.0 - s) * (1.0 - t)), scale(low[m - 1], s * (1.0 - t))),
                        add(scale(left[m - 1], (1.0 - s) * t), scale(right[m - 1], s * t)),
                    );
                    poles.push(sub(sides, ends));
                }
            }
            for i in 0..m {
                (poles[i * m], poles[i * m + m - 1]) = (low[i], high[m - 1 - i]);
                (poles[i], poles[(m - 1) * m + i]) = (left[i], right[i]);
            }
            // The other way around, so that it looks into the zone
            let net = Net {
                count: [m, m],
                poles: (0..m * m).map(|k| poles[(k % m) * m + k / m]).collect(),
            };
            // Two corners lie within the rim, where the sides go straight on.
            let is_at_rim = |[s, t]: &[f64; 2]| (s + 1.0 - t).min(1.0 - s + t) < AT_RIM;
            let places = along.at.iter().flat_map(|s| along.at.iter().map(move |t| [*s, *t]));
            let normals = places.filter(|at| !is_at_rim(at)).map(|at| net.place([along; 2], at).1);
            let normals: Vec<Vec3> = normals.collect();
            let mean = normals.iter().fold([0.0; 3], |sum, normal| add(sum, *normal));
            if normals.iter().any(|normal| dot(*normal, mean) <= 0.0) {
                return None;
            }
            of.faces.push(Face {
                count: [m, m],
                poles: net.poles,
                sides: [(start, false), (end, true), (b, false), (a, false)],
            });
        }
        Some(())
    }
}

/// Turns a curve at its ends into the surface.
fn lean(poles: &mut [Vec3], normal: impl Fn(Vec3) -> Vec3) {
    let last = poles.len() - 1;
    for (end, next) in [(0, 1), (last, last - 1)] {
        poles[next] = add(poles[end], square_to(sub(poles[next], poles[end]), normal(poles[end])));
    }
}

/// Turns a face along all its sides into the surface, so that it goes on smoothly in the next one.
fn touch(net: &mut Net, splines: [&Spline; 2], normal: &dyn Fn(Vec3) -> Vec3) {
    let normals: [Vec<Vec3>; 4] = std::array::from_fn(|side| {
        let spline = splines[side % 2];
        let poles: Vec<Vec3> = (0..net.along(side)).map(|k| net.poles[net.side(side, k)[0]]).collect();
        spline.at.iter().map(|t| normal(curve(spline, &poles, *t))).collect()
    });
    // The poles beside a corner belong to two sides.
    for _ in 0..30 {
        for (side, normals) in normals.iter().enumerate() {
            let spline = splines[side % 2];
            let count = net.along(side);
            let ways: Vec<Vec3> = (0..count)
                .map(|k| {
                    let [on, beside] = net.side(side, k);
                    sub(net.poles[beside], net.poles[on])
                })
                .collect();
            let turned: Vec<Vec3> = spline
                .at
                .iter()
                .zip(normals)
                .map(|(t, normal)| square_to(curve(spline, &ways, *t), *normal))
                .collect();
            for (k, way) in spline.through(&turned).into_iter().enumerate().take(count - 1).skip(1) {
                let [on, beside] = net.side(side, k);
                net.poles[beside] = add(net.poles[on], way);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::exact::Exact;
    use super::super::joint::{Arm, Joint};
    use super::super::near::SUNK;
    use super::super::shape::{Rod, Shape, images};
    use super::*;

    /// Struts of this thickness from one place in these directions, each 8 long
    fn star(ways: &[Vec3], thick: f64, wider: f64) -> (Shape, Joint) {
        let middle = [0.3, -0.2, 0.1].map(|x| x * thick);
        let rods = ways.iter().map(|way| {
            let to = add(middle, scale(unit(*way), 8.0 * thick));
            Rod::new(middle, to, 0.5 * thick, [0.5 * wider * thick, 0.5 * thick])
        });
        let rods: Vec<Rod> = rods.collect();
        let shape = Shape::new(&images(&rods, [false; 3]), rods.len(), thick, &|_| {
            (f64::INFINITY, [0.0; 3])
        });
        let arms = (0..ways.len()).map(|rod| Arm {
            rod,
            end: 0,
            from: 1.2 * thick,
            most: 4.0 * thick,
            radius: Some(0.5 * thick),
        });
        let joint = Joint {
            middle,
            arms: arms.collect(),
            in_zone: false,
        };
        (shape, joint)
    }

    /// Every edge lies between two faces that run along it in opposite directions, those of the circles at one.
    fn check_closed(of: &Faces) {
        let mut uses = vec![vec![]; of.edges.len()];
        for face in &of.faces {
            let net = Net {
                count: face.count,
                poles: face.poles.clone(),
            };
            for (k, (edge, back)) in face.sides.iter().enumerate() {
                // Whether the face is on its right
                uses[*edge].push(*back == (k < 2));
                let mut poles: Vec<Vec3> = (0..net.along(k)).map(|i| net.poles[net.side(k, i)[0]]).collect();
                if *back {
                    poles.reverse();
                }
                assert_eq!(poles, of.edges[*edge], "side {k}");
            }
        }
        for (_, circle) in &of.circles {
            circle.iter().for_each(|(edge, back)| uses[*edge].push(*back));
        }
        for (edge, mut uses) in uses.into_iter().enumerate() {
            uses.sort_unstable();
            assert_eq!(uses, [false, true], "{edge} of {}", of.edges.len());
        }
    }

    #[test]
    fn faces_follow_the_formula_and_meet_smoothly() {
        let sets: [&[Vec3]; 4] = [
            &[[1.0, 0.0, 0.0], [-0.2, 1.0, 0.1]],
            &[[1.0, 0.0, 0.0], [-0.3, 1.0, 0.0], [0.1, -0.4, 1.0]],
            // At 30 degrees
            &[[1.0, 0.0, 0.0], [0.866, 0.5, 0.0], [-1.0, 0.3, 0.1]],
            &[
                [1.0, 0.1, 0.0],
                [0.0, 1.0, 0.0],
                [-1.0, 0.0, 0.3],
                [0.0, -1.0, 0.0],
                [0.1, 0.0, 1.0],
            ],
        ];
        for (ways, wider) in sets.into_iter().zip([1.0, 1.3, 1.0, 1.0]) {
            let mut counts = vec![];
            for thick in [1.0, 1e-3] {
                let (shape, joint) = star(ways, thick, wider);
                let near = Near::new(&shape, &[], joint.middle, 9.0 * thick, 0.0, thick);
                let of = joint.faces(&near).unwrap();
                check_closed(&of);
                counts.push(of.faces.iter().map(|face| face.count).collect::<Vec<_>>());
            }
            assert_eq!(counts[0], counts[1]);
        }
    }

    #[test]
    fn a_joint_at_a_zone_closes_in_it() {
        let zones = [Exact::Box {
            min: [-9.0, -9.0, -3.0],
            max: [9.0, 9.0, 0.2],
            open: [0.0; 6],
        }];
        for ways in [&[[0.3, 0.1, 1.0]][..], &[[1.0, 0.0, 1.0], [-0.8, 0.1, 1.0]]] {
            let (shape, mut joint) = star(ways, 1.0, 1.0);
            joint.in_zone = true;
            joint.middle[2] -= 0.2;
            let near = Near::new(&shape, &zones, joint.middle, 9.0, SUNK, 1.0);
            let of = joint.faces(&near).unwrap();
            check_closed(&of);
        }
    }

    /// Another strut that lies right below the surface of the zone, from the same place on: the rim of the first one follows its ridge out of sight.
    #[test]
    fn a_joint_whose_faces_would_fold_has_none() {
        let zones = [Exact::Round {
            ends: [[-2.24, 0.0, 0.0], [2.26, 0.0, 0.0]],
            radii: [3.2; 2],
            inner: 0.0,
            open: [1.5; 2],
        }];
        let from = [0.125, 1.862, -2.58];
        let along = |way: Vec3, long: f64, radius: f64| {
            Rod::new(from, add(from, scale(unit(way), long)), radius, [1.118, radius])
        };
        let rods = [
            along([0.261, -0.451, -0.854], 14.08, 0.666),
            along([0.032, 0.15, 0.988], 14.67, 0.746),
        ];
        let joint = Joint {
            middle: [-0.057, 2.1765, -1.984],
            arms: vec![Arm {
                rod: 0,
                end: 0,
                from: 3.19,
                most: 7.57,
                radius: Some(0.666),
            }],
            in_zone: true,
        };
        for (count, fits) in [(2, false), (1, true)] {
            let to_zone = |p| zones[0].outside(p, 0.0);
            let shape = Shape::new(&images(&rods[..count], [false; 3]), count, 1.035, &to_zone);
            let near = Near::new(&shape, &zones, joint.middle, 12.0, SUNK * 1.035, 1.035);
            assert_eq!(joint.faces(&near).is_some(), fits, "{count}");
        }
    }

    /// Seen from the middle of such a joint, a line to a circle may run along its strut, where the axis tells nothing about how far the surface is.
    #[test]
    fn the_middle_of_a_joint_may_lie_beside_a_strut() {
        let zones = [Exact::Box {
            min: [-9.0, -9.0, -3.0],
            max: [9.0, 9.0, 0.2],
            open: [0.0; 6],
        }];
        let (shape, mut joint) = star(&[[0.0, 0.0, 1.0], [-1.0, 0.0, 1.0]], 1.0, 1.0);
        joint.in_zone = true;
        for beside in [0.3, 0.35] {
            joint.middle = [0.3 - beside, -0.2, -0.3];
            let near = Near::new(&shape, &zones, joint.middle, 9.0, SUNK, 1.0);
            check_closed(&joint.faces(&near).unwrap());
        }
    }
}
