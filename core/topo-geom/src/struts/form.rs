//! What a part made of struts is made of, so that a CAD file can have it without triangles.

use super::exact::{Exact, Line, Outline, write_zone};
use super::region::Region;
use super::shape::Rod;
use super::triangles::Triangles;
use crate::vector::{Vec3, add, length, scale};
use std::sync::Arc;

/// Seen from the middle of the part
#[derive(Clone, Debug, PartialEq)]
pub struct Form {
    pub middle: Vec3,
    pub planes: [bool; 3],
    /// Of the computed share: first so many struts, then what leads from them through the supports and loads
    pub struts: usize,
    pub rods: Vec<Rod>,
    /// What stays solid and is joined with the struts, what is cut out of both, what stays solid all the same, and so on in turns
    pub zones: Vec<Vec<Exact>>,
}

/// The first number, which tells how the others are to be read
const KIND: f64 = 1.0;
/// Nobody designs a longer strut, in its radii.
const LONGEST: f64 = 1e5;

/// How much longer what leads through a face becomes at most, in its diameters
const THROUGH: f64 = 4.0;
/// Steps along it, in its radii, and by which share there may be less room than it needs
const LEAST_STEP: f64 = 0.05;
const NARROWER: f64 = 1e-3;

/// A zone before others took something away from it, and these others
pub fn whole(zone: &Region) -> (&Region, Vec<&Region>) {
    let (mut zone, mut others) = (zone, vec![]);
    while let Region::Less(of, without, _) = zone {
        others.push(without.as_ref());
        zone = of;
    }
    (zone, others)
}

/// `zones` of [`Form`] for those that take places away from each other: a later one counts more. `None` if one has no exact faces.
pub fn in_order(
    solid: &[Arc<Region>],
    empty: &[Arc<Region>],
    part: Option<&Triangles>,
    off: f64,
    beyond: f64,
) -> Option<Vec<Vec<Exact>>> {
    let all: Vec<_> = solid.iter().chain(empty).map(|zone| whole(zone)).collect();
    let is_empty = |n: usize| n >= solid.len();
    let mut later = vec![];
    for (n, (_, others)) in all.iter().enumerate() {
        for other in others {
            let is_it = |m: &usize| is_empty(*m) != is_empty(n) && all[*m].0.is_like(other, off);
            // What counts as free takes away from both and is none of them.
            later.push((n, (0..all.len()).find(is_it)?));
        }
    }
    let mut turn: Vec<usize> = (0..all.len()).map(|n| usize::from(is_empty(n))).collect();
    for _ in 0..=all.len() {
        let before = turn.clone();
        later.iter().for_each(|(n, m)| turn[*m] = turn[*m].max(turn[*n] + 1));
        if turn == before {
            let mut zones = vec![vec![]; turn.iter().max().map_or(0, |most| most + 1)];
            for (turn, (zone, _)) in turn.iter().zip(&all) {
                zones[*turn].extend(Exact::of(zone, part, beyond)?);
            }
            return Some(zones);
        }
    }
    None
}

struct Reader<'a>(std::slice::Iter<'a, f64>);

impl Reader<'_> {
    fn next(&mut self) -> Option<f64> {
        self.0.next().copied().filter(|x| x.is_finite())
    }

    fn all<const N: usize>(&mut self) -> Option<[f64; N]> {
        let mut all = [0.0; N];
        for x in &mut all {
            *x = self.next()?;
        }
        Some(all)
    }

    /// As many things as the next number tells
    fn list<T>(&mut self, mut one: impl FnMut(&mut Self) -> Option<T>) -> Option<Vec<T>> {
        let count = self.next()?;
        // Each has at least a number.
        if !(0.0..=self.0.len() as f64).contains(&count) {
            return None;
        }
        (0..count as usize).map(|_| one(self)).collect()
    }
}

fn read_zone(from: &mut Reader<'_>) -> Option<Exact> {
    Some(match from.next()? {
        0.0 => Exact::Box {
            min: from.all()?,
            max: from.all()?,
            open: from.all()?,
        },
        1.0 => Exact::Round {
            ends: [from.all()?, from.all()?],
            radii: from.all()?,
            inner: from.next()?,
            open: from.all()?,
        },
        2.0 => {
            let (origin, axes) = (from.all()?, [from.all()?, from.all()?]);
            let depth = from.next()?;
            let lines = from.list(|from| {
                let corners = from.list(|from| from.all())?;
                if !corners.is_empty() {
                    return Some(Line::Corners(corners));
                }
                let [x, y, radius] = from.all()?;
                Some(Line::Circle { center: [x, y], radius })
            })?;
            Exact::Behind {
                outline: Outline { origin, axes, lines },
                depth,
            }
        }
        3.0 => Exact::Ring {
            center: from.all()?,
            way: from.all()?,
            radius: from.next()?,
            round: from.next()?,
        },
        _ => return None,
    })
}

/// How far something as wide as this rod may go on from its end until the part begins again, at most `most`. The end lies behind the nearest face.
fn free_behind(rod: &Rod, part: &Triangles, most: f64) -> f64 {
    let end = rod.to();
    let mut by = 0.0;
    while by < most {
        let p = add(end, scale(rod.way, by));
        let room = -part
            .inside(p, &[], f64::INFINITY)
            .map_or(f64::NEG_INFINITY, |(deep, _)| deep);
        // The face behind is as far away as the end and the way from there.
        let least = (rod.radius + by).min(2.0 * rod.radius);
        if room < (1.0 - NARROWER) * least {
            break;
        }
        by += (room - least).max(LEAST_STEP * rod.radius);
    }
    by.min(most)
}

impl Form {
    /// Lets what leads through a face of the part go on behind it: the joint before it has to end somewhere, and there is nothing that counts.
    pub fn through(mut self, part: Option<&Triangles>) -> Self {
        let solid: Vec<Exact> = self.zones.iter().step_by(2).flatten().map(Exact::beyond).collect();
        let struts = self.struts;
        // Of a joint that lies in the face nothing leads through it.
        let mut n = 0;
        self.rods.retain(|rod| {
            n += 1;
            n <= struts || rod.long > 0.0
        });
        for rod in &mut self.rods[self.struts..] {
            // Zones go on behind the part themselves.
            if !solid.iter().any(|zone| zone.outside(rod.to(), 0.0).0 < 0.0) {
                let most = THROUGH * 2.0 * rod.radius;
                rod.long += part.map_or(most, |part| free_behind(rod, part, most));
            }
        }
        self
    }

    /// As numbers, for a page to keep
    pub fn numbers(&self) -> Vec<f64> {
        let mut all = vec![KIND];
        all.extend(self.middle);
        all.extend(self.planes.map(|is| f64::from(u8::from(is))));
        all.extend([self.struts as f64, self.rods.len() as f64]);
        for rod in &self.rods {
            all.extend(rod.from.iter().chain(&rod.way));
            all.extend([rod.long, rod.radius, rod.ends[0], rod.ends[1]]);
        }
        all.push(self.zones.len() as f64);
        for zones in &self.zones {
            all.push(zones.len() as f64);
            zones.iter().for_each(|zone| write_zone(zone, true, &mut all));
        }
        all
    }

    /// `None` if these numbers are not those of a form.
    pub fn of_numbers(numbers: &[f64]) -> Option<Self> {
        let mut from = Reader(numbers.iter());
        if from.next()? != KIND {
            return None;
        }
        let form = Self {
            middle: from.all()?,
            planes: from.all()?.map(|x: f64| x != 0.0),
            struts: from.next()? as usize,
            rods: from.list(|from| {
                let (start, way) = (from.all()?, from.all()?);
                let [long, radius, a, b] = from.all()?;
                let is_body = (0.0..=LONGEST * radius).contains(&long)
                    && radius > 0.0
                    && a >= radius
                    && b >= radius
                    && (length(way) - 1.0).abs() < 1e-6;
                is_body.then_some(Rod {
                    from: start,
                    way,
                    long,
                    radius,
                    ends: [a, b],
                })
            })?,
            zones: from.list(|from| from.list(read_zone))?,
        };
        (from.0.as_slice().is_empty() && form.struts <= form.rods.len()).then_some(form)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Surface;
    use topo_core::job::{CancelWord, Context};
    use topo_core::pool::NativePool;

    fn form() -> Form {
        let round = Exact::Round {
            ends: [[1.0, 2.0, 3.0], [1.0, 2.0, 9.0]],
            radii: [3.0, 2.0],
            inner: 0.5,
            open: [0.4, 0.0],
        };
        let outline = Outline {
            origin: [4.0, 5.0, 6.0],
            axes: [[0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            lines: vec![
                Line::Corners(vec![[0.0, 0.0], [9.0, 0.0], [0.0, 9.0]]),
                Line::Circle {
                    center: [2.0, 2.0],
                    radius: 0.5,
                },
            ],
        };
        Form {
            middle: [0.1, -0.2, 0.3],
            planes: [true, false, false],
            struts: 1,
            rods: vec![Rod::new([0.0; 3], [0.0, 3.0, 4.0], 0.5, [0.6, 0.5])],
            zones: vec![
                vec![Exact::Behind { outline, depth: 0.7 }],
                vec![Exact::Box {
                    min: [0.0; 3],
                    max: [1.0; 3],
                    open: [0.0, 0.1, 0.0, 0.0, 0.2, 0.0],
                }],
                vec![round.clone(), round],
            ],
        }
    }

    /// Closed, with sides at these places across x
    fn walls(at: &[[f64; 2]], cx: &Context<'_>) -> Triangles {
        let most = 20.0 * (at[0][0] / 9.0).abs();
        let (mut points, mut triangles) = (vec![], vec![]);
        for ends in at {
            let first = points.len() as u32;
            points.extend((0..8).map(|k| [ends[k & 1], [-most, most][k >> 1 & 1], [-most, most][k >> 2]]));
            for [a, b, c, d] in [
                [0, 2, 3, 1],
                [4, 5, 7, 6],
                [0, 1, 5, 4],
                [2, 6, 7, 3],
                [0, 4, 6, 2],
                [1, 3, 7, 5],
            ] {
                triangles.extend([[a, b, c], [a, c, d]].map(|corners| corners.map(|k: u32| first + k)));
            }
        }
        Triangles::closed(&Surface { points, triangles }, [0.0; 3], cx)
            .unwrap()
            .unwrap()
    }

    #[test]
    fn what_leads_through_a_face_ends_before_the_part_begins_again() {
        let (pool, cancel) = (NativePool::new(1).unwrap(), CancelWord::new());
        let cx = Context {
            pool: &pool,
            cancel: &cancel,
            id: 1,
        };
        let foot = |long: f64| Rod::new([-2.0, 0.0, 0.0], [long - 2.0, 0.0, 0.0], 1.0, [1.0; 2]);
        let far = |at: &[[f64; 2]], scaled: f64| {
            let times = |x: f64| x * scaled;
            let mut of = form();
            of.zones.clear();
            of.rods.extend([foot(0.0), foot(3.0)]);
            of.rods.iter_mut().for_each(|rod| {
                *rod = Rod::new(
                    rod.from.map(times),
                    rod.to().map(times),
                    times(rod.radius),
                    rod.ends.map(times),
                );
            });
            let at: Vec<[f64; 2]> = at.iter().map(|ends| ends.map(times)).collect();
            let of = of.through(Some(&walls(&at, &cx)));
            assert_eq!(of.rods.len(), 2, "one has no length");
            of.rods[1].long / scaled - 2.0
        };
        let near = |a: f64, b: f64| assert!((a - b).abs() < 0.06, "{a} instead of {b}");
        near(far(&[[-9.0, 0.0]], 1.0), 9.0);
        // Its end stays half as far away as it is thick, also from a thin wall, or as far as from the face behind it.
        for scaled in [1.0, 1e-3, 1e3] {
            near(far(&[[-9.0, 0.0], [5.0, 9.0]], scaled), 3.0);
            near(far(&[[-9.0, 0.0], [6.0, 6.01]], scaled), 4.0);
            near(far(&[[-9.0, 0.0], [2.5, 9.0]], scaled), 1.25);
        }
        let without = Form {
            zones: vec![],
            ..form()
        };
        assert_eq!(without.clone().through(None), without);
    }

    #[test]
    fn numbers_give_the_same_form_and_others_none() {
        let numbers = form().numbers();
        assert_eq!(Form::of_numbers(&numbers), Some(form()));
        for count in 0..numbers.len() {
            assert_eq!(Form::of_numbers(&numbers[..count]), None, "{count}");
        }
        for k in 0..numbers.len() {
            let mut other = numbers.clone();
            other[k] = f64::NAN;
            assert_eq!(Form::of_numbers(&other), None, "{k}");
        }
        assert_eq!(Form::of_numbers(&[&numbers[..], &[0.0]].concat()), None);
        // More struts than rods, a way of another length, and a strut that is much too long
        for (k, by) in [(7, 1.0), (13, 0.1), (15, 1e9)] {
            let mut other = numbers.clone();
            other[k] += by;
            assert_eq!(Form::of_numbers(&other), None, "{k}");
        }
    }
}
