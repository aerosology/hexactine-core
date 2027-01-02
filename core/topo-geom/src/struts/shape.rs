//! The formula of a part made of struts: round bars that flow into each other where they meet.

use super::shares::across;
use crate::vector::{Vec3, add, bounds, dot, length, scale, sub};
use topo_core::math::{exp, ln};

/// How far the surface goes around a corner, in diameters of the thinnest strut
pub const ROUND: f64 = 0.35;
/// How long the way is on which the middle of a bar comes to its end, in its diameters. A sudden end would be a jump of the curvature.
const SOFT: f64 = 0.4;
/// Radius of the throat between struts that meet at an acute angle, in diameters of the thinnest strut. Without it the throat would get sharper
/// with the angle, 0.04 at 24 degrees. There 0.25 is still too sharp: the stress stays as high as without it, and only 0.5 takes the peak away.
pub const THROAT: f64 = 0.5;
/// Cosines of the angles between two struts from which on the throat begins to count, and from which on it counts in full: 75 and 55 degrees
const ACUTE: [f64; 2] = [0.26, 0.57];
/// Sine of the angle on both sides of the place where the throat touches the strut in which one goes over into the other
const TURN: f64 = 0.64;

/// A cylinder, wider at its ends
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rod {
    pub from: Vec3,
    /// Of length 1
    pub way: Vec3,
    pub long: f64,
    /// In the middle
    pub radius: f64,
    /// At both ends, where a joint is thicker than its struts
    pub ends: [f64; 2],
}

/// 0 up to -`half`, x from `half` on, and smooth up to its curvature between, with the slope
fn from_zero(x: f64, half: f64) -> (f64, f64) {
    if x >= half {
        return (x, 1.0);
    }
    let up = (x + half).max(0.0);
    let all = 16.0 * half * half * half;
    (
        up * up * up * (3.0 * half - x) / all,
        up * up * (3.0 * (3.0 * half - x) - up) / all,
    )
}

/// From 0 to 1, with no slope and no curvature at both ends
pub fn smooth_step(x: f64) -> f64 {
    let x = x.clamp(0.0, 1.0);
    x * x * x * (10.0 - x * (15.0 - 6.0 * x))
}

impl Rod {
    pub fn new(from: Vec3, to: Vec3, radius: f64, ends: [f64; 2]) -> Self {
        let way = sub(to, from);
        let long = length(way);
        Self {
            from,
            way: scale(way, 1.0 / long.max(f64::MIN_POSITIVE)),
            long,
            radius,
            ends,
        }
    }

    pub fn to(&self) -> Vec3 {
        add(self.from, scale(self.way, self.long))
    }

    pub fn widest(&self) -> f64 {
        self.ends.iter().fold(self.radius, |a, b| a.max(*b))
    }

    /// Nearly the distance from its surface, negative inside, and its slope
    pub fn outside(&self, p: Vec3) -> (f64, Vec3) {
        let off = sub(p, self.from);
        let soft = (2.0 * SOFT * self.radius).min(0.5 * self.long);
        let (low, slope) = from_zero(dot(off, self.way), soft);
        let (left, other) = from_zero(self.long - low, soft);
        let (at, slope) = (self.long - left, slope * other);
        let (mut radius, mut wider) = (self.radius, 0.0);
        for (at, end, sign) in [(at, self.ends[0], -1.0), (left, self.ends[1], 1.0)] {
            // It thins out within three of its radii, smoothly into the strut.
            let part = (1.0 - at / (3.0 * end).max(f64::MIN_POSITIVE)).max(0.0);
            let more = (end - self.radius) * part;
            if self.radius + more * part > radius {
                radius = self.radius + more * part;
                wider = sign * 2.0 * more / (3.0 * end);
            }
        }
        let beside = sub(off, scale(self.way, at));
        let far = length(beside);
        let out = scale(beside, 1.0 / far.max(f64::MIN_POSITIVE));
        let along = slope * (dot(out, self.way) + wider);
        (far - radius, sub(out, scale(self.way, along)))
    }
}

/// Whether a place is in a box
pub fn is_in(p: Vec3, (min, max): &(Vec3, Vec3)) -> bool {
    (0..3).all(|d| min[d] <= p[d] && p[d] <= max[d])
}

/// A bar of the whole part: the image of one of the computed share across some planes of symmetry, one bit for each
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Image {
    pub of: usize,
    pub across: usize,
    pub rod: Rod,
}

/// Across these planes, one bit for each
pub fn turned(p: Vec3, across: usize) -> Vec3 {
    [0, 1, 2].map(|d| if across >> d & 1 == 1 { -p[d] } else { p[d] })
}

/// Of each bar itself and all its images. Those of the computed share come first, in their order.
pub fn images(rods: &[Rod], planes: [bool; 3]) -> Vec<Image> {
    let mut all = vec![];
    for across in (0..8).filter(|across| (0..3).all(|d| planes[d] || across >> d & 1 == 0)) {
        for (of, rod) in rods.iter().enumerate() {
            let end = rod.to();
            // One in the plane is its own image.
            if (0..3).all(|d| across >> d & 1 == 0 || rod.from[d] != 0.0 || end[d] != 0.0) {
                let rod = Rod {
                    from: turned(rod.from, across),
                    way: turned(rod.way, across),
                    ..*rod
                };
                all.push(Image { of, across, rod });
            }
        }
    }
    all
}

/// Two bars that meet at an acute angle, and how much their throat counts
pub type Acute = ([usize; 2], f64);

/// The place where a bar goes into a zone at an acute angle: on the side of the bar where the throat is, with the slope of the zone there
#[derive(Clone, Copy, Debug)]
pub struct AtZone {
    pub rod: usize,
    normal: Vec3,
    much: f64,
}

/// How much a throat counts, from the cosine of its angle
fn sharpness(cosine: f64) -> f64 {
    smooth_step((cosine - ACUTE[0]) / (ACUTE[1] - ACUTE[0]))
}

impl AtZone {
    /// Of bar number `rod`, at all places where its middle goes through the surface of a zone
    fn all(rod: usize, of: &Rod, to_zones: &dyn Fn(Vec3) -> (f64, Vec3)) -> Vec<Self> {
        let on = |beside: Vec3, t: f64| add(add(of.from, beside), scale(of.way, t));
        let count = (4.0 * of.long / of.radius).ceil().max(1.0) as usize;
        let step = of.long / count as f64;
        // From one that is not in a zone to one that is
        let surface = |beside: Vec3, mut out: f64, mut inside: f64| {
            for _ in 0..50 {
                let middle = 0.5 * (out + inside);
                *(if to_zones(on(beside, middle)).0 < 0.0 {
                    &mut inside
                } else {
                    &mut out
                }) = middle;
            }
            inside
        };
        let is_in: Vec<bool> = (0..=count)
            .map(|k| to_zones(on([0.0; 3], step * k as f64)).0 < 0.0)
            .collect();
        let crossings = (1..=count).filter(|k| is_in[*k] != is_in[k - 1]);
        let found = crossings.filter_map(|k| {
            // Out of the zone
            let (sign, inside) = if is_in[k] { (-1.0, k) } else { (1.0, k - 1) };
            let inside = step * inside as f64;
            let at = surface([0.0; 3], inside + sign * step, inside);
            let normal = to_zones(on([0.0; 3], at)).1;
            let beside = sub(scale(of.way, dot(normal, of.way)), normal);
            let sine = length(beside);
            if sharpness(sine) == 0.0 {
                return None;
            }
            // On this side of the bar it is farther out that it meets the zone.
            let beside = scale(beside, of.radius / sine);
            let far = (0..=(8.0 * of.radius / step) as usize)
                .rev()
                .map(|k| at + sign * step * k as f64)
                .find(|t| to_zones(on(beside, *t)).0 < 0.0)?;
            let at = surface(beside, far + sign * step, far);
            let normal = to_zones(on(beside, at)).1;
            let along = dot(normal, of.way);
            let much = sharpness((1.0 - along * along).max(0.0).sqrt());
            (much > 0.0).then_some(Self { rod, normal, much })
        });
        found.collect()
    }

    fn across(&self, rod: usize, planes: usize) -> Self {
        Self {
            rod,
            normal: turned(self.normal, planes),
            much: self.much,
        }
    }
}

/// Bars, which are joined where an end of one is exactly that of another
pub struct Shape {
    pub rods: Vec<Rod>,
    pub acute: Vec<Acute>,
    pub at_zone: Vec<AtZone>,
    /// Distances that differ by this differ by a factor of e in what they add to [`part_of`](Self::part_of).
    pub round: f64,
    throat: f64,
}

impl Shape {
    /// `all`: as from [`images`], those of the first `struts` have throats where they go into a zone. `to_zones`: how far a place is from the zones
    /// that stay solid, with the slope of that
    pub fn new(all: &[Image], struts: usize, thinnest: f64, to_zones: &dyn Fn(Vec3) -> (f64, Vec3)) -> Self {
        let rods: Vec<Rod> = all.iter().map(|image| image.rod).collect();
        let mut acute = vec![];
        for (i, a) in rods.iter().enumerate() {
            for (j, b) in rods.iter().enumerate().take(i) {
                for (p, out) in [(a.from, 1.0), (a.to(), -1.0)] {
                    for (q, other) in [(b.from, 1.0), (b.to(), -1.0)] {
                        let cosine = out * other * dot(a.way, b.way);
                        let much = sharpness(cosine);
                        if much > 0.0 && length(sub(p, q)) < 1e-9 * thinnest {
                            acute.push(([i, j], much));
                        }
                    }
                }
            }
        }
        // The same to the last digit across the planes of symmetry
        let share = all.iter().take(struts);
        let own: Vec<Vec<AtZone>> = share.map(|image| AtZone::all(image.of, &image.rod, to_zones)).collect();
        let images = all.iter().enumerate().filter(|(_, image)| image.of < struts);
        let at_zone = images.flat_map(|(r, image)| own[image.of].iter().map(move |at| at.across(r, image.across)));
        Self {
            at_zone: at_zone.collect(),
            rods,
            acute,
            round: 0.5 * ROUND * thinnest,
            throat: THROAT * thinnest,
        }
    }

    /// The parts of all bodies are added. What is this far from nothing but one body has its distance.
    pub fn part_of(&self, off: f64) -> f64 {
        exp((-off / self.round).min(40.0))
    }

    pub fn distance_of(&self, sum: f64) -> f64 {
        -ln(sum.max(f64::MIN_POSITIVE)) * self.round
    }

    /// What two bars that meet at an acute angle add to their own parts. Without it a place where both are as near is rounded with a radius that
    /// shrinks with the angle; with it a ball fits in there.
    pub fn throat_of(&self, ([i, j], much): Acute, p: Vec3) -> f64 {
        let [a, b] = [i, j].map(|n| self.rods[n].outside(p));
        self.throat(a, b, much)
    }

    /// The same for a bar and the zones, which are this far away. With their real slope instead of that where the throat begins, each of their edges
    /// would bend the throat.
    pub fn throat_at_zone(&self, at: &AtZone, zones: f64, p: Vec3) -> f64 {
        self.throat(self.rods[at.rod].outside(p), (zones, at.normal), at.much)
    }

    /// Around each bar, and so much more
    pub fn boxes(&self, margin: f64) -> Vec<(Vec3, Vec3)> {
        let around = |rod: &Rod| {
            let (min, max) = bounds(&[rod.from, rod.to()]);
            let more = rod.widest() + margin;
            (min.map(|x| x - more), max.map(|x| x + more))
        };
        self.rods.iter().map(around).collect()
    }

    /// How much the surface there is bent inwards: one divided by the radius where it is the narrowest, 0 if it is flat or bulges. `boxes`: around the
    /// bars as far as they count, `zones`: how far a place is from the zones that stay solid
    pub fn bent_inwards(&self, p: Vec3, zones: &dyn Fn(Vec3) -> f64, boxes: &[(Vec3, Vec3)]) -> f64 {
        let here: Vec<bool> = boxes.iter().map(|around| is_in(p, around)).collect();
        let acute = self.acute.iter().filter(|([i, j], _)| here[*i] && here[*j]);
        let acute: Vec<Acute> = acute.copied().collect();
        let outside = |p: Vec3| {
            let rods = self.rods.iter().zip(&here).filter(|(_, here)| **here);
            let sum = rods.fold(0.0, |sum, (rod, _)| sum + self.part_of(rod.outside(p).0));
            let sum = acute.iter().fold(sum, |sum, both| sum + self.throat_of(*both, p));
            let off = zones(p);
            let at_zones = self.at_zone.iter().filter(|at| here[at.rod]);
            self.distance_of(at_zones.fold(sum + self.part_of(off), |sum, at| sum + self.throat_at_zone(at, off, p)))
        };
        let step = 0.3 * self.round;
        let beside = |way: Vec3| [-step, step].map(|by| outside(add(p, scale(way, by))));
        let slope = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]].map(|way| {
            let [before, after] = beside(way);
            (after - before) / (2.0 * step)
        });
        let steep = length(slope);
        if steep < 1e-3 {
            return 0.0;
        }
        // The distance along two lines on the surface and the one between them
        let (here, [a, b]) = (outside(p), across(scale(slope, 1.0 / steep)));
        let half = 0.5f64.sqrt();
        let [a, b, both] = [a, b, scale(add(a, b), half)].map(|way| {
            let [before, after] = beside(way);
            (before + after - 2.0 * here) / (step * step * steep)
        });
        let (mean, apart, turned) = (0.5 * (a + b), 0.5 * (a - b), both - 0.5 * (a + b));
        ((apart * apart + turned * turned).sqrt() - mean).max(0.0)
    }

    fn throat(&self, (a, along): (f64, Vec3), (b, other): (f64, Vec3), much: f64) -> f64 {
        let both = self.part_of(a) + self.part_of(b);
        if both < 1e-12 {
            return 0.0;
        }
        let cosine = dot(along, other) / (length(along) * length(other)).max(f64::MIN_POSITIVE);
        let cosine = cosine.clamp(-0.995, 0.995);
        // Of half the angle between their surfaces, as they are here
        let [sine, cosine, much] = [
            (0.5 * (1.0 + cosine)).sqrt(),
            (0.5 * (1.0 - cosine)).sqrt(),
            much * smooth_step(0.5 * (1.0 - cosine)),
        ];
        // From the middle of the ball, which touches both
        let inward = (self.throat - 0.5 * (a + b)) / sine;
        let across = (a - b).abs() / (2.0 * cosine);
        let far = (inward * inward + across * across).sqrt();
        // Sine and cosine of the angle from where the ball touches the nearer bar
        let beyond = (across * sine - inward * cosine) / far.max(f64::MIN_POSITIVE);
        let straight = (across * cosine + inward * sine) / far.max(f64::MIN_POSITIVE);
        let share = if straight < 0.0 {
            straight
        } else {
            let turned = from_zero(beyond, TURN).0;
            (1.0 - turned * turned).max(0.0).sqrt()
        };
        let ball = self.throat - far * share;
        let deeper = much * (self.distance_of(both) - ball) / self.round;
        both * (exp(deeper.clamp(-40.0, 40.0)) - 1.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::angle::{cos, sin};

    #[test]
    fn slopes_are_those_of_the_distances_also_at_wider_ends() {
        let rod = Rod::new([1.0, 2.0, 0.0], [1.0, 5.0, 4.0], 0.5, [0.7, 0.5]);
        for n in 0..500 {
            let p = [5, 7, 11].map(|m| f64::from(n * m % 41) / 41.0 * 7.0 - 1.0);
            let (_, slope) = rod.outside(p);
            for d in 0..3 {
                let [before, after] = [-1e-6, 1e-6].map(|by| {
                    let mut at = p;
                    at[d] += by;
                    rod.outside(at).0
                });
                assert!((slope[d] - (after - before) / 2e-6).abs() < 1e-5, "{p:?}");
            }
        }
    }

    /// In the plane of two struts, where they part: the surface in the middle between them, and beside it
    #[test]
    fn a_ball_fits_between_struts_at_any_acute_angle() {
        for scale in [1.0, 1e-3] {
            for degrees in [15.0, 24.0, 40.0, 55.0] {
                let half = f64::to_radians(0.5 * degrees);
                let rods = [1.0, -1.0].map(|side| {
                    let to = [8.0 * cos(half), 8.0 * side * sin(half), 0.0].map(|x| x * scale);
                    Rod::new([0.0; 3], to, 0.5 * scale, [0.5 * scale; 2])
                });
                let shape = Shape::new(&images(&rods, [false; 3]), 2, scale, &|_| (f64::INFINITY, [0.0; 3]));
                let outside = |x: f64, y: f64| {
                    let p = [x * scale, y * scale, 0.0];
                    let all = rods.iter().map(|rod| shape.part_of(rod.outside(p).0)).sum::<f64>();
                    shape.distance_of(all + shape.throat_of(shape.acute[0], p))
                };
                let edge = |y: f64| {
                    let (mut inside, mut out) = (0.0, 7.9);
                    for _ in 0..60 {
                        let middle = 0.5 * (inside + out);
                        *(if outside(middle, y) < 0.0 {
                            &mut inside
                        } else {
                            &mut out
                        }) = middle;
                    }
                    inside
                };
                let rise = edge(0.1) - edge(0.0);
                let radius = (0.01 + rise * rise) / (2.0 * rise);
                assert!(radius > 0.45, "{degrees}: {radius}");
                let on_strut = [
                    4.0 * cos(half) - 0.5 * sin(half),
                    4.0 * sin(half) + 0.5 * cos(half),
                    0.0,
                ];
                let [throat, strut] = [[edge(0.0), 0.0, 0.0], on_strut].map(|p| {
                    let p = p.map(|x| x * scale);
                    scale * shape.bent_inwards(p, &|_| f64::INFINITY, &shape.boxes(scale))
                });
                assert!(
                    (throat * radius - 1.0).abs() < 0.1 && strut < 0.01,
                    "{degrees}: {throat} {radius} {strut}"
                );
            }
        }
    }

    /// As above, for a strut that leaves a zone below y = 0 along the x-axis
    #[test]
    fn a_ball_fits_between_a_strut_and_a_zone_at_any_acute_angle() {
        for scale in [1.0, 1e-3] {
            for degrees in [15.0, 24.0, 40.0, 55.0] {
                let angle = f64::to_radians(degrees);
                let on_axis = |t: f64| [t * cos(angle) * scale, t * sin(angle) * scale, 0.0];
                let rod = Rod::new(on_axis(-3.0), on_axis(9.0), 0.5 * scale, [0.5 * scale; 2]);
                let shape = Shape::new(&images(&[rod], [false; 3]), 1, scale, &|p| (p[1], [0.0, 1.0, 0.0]));
                let [at] = shape.at_zone[..] else { panic!("{degrees}") };
                let [x, y] = [cos(0.5 * angle), sin(0.5 * angle)];
                // From the corner between their surfaces along the middle, and beside that
                let outside = |along: f64, beside: f64| {
                    let p = [0.5 / sin(angle) + along * x - beside * y, along * y + beside * x, 0.0];
                    let p = p.map(|x| x * scale);
                    let all = shape.part_of(rod.outside(p).0) + shape.part_of(p[1]);
                    shape.distance_of(all + shape.throat_at_zone(&at, p[1], p))
                };
                let edge = |beside: f64| {
                    let (mut inside, mut out) = (0.0, 4.0);
                    for _ in 0..60 {
                        let middle = 0.5 * (inside + out);
                        *(if outside(middle, beside) < 0.0 {
                            &mut inside
                        } else {
                            &mut out
                        }) = middle;
                    }
                    inside
                };
                let rise = 0.5 * (edge(0.1) + edge(-0.1)) - edge(0.0);
                let radius = (0.01 + rise * rise) / (2.0 * rise);
                assert!(radius > 0.45, "{degrees}: {radius}");
                let in_throat = [0.5 / sin(angle) + edge(0.0) * x, edge(0.0) * y, 0.0];
                let on_strut = [
                    7.0 * cos(angle) - 0.5 * sin(angle),
                    7.0 * sin(angle) + 0.5 * cos(angle),
                    0.0,
                ];
                let [throat, strut] = [in_throat, on_strut]
                    .map(|p| p.map(|x| x * scale))
                    .map(|p| scale * shape.bent_inwards(p, &|p| p[1], &shape.boxes(scale)));
                assert!(
                    (throat * radius - 1.0).abs() < 0.1 && strut < 0.01,
                    "{degrees}: {throat} {radius} {strut}"
                );
            }
        }
    }

    /// Where a zone is no longer flat, the slope of its surface is another than where the throat begins: on its far side the opposite one.
    #[test]
    fn a_throat_adds_nothing_on_the_far_side_of_a_zone() {
        let round = |p: Vec3| {
            let far = length(p);
            (far - 3.0, scale(p, 1.0 / far))
        };
        let rod = Rod::new([0.0, 2.9, 0.0], [8.0, 4.5, 0.0], 0.5, [0.5; 2]);
        let shape = Shape::new(&images(&[rod], [false; 3]), 1, 1.0, &round);
        let [at] = shape.at_zone[..] else { panic!("no throat") };
        for degrees in [150.0, 180.0, 210.0, 240.0, 270.0] {
            let angle = f64::to_radians(degrees);
            let p = [3.0 * cos(angle), 3.0 * sin(angle), 0.0];
            let more = shape.throat_at_zone(&at, round(p).0, p);
            assert!(more.abs() < 1e-3, "{degrees}: {more}");
        }
    }

    #[test]
    fn a_strut_in_a_plane_of_symmetry_is_its_own_image() {
        let rod = |to: Vec3| Rod::new([0.0, 1.0, 1.0], to, 0.5, [0.5; 2]);
        let all = images(&[rod([0.0, 3.0, 1.0]), rod([2.0, 3.0, 1.0])], [true, true, false]);
        let of = |n: usize| {
            all.iter()
                .filter(|image| image.of == n)
                .map(|image| image.across)
                .collect::<Vec<_>>()
        };
        assert_eq!((of(0), of(1)), (vec![0, 2], vec![0, 1, 2, 3]));
    }
}
