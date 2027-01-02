//! What struts end at: the places where the result of an optimization touches its supports and loads, and its solid zones.

use super::frame::{Case, Load, Pad};
use super::groups::{Contact, Group, Touch, drop_loose, labels};
use super::inner_edges::{Free, inner_edges};
use super::region::{Plate, Region, Zones};
use super::space::Space;
use super::thin::{Cubes, Kind};
use super::triangles::Triangles;
use crate::Surface;
use crate::memory::make_room;
use crate::place::lever::turn_under;
use crate::place::straight::SINGLE;
use crate::place::{Allowed, FaceCondition, Hole, Per, Spot, holes, images, refuse_loads, symmetries, turns};
use crate::scan::bad;
use crate::vector::{Vec3, add, bounds, cross, dot, length, scale, sub};
use crate::weld::{join, root};
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
use std::sync::{Arc, Mutex};
use topo_core::discretization::Grid;
use topo_core::job::{Context, JobError, try_vec};
use topo_core::math::powi;
use topo_core::problem::Material;
use topo_core::symmetry::Loads;

/// At pads, each with its moment, and the body force
type Forces = (Vec<(usize, Vec3, Vec3)>, Vec3);
/// A triangle, or what a spot leaves of it, and its number in the surface
type Piece = ([Vec3; 3], u32);

/// A result of an optimization with what it is held by and carries
pub struct Part<'a> {
    pub surface: &'a Surface,
    pub conditions: &'a [FaceCondition],
    /// Loads, as for [`PartInGrid`](crate::run::PartInGrid)
    pub together: &'a [Vec<usize>],
    pub grid: &'a Grid,
    /// Per node of the grid
    pub density: &'a [f32],
    /// What is denser is solid.
    pub level: f64,
    /// The least thickness of what carries the loads to the struts
    pub plate: f64,
    pub material: Material,
}

/// More cubes than this are made as large as the cells instead of half as large.
const MOST: f64 = 6e7;
/// Between the nodes of a slanted strut of one cell the density is lower than in it. Beside solid cubes this share of the level is enough.
const FAINT: f64 = 0.5;
/// Share of the result that has to have its mirror image for a plane to count
const MIRRORED: f64 = 0.97;

pub(super) struct Solid {
    /// Pads are fixed. What joins none of them is left out.
    pub cubes: Cubes,
    pub edge: f64,
    /// Of the cubes, seen from the middle of the part
    pub origin: Vec3,
    /// The pad that each fixed cube belongs to; none for those beyond a plane of symmetry
    pub pad_of: Vec<(u32, Option<usize>)>,
}

impl Solid {
    pub fn place(&self, n: usize) -> Vec3 {
        let at = self.cubes.place(n);
        [0, 1, 2].map(|d| self.origin[d] + self.edge * (at[d] as f64 + 0.5))
    }
}

/// Parts of a condition: what it is, its triangles, and where on them it acts
pub fn faces(condition: &FaceCondition) -> (&FaceCondition, &[u32], Option<Spot>) {
    match condition {
        FaceCondition::Within { spot, condition } => {
            let (condition, triangles, _) = faces(condition);
            (condition, triangles, Some(*spot))
        }
        FaceCondition::Fixed { triangles, .. }
        | FaceCondition::Force { triangles, .. }
        | FaceCondition::ForceAt { triangles, .. }
        | FaceCondition::Output { triangles, .. }
        | FaceCondition::Spring { triangles, .. }
        | FaceCondition::Bolt { triangles, .. }
        | FaceCondition::Zone { triangles, .. } => (condition, triangles, None),
        FaceCondition::ZoneIn { .. } | FaceCondition::ZoneInside { .. } | FaceCondition::BodyForce { .. } => {
            (condition, &[], None)
        }
    }
}

/// Of the density, between the nodes of its grid
fn sample(part: &Part<'_>, p: Vec3) -> f64 {
    let Grid { cells, size, origin } = part.grid;
    let (mut first, mut share) = ([0; 3], [0.0; 3]);
    for d in 0..3 {
        let at = ((p[d] - origin[d]) / size[d]).clamp(0.0, cells[d] as f64);
        first[d] = (at as usize).min(cells[d] - 1);
        share[d] = at - first[d] as f64;
    }
    (0..8).fold(0.0, |sum, corner| {
        let on = [0, 1, 2].map(|d| corner >> d & 1);
        let weight = (0..3).fold(1.0, |w, d| w * if on[d] == 1 { share[d] } else { 1.0 - share[d] });
        let [i, j, k] = [0, 1, 2].map(|d| first[d] + on[d]);
        sum + weight * f64::from(part.density[i + (cells[0] + 1) * (j + (cells[1] + 1) * k)])
    })
}

/// Fills `all` layer by layer, on all threads.
fn by_layer<T: Send>(
    all: &mut [T],
    layer: usize,
    cx: &Context<'_>,
    value: impl Fn(usize) -> T + Sync,
) -> Result<(), JobError> {
    let layers: Vec<Mutex<&mut [T]>> = all.chunks_mut(layer).map(Mutex::new).collect();
    cx.pool.run(layers.len(), 1, &|k| {
        if cx.check_cancelled().is_ok()
            && let Ok(mut own) = layers[k].lock()
        {
            own.iter_mut()
                .enumerate()
                .for_each(|(n, to)| *to = value(k * layer + n));
        }
    });
    cx.check_cancelled()
}

/// Refuses conditions and loads that struts cannot be designed for.
pub fn check(conditions: &[FaceCondition], together: &[Vec<usize>]) -> Result<(), JobError> {
    for (n, condition) in conditions.iter().enumerate() {
        let what = match faces(condition).0 {
            FaceCondition::Output { .. } => "a mechanism cannot be rebuilt as struts",
            FaceCondition::Spring { .. } => "struts on an elastic support cannot be computed yet",
            FaceCondition::Force { aim: Some(_), .. } => {
                "struts for a force of uncertain direction cannot be computed yet"
            }
            _ => continue,
        };
        return bad(format!("condition {}: {what}", n + 1));
    }
    let force = |n: usize| match faces(conditions.get(n)?).0 {
        FaceCondition::Force { force, .. } | FaceCondition::ForceAt { force, .. } => Some(*force),
        _ => None,
    };
    let is_force = |n: usize| force(n).is_some_and(|force| force != [0.0; 3]);
    let is_weight = |n: usize| matches!(conditions.get(n), Some(FaceCondition::BodyForce { .. }));
    refuse_loads(conditions.len(), is_force, is_weight, together)
}

/// The holes of a bolt with their places seen from `middle`, and the pieces of the walls that belong to each
fn by_hole(
    part: &Part<'_>,
    (walls, spot): (&[u32], Option<&Spot>),
    middle: Vec3,
    pieces: &[Piece],
    cx: &Context<'_>,
) -> Result<Vec<(Hole, Vec<Piece>)>, JobError> {
    let mut all: Vec<(Hole, Vec<_>)> = vec![];
    for mut hole in holes(part.surface, walls, spot, cx)? {
        hole.center = sub(hole.center, middle);
        all.push((hole, vec![]));
    }
    for piece in pieces {
        let at = scale(piece.0.iter().fold([0.0; 3], |sum, p| add(sum, *p)), 1.0 / 3.0);
        let off = |hole: &Hole| {
            // Two holes in one line lie behind each other.
            let half = 0.5 * (hole.ends[1] - hole.ends[0]);
            let way = sub(at, hole.center);
            let beyond = (way[hole.axis].abs() - half).max(0.0);
            let across = length([0, 1, 2].map(|d| if d == hole.axis { 0.0 } else { way[d] }));
            (across - hole.radius).abs() + beyond
        };
        if let Some((_, own)) = all.iter_mut().min_by(|a, b| off(&a.0).total_cmp(&off(&b.0))) {
            own.push(*piece);
        }
    }
    Ok(all)
}

/// The triangles of a condition in order, each with the piece that hangs together with it at corners
fn hanging_together(surface: &Surface, own: &[u32]) -> Result<Vec<(u32, u32)>, JobError> {
    let mut group = vec![];
    make_room(&mut group, surface.points.len())?;
    group.extend(0..surface.points.len() as u32);
    for [a, b, c] in own.iter().map(|t| surface.triangles[*t as usize]) {
        join(&mut group, a, b);
        join(&mut group, a, c);
    }
    let pieces = own
        .iter()
        .map(|t| (*t, root(&mut group, surface.triangles[*t as usize][0])));
    let mut pieces: Vec<(u32, u32)> = pieces.collect();
    pieces.sort_unstable();
    Ok(pieces)
}

/// What a condition acts on, seen from `middle`
fn pieces(surface: &Surface, own: &[u32], spot: Option<&Spot>, middle: Vec3) -> Vec<Piece> {
    let pieces = own.iter().flat_map(|t| {
        let corners = surface.triangles[*t as usize].map(|p| surface.points[p as usize]);
        let pieces: Vec<_> = match spot {
            Some(spot) => spot.cut_out(corners).collect(),
            None => vec![corners],
        };
        pieces.into_iter().map(|piece| (piece.map(|p| sub(p, middle)), *t))
    });
    pieces.collect()
}

fn of_pieces(pieces: &[Piece], cx: &Context<'_>) -> Result<Option<Triangles>, JobError> {
    let (corners, numbers) = pieces.iter().copied().unzip();
    Triangles::new(corners, numbers, cx)
}

/// What the conditions keep solid and empty, seen from `middle`
pub fn zones(
    surface: &Surface,
    conditions: &[FaceCondition],
    middle: Vec3,
    cx: &Context<'_>,
) -> Result<Zones, JobError> {
    let largest = surface.points.as_flattened().iter().fold(0.0f64, |a, x| a.max(x.abs()));
    let mut zones = Zones {
        touching: 4.0 * SINGLE * largest,
        ..Zones::default()
    };
    for condition in conditions {
        let (condition, own, spot) = faces(condition);
        match condition {
            FaceCondition::Zone {
                depth, zone, straight, ..
            } => {
                let Some(triangles) = of_pieces(&pieces(surface, own, spot.as_ref(), middle), cx)? else {
                    continue;
                };
                let region = if *straight {
                    Region::straight(&triangles, *depth, largest, cx)?
                } else {
                    Region::Behind(Arc::new(triangles), *depth)
                };
                zones.add(region, *zone);
            }
            FaceCondition::ZoneIn { body, zone } => {
                zones.add(Region::Body(body.moved(scale(middle, -1.0))), *zone);
            }
            FaceCondition::ZoneInside { surface, zone } => {
                if let Some(triangles) = Triangles::closed(surface, middle, cx)? {
                    zones.add(Region::Inside(triangles), *zone);
                }
            }
            _ => {}
        }
    }
    Ok(zones)
}

/// What the struts of a part have to do, and the cubes of its result. The middle of the part is the origin of both.
pub(super) fn find(part: &Part<'_>, cx: &Context<'_>) -> Result<(Case, Solid, Vec3), JobError> {
    part.grid.check()?;
    if part.density.len() != part.grid.cells.iter().map(|c| c + 1).product::<usize>() {
        return bad("the density needs one value per node of the grid");
    }
    if !part.density.iter().all(|x| x.is_finite()) {
        return bad("a density is not a number");
    }
    check(part.conditions, part.together)?;
    let allowed = symmetries(part.surface, part.conditions, part.together, cx)?;
    let (min, max) = bounds(&part.surface.points);
    let middle = scale(add(min, max), 0.5);
    let corners = |t: u32| part.surface.triangles[t as usize].map(|p| sub(part.surface.points[p as usize], middle));
    let all = Triangles::new(
        (0..part.surface.triangles.len() as u32).map(corners).collect(),
        (0..part.surface.triangles.len() as u32).collect(),
        cx,
    )?;

    // Cubes as fine as the surface of the result is
    let extent = sub(max, min);
    let cell = part.grid.size.iter().fold(f64::INFINITY, |a, b| a.min(*b));
    let edges = |edge: f64| extent.map(|e| 2.0 * (0.5 * e / edge).ceil() + 4.0);
    let edge = if edges(0.5 * cell).iter().product::<f64>() > MOST {
        cell
    } else {
        0.5 * cell
    };
    let count = edges(edge).map(|n| n as usize);
    let origin = count.map(|n| -0.5 * edge * n as f64);
    let mut cubes = Cubes {
        count,
        kinds: try_vec(Kind::Empty, count.iter().product())?,
    };
    let layer = count[0] * count[1];
    let shape = Cubes { count, kinds: vec![] };
    let place = |n: usize| {
        let at = shape.place(n);
        [0, 1, 2].map(|d| origin[d] + edge * (at[d] as f64 + 0.5))
    };
    let mut planes = [false; 3];
    for (d, plane) in planes.iter_mut().enumerate() {
        let is_allowed = matches!(allowed[d], Allowed::ByAll | Allowed::Reversing | Allowed::ByEach);
        *plane = is_allowed && is_nearly_mirrored(part, middle, d, cx)?;
    }
    let is_border = |n: usize| (0..3).any(|d| shape.place(n)[d] == 0 || shape.place(n)[d] + 1 == count[d]);

    let largest = min.iter().chain(&max).fold(0.0f64, |a, x| a.max(x.abs()));
    let mut contacts: Vec<Contact> = vec![];
    let mut zones = zones(part.surface, part.conditions, middle, cx)?;
    for (n, condition) in part.conditions.iter().enumerate() {
        let (condition, own, spot) = faces(condition);
        let pieces = pieces(part.surface, own, spot.as_ref(), middle);
        let of_contact = match condition {
            FaceCondition::Bolt { .. } => {
                let all = by_hole(part, (own, spot.as_ref()), middle, &pieces, cx)?;
                all.into_iter().map(|(hole, own)| (Some(hole), own)).collect()
            }
            FaceCondition::Fixed { .. } | FaceCondition::Force { .. } | FaceCondition::ForceAt { .. } => {
                vec![(None, pieces)]
            }
            _ => vec![],
        };
        let hanging = if of_contact.is_empty() {
            Arc::default()
        } else {
            Arc::new(hanging_together(part.surface, own)?)
        };
        for (hole, pieces) in of_contact {
            let Some(triangles) = of_pieces(&pieces, cx)? else {
                continue;
            };
            let is_loaded = matches!(condition, FaceCondition::Force { .. } | FaceCondition::ForceAt { .. });
            let same = |c: &Contact| {
                let (_, triangles, there) = faces(&part.conditions[c.condition]);
                c.is_loaded == is_loaded && c.hole.is_none() && hole.is_none() && triangles == own && there == spot
            };
            let twin = contacts.iter().position(same);
            let area = pieces
                .iter()
                .map(|([a, b, c], _)| 0.5 * length(cross(sub(*b, *a), sub(*c, *a))))
                .sum();
            contacts.push(Contact {
                condition: n,
                triangles: Arc::new(triangles),
                area,
                is_loaded,
                hole,
                twin,
                pieces: hanging.clone(),
            });
        }
    }
    for d in (0..3).filter(|d| planes[*d]) {
        zones.mirror(d, 0.01 * edge, cx)?;
    }
    let Zones { solid, empty, touching } = zones;
    let is_in_part = |p: Vec3| all.as_ref().is_none_or(|all| all.contains(p));
    let is_open = |p: Vec3| is_in_part(p) && !empty.iter().any(|zone| zone.outside(p).0 <= 0.0);
    let is_dense = |p: Vec3| {
        let is_dense_at = |p: Vec3| sample(part, add(p, middle)) > part.level;
        // A layer of the result at a side of the part may have its nodes beyond that side.
        is_dense_at(p)
            || (0..6).any(|side| {
                let mut beside = p;
                beside[side / 2] += if side.is_multiple_of(2) { edge } else { -edge };
                is_dense_at(beside) && all.as_ref().is_some_and(|all| !all.contains(beside))
            })
    };
    by_layer(&mut cubes.kinds, layer, cx, |n| {
        let p = place(n);
        if is_border(n) || !is_open(p) {
            return Kind::Empty;
        }
        // The plate under a load is there even where the result has nothing.
        let touches = |loaded: bool| {
            contacts
                .iter()
                .any(|c| c.is_loaded == loaded && c.twin.is_none() && c.triangles.within(p, edge))
        };
        if solid.iter().any(|zone| zone.outside(p).0 <= 0.0) || touches(true) {
            Kind::Fixed
        } else if !is_dense(p) {
            Kind::Empty
        } else if touches(false) {
            Kind::Fixed
        } else {
            Kind::Solid
        }
    })?;
    for n in cubes.beside()? {
        let p = place(n);
        if sample(part, add(p, middle)) > FAINT * part.level && is_open(p) && !is_border(n) {
            cubes.kinds[n] = Kind::Solid;
        }
    }
    if cubes.kinds.iter().all(|k| *k == Kind::Empty) {
        return bad("nothing of the result is dense enough yet: let it compute longer");
    }

    let label = labels(&cubes)?;
    drop_loose(&mut cubes, cx)?;
    let groups = label.iter().map(|(_, l)| *l as usize + 1).max().unwrap_or(0);
    let mut found: Vec<Group> = (0..groups).map(|_| Group::new(contacts.len(), solid.len())).collect();
    for (done, (n, l)) in label.iter().enumerate() {
        if done.is_multiple_of(1024) {
            cx.check_cancelled()?;
        }
        let p = place(*n as usize);
        let group = &mut found[*l as usize];
        group.all.add(p);
        let mut stays = false;
        for (z, zone) in solid.iter().enumerate() {
            let is_within = zone.outside(p).0 <= 0.0;
            group.zones[z] |= is_within;
            stays |= is_within;
        }
        for (c, contact) in contacts.iter().enumerate().filter(|(_, c)| c.twin.is_none()) {
            let near = contact.triangles.near(p, edge);
            if !near.is_empty() {
                group.contacts[c].add(p);
                group.near.extend(near.into_iter().map(|t| (c, t)));
                stays |= contact.is_loaded;
            }
        }
        if stays {
            group.stays.add(p);
        }
    }
    for group in &mut found {
        for (c, contact) in contacts.iter().enumerate() {
            if let Some(twin) = contact.twin {
                group.contacts[c] = group.contacts[twin];
            }
        }
    }
    // On the computed side, or on the plane itself
    let is_kept = |group: &Group| (0..3).all(|d| !planes[d] || group.all.max[d] > 0.0);
    let kept: Vec<usize> = (0..groups).filter(|g| is_kept(&found[*g])).collect();
    let mut pads = vec![];
    let (mut at_pads, mut ends) = (vec![], vec![]);
    for g in &kept {
        let group = &found[*g];
        let on = [0, 1, 2].map(|d| planes[d] && group.all.min[d] < 0.0);
        let touched = (0..contacts.len()).filter(|c| group.contacts[*c].count > 0.0).collect();
        at_pads.push(group.sides(&contacts));
        let plates = contacts
            .iter()
            .enumerate()
            .filter(|(_, c)| c.is_loaded && c.twin.is_none());
        let own = plates.enumerate().filter(|(_, (c, _))| group.contacts[*c].count > 0.0);
        let own = own.map(|(plate, _)| solid.len() + plate);
        ends.push((0..solid.len()).filter(|z| group.zones[*z]).chain(own).collect());
        pads.push(Pad {
            center: on_planes(group.all.center(), on),
            on,
            held: group.held(part, &contacts, edge),
            faces: touched,
        });
    }
    // Of a face that empty zones cover partly, by the cubes at it
    let open_share = |c: usize, open: f64| -> Result<f64, JobError> {
        if empty.is_empty() {
            return Ok(1.0);
        }
        let whole = AtomicUsize::new(0);
        cx.pool.run(count[2], 1, &|k| {
            let own = (k * layer..(k + 1) * layer).map(place);
            let at_it = own.filter(|p| contacts[c].triangles.within(*p, edge) && is_in_part(*p));
            whole.fetch_add(at_it.count(), Relaxed);
        });
        cx.check_cancelled()?;
        Ok(open / whole.into_inner() as f64)
    };
    let forces = |load: usize| -> Result<Forces, JobError> {
        let (mut forces, mut body_force) = (vec![], [0.0; 3]);
        let is_named = |n: usize| part.together.iter().any(|load| load.contains(&n));
        let acts = |n: usize| part.together.get(load).is_none_or(|own| own.contains(&n));
        for (n, condition) in part.conditions.iter().enumerate() {
            match faces(condition).0 {
                FaceCondition::BodyForce { force } if acts(n) || !is_named(n) => body_force = add(body_force, *force),
                condition @ (FaceCondition::Force { force, .. } | FaceCondition::ForceAt { force, .. }) if acts(n) => {
                    let Some(c) = contacts.iter().position(|c| c.condition == n) else {
                        continue;
                    };
                    let mut all = Touch::default();
                    found.iter().for_each(|group| all.join(&group.contacts[c]));
                    let whole = all.count;
                    if whole == 0.0 {
                        return bad(format!(
                            "the result has nothing left of the faces that condition {} pulls at",
                            n + 1
                        ));
                    }
                    let (mut total, mut turn) = (*force, [0.0; 3]);
                    if let FaceCondition::Force { per: Per::Area, .. } = condition {
                        total = scale(total, contacts[c].area * open_share(c, whole)?);
                    }
                    if let FaceCondition::ForceAt { at, .. } = condition {
                        let arm = sub(sub(*at, middle), all.center());
                        // Each cube takes its share of the moment like a node of a mesh.
                        turn = turn_under(all.inertia(), cross(arm, total), &format!("condition {}", n + 1))?;
                    }
                    for (pad, g) in kept.iter().enumerate() {
                        let touch = &found[*g].contacts[c];
                        if touch.count > 0.0 {
                            let at = touch.center();
                            let turning = cross(turn, sub(at, all.center()));
                            let own = add(scale(total, touch.count / whole), scale(turning, touch.count));
                            let around = touch.inertia().map(|row| dot(row, turn));
                            let moment = add(cross(sub(at, pads[pad].center), own), around);
                            forces.push((pad, own, moment));
                        }
                    }
                }
                _ => {}
            }
        }
        // The weight of the struts counts with these.
        for (pad, g) in kept.iter().enumerate() {
            let stays = &found[*g].stays;
            if stays.count > 0.0 && body_force != [0.0; 3] {
                let own = scale(body_force, stays.count * powi(edge, 3));
                forces.push((pad, own, cross(sub(stays.center(), pads[pad].center), own)));
            }
        }
        Ok((forces, body_force))
    };
    let chosen: Vec<_> = (0..3).filter(|d| planes[*d]).collect();
    let turned = images(
        part.surface,
        part.conditions,
        part.together,
        &chosen.iter().map(|d| turns()[*d]).collect::<Vec<_>>(),
        true,
        cx,
    )?;
    let young = part.material.young;
    let mut loads = vec![];
    for (load, images) in turned.iter().enumerate() {
        let (forces, body_force) = forces(load)?;
        let reversed = chosen
            .iter()
            .zip(images)
            .filter(|(_, image)| image.loads == Some(Loads::Reversed));
        loads.push(Load {
            kind: reversed.map(|(d, _)| 1 << d).sum(),
            forces: forces
                .into_iter()
                .map(|(pad, f, m)| (pad, scale(f, 1.0 / young), scale(m, 1.0 / young)))
                .collect(),
            body_force: scale(body_force, 1.0 / young),
        });
    }
    if !pads.iter().any(|pad| pad.held.contains(&true)) {
        return bad("the result touches none of its supports");
    }
    let pad_of = label
        .into_iter()
        .map(|(n, l)| (n, kept.iter().position(|g| *g == l as usize)))
        .collect();
    let (mut plates, mut touched) = (vec![], vec![]);
    for contact in contacts {
        if contact.is_loaded && contact.twin.is_none() {
            plates.push(Plate::new(contact.triangles.clone(), part.plate, largest, cx)?);
        }
        touched.push((contact.triangles, contact.is_loaded));
    }
    let case = Case {
        planes,
        pads,
        loads,
        poisson: part.material.poisson,
        space: Space {
            at_pads,
            ends,
            empty,
            touching,
            grace: part.plate,
            solid,
            plates,
            faces: touched,
            inner_edges: all.as_ref().map_or(vec![], inner_edges),
            free: Free::default(),
            part: all,
        },
    };
    Ok((
        case,
        Solid {
            cubes,
            edge,
            origin,
            pad_of,
        },
        middle,
    ))
}

/// With the coordinates that lie in planes of symmetry exactly there
pub(super) fn on_planes(p: Vec3, on: [bool; 3]) -> Vec3 {
    [0, 1, 2].map(|d| if on[d] { 0.0 } else { p[d] })
}

/// Whether nearly all of the result has something solid where its image across the middle is, or beside it
fn is_nearly_mirrored(part: &Part<'_>, middle: Vec3, d: usize, cx: &Context<'_>) -> Result<bool, JobError> {
    let Grid { cells, size, origin } = part.grid;
    let [x, y, z] = cells.map(|c| c + 1);
    let (solid, there) = (AtomicUsize::new(0), AtomicUsize::new(0));
    let is_solid = |p: Vec3| sample(part, p) > part.level;
    cx.pool.run(z, 1, &|k| {
        let (mut own, mut both) = (0, 0);
        for n in 0..x * y {
            if f64::from(part.density[k * x * y + n]) <= part.level {
                continue;
            }
            let at = [n % x, n / x, k];
            let mut image = [0, 1, 2].map(|d| origin[d] + size[d] * at[d] as f64);
            image[d] = 2.0 * middle[d] - image[d];
            let is_beside = |side: usize| {
                let mut p = image;
                p[side / 2] += if side.is_multiple_of(2) {
                    size[side / 2]
                } else {
                    -size[side / 2]
                };
                is_solid(p)
            };
            own += 1;
            both += usize::from(is_solid(image) || (0..6).any(is_beside));
        }
        solid.fetch_add(own, Relaxed);
        there.fetch_add(both, Relaxed);
    });
    cx.check_cancelled()?;
    Ok(there.into_inner() as f64 >= MIRRORED * solid.into_inner() as f64)
}

#[cfg(test)]
mod tests {
    use super::*;
    use topo_core::job::CancelWord;
    use topo_core::pool::NativePool;

    /// A table 8 x 4 x 4 whose top takes the load at its two ends only
    #[test]
    fn a_force_beside_its_faces_keeps_its_moment() {
        let corners = |n: u32| {
            [
                [0.0, 1.0, 7.0, 8.0][n as usize % 4],
                f64::from(n / 4 % 2 * 4),
                f64::from(n / 8 * 4),
            ]
        };
        let mut triangles = vec![];
        let mut side = |[a, b, c, d]: [u32; 4]| triangles.extend([[a, b, c], [a, c, d]]);
        (0..3).for_each(|n| side([8 + n, 9 + n, 13 + n, 12 + n]));
        (0..3).for_each(|n| side([n, 4 + n, 5 + n, 1 + n]));
        (0..3).for_each(|n| side([n, 1 + n, 9 + n, 8 + n]));
        (0..3).for_each(|n| side([4 + n, 12 + n, 13 + n, 5 + n]));
        side([0, 8, 12, 4]);
        side([3, 7, 15, 11]);
        let surface = Surface {
            points: (0..16).map(corners).collect(),
            triangles,
        };
        let (force, at) = ([1.0, -2.0, 3.0], [11.0, 5.0, 9.0]);
        let conditions = [
            FaceCondition::Fixed {
                triangles: (6..12).collect(),
                components: [true; 3],
            },
            FaceCondition::ForceAt {
                triangles: vec![0, 1, 4, 5],
                force,
                at,
            },
        ];
        let grid = Grid {
            cells: [16, 8, 8],
            size: [0.5; 3],
            origin: [0.0; 3],
        };
        let part = Part {
            surface: &surface,
            conditions: &conditions,
            together: &[],
            grid: &grid,
            density: &vec![1.0; 17 * 9 * 9],
            level: 0.5,
            plate: 0.5,
            material: Material {
                young: 2.0,
                poisson: 0.3,
            },
        };
        let (pool, cancel) = (NativePool::new(1).unwrap(), CancelWord::new());
        let cx = Context {
            pool: &pool,
            cancel: &cancel,
            id: 1,
        };
        let (case, _, middle) = find(&part, &cx).unwrap();
        let on = &case.loads[0].forces;
        assert_eq!(on.len(), 2);
        let whole = on.iter().fold([0.0; 3], |sum, (_, f, _)| add(sum, *f));
        let about = on.iter().fold([0.0; 3], |sum, (pad, f, m)| {
            let arm = sub(add(case.pads[*pad].center, middle), at);
            add(sum, add(*m, cross(arm, *f)))
        });
        assert!(length(sub(scale(whole, 2.0), force)) < 1e-12, "{whole:?}");
        assert!(length(about) < 1e-10, "{about:?}");
    }
}
