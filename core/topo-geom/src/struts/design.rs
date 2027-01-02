//! From the struts of a result to a part that holds: sizing, a search for better struts, and what a calculation of the solid teaches.

use super::exact::Exact;
use super::form::{Form, in_order};
use super::frame::Layout;
use super::read::{Struts, from_line, keep_used_pads};
use super::search::Search;
use super::shape::{ROUND, Rod, THROAT};
use super::size::{Effort, KEPT, Settings, Sized, size};
use super::solid::{FAR, rods, shape, solid, to_kept};
use super::space::Space;
use crate::Surface;
use crate::scan::bad;
use crate::vector::{Vec3, length, sub};
use std::sync::Mutex;
use topo_core::job::{Context, Job, JobError, Status};

const FIRST: Effort = Effort {
    iterations: 150,
    rounds: 3,
    reach: 1.5,
    step: 0.15,
    hopeless: f64::INFINITY,
};
/// After a calculation of the solid joints only move a little, or its stress would say nothing about the next one.
const AGAIN: Effort = Effort {
    iterations: 40,
    rounds: 2,
    reach: 0.1,
    step: 0.05,
    hopeless: f64::INFINITY,
};
/// Searches beside each other. The result must not depend on the number of threads, so this does not either.
const SEARCHES: usize = 8;
const TRIES: usize = 60;

/// How often the part is calculated at most
const ROUNDS: usize = 8;
/// Size of the cells to calculate with, in diameters of the thinnest strut. Where no mesh fits, they become smaller. The next part begins
/// with the size that fitted, unless that is less than this share of the usual one: each try takes longer then.
const CELL: f64 = 1.0 / 3.0;
const SMALL: f64 = 0.75;
/// A joint gets at most so many times as thick as its thickest strut.
const THICKEST: f64 = 1.9;
/// What changes of the joints aim at, in allowed stresses. The stress at a single place scatters by some percent from mesh to mesh, so
/// each round aims lower by this factor.
const GOAL: f64 = 0.96;
const LOWER: f64 = 0.985;
/// When a joint is thicker than it has to be
const IDLE: f64 = 0.85;
/// By this share the stress is higher than calculated where the surface is bent inwards with a radius of one cell, and the less the wider it is. Measured
/// in a bracket, see `docs/architecture/struts.md`.
const PER_CELL: f64 = 0.5;
/// How far from an empty zone that cuts a strut, or from what is free at an edge, the stress is that of a round edge, in its radii
const AT_EDGE: f64 = 0.25;
/// At most so many times struts get new sizes because the inner edges became more or less round, until that changes by less than this share.
const SETTLE: usize = 4;
const SETTLED: f64 = 0.05;
/// How far zones go on beyond the part in what a CAD file is made of, farther than the thickest joint reaches, in diameters of the thinnest strut. Where
/// a joint went around their end, no smooth face would fit.
const BEYOND: f64 = 1.0;
/// A zone that sticks out of another one by less than this changes nothing there.
const HIDDEN: f64 = 0.005;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Wanted {
    /// The least diameter
    pub least: f64,
    /// Allowed stress
    pub stress: f64,
    /// Times a load may grow before the part buckles
    pub buckling: f64,
    /// Whether other struts are looked for. Without, those there are only get their thickness and the best places of their joints.
    pub search: bool,
}

enum Stage {
    First,
    Search(Vec<Mutex<Search>>, usize),
    Done,
}

/// The design so far, in the computed share
pub struct Design {
    pub struts: Struts,
    wanted: Wanted,
    settings: Settings,
    now: Option<Sized>,
    /// For each joint, how many times as thick as its thickest strut it is
    pub thicker: Vec<f64>,
    stage: Stage,
    /// Volume and stress of the best calculated part
    best: Option<(f64, f64)>,
    rounds: usize,
    /// Of the cells to begin with, like [`CELL`]
    cell: f64,
}

/// What the bars have, without the joints
#[derive(Clone, Debug, PartialEq)]
pub struct Found {
    pub volume: f64,
    /// Of the worst load
    pub buckling: f64,
    /// Whether that is as high as asked for
    pub stable: bool,
    /// Whether nothing of a strut is cut off at the sides of the part or at its empty zones
    pub inside: bool,
}

/// Of the calculated part
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Learned {
    /// The highest away from supports and from what was solid before
    pub stress: f64,
    /// Whether that is allowed
    pub holds: bool,
    /// Whether this part is the best so far
    pub is_best: bool,
    /// Whether another one is not worth its time
    pub is_enough: bool,
}

impl Wanted {
    pub fn check(&self) -> Result<(), JobError> {
        let all = [self.least, self.stress, self.buckling];
        if !all.iter().all(|x| x.is_finite() && *x > 0.0) {
            return bad("the least thickness, the stress and the buckling factor have to be above zero");
        }
        Ok(())
    }
}

impl Design {
    pub fn new(mut struts: Struts, wanted: Wanted) -> Result<Self, JobError> {
        wanted.check()?;
        keep_used_pads(&mut struts.layout, &mut struts.case)?;
        let settings = Settings::new(&struts.layout, wanted.least, 1.0, wanted.buckling);
        Ok(Self {
            struts,
            wanted,
            settings,
            now: None,
            thicker: vec![],
            stage: Stage::First,
            best: None,
            rounds: 0,
            cell: CELL,
        })
    }

    pub fn layout(&self) -> &Layout {
        self.now.as_ref().map_or(&self.struts.layout, |now| &now.layout)
    }

    pub fn fraction(&self) -> f64 {
        match &self.stage {
            Stage::First => 0.0,
            Stage::Search(_, tried) => 0.05 + 0.95 * *tried as f64 / TRIES as f64,
            Stage::Done => 1.0,
        }
    }

    pub fn found(&self) -> Option<Found> {
        let now = self.now.as_ref()?;
        let buckling = now.buckling.iter().fold(f64::INFINITY, |a, b| a.min(*b));
        let Layout {
            joints,
            pads,
            bars,
            diameters,
            ..
        } = &now.layout;
        let space = &self.struts.case.space;
        let inside = bars.iter().zip(diameters).all(|([a, b], d)| {
            let (room, _) = space.around(joints[*a], joints[*b], [pads[*a], pads[*b]], *d);
            0.5 * d - room < KEPT * self.settings.thick
        });
        Some(Found {
            volume: now.volume,
            buckling,
            stable: buckling > (1.0 - KEPT) * self.wanted.buckling,
            inside,
        })
    }

    /// Ends the search with the best struts so far.
    pub fn stop(&mut self) {
        if let Stage::Search(_, tried) = &mut self.stage {
            *tried = TRIES;
        }
    }

    fn first(&mut self, cx: &Context<'_>) -> Result<Stage, JobError> {
        let Self {
            struts,
            settings,
            wanted,
            ..
        } = self;
        struts.case.round_inner_edges(THROAT * wanted.least, cx)?;
        let case = &struts.case;
        let loose = || JobError::BadInput("the struts do not hold each other: one more is needed".into());
        // The case is in units of Young's modulus.
        settings.stress = wanted.stress / struts.young;
        if !settings.fit(case, &mut struts.layout) {
            return Err(loose());
        }
        let even = vec![1.0; struts.layout.bars.len()];
        let first = size(case, &struts.layout, &even, settings, FIRST, cx);
        cx.check_cancelled()?;
        let first = first.ok_or_else(loose)?;
        // Now that it is known, all designs are compared with it.
        settings.volume = first.volume;
        let first = size(case, &first.layout, &even, settings, FIRST, cx);
        cx.check_cancelled()?;
        let first = first.ok_or_else(loose)?;
        if !self.wanted.search {
            return self.finish(first, cx).map(|()| Stage::Done);
        }
        let searches = (0..SEARCHES as u64)
            .map(|n| Mutex::new(Search::new(first.clone(), n)))
            .collect();
        self.now = Some(first);
        Ok(Stage::Search(searches, 0))
    }

    fn bests(searches: &mut [Mutex<Search>]) -> Vec<Sized> {
        let mut all: Vec<Sized> = searches
            .iter_mut()
            .filter_map(|s| Some(s.get_mut().ok()?.best.clone()))
            .collect();
        all.sort_by(Sized::order);
        all
    }

    fn finish(&mut self, best: Sized, cx: &Context<'_>) -> Result<(), JobError> {
        let last = size(&self.struts.case, &best.layout, &best.shares, &self.settings, FIRST, cx);
        cx.check_cancelled()?;
        let best = last.filter(|last| last.order(&best).is_le()).unwrap_or(best);
        self.thicker = vec![1.0; best.layout.joints.len()];
        self.now = Some(best);
        self.settle(FIRST, cx)
    }

    /// How round inner edges become depends on the thinnest strut, and the struts on what is left free there. The last sizes always belong to what is free.
    fn settle(&mut self, effort: Effort, cx: &Context<'_>) -> Result<(), JobError> {
        for _ in 0..SETTLE {
            let round = THROAT * self.thinnest();
            let case = &mut self.struts.case;
            if case.space.inner_edges.is_empty() || (round / case.space.free.round - 1.0).abs() < SETTLED {
                break;
            }
            let was_sharp = case.space.free.zones.is_empty();
            case.round_inner_edges(round, cx)?;
            if was_sharp && case.space.free.zones.is_empty() {
                break;
            }
            if let Some(now) = &mut self.now
                && let Some(next) = size(&self.struts.case, &now.layout, &now.shares, &self.settings, effort, cx)
            {
                *now = next;
            }
            cx.check_cancelled()?;
        }
        Ok(())
    }

    /// The smooth solid in the place of the part, not cut with it yet
    pub fn solid(&self, cx: &Context<'_>) -> Result<Surface, JobError> {
        let mut surface = solid(&self.struts.case, self.layout(), &self.thicker, cx)?;
        let middle = self.struts.middle;
        surface
            .points
            .iter_mut()
            .for_each(|p| (0..3).for_each(|d| p[d] += middle[d]));
        Ok(surface)
    }

    /// What [`Self::solid`] is made of, if its zones have exact faces
    pub fn form(&self) -> Option<Form> {
        let case = &self.struts.case;
        let Space {
            part,
            solid,
            empty,
            plates,
            ..
        } = &case.space;
        let off = case.space.touching.max(1e-3 * self.thinnest());
        let rods = rods(case, self.layout(), &self.thicker);
        let widest = rods.iter().map(Rod::widest).fold(0.0, f64::max);
        let beyond = widest + BEYOND * self.thinnest();
        let mut zones = in_order(solid, empty, part.as_ref(), off, beyond)?;
        zones.resize(zones.len().max(1), vec![]);
        for plate in plates {
            zones[0].extend(Exact::of(&plate.region, part.as_ref(), beyond)?);
        }
        // Cut out of the struts before anything that stays solid is joined with them
        zones.splice(0..0, [vec![], case.space.free.zones.clone()]);
        let form = Form {
            middle: self.struts.middle,
            planes: case.planes,
            struts: self.layout().bars.len(),
            rods,
            zones: zones
                .into_iter()
                .map(|zones| Exact::without_hidden(zones, HIDDEN * self.thinnest()))
                .collect(),
        };
        Some(form.through(part.as_ref()))
    }

    /// Diameter of the thinnest strut, which decides how finely the part is cut and calculated
    pub fn thinnest(&self) -> f64 {
        let all = self.layout().diameters.iter();
        all.fold(f64::INFINITY, |a, b| a.min(*b)).max(self.wanted.least)
    }

    /// Size of the cells to calculate the part with
    pub fn cell(&self) -> f64 {
        self.thinnest() * self.cell
    }

    /// In the place of [`Self::learn`] after a part that could not be calculated: no mesh fits it, often for a single place. One with
    /// joints that are a little thicker is another part. False if that is not worth its time.
    pub fn vary(&mut self) -> bool {
        let is_other = self.cell != CELL || self.thicker.iter().any(|t| *t < THICKEST);
        self.thicker.iter_mut().for_each(|t| *t = (*t * 1.05).min(THICKEST));
        self.cell = CELL;
        self.rounds += 1;
        is_other && self.rounds < ROUNDS
    }

    /// Makes joints and struts thicker where the calculated stress at points of the part is too high, and joints thinner where it need
    /// not be. Right beside supports the stress depends on the mesh, and what stays solid is not ours: neither counts. `cell`: the size
    /// of the cells that fitted.
    pub fn learn(
        &mut self,
        volume: f64,
        cell: f64,
        points: &[Vec3],
        stress: &[f64],
        cx: &Context<'_>,
    ) -> Result<Learned, JobError> {
        let thinnest = self.thinnest();
        let fitted = cell / thinnest;
        self.cell = if fitted < SMALL * CELL { CELL } else { fitted };
        let Some(now) = &mut self.now else {
            return bad("the struts have no size yet");
        };
        let case = &mut self.struts.case;
        let layout = &now.layout;
        let shape = shape(case, layout, &self.thicker);
        let boxes = shape.boxes(FAR * ROUND * thinnest);
        let mut radii = vec![0.0f64; layout.joints.len()];
        for (bar, d) in layout.bars.iter().zip(&layout.diameters) {
            bar.iter().for_each(|j| radii[*j] = radii[*j].max(0.5 * d));
        }
        // The highest at each joint and along each bar between them, in allowed stresses
        let (mut at_joint, mut along) = (vec![0.0f64; radii.len()], vec![0.0f64; layout.bars.len()]);
        let mut highest = 0.0f64;
        let mut on_plate = vec![0.0f64; case.space.plates.len()];
        let holding = case.pads.iter().filter(|pad| pad.held.contains(&true));
        let held = holding.flat_map(|pad| &pad.faces).map(|f| &case.space.faces[*f]);
        let held: Vec<_> = held
            .filter(|(_, is_loaded)| !is_loaded)
            .map(|(face, _)| face.clone())
            .collect();
        let round = THROAT * thinnest;
        let at_most = 1.0 + PER_CELL * cell / round;
        let margin = 0.5 * layout.diameters.iter().fold(0.0f64, |a, b| a.max(*b));
        for (p, stress) in points.iter().zip(stress) {
            if at_most * stress < 0.5 * self.wanted.stress && at_most * stress <= highest {
                continue;
            }
            // The struts, supports and loads of the share stand for their images.
            let p = case.folded(sub(*p, self.struts.middle));
            let space = &case.space;
            if space.solid.iter().any(|zone| zone.outside(p).0 < 0.1 * margin)
                || held.iter().any(|face| face.within(p, margin))
            {
                continue;
            }
            let is_cut = space.empty.iter().any(|zone| zone.outside(p).0 < AT_EDGE * round);
            let stress = if is_cut || space.free.outside(p, &[], AT_EDGE * round).is_some() {
                at_most * stress
            } else {
                let bent = shape.bent_inwards(p, &|p| to_kept(case, p).0, &boxes);
                stress * (1.0 + PER_CELL * cell * bent).min(at_most)
            };
            let used = stress / self.wanted.stress;
            highest = highest.max(stress);
            if used < 0.5 {
                continue;
            }
            for (on, plate) in on_plate.iter_mut().zip(&space.plates) {
                if plate.region.outside(p).0 < 0.1 * margin {
                    *on = on.max(used);
                }
            }
            let joints = (0..radii.len()).map(|j| (length(sub(p, layout.joints[j])) / (radii[j] * self.thicker[j]), j));
            let nearest = joints.fold((f64::INFINITY, 0), |a, b| if b.0 < a.0 { b } else { a });
            if nearest.0 < 2.5 {
                at_joint[nearest.1] = at_joint[nearest.1].max(used);
                continue;
            }
            let bars = (0..along.len()).map(|b| {
                let [from, to] = layout.bars[b].map(|j| layout.joints[j]);
                (from_line(p, from, to).0 - 0.5 * layout.diameters[b], b)
            });
            let nearest = bars.fold((f64::INFINITY, 0), |a, b| if b.0 < a.0 { b } else { a });
            along[nearest.1] = along[nearest.1].max(used);
        }
        let holds = highest <= self.wanted.stress;
        let goal = GOAL * (0..self.rounds).fold(1.0, |goal, _| goal * LOWER);
        let plates = &case.space.plates;
        let deeper = plates.iter().map(|plate| {
            // Like the images of its pieces in the share, which may belong to other plates
            let at: Vec<Vec3> = plate.region.places().into_iter().map(|p| case.folded(p)).collect();
            let same = plates.iter().zip(&on_plate);
            let same = same.filter(|(other, _)| at.iter().any(|p| other.triangles.within(*p, 0.5 * plate.depth)));
            let used = same.fold(0.0f64, |a, (_, used)| a.max(*used));
            plate.depth * (used / goal).sqrt().clamp(1.0, 1.3)
        });
        let deeper: Vec<f64> = deeper.collect();
        for (plate, deeper) in case.space.plates.iter_mut().zip(deeper) {
            if deeper > plate.depth {
                plate.deepen(deeper, cx)?;
            }
        }
        for (j, used) in at_joint.iter().enumerate() {
            if *used > goal {
                // The stress of a bent joint falls with the third power of its thickness, that of a pulled one with the second.
                let wanted = self.thicker[j].max(1.05) * (used / goal).sqrt().min(1.4);
                self.thicker[j] = wanted.min(THICKEST);
                if wanted > THICKEST {
                    for b in (0..along.len()).filter(|b| layout.bars[*b].contains(&j)) {
                        along[b] = along[b].max(*used);
                    }
                }
            } else if holds && *used < IDLE {
                self.thicker[j] = (self.thicker[j] * 0.93).max(1.0);
            }
        }
        for (share, used) in now.shares.iter_mut().zip(&along) {
            if *used > goal {
                *share *= (goal / used).max(0.7);
            }
        }
        let allowed = self.wanted.stress;
        let is_best = self
            .best
            .is_none_or(|(before, stress)| match (holds, stress <= allowed) {
                (true, true) => volume < before,
                (false, false) => highest < stress,
                (holds, _) => holds,
            });
        self.rounds += 1;
        // Once one holds, the next shows whether less does too.
        let held_before = self
            .best
            .is_some_and(|(before, stress)| stress <= allowed && volume > 0.99 * before);
        let learned = Learned {
            stress: highest,
            holds,
            is_best,
            is_enough: held_before || self.rounds >= ROUNDS,
        };
        if is_best {
            self.best = Some((volume, highest));
        }
        if learned.is_enough {
            return Ok(learned);
        }
        if let Some(next) = size(case, &now.layout, &now.shares, &self.settings, AGAIN, cx) {
            *now = next;
        }
        cx.check_cancelled()?;
        self.settle(AGAIN, cx)?;
        Ok(learned)
    }
}

impl Job for Design {
    fn step(&mut self, cx: &Context<'_>) -> Result<Status, JobError> {
        cx.check_cancelled()?;
        self.stage = match std::mem::replace(&mut self.stage, Stage::Done) {
            Stage::First => self.first(cx)?,
            Stage::Search(mut searches, tried) if tried >= TRIES => {
                let best = Self::bests(&mut searches).into_iter().next();
                if let Some(best) = best {
                    self.finish(best, cx)?;
                }
                Stage::Done
            }
            Stage::Search(mut searches, tried) => {
                let (case, settings) = (&self.struts.case, &self.settings);
                cx.pool.run(SEARCHES, 1, &|n| {
                    if let Ok(mut search) = searches[n].lock() {
                        search.step(case, settings, tried as f64 / TRIES as f64, cx);
                    }
                });
                cx.check_cancelled()?;
                let bests = Self::bests(&mut searches);
                if tried + 1 == TRIES / 2 || tried + 1 == 3 * TRIES / 4 {
                    // The worse half goes on from the better one.
                    let limit = &bests[SEARCHES / 2 - 1];
                    let behind = searches
                        .iter_mut()
                        .filter_map(|s| s.get_mut().ok())
                        .filter(|s| s.best.order(limit).is_gt());
                    behind.zip(&bests).for_each(|(search, best)| search.follow(best));
                }
                self.now = bests.into_iter().next().or(self.now.take());
                Stage::Search(searches, tried + 1)
            }
            Stage::Done => Stage::Done,
        };
        Ok(match self.stage {
            Stage::Done => Status::Done,
            _ => Status::Running,
        })
    }
}
