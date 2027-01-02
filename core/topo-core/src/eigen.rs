//! The largest values of a part and the movements that belong to them, from what forces do to it: G u = value · (K - D) u, with the stiffness K.
//! - Vibrations: G are the masses, there is no D, and 1 / value is ω².
//! - Buckling: G u are the forces of the stress under the load on the part moved by u, D u those that the cells need too much, and 1 / value is the
//!   factor for the load. Values below 0 are of the opposite load.
//!
//! Written from Y. Saad, "Numerical Methods for Large Eigenvalue Problems", 2nd ed., SIAM 2011: the method of Davidson (algorithm 8.1), here
//! with about K⁻¹ in front of what is still wrong, several vectors at a time and in the inner product of K. With exact solutions it finds what
//! the method of Lanczos does. It needs none, and a single step of the solver for each force is the fastest: what that makes is the exact
//! movement under the forces without those left over, so K u is known all the same, and nothing wrong gets into the values. Only the way to them
//! is a little longer.
//!
//! Few vectors are kept (A. Stathopoulos, "Nearly optimal preconditioned methods for Hermitian eigenproblems under limited memory. Part I", SIAM
//! J. Sci. Comput. 29 (2007), 481-514): each has as many values as all displacements.
//!
//! Of a symmetric part a share is enough. Its movements are of several kinds, each kept or reversed at each of the planes, and neither K nor G
//! joins two kinds. One search goes through all of them, so that only the largest values of the whole part are made exact, not those of each kind.
//!
//! All vectors are in double precision: a movement without its share of all others is small, and with less precision its forces no longer
//! belong to it. On slender struts that put values up to 20 % off.

#[cfg(test)]
mod tests;
mod vectors;

use crate::job::{Context, JobError, try_vec};
use crate::opt::Rough;
use crate::pool::Pool;
use crate::vector::{change, dot};
use vectors::{add, combine, empty, products, replace};

/// Vectors that are asked for together. Two struts that are alike, or vibrations of the same frequency, as of a square rod, need as many.
const BLOCK: usize = 3;
const MOST_ROUNDS: usize = 300;
/// Without an exact movement after so many rounds, something may be wrong with the part. Most searches are over by then.
const DOUBTFUL: usize = 30;
/// What is still wrong with a movement, relative to its value: that is off by less, by about the square of this without close neighbors. Of
/// many values within a few percent of each other more could take a mixture for one of them.
pub const EXACT: f64 = 0.003;
/// For the solver: a single step for each force, which misses up to half of the movement. To solve for a tenth takes two to five times as long in
/// all, as the search makes up for what is missing with hardly more forces.
const AT_ONCE: f64 = 1.0;
/// A movement whose value is below another one by so many times what is wrong with it does not come before that any more. Of 6000 symmetric
/// rows of masses as in the tests, 2 left out a movement in 4, and 6 in none.
const FAR: f64 = 6.0;
/// So many movements of each kind are made exact, or known to be below, behind those that are found. With only one of them, 5 of 6000 rows
/// with a few heavy masses ended with a movement instead of another one whose value is 1 % larger; that costs a tenth fewer forces.
const LOOKED_AT: usize = 2;
/// A value that grows by more than this, relative to itself, is not that of the same movement: what was wrong with an exact one is less.
const NEW: f64 = 1e-4;
/// So many rounds go on after a second beginning, for what stands behind the movements found and may come before them once it is exact.
const MORE_ROUNDS: usize = 10;
/// One this close below the least that is wanted may be that one, but for rounding.
const ALIKE: f64 = 0.999;
const NOTHING: f64 = 1e-10;
/// Of a direction this much has to be left, beside others, for it to count.
const ALONG: f64 = 1e-6;

/// A symmetric matrix as rows. Its values, the largest first, each with its vector (Jacobi).
pub fn eigen(matrix: &[Vec<f64>]) -> Vec<(f64, Vec<f64>)> {
    let n = matrix.len();
    let mut a = matrix.to_vec();
    let mut v: Vec<Vec<f64>> = (0..n)
        .map(|i| (0..n).map(|j| f64::from(u8::from(i == j))).collect())
        .collect();
    let size = a.iter().flatten().map(|x| x * x).sum::<f64>().sqrt();
    for _ in 0..50 {
        let rest: f64 = (0..n).flat_map(|p| a[p][p + 1..].iter()).map(|x| x * x).sum();
        if rest.sqrt() <= 1e-15 * size {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                let off = a[p][q];
                if off == 0.0 {
                    continue;
                }
                let half = (a[q][q] - a[p][p]) / (2.0 * off);
                let tan = if half < 0.0 { -1.0 } else { 1.0 } / (half.abs() + (1.0 + half * half).sqrt());
                let cos = 1.0 / (1.0 + tan * tan).sqrt();
                let sin = tan * cos;
                for row in &mut a {
                    (row[p], row[q]) = (cos * row[p] - sin * row[q], sin * row[p] + cos * row[q]);
                }
                for m in [&mut a, &mut v] {
                    for k in 0..n {
                        (m[p][k], m[q][k]) = (cos * m[p][k] - sin * m[q][k], sin * m[p][k] + cos * m[q][k]);
                    }
                }
            }
        }
    }
    let mut all: Vec<(f64, Vec<f64>)> = v.into_iter().enumerate().map(|(i, v)| (a[i][i], v)).collect();
    all.sort_by(|a, b| b.0.total_cmp(&a.0));
    all
}

/// What the search asks for, with three values per node each
pub trait Part {
    /// Of how many kinds the movements are that have nothing to do with each other. They count from 0.
    fn kinds(&self) -> usize {
        1
    }
    /// The movement under a force of this kind without what is left of it, of which about `tolerance` may be missing
    fn displace(&mut self, cx: &Context<'_>, kind: usize, force: &[f64], tolerance: f64) -> Result<Rough, JobError>;
    /// G u
    fn forces(&self, cx: &Context<'_>, kind: usize, u: &[f64]) -> Result<Vec<f64>, JobError>;
    /// D u, for all movements or none
    fn excess(&self, _: &Context<'_>, _kind: usize, _u: &[f64]) -> Result<Option<Vec<f64>>, JobError> {
        Ok(None)
    }
}

/// With its kind
pub type Start = (usize, Vec<f64>);

/// A movement of a part that is nearly the same
pub struct Known {
    pub kind: usize,
    pub movement: Vec<f64>,
    /// K times the movement, with the stiffness of this part
    pub held: Vec<f64>,
}

#[derive(Clone, Debug)]
pub struct Found {
    pub value: f64,
    pub kind: usize,
    pub shape: Vec<f64>,
}

impl Found {
    /// Always in the same of both directions: the farthest place moves up its longest axis, by 1 in all.
    pub fn by_1(mut self) -> Self {
        let squared = |u: &[f64; 3]| u.iter().map(|x| x * x).sum::<f64>();
        let (mut farthest, mut way) = ([0.0; 3], 0.0);
        for u in self.shape.as_chunks::<3>().0 {
            if squared(u) > way {
                (farthest, way) = (*u, squared(u));
            }
        }
        let main = farthest
            .into_iter()
            .fold(0.0, |most: f64, x| if x.abs() > most.abs() { x } else { most });
        if way > 0.0 {
            let by = main.signum() / way.sqrt();
            self.shape.iter_mut().for_each(|x| *x *= by);
        }
        self
    }
}

/// A movement of one kind, as made of the vectors of this kind
struct Movement {
    value: f64,
    kind: usize,
    /// Of each vector; there can be more by now, of which it has nothing.
    shares: Vec<f64>,
}

/// Of those from `from` on, the next ones of this kind that are looked at
fn next_of(best: &[Movement], from: usize, kind: usize) -> impl Iterator<Item = usize> {
    (from..best.len())
        .filter(move |i| best[*i].kind == kind)
        .take(LOOKED_AT)
}

/// What the forces asked for are to make exact
struct Wrong {
    /// All that the vectors make, the largest value first
    best: Vec<Movement>,
    /// Which of them were exact, or known not to count, before
    settled: Vec<bool>,
    /// Which of `best` each of the forces belongs to
    asked: Vec<usize>,
}

pub struct Search {
    wanted: usize,
    /// No value below this is wanted.
    least: f64,
    /// [`EXACT`] or as from [`Search::rough`]
    exact: f64,
    /// As from [`Search::rough`]
    counts: Option<fn(f64) -> f64>,
    kinds: Vec<Kind>,
    /// Whether another movement may have been left out of those that the search began with
    looks: bool,
    asked: Vec<Start>,
    /// What each of them does, once it is known
    moved: Vec<Option<Rough>>,
    /// That of the force solved for last: another one costs the solver some work.
    last: usize,
    wrong: Option<Wrong>,
    /// What was asked for in the round before
    before: Vec<Movement>,
    rounds: usize,
    /// As from [`Search::among_many`]
    among_many: bool,
    /// The round of the second beginning
    again: Option<usize>,
    open: Option<f64>,
}

/// What is known of the movements of one kind
#[derive(Default)]
struct Kind {
    /// `vectors[i]` · `held[j]` is 1 for i = j, otherwise 0.
    vectors: Vec<Vec<f64>>,
    /// K times each
    held: Vec<Vec<f64>>,
    /// `vectors[i]` · G `vectors[j]`
    matrix: Vec<Vec<f64>>,
    /// The same with D; empty without one
    excess: Vec<Vec<f64>>,
}

/// A symmetric matrix between sums of its rows and columns with these shares
fn between(shares: &[Vec<f64>], matrix: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let times = |row: &[f64], x: &[f64]| row.iter().zip(x).map(|(a, b)| a * b).sum::<f64>();
    let images: Vec<Vec<f64>> = shares
        .iter()
        .map(|x| matrix.iter().map(|row| times(row, x)).collect())
        .collect();
    shares
        .iter()
        .map(|x| images.iter().map(|image| times(image, x)).collect())
        .collect()
}

/// By the rows of a symmetric matrix that come to it, and the columns
fn grow(matrix: &mut Vec<Vec<f64>>, rows: Vec<Vec<f64>>) {
    let before = matrix.len();
    for row in rows {
        for (other, x) in matrix[..before].iter_mut().zip(&row) {
            other.push(*x);
        }
        matrix.push(row);
    }
}

fn turned(mut all: Vec<Vec<f64>>) -> Vec<Vec<f64>> {
    all.iter_mut().flatten().for_each(|x| *x = -*x);
    all
}

/// From -1 to 1, always the same ones
fn random() -> impl FnMut() -> f64 {
    let mut state = 1u64;
    move || {
        state = state * 48_271 % 2_147_483_647;
        2.0 * state as f64 / 2_147_483_647.0 - 1.0
    }
}

/// Smooth movements of all places that share no symmetry, so that nothing that is looked for is missing in them. They depend on the place
/// only, not on the mesh.
fn smooth_movements(places: &[[f64; 3]]) -> Result<Vec<Vec<f64>>, JobError> {
    let (mut low, mut high) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in places {
        low = std::array::from_fn(|d| low[d].min(p[d]));
        high = std::array::from_fn(|d| high[d].max(p[d]));
    }
    let half = (0..3).fold(f64::MIN_POSITIVE, |m, d| m.max(0.5 * (high[d] - low[d])));
    let mut random = random();
    let mut all = vec![];
    for _ in 0..BLOCK {
        let w: [[f64; 10]; 3] = std::array::from_fn(|_| std::array::from_fn(|_| random()));
        let mut movement = try_vec(0.0, 3 * places.len())?;
        for (to, p) in movement.as_chunks_mut::<3>().0.iter_mut().zip(places) {
            let [x, y, z] = std::array::from_fn(|d| (p[d] - 0.5 * (low[d] + high[d])) / half);
            let powers = [1.0, x, y, z, x * x, y * y, z * z, x * y, y * z, z * x];
            *to = w.map(|w| w.iter().zip(powers).map(|(w, x)| w * x).sum());
        }
        all.push(movement);
    }
    Ok(all)
}

/// Those for the movements of each of so many kinds
pub fn smooth_of_all_kinds(places: &[[f64; 3]], kinds: usize) -> Result<Vec<Start>, JobError> {
    let of = |kind| Ok(smooth_movements(places)?.into_iter().map(move |one| (kind, one)));
    let all = (0..kinds).map(of).collect::<Result<Vec<_>, JobError>>()?;
    Ok(all.into_iter().flatten().collect())
}

impl Search {
    /// The `wanted` largest values of all kinds that are not below `least`. Beside those that are `known` the search begins with
    /// `others`, such as [`smooth_of_all_kinds`]. What shares nothing with any of them all, as with another symmetry, is not found.
    pub fn new(
        cx: &Context<'_>,
        part: &dyn Part,
        (wanted, least): (usize, f64),
        mut known: Vec<Known>,
        others: &[Start],
    ) -> Result<Self, JobError> {
        let mut kinds = vec![];
        for n in 0..part.kinds() {
            let own = known.extract_if(.., |one| one.kind == n);
            let (movements, held) = own.map(|one| (one.movement, one.held)).unzip();
            let mut kind = Kind::default();
            kind.add(cx, (part, n), movements, held)?;
            kinds.push(kind);
        }
        let asked = others
            .iter()
            .map(|(kind, movement)| Ok((*kind, part.forces(cx, *kind, movement)?)));
        let asked = asked.collect::<Result<Vec<_>, JobError>>()?;
        Ok(Self {
            wanted,
            least,
            exact: EXACT,
            counts: None,
            kinds,
            looks: !others.is_empty(),
            moved: asked.iter().map(|_| None).collect(),
            asked,
            last: 0,
            wrong: None,
            before: vec![],
            rounds: 0,
            among_many: false,
            again: None,
            open: None,
        })
    }

    /// For a sum in which a value counts by `counts` of its share of the largest, at most 1: what is wrong with a movement may be `exact`
    /// relative to its value, and the more the less it counts. After the last round the values are what they are.
    pub fn rough(self, exact: f64, counts: fn(f64) -> f64) -> Self {
        Self {
            exact,
            counts: Some(counts),
            ..self
        }
    }

    /// What may still be wrong with a movement, relative to its value, instead of [`EXACT`]
    pub fn exact(self, exact: f64) -> Self {
        Self { exact, ..self }
    }

    /// For very many values that may be nearly equal, as those of the struts of a part that buckles, the largest of which may be hidden among them:
    /// once all are found, the search begins again from other movements. If it does not come to an end, it returns what it has.
    pub fn among_many(self) -> Self {
        Self {
            among_many: true,
            ..self
        }
    }

    /// If the search [among many](Search::among_many) was given up before the next value was exact: this is about it, or less than it.
    pub fn open(&self) -> Option<f64> {
        self.open
    }

    /// If no movement is exact after many rounds, once the one with the largest value: where nothing holds the part, it is none of a vibration, and
    /// the search would not end.
    pub fn doubtful(&self, cx: &Context<'_>) -> Result<Option<Found>, JobError> {
        let is_new = self.moved.iter().all(Option::is_none);
        let wrong = self
            .wrong
            .as_ref()
            .filter(|wrong| self.rounds == DOUBTFUL && is_new && !wrong.settled[0]);
        let first = wrong.map(|wrong| self.end(cx.pool, &wrong.best, 1)).transpose()?;
        Ok(first.into_iter().flatten().next())
    }

    /// Solves for one force. Those found at the end, the largest first
    pub fn step(&mut self, cx: &Context<'_>, part: &mut dyn Part) -> Result<Option<Vec<Found>>, JobError> {
        cx.check_cancelled()?;
        let open = |n: &usize| self.moved[*n].is_none();
        let all = 0..self.asked.len();
        let same = all.clone().filter(open).find(|n| self.asked[*n].0 == self.last);
        if let Some(next) = same.or_else(|| all.clone().find(open)) {
            let (kind, force) = &self.asked[next];
            self.moved[next] = Some(part.displace(cx, *kind, force, AT_ONCE)?);
            self.last = *kind;
        }
        if self.moved.iter().any(Option::is_none) {
            return Ok(None);
        }
        self.rounds += 1;
        let asked = std::mem::take(&mut self.asked);
        let moved: Vec<Rough> = std::mem::take(&mut self.moved).into_iter().flatten().collect();
        let (mut settled, mut found, mut open) = (vec![], 0, None);
        let before = self.wrong.take();
        if let Some(wrong) = &before {
            let best = &wrong.best;
            (settled, found, open) = self.exact_ones(cx.pool, wrong, &asked, &moved);
            let is_end = open.as_ref().is_some_and(|open| !open.contains(&true));
            if is_end && (!self.among_many || self.again.is_some_and(|round| self.rounds > round + MORE_ROUNDS)) {
                return self.end(cx.pool, best, found).map(Some);
            }
            if is_end && self.again.is_none() {
                self.again = Some(self.rounds);
                self.ask(self.unlike(cx, part)?);
                return Ok(None);
            }
            if self.rounds >= MOST_ROUNDS && self.among_many {
                let next = best.get(found).map(|next| next.value);
                self.open = next.filter(|next| *next > self.least.max(0.0));
                return self.end(cx.pool, best, found).map(Some);
            }
            if self.rounds >= MOST_ROUNDS && self.counts.is_some() {
                return self.end(cx.pool, best, best.len()).map(Some);
            }
            if self.rounds >= MOST_ROUNDS {
                return Err(JobError::NotConverged {
                    iterations: self.rounds,
                });
            }
        }
        let vectors: usize = self.kinds.iter().map(|kind| kind.vectors.len()).sum();
        if vectors + moved.len() > self.wanted + BLOCK * (3 + self.kinds.len()) {
            self.restart(cx.pool);
        }
        let mut new: Vec<[Vec<Vec<f64>>; 2]> = self.kinds.iter().map(|_| [vec![], vec![]]).collect();
        for ((kind, mut force), moved) in asked.into_iter().zip(moved) {
            add(cx.pool, -1.0, &moved.left, &mut force);
            new[kind][0].push(moved.displacement);
            new[kind][1].push(force);
        }
        for (n, [vectors, forces]) in new.into_iter().enumerate() {
            self.kinds[n].add(cx, (part, n), vectors, forces)?;
        }
        let best = self.largest();
        // What grew is not the same movement: one that was not seen before may stand in front of those that were exact.
        let of = |one: &Movement| self.counts.map_or(1.0, |counts| counts(one.value / best[0].value));
        let is_same = |(now, before): (&Movement, &Movement)| {
            let grown = now.value - before.value;
            now.kind == before.kind && grown * of(now) <= NEW * before.value.abs().max(self.least)
        };
        let pairs = best.iter().zip(before.iter().flat_map(|before| &before.best));
        settled = pairs
            .zip(settled)
            .map(|(pair, settled)| settled && is_same(pair))
            .collect();
        settled.resize(best.len(), false);
        let still = settled.iter().take_while(|settled| **settled).count();
        if still < found.min(self.wanted) {
            open = None;
        }
        let from = still.min(self.wanted);
        if from == best.len() {
            return self.end(cx.pool, &best, from).map(Some);
        }
        self.before = before.map_or(vec![], |Wrong { best, asked, .. }| {
            let best = best.into_iter().enumerate();
            best.filter(|(i, _)| asked.contains(i)).map(|(_, one)| one).collect()
        });
        let enough = self.enough(&best);
        let asked: Vec<usize> = match &open {
            Some(open) if open.contains(&true) => {
                let kinds = (0..open.len()).filter(|kind| open[*kind]);
                let next = kinds.flat_map(|kind| next_of(&best, enough, kind));
                next.filter(|i| !settled[*i]).collect()
            }
            // Without others to look at only those that are wanted
            _ => {
                let last = if self.looks {
                    best.len()
                } else {
                    self.wanted.min(best.len())
                };
                (from..last).filter(|i| !settled[*i]).take(BLOCK).collect()
            }
        };
        let forces = self.left(cx, part, &asked.iter().map(|i| &best[*i]).collect::<Vec<_>>())?;
        self.ask(forces);
        self.wrong = Some(Wrong { best, settled, asked });
        Ok(None)
    }

    /// How many of the first ones are wanted
    fn enough(&self, best: &[Movement]) -> usize {
        let first = best.iter().take(self.wanted);
        first.take_while(|one| one.value >= ALIKE * self.least).count()
    }

    /// Which ones are exact or not wanted, now that it is known what the forces `asked` for do, how many of the first ones are, and once these are
    /// all: of which kinds another one may belong to them
    fn exact_ones(
        &self,
        pool: &Pool,
        wrong: &Wrong,
        asked: &[Start],
        moved: &[Rough],
    ) -> (Vec<bool>, usize, Option<Vec<bool>>) {
        let best = &wrong.best;
        let mut off = vec![f64::INFINITY; best.len()];
        for ((i, (_, force)), moved) in wrong.asked.iter().zip(asked).zip(moved) {
            // Not a number only where the solver stopped far too early to tell
            off[*i] = dot(pool, &moved.displacement, force).sqrt();
        }
        // Exact, or so far below this value that it stays there
        let settled = |below: f64| {
            let is_settled = |i: usize| {
                let (value, off) = (best[i].value, off[i]);
                // As if its value were as large as what is wrong with it allows
                let share = ((value + off) / best[0].value).min(1.0);
                let counts = self.counts.map_or(1.0, |counts| counts(share));
                wrong.settled[i] || off * counts <= self.exact * value.abs() || value + FAR * off < below
            };
            (0..best.len()).map(is_settled).collect::<Vec<_>>()
        };
        let (all, enough) = (settled(self.least), self.enough(best));
        let found = all.iter().take_while(|settled| **settled).count();
        if found <= enough && found < self.wanted.min(best.len()) {
            return (all, found, None);
        }
        let all = if enough < self.wanted {
            all
        } else {
            settled(best[enough - 1].value)
        };
        // The first vectors tell little of a kind: its largest value may look far too low.
        let is_open = |kind| self.looks && next_of(best, enough, kind).any(|i| !all[i]);
        let open = (0..self.kinds.len()).map(is_open).collect();
        (all, found, Some(open))
    }

    fn ask(&mut self, forces: Vec<Start>) {
        self.moved = forces.iter().map(|_| None).collect();
        self.asked = forces;
    }

    /// What G makes of movements of single nodes, in which every strut has its share
    fn unlike(&self, cx: &Context<'_>, part: &dyn Part) -> Result<Vec<Start>, JobError> {
        let mut random = random();
        let len = self
            .kinds
            .iter()
            .find_map(|kind| kind.vectors.first())
            .map_or(0, Vec::len);
        let mut all = vec![];
        for kind in 0..self.kinds.len() {
            for _ in 0..BLOCK {
                let mut movement = try_vec(0.0, len)?;
                movement.iter_mut().for_each(|x| *x = random());
                all.push((kind, part.forces(cx, kind, &movement)?));
            }
        }
        Ok(all)
    }

    fn end(&self, pool: &Pool, best: &[Movement], found: usize) -> Result<Vec<Found>, JobError> {
        let all = best.iter().take(found.min(self.wanted));
        let all = all.filter(|m| m.value > 0.0 && m.value >= ALIKE * self.least);
        let of = |one: &Movement| {
            let [shape] = <[_; 1]>::try_from(self.kinds[one.kind].shapes(pool, &[&one.shares])?).unwrap_or_default();
            Ok(Found {
                value: one.value,
                kind: one.kind,
                shape,
            })
        };
        all.map(of).collect()
    }

    /// G u - value (K - D) u of each
    fn left(&self, cx: &Context<'_>, part: &dyn Part, movements: &[&Movement]) -> Result<Vec<Start>, JobError> {
        let mut all: Vec<Option<Start>> = movements.iter().map(|_| None).collect();
        for (n, kind) in self.kinds.iter().enumerate() {
            let at: Vec<usize> = (0..movements.len()).filter(|i| movements[*i].kind == n).collect();
            if at.is_empty() {
                continue;
            }
            let own: Vec<&Movement> = at.iter().map(|i| movements[*i]).collect();
            let shares: Vec<_> = own.iter().map(|one| &one.shares[..]).collect();
            let shapes = kind.shapes(cx.pool, &shares)?;
            let mut forces = vec![];
            for (shape, one) in shapes.iter().zip(&own) {
                let mut force = part.forces(cx, n, shape)?;
                if let Some(excess) = part.excess(cx, n, shape)? {
                    add(cx.pool, one.value, &excess, &mut force);
                }
                forces.push(force);
            }
            drop(shapes);
            let held = own
                .iter()
                .map(|one| one.shares.iter().map(|share| -one.value * share).collect());
            combine(cx.pool, &kind.held, &held.collect::<Vec<_>>(), &mut forces);
            // Nothing of it acts along the vectors but what rounding leaves. On soft springs that moves the part farther than all that is wrong:
            // the search did not come to an end.
            let along = turned(products(cx.pool, &kind.vectors, &forces));
            combine(cx.pool, &kind.held, &along, &mut forces);
            at.into_iter()
                .zip(forces)
                .for_each(|(i, force)| all[i] = Some((n, force)));
        }
        Ok(all.into_iter().flatten().collect())
    }

    /// All that is made of the vectors, the largest values first
    fn largest(&self) -> Vec<Movement> {
        let of = |(n, kind): (usize, &Kind)| {
            let all = kind.solved().into_iter();
            all.map(move |(value, shares)| Movement { value, kind: n, shares })
        };
        let mut all: Vec<_> = self.kinds.iter().enumerate().flat_map(of).collect();
        all.sort_by(|a, b| b.value.total_cmp(&a.value));
        all
    }

    /// Keeps the best movements, and what was asked for in the round before: with that the search goes on nearly as well as with all vectors.
    fn restart(&mut self, pool: &Pool) {
        let best = self.largest();
        for (n, kind) in self.kinds.iter_mut().enumerate() {
            let mut shares: Vec<Vec<f64>> = vec![];
            // Of each kind some, or the search would forget that there are such movements.
            let own = best.iter().enumerate().filter(|(_, one)| one.kind == n).enumerate();
            let own = own.filter(|(among_own, (among_all, _))| *among_own < BLOCK || *among_all < self.wanted + BLOCK);
            let before = self.before.iter().filter(|one| one.kind == n);
            for one in own.map(|(_, (_, one))| one).chain(before) {
                let mut new = one.shares.clone();
                new.resize(kind.vectors.len(), 0.0);
                for _ in 0..2 {
                    for other in &shares {
                        let along: f64 = other.iter().zip(&new).map(|(a, b)| a * b).sum();
                        new.iter_mut().zip(other).for_each(|(x, other)| *x -= along * other);
                    }
                }
                let long = new.iter().map(|x| x * x).sum::<f64>().sqrt();
                if long > ALONG {
                    new.iter_mut().for_each(|x| *x /= long);
                    shares.push(new);
                }
            }
            kind.keep(pool, &shares);
        }
        self.before.clear();
    }
}

impl Kind {
    /// The values, the largest first, and the shares of G y = value · (1 - D) y for the small matrices
    fn solved(&self) -> Vec<(f64, Vec<f64>)> {
        if self.excess.is_empty() {
            return eigen(&self.matrix);
        }
        // 1 - D = Q B Qᵀ, whose values are above 0, as cells keep a share of their energy
        let rows = self.excess.iter().enumerate();
        let one = |i: usize, j: usize| f64::from(u8::from(i == j));
        let rest: Vec<Vec<f64>> = rows
            .map(|(i, row)| row.iter().enumerate().map(|(j, x)| one(i, j) - x).collect())
            .collect();
        let root: Vec<Vec<f64>> = eigen(&rest)
            .into_iter()
            .map(|(b, q)| q.into_iter().map(|x| x / b.max(ALONG).sqrt()).collect())
            .collect();
        let found = eigen(&between(&root, &self.matrix)).into_iter();
        let back = |y: Vec<f64>| {
            let share = |i: usize| y.iter().zip(&root).map(|(y, q)| y * q[i]).sum();
            (0..y.len()).map(share).collect()
        };
        found.map(|(value, y)| (value, back(y))).collect()
    }

    /// Made of the vectors with these shares
    fn shapes(&self, pool: &Pool, shares: &[&[f64]]) -> Result<Vec<Vec<f64>>, JobError> {
        let mut made = empty(shares.len(), self.vectors.first().map_or(0, Vec::len))?;
        let shares: Vec<_> = shares.iter().map(|shares| shares.to_vec()).collect();
        combine(pool, &self.vectors, &shares, &mut made);
        Ok(made)
    }

    /// Only those with these shares of the vectors, orthogonal to each other and of length 1
    fn keep(&mut self, pool: &Pool, shares: &[Vec<f64>]) {
        replace(pool, &mut self.vectors, shares);
        replace(pool, &mut self.held, shares);
        self.matrix = between(shares, &self.matrix);
        if !self.excess.is_empty() {
            self.excess = between(shares, &self.excess);
        }
    }

    /// Takes the other vectors out of these, whose forces K u are these, and keeps what is left, if anything.
    fn add(
        &mut self,
        cx: &Context<'_>,
        (part, own): (&dyn Part, usize),
        mut vectors: Vec<Vec<f64>>,
        mut forces: Vec<Vec<f64>>,
    ) -> Result<(), JobError> {
        let pool = cx.pool;
        let long = |vector: &[f64], forces: &[f64]| dot(pool, vector, forces).max(0.0).sqrt();
        let mut before: Vec<f64> = vectors.iter().zip(&forces).map(|(u, f)| long(u, f)).collect();
        // Where most of one is taken out, rounding leaves something of the others in the rest.
        let mut again = true;
        for _ in 0..2 {
            if !std::mem::take(&mut again) {
                break;
            }
            let shares = turned(products(pool, &self.held, &vectors));
            combine(pool, &self.vectors, &shares, &mut vectors);
            combine(pool, &self.held, &shares, &mut forces);
            let mut n = 0;
            while n < vectors.len() {
                let (others, vector) = vectors.split_at_mut(n);
                let (held, force) = forces.split_at_mut(n);
                for (other, held) in others.iter().zip(&*held) {
                    let share = dot(pool, &vector[0], held);
                    add(pool, -share, other, &mut vector[0]);
                    add(pool, -share, held, &mut force[0]);
                }
                let left = long(&vector[0], &force[0]);
                if left.is_nan() || left <= NOTHING * before[n] {
                    vectors.remove(n);
                    forces.remove(n);
                    before.remove(n);
                    continue;
                }
                for values in [&mut vector[0], &mut force[0]] {
                    change(pool, [values], |_, [values]| values.iter_mut().for_each(|x| *x /= left));
                }
                again |= left < 0.5 * before[n];
                before[n] = 1.0;
                n += 1;
            }
        }
        let of = |u: &Vec<f64>| Ok((part.forces(cx, own, u)?, part.excess(cx, own, u)?));
        let images = vectors.iter().map(of).collect::<Result<Vec<_>, JobError>>()?;
        let (images, excess): (Vec<_>, Vec<_>) = images.into_iter().unzip();
        self.vectors.append(&mut vectors);
        self.held.append(&mut forces);
        grow(&mut self.matrix, products(pool, &self.vectors, &images));
        let excess: Vec<_> = excess.into_iter().flatten().collect();
        grow(&mut self.excess, products(pool, &self.vectors, &excess));
        Ok(())
    }
}
