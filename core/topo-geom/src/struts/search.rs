//! Other struts between the same pads that make the part lighter: random changes, each followed by a new sizing. Now and then a
//! change for the worse is kept, less and less often, so that the search leaves a dead end (simulated annealing).

use super::dense::random;
use super::frame::{Case, Layout};
use super::size::{Effort, Settings, Sized, size};
use super::tangled::passing;
use crate::vector::{Vec3, add, length, scale, sub};
use topo_core::job::Context;
use topo_core::math::exp;

/// After a change: a short look first, then the sizing.
const SHORT: Effort = Effort {
    iterations: 7,
    rounds: 1,
    reach: 0.8,
    step: 0.15,
    hopeless: f64::INFINITY,
};
const LONGER: Effort = Effort {
    iterations: 40,
    rounds: 2,
    reach: 1.5,
    step: 0.15,
    hopeless: f64::INFINITY,
};
/// How much worse a design may be after the short look, and in the end at the start of the search, in merit
const WORSE: f64 = 0.05;
const WARM: f64 = 0.012;

#[derive(Clone, Copy, PartialEq)]
enum Kind {
    Brace,
    Across,
    Halve,
    Less,
    Straight,
    Merge,
    Join,
}

/// How often a kind of change is tried
fn weight(kind: Kind) -> f64 {
    match kind {
        Kind::Brace | Kind::Across | Kind::Join => 3.0,
        Kind::Less => 2.5,
        Kind::Straight | Kind::Merge => 1.0,
        // There is one for every slender bar, and few of them help.
        Kind::Halve => 0.5,
    }
}

/// One of several searches that do not know of each other.
pub struct Search {
    state: u64,
    now: Sized,
    pub best: Sized,
}

/// Without bars that lead nowhere or carry nothing, double ones and joints without a bar
pub fn tidy(case: &Case, mut layout: Layout) -> Layout {
    loop {
        let mut degree = vec![0; layout.joints.len()];
        layout.bars.iter().flatten().for_each(|j| degree[*j] += 1);
        // Its image goes on where a bar ends on a plane, unless it lies in that plane.
        let goes_on = |j: usize, from: usize| {
            let (p, q) = (layout.joints[j], layout.joints[from]);
            (0..3).any(|d| case.planes[d] && p[d] == 0.0 && q[d] != 0.0)
        };
        let ends = |j: usize, from: usize| degree[j] == 1 && layout.pads[j].is_none() && !goes_on(j, from);
        let is_on_one_pad = |a: usize, b: usize| layout.pads[a].is_some() && layout.pads[a] == layout.pads[b];
        let mut keep: Vec<bool> = layout
            .bars
            .iter()
            .map(|[a, b]| a != b && !is_on_one_pad(*a, *b) && !ends(*a, *b) && !ends(*b, *a))
            .collect();
        for b in 0..layout.bars.len() {
            let [x, y] = layout.bars[b];
            let is_same = |a: &usize| keep[*a] && (layout.bars[*a] == [x, y] || layout.bars[*a] == [y, x]);
            if let Some(first) = (0..b).find(is_same) {
                layout.diameters[first] = layout.diameters[first].max(layout.diameters[b]);
                layout.added[first] &= layout.added[b];
                keep[b] = false;
            }
        }
        if keep.iter().all(|k| *k) {
            return layout.compact();
        }
        layout.keep_bars(&keep);
    }
}

impl Layout {
    /// Without joints that have no bar
    pub fn compact(self) -> Self {
        let mut layout = self;
        let mut new = vec![usize::MAX; layout.joints.len()];
        let mut used = vec![false; layout.joints.len()];
        layout.bars.iter().flatten().for_each(|j| used[*j] = true);
        let mut count = 0;
        for (j, used) in used.iter().enumerate() {
            if *used {
                (layout.joints[count], layout.pads[count], new[j]) = (layout.joints[j], layout.pads[j], count);
                count += 1;
            }
        }
        layout.joints.truncate(count);
        layout.pads.truncate(count);
        layout.bars.iter_mut().flatten().for_each(|j| *j = new[*j]);
        layout
    }

    pub fn keep_bars(&mut self, keep: &[bool]) {
        let mut each = keep.iter().copied().cycle();
        self.bars.retain(|_| each.next() == Some(true));
        self.diameters.retain(|_| each.next() == Some(true));
        self.added.retain(|_| each.next() == Some(true));
    }

    pub fn add_bar(&mut self, ends: [usize; 2], diameter: f64, added: bool) {
        self.bars.push(ends);
        self.diameters.push(diameter);
        self.added.push(added);
    }

    /// A new joint on a bar
    pub fn divide(&mut self, bar: usize, at: Vec3) -> usize {
        let joint = self.joints.len();
        self.joints.push(at);
        self.pads.push(None);
        let to = std::mem::replace(&mut self.bars[bar][1], joint);
        self.add_bar([joint, to], self.diameters[bar], self.added[bar]);
        joint
    }

    fn others(&self, joint: usize) -> Vec<(usize, usize)> {
        let at = |(b, [x, y]): (usize, &[usize; 2])| {
            if *x == joint {
                Some((b, *y))
            } else {
                (*y == joint).then_some((b, *x))
            }
        };
        self.bars.iter().enumerate().filter_map(at).collect()
    }

    pub fn replace(&mut self, joint: usize, by: usize) {
        self.bars
            .iter_mut()
            .flatten()
            .filter(|j| **j == joint)
            .for_each(|j| *j = by);
    }
}

/// Every change of the struts that makes sense
fn changes(case: &Case, settings: &Settings, layout: &Layout) -> Vec<(Kind, Layout)> {
    let mut all = vec![];
    let joints = layout.joints.len();
    for b in 0..layout.bars.len() {
        let mut less = layout.clone();
        less.keep_bars(&(0..layout.bars.len()).map(|o| o != b).collect::<Vec<_>>());
        all.push((Kind::Less, less));
    }
    for j in (0..joints).filter(|j| layout.pads[*j].is_none()) {
        let others = layout.others(j);
        if let [(_, _), (b, to)] = others[..] {
            let mut straight = layout.clone();
            straight.diameters[others[0].0] = layout.diameters[others[0].0].max(layout.diameters[b]);
            straight.added[others[0].0] &= layout.added[b];
            straight.keep_bars(&(0..layout.bars.len()).map(|o| o != b).collect::<Vec<_>>());
            straight.replace(j, to);
            all.push((Kind::Straight, straight));
        }
        for (_, to) in &others {
            let (p, q) = (layout.joints[j], layout.joints[*to]);
            let leaves_plane = (0..3).any(|d| case.planes[d] && p[d] == 0.0 && q[d] != 0.0);
            if others.len() > 2 && length(sub(p, q)) < 0.9 * settings.far && !leaves_plane {
                let mut merged = layout.clone();
                merged.replace(j, *to);
                all.push((Kind::Merge, merged));
            }
        }
    }
    let joined = passing(case, layout, settings.least);
    all.extend(
        joined
            .iter()
            .filter_map(|both| Some((Kind::Join, layout.joined(both, case.planes)?))),
    );
    let is_free = |from: Vec3, to: Vec3, pads: [Option<usize>; 2]| {
        length(sub(from, to)) > 0.6 * settings.far
            && case.space.around(from, to, pads, settings.thick).0 > -0.3 * settings.far
    };
    for a in 0..joints {
        for b in a..joints {
            let (p, q, pads) = (layout.joints[a], layout.joints[b], [layout.pads[a], layout.pads[b]]);
            let on_one_pad = pads[0].is_some() && pads[0] == pads[1];
            let is_known = || layout.bars.iter().any(|bar| *bar == [a, b] || *bar == [b, a]);
            if a != b && !on_one_pad && !is_known() && is_free(p, q, pads) {
                let mut more = layout.clone();
                more.add_bar([a, b], settings.least, true);
                all.push((Kind::Brace, more));
            }
            for d in (0..3).filter(|d| case.planes[*d] && p[*d] != 0.0 && q[*d] != 0.0) {
                // To the image of the other joint; the images of both struts meet on the plane.
                let mut image = q;
                image[d] = -q[d];
                let mut middle = add(p, scale(sub(image, p), p[d] / (p[d] + q[d])));
                middle[d] = 0.0;
                if is_free(p, middle, [pads[0], None]) && is_free(q, middle, [pads[1], None]) {
                    let mut more = layout.clone();
                    more.joints.push(middle);
                    more.pads.push(None);
                    more.add_bar([a, joints], settings.least, true);
                    if a != b {
                        more.add_bar([b, joints], settings.least, true);
                    }
                    all.push((Kind::Across, more));
                }
            }
        }
    }
    // A slender bar is held in its middle: by its images, or from another joint.
    for (b, [from, to]) in layout.bars.iter().enumerate() {
        let [p, q] = [layout.joints[*from], layout.joints[*to]];
        if length(sub(p, q)) < 1.2 * settings.far {
            continue;
        }
        let middle = scale(add(p, q), 0.5);
        let mut halved = layout.clone();
        let joint = halved.divide(b, middle);
        let off: Vec<usize> = (0..3).filter(|d| case.planes[*d] && middle[*d] > 0.0).collect();
        let each = off.iter().map(|d| vec![*d]);
        let together = (off.len() > 1).then(|| off.clone());
        for planes in each.chain(together) {
            let mut more = halved.clone();
            for d in planes {
                let mut foot = middle;
                foot[d] = 0.0;
                more.joints.push(foot);
                more.pads.push(None);
                more.add_bar([joint, more.joints.len() - 1], settings.least, true);
            }
            all.push((Kind::Halve, more));
        }
        for other in (0..joints).filter(|j| j != from && j != to) {
            if is_free(middle, layout.joints[other], [None, layout.pads[other]]) {
                let mut more = halved.clone();
                more.add_bar([joint, other], settings.least, true);
                all.push((Kind::Halve, more));
            }
        }
    }
    all
}

impl Search {
    pub fn new(start: Sized, number: u64) -> Self {
        // Xorshift needs bits all over the word.
        let state = (number + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        Self {
            state,
            best: start.clone(),
            now: start,
        }
    }

    /// Goes on from what another search has found.
    pub fn follow(&mut self, other: &Sized) {
        (self.now, self.best) = (other.clone(), other.clone());
    }

    /// Tries one change. `done`: the share of the search that is over.
    pub fn step(&mut self, case: &Case, settings: &Settings, done: f64, cx: &Context<'_>) {
        let all = changes(case, settings, &self.now.layout);
        let kinds = [
            Kind::Brace,
            Kind::Across,
            Kind::Halve,
            Kind::Less,
            Kind::Straight,
            Kind::Merge,
            Kind::Join,
        ];
        let there: Vec<Kind> = kinds
            .into_iter()
            .filter(|kind| all.iter().any(|(k, _)| k == kind))
            .collect();
        let mut at = random(&mut self.state) * there.iter().map(|k| weight(*k)).sum::<f64>();
        let Some(chosen) = there.iter().find(|k| {
            at -= weight(**k);
            at < 0.0
        }) else {
            return;
        };
        let own: Vec<&Layout> = all
            .iter()
            .filter(|(k, _)| k == chosen)
            .map(|(_, layout)| layout)
            .collect();
        let number = (random(&mut self.state) * own.len() as f64) as usize;
        let luck = random(&mut self.state);
        let Some(next) = own.get(number).map(|layout| tidy(case, (*layout).clone())) else {
            return;
        };
        if (0..case.pads.len()).any(|pad| !next.pads.contains(&Some(pad))) {
            return;
        }
        let even = |layout: &Layout| vec![1.0; layout.bars.len()];
        let warm = WARM * (1.0 - done / 0.8).max(0.0);
        let Some(short) = size(case, &next, &even(&next), settings, SHORT, cx) else {
            return;
        };
        if short.merit > self.now.merit + WORSE + warm {
            return;
        }
        let effort = Effort {
            hopeless: self.now.merit + 3.0 * warm,
            ..LONGER
        };
        let Some(found) = size(case, &short.layout, &short.shares, settings, effort, cx) else {
            return;
        };
        let worse = found.merit - self.now.merit;
        if worse < -1e-4 || luck < exp(-worse / warm.max(1e-7)) {
            self.now = found;
            if self.now.is_better_than(&self.best, 1e-4) {
                self.best = self.now.clone();
            }
        }
    }
}

#[cfg(test)]
pub mod tests {
    use super::super::inner_edges::Free;
    use super::*;
    use crate::struts::space::Space;

    pub fn case(planes: [bool; 3]) -> Case {
        Case {
            planes,
            pads: vec![],
            loads: vec![],
            poisson: 0.3,
            space: Space {
                part: None,
                at_pads: vec![],
                ends: vec![],
                empty: vec![],
                touching: 0.0,
                grace: 0.0,
                solid: vec![],
                plates: vec![],
                faces: vec![],
                inner_edges: vec![],
                free: Free::default(),
            },
        }
    }

    #[test]
    fn what_carries_nothing_is_left_out() {
        let case = case([true, false, false]);
        let joints = vec![
            [5.0, 0.0, 0.0],
            [5.0, 9.0, 0.0],
            [5.0, 1.0, 0.0],
            [5.0, 5.0, 5.0],
            [0.0, 5.0, 5.0],
            [0.0, 9.0, 9.0],
        ];
        let all = Layout {
            joints,
            pads: vec![Some(0), Some(1), Some(0), None, None, None],
            ..Layout::default()
        };
        let left = |bars: &[[usize; 2]]| {
            let mut own = all.clone();
            bars.iter().for_each(|ends| own.add_bar(*ends, 1.0, true));
            tidy(&case, own).bars.len()
        };
        assert_eq!(left(&[[0, 1]]), 1);
        assert_eq!(left(&[[0, 1], [1, 0]]), 1, "two of the same");
        assert_eq!(left(&[[0, 1], [0, 3], [3, 0]]), 1, "two of the same that lead nowhere");
        assert_eq!(left(&[[0, 1], [0, 2]]), 1, "both ends on one pad");
        assert_eq!(left(&[[0, 1], [0, 4]]), 2, "its image goes on");
        assert_eq!(left(&[[0, 1], [0, 4], [4, 5]]), 2, "in the plane nothing goes on");
    }
}
