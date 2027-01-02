//! Which contacts of a problem hold, found before the first iteration.

use super::weight;
use super::{MOST_ROUNDS, Optimization, Search};
use crate::discretization::LOOSE;
use crate::gradients::TOLERANCE;
use crate::job::{Context, JobError};

/// The contact is found once the force on contacts that hold and pull, or push and do not hold, is at most this share
/// of the force on all contacts and of the load. A last few may go to and fro for ever.
const SETTLED: f64 = 0.01;

impl Optimization {
    pub(super) fn find_contacts(&mut self, cx: &Context<'_>, weighing: Option<&[f64]>) -> Result<(), JobError> {
        while let Some(search) = self.search.take() {
            self.search = self.find_contact(cx, search, weighing)?;
        }
        Ok(())
    }

    /// One round to find which contacts hold, for the physical densities the run starts with: solve, then keep those that the part
    /// pushes on. All hold at first, and each load has its own. `weighing` are the volumes of a finished part that weigh,
    /// otherwise those of the design count. Returns what is left to do.
    pub(super) fn find_contact(
        &mut self,
        cx: &Context<'_>,
        mut search: Search,
        weighing: Option<&[f64]>,
    ) -> Result<Option<Search>, JobError> {
        search.rounds += 1;
        let (size, contacts) = (3 * self.physical.len(), search.holds.len() / search.settled.len());
        let loads = search.holds.chunks_exact_mut(contacts).zip(&mut search.settled);
        for (n, (holds, settled)) in loads.enumerate().filter(|(_, (_, settled))| !**settled) {
            let weight = self.weight.as_ref();
            let weight =
                weight.map(|weight| weighing.map_or_else(|| weight.acting(n), |volumes| weight.on(n, volumes)));
            let load = &weight::with(&self.load[size * n..][..size], weight)?;
            let displacement = &mut self.displacement[size * n..][..size];
            self.on.set_load(n)?;
            self.on.set_contact(holds);
            self.on.set_density(cx, &self.physical)?;
            self.on.solve(cx, TOLERANCE, load, displacement)?;
            let forces = self.on.contact_forces(displacement)?;
            // The load counts as well: pulled across its bolts, a part hardly pushes on them.
            let load: f64 = load.iter().map(|f| f.abs()).sum();
            // What the contacts that let go still carry: next to nothing, unless nothing else holds the part.
            let mut left = 0.0;
            let (mut wrong, mut all) = (0.0, load);
            for (holds, force) in holds.iter().zip(&forces) {
                wrong += if *holds == (*force > 0.0) { 0.0 } else { force.abs() };
                all += if *holds { force.abs() } else { 0.0 };
                left += if *holds { 0.0 } else { LOOSE * force.abs() };
            }
            *settled = wrong <= SETTLED * all;
            if !*settled {
                for (holds, force) in holds.iter_mut().zip(&forces) {
                    *holds = *force > 0.0;
                }
            } else if left > SETTLED * load {
                return Err(let_go("the forces pull it off them"));
            }
        }
        if !search.settled.contains(&false) {
            self.state.contact = search.holds;
            return Ok(None);
        }
        if search.rounds >= MOST_ROUNDS {
            return Err(let_go(&format!(
                "where it pushes on them still changes after {MOST_ROUNDS} rounds"
            )));
        }
        Ok(Some(search))
    }
}

fn let_go(why: &str) -> JobError {
    JobError::BadInput(format!(
        "the bolts do not hold the part, because head and nut only push: {why}. Add a support or another bolt"
    ))
}
