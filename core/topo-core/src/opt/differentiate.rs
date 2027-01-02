//! A design that an optimizer outside gave to [`Optimization::evaluate`]: kept in the solver for other forces and derivatives

use super::analysis::multiply;
use super::{Optimization, contact_of};
use crate::job::{Context, JobError, try_collect, try_vec};
use crate::problem::Zone;
use crate::symmetry::average;

/// Which design [`Optimization::displace`] moves while no finished part is placed
#[derive(Clone, Copy, PartialEq)]
pub(super) enum Evaluated {
    None,
    /// That of [`Optimization::physical`]; the load whose contacts the solver has now, if it has the design at all
    Design {
        load: Option<usize>,
    },
}

impl Optimization {
    /// A derivative with respect to each cell, as an optimizer outside needs it
    pub(super) fn of_design(&self, mut derivative: Vec<f64>, factor: f64) -> Result<Vec<f64>, JobError> {
        if !self.orbits.is_empty() {
            average(&self.orbits, &mut derivative)?;
        }
        for (x, zone) in derivative.iter_mut().zip(&self.zones) {
            *x = if *zone == Zone::Free { factor * *x } else { 0.0 };
        }
        Ok(derivative)
    }

    /// The derivative of Σ wᵢ uᵢᵀ K uᵢ + Σ gₙ ρₙ with respect to the density of each cell of the design from
    /// [`Optimization::evaluate`], at fixed uᵢ: the `displacements` with their weights wᵢ, three values per node each, and
    /// `by_density` the factors gₙ of the physical densities ρₙ. K has the contacts that hold under the load `number`.
    pub fn differentiate(
        &mut self,
        cx: &Context<'_>,
        number: usize,
        displacements: &[(f64, Vec<f64>)],
        by_density: &[f64],
    ) -> Result<Vec<f64>, JobError> {
        self.check_evaluated()?;
        let nodes = self.physical.len();
        let fits = |values: &[f64], count: usize| values.len() == count && values.iter().all(|x| x.is_finite());
        let all_fit = displacements
            .iter()
            .all(|(weight, u)| weight.is_finite() && fits(u, 3 * nodes));
        if !all_fit || !fits(by_density, nodes) || number >= self.loads() {
            return Err(JobError::BadInput(
                "a derivative needs three values for each node of a displacement, one for each density, and one of the loads".into(),
            ));
        }
        self.take_up(cx, number)?;
        let mut change = try_collect(by_density.iter().copied())?;
        for (weight, u) in displacements {
            self.on.add_energy(cx, *weight, u, u, &mut change)?;
        }
        let (mut back, mut between) = (try_vec(0.0, nodes)?, try_vec(0.0, nodes)?);
        multiply(cx, &change, &self.slope, &mut back);
        let mut derivative = try_vec(0.0, self.zones.len())?;
        self.on.filter_transposed(cx, &back, &mut between, &mut derivative)?;
        self.of_design(derivative, 1.0)
    }

    pub(super) fn check_evaluated(&self) -> Result<(), JobError> {
        if self.evaluated == Evaluated::None {
            return Err(JobError::BadInput(
                "no finished part was placed and no design evaluated".into(),
            ));
        }
        if self.copies != 1.0 || !self.orbits.is_empty() {
            return Err(JobError::BadInput(
                "a design can only be moved by any force without symmetry".into(),
            ));
        }
        Ok(())
    }

    /// Gives the solver the placed part or the design with the contacts of the load `number`, unless it has them.
    pub(super) fn take_up(&mut self, cx: &Context<'_>, number: usize) -> Result<(), JobError> {
        let has = match (&self.placed, self.evaluated) {
            (Some(placed), _) => placed.load,
            (None, Evaluated::Design { load }) => load,
            (None, Evaluated::None) => None,
        };
        let no_contacts = self.state.contact.is_empty();
        self.on.set_load(number)?;
        // A kind of movements has the contacts of the first load.
        let loads = self.loads();
        let of_contacts = |number: usize| if number < loads { number } else { 0 };
        if has.is_some_and(|has| no_contacts || of_contacts(has) == of_contacts(number)) {
            return Ok(());
        }
        if !no_contacts {
            self.on
                .set_contact(contact_of(&self.state.contact, self.loads(), number));
        }
        if let Some(placed) = &mut self.placed {
            placed.load = None;
            self.on.set_solid(cx, &self.physical, placed.level)?;
            placed.load = Some(number);
        } else {
            self.evaluated = Evaluated::Design { load: None };
            self.on.set_density(cx, &self.physical)?;
            self.evaluated = Evaluated::Design { load: Some(number) };
        }
        Ok(())
    }
}
