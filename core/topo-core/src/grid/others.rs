//! The other ways the mirror planes of a share hold it: what of [`Cubes`] changes with them.

use super::Cubes;
use super::multigrid::{Held, Supports};
use crate::job::JobError;
use crate::symmetry::Mirrored;

/// What takes the place of `mirrored`, `held`, the supports of `multigrid` and `on_grids`
pub struct Other {
    pub mirrored: Mirrored,
    pub held: Held<f64>,
    pub supports: Supports,
    pub on_grids: bool,
}

impl Cubes {
    pub(super) fn hold_as(&mut self, wanted: Mirrored) -> Result<(), JobError> {
        let Some(other) = self.others.iter_mut().find(|other| other.mirrored == wanted) else {
            return Ok(());
        };
        if self.keeps_grids {
            self.multigrid.swap_with_matrices(&mut other.supports, other.on_grids)?;
            std::mem::swap(&mut self.on_grids, &mut other.on_grids);
        } else {
            self.multigrid.swap_supports(&mut other.supports);
            self.on_grids = false;
        }
        (self.on_sheet, self.on_card) = (None, false);
        std::mem::swap(&mut self.mirrored, &mut other.mirrored);
        std::mem::swap(&mut self.held, &mut other.held);
        self.layers.update(&mut self.held.faces, &self.density.nodal);
        if let Some(sheet) = &mut self.sheet {
            sheet.hold(&self.held);
        }
        if let Some(accelerated) = &mut self.accelerator {
            accelerated.hold(&self.layout, &self.held);
        }
        Ok(())
    }
}
