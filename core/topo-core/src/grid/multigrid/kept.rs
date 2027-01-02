//! The matrices for several ways to hold a part, where a search goes to and fro between them under the same density.

use super::{Level, Matrix, Multigrid, Stencil, Supports};
use crate::banded::Banded;
use crate::job::{JobError, try_vec};

/// What [`Multigrid::update`] finds for one way
pub struct Found {
    levels: Vec<OfLevel>,
    direct: Banded,
}

struct OfLevel {
    matrix: Matrix,
    inverse: Vec<f32>,
    largest: f64,
}

impl OfLevel {
    fn like(level: &Level) -> Result<Self, JobError> {
        Ok(Self {
            matrix: match level.matrix {
                Matrix::None => Matrix::None,
                Matrix::Stencil(_) => Matrix::Stencil(Stencil::new(&level.layout)?),
            },
            inverse: try_vec(0.0, level.inverse.len())?,
            largest: level.largest,
        })
    }
}

impl Multigrid {
    /// As [`Multigrid::swap_supports`], but the matrices stay with the supports they belong to. Where the new ones have those of the present
    /// density, which the caller knows, they `are_found`, and there is nothing to update.
    pub fn swap_with_matrices(&mut self, supports: &mut Supports, are_found: bool) -> Result<(), JobError> {
        let mut found = match supports.found.take() {
            Some(found) => found,
            None => Found {
                levels: self.levels.iter().map(OfLevel::like).collect::<Result<_, _>>()?,
                direct: self.direct.another()?,
            },
        };
        for (level, other) in self.levels.iter_mut().zip(&mut found.levels) {
            std::mem::swap(&mut level.matrix, &mut other.matrix);
            std::mem::swap(&mut level.inverse, &mut other.inverse);
            if are_found {
                std::mem::swap(&mut level.largest, &mut other.largest);
            } else {
                // The next measurement goes on from the last one, whatever held the part then.
                other.largest = level.largest;
            }
        }
        std::mem::swap(&mut self.direct, &mut found.direct);
        self.swap_supports(supports);
        supports.found = Some(found);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use crate::discretization::{Discretization, Grid};
    use crate::grid::Cubes;
    use crate::job::{CancelWord, Context};
    use crate::pool::Pool;
    use crate::problem::{Material, Parameters, Problem};
    use crate::symmetry::Loads;

    #[test]
    fn the_matrices_are_kept_for_movements_but_not_for_loads() {
        let grid = Grid {
            cells: [8; 3],
            size: [1.0; 3],
            origin: [0.0; 3],
        };
        let parameters = Parameters {
            volume_fraction: 1.0,
            penalty: 3.0,
            epsilon: 1e-6,
            filter_radius: 1.5,
            move_limit: 0.1,
            beta_interval: 1,
            beta_max: 1.0,
            max_iterations: 1,
            tolerance: 1e-5,
            max_compliance: None,
            max_displacement: None,
            max_stress: None,
            least_frequency: None,
            conservatism: None,
            bending_modes: false,
            solver_tolerance: None,
        };
        let material = Material {
            young: 1.0,
            poisson: 0.3,
        };
        let (pool, cancel) = (Pool::new(), CancelWord::new());
        let cx = &Context {
            pool: &pool,
            cancel: &cancel,
            id: 1,
        };
        let count = grid.node_count();
        let by_load = [Loads::Kept, Loads::Reversed].map(|way| [None, None, Some(way)]);
        for loads in [0, 2] {
            let mut problem = Problem::new(material, grid.cell_count(), count).unwrap();
            problem.load = vec![0.0; 3 * count * loads];
            problem.fixed = (0..3 * count).map(|i| i / 3 % 9 == 0).collect();
            let mut on = Cubes::new(&grid, None, None, &problem, &parameters, &by_load).unwrap();
            on.set_density(cx, &vec![1.0; count]).unwrap();
            let has_matrices = [0, 1, 0, 1].map(|number| {
                on.set_load(number).unwrap();
                let before = on.on_grids;
                on.solve(cx, 1e-6, &vec![1.0; 3 * count], &mut vec![0.0; 3 * count])
                    .unwrap();
                before
            });
            assert_eq!(has_matrices, [false, false, loads == 0, loads == 0]);
        }
    }
}
