//! Where a problem is computed, on a grid of cubes or on a free mesh, behind one interface for the optimizer.

use crate::accelerator::Accelerator;
use crate::job::{Context, JobError, try_collect};

/// Cells and nodes are numbered x first, then y, then z.
///
/// A plane problem is one layer of cells with every z component fixed (plane strain); its thickness is `size[2]`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Grid {
    pub cells: [usize; 3],
    pub size: [f64; 3],
    pub origin: [f64; 3],
}

impl Grid {
    pub fn check(&self) -> Result<(), JobError> {
        let bad = |what: &str| Err(JobError::BadInput(what.into()));
        let nodes = self
            .cells
            .iter()
            .try_fold(1u32, |n, &c| n.checked_mul(u32::try_from(c).ok()?.checked_add(1)?));
        if self.cells.contains(&0) {
            bad("the grid needs at least one cell in each direction")
        } else if nodes.is_none() {
            bad("the grid has too many cells")
        } else if !self.size.iter().all(|h| h.is_finite() && *h > 0.0) {
            bad("the cells need a positive size")
        } else if !self.origin.iter().all(|x| x.is_finite()) {
            bad("the position of the grid is not a number")
        } else {
            Ok(())
        }
    }

    pub fn cell_count(&self) -> usize {
        self.cells.iter().product()
    }

    pub fn node_count(&self) -> usize {
        self.cells.iter().map(|c| c + 1).product()
    }

    /// Of each node
    pub fn places(&self) -> Result<Vec<[f64; 3]>, JobError> {
        try_collect((0..self.node_count()).map(|node| self.place_of(node)))
    }

    pub fn place_of(&self, node: usize) -> [f64; 3] {
        let at = place(self.cells.map(|c| c + 1), node);
        std::array::from_fn(|d| self.origin[d] + at[d] as f64 * self.size[d])
    }
}

pub fn number(count: [usize; 3], [i, j, k]: [usize; 3]) -> usize {
    i + count[0] * (j + count[1] * k)
}

pub fn place(count: [usize; 3], number: usize) -> [usize; 3] {
    [
        number % count[0],
        number / count[0] % count[1],
        number / count[0] / count[1],
    ]
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CellKind {
    Tetrahedron,
    Pyramid,
    Prism,
    Hexahedron,
}

impl CellKind {
    pub fn nodes(self) -> usize {
        match self {
            Self::Tetrahedron => 4,
            Self::Pyramid => 5,
            Self::Prism => 6,
            Self::Hexahedron => 8,
        }
    }
}

/// Numbers and order are those of the file, so results can go back into it.
///
/// The nodes of a cell: the base counterclockwise as seen from inside the cell, then the apex or, for prisms and
/// hexahedra, the opposite side in the same order. This is the order of Gmsh, and every volume is positive in it.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Mesh {
    pub points: Vec<[f64; 3]>,
    pub kinds: Vec<CellKind>,
    /// Cell after cell, `kinds[c].nodes()` for cell `c`.
    pub nodes: Vec<u32>,
}

/// Share of its stiffness that a contact keeps where the part leaves it, so that the part has a place even where
/// nothing pushes.
pub const LOOSE: f64 = 1e-8;

/// Stiffness of the void around a solid part: the ε of the parameters may be so large that the void carries load.
pub const VOID: f64 = 1e-6;

/// Of a piece of a cell that is solid where the density exceeds `level`. `middle` is the density in its middle, `range`
/// how much it varies across the piece.
pub fn share_above(level: f64, middle: f64, range: f64) -> f64 {
    let above = middle - level;
    if above >= 0.5 * range {
        1.0
    } else if above <= -0.5 * range {
        0.0
    } else {
        above / range + 0.5
    }
}

/// As [`share_above`].
pub fn stiffness_above(level: f64, middle: f64, range: f64) -> f64 {
    VOID + (1.0 - VOID) * share_above(level, middle, range)
}

pub fn range_of(values: impl Iterator<Item = f64>) -> f64 {
    let (low, high) = values.fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), x| {
        (if x < low { x } else { low }, if x > high { x } else { high })
    });
    high - low
}

/// Of the solid part
pub struct Volumes {
    /// Divided among the solid nodes around it
    pub of_nodes: Vec<f64>,
    /// For each cell of a grid the share of each of its eighths, numbered as its corners; empty for a free mesh
    pub in_cells: Vec<[f64; 8]>,
    /// Which nodes belong to bodies that are left out
    pub idle: Vec<bool>,
}

/// Of the design, at the quadrature points. At a density ρ the stress σ of solid material under the same strain counts as √ρ σ:
/// so the stress of a member that fades goes to 0, and the optimization can take it out.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StressMean {
    pub largest: f64,
    /// (∫ (√ρ σ)¹² dV / V)^(1/12), with the volume V of the part
    pub mean: f64,
}

/// What the optimizer needs of a discretization. Material, fixed components and springs of its
/// [`Problem`](crate::problem::Problem) stay as they are.
///
/// All arrays use the numbering of the problem: one value per cell, one per node, or three per node (x, y, z of node 0,
/// then of node 1, …). An implementation with another order translates here.
pub trait Discretization {
    fn cells(&self) -> usize;
    fn nodes(&self) -> usize;

    /// For every node, whether `inside` holds for all cells around it.
    fn nodes_inside(&self, inside: &dyn Fn(usize) -> bool) -> Result<Vec<bool>, JobError>;

    /// Cell to filtered nodal densities: (R² K + M) `node` = T `cell`. `node` holds the start vector.
    fn filter(&mut self, cx: &Context<'_>, cell: &[f64], node: &mut [f64]) -> Result<(), JobError>;

    /// The transposed operation for a derivative: (R² K + M) `between` = `node`, `cell` = Tᵀ `between`. `between` holds
    /// the start vector; the caller keeps one for each quantity it filters.
    fn filter_transposed(
        &mut self,
        cx: &Context<'_>,
        node: &[f64],
        between: &mut [f64],
        cell: &mut [f64],
    ) -> Result<(), JobError>;

    fn set_density(&mut self, cx: &Context<'_>, physical: &[f64]) -> Result<(), JobError>;

    /// Solid where the physical density exceeds `level`, void elsewhere, until the next `set_density`.
    /// [`Discretization::add_energy`] is not for this.
    fn set_solid(&mut self, cx: &Context<'_>, physical: &[f64], level: f64) -> Result<(), JobError>;

    /// What is solid as in [`Discretization::set_solid`]. Bodies that join no node with a `load`, three values per node,
    /// with a support are left out, as if they were void.
    fn solid_volumes(&self, physical: &[f64], level: f64, load: &[f64]) -> Result<Volumes, JobError>;

    /// The integral of the shape function of each node over the part: how much of a force per volume it carries. 0 for what
    /// is in [`weightless`](crate::problem::Problem::weightless) cells only, and in a body of a mesh that is not held along
    /// x, y and z.
    fn node_volumes(&self) -> Result<Vec<f64>, JobError>;

    /// The same for what is solid as in [`Discretization::set_solid`], divided among the solid nodes only: hardly anything
    /// holds the others. Bodies that are not held along x, y and z count as void: they
    /// would fall.
    fn solid_node_volumes(&self, physical: &[f64], level: f64) -> Result<Vec<f64>, JobError>;

    /// What is solid as in [`Discretization::set_solid`]; see [`around`](crate::bodies::around).
    fn around_bodies(&self, physical: &[f64], level: f64, at: &dyn Fn(usize) -> bool) -> Result<Vec<bool>, JobError>;

    /// uᵀ K u if all of the material were the [`VOID`] around a solid part.
    fn void_energy(&self, cx: &Context<'_>, u: &[f64]) -> Result<f64, JobError>;

    /// Under which of the loads the part moves from now on, the first one until then: where only a share of it is computed, what its
    /// mirror planes hold depends on that. The density and the contacts stay as they are.
    fn set_load(&mut self, _number: usize) -> Result<(), JobError> {
        Ok(())
    }

    /// Which of the [contacts](crate::problem::Problem::contacts) hold from the next `set_density` on; all of them
    /// until then. The others keep the share [`LOOSE`] of their stiffness.
    fn set_contact(&mut self, _holds: &[bool]) {}

    /// The force with which the part pushes on each contact, below 0 where it pulls. For one that does not hold it is
    /// the force it would have if it held.
    fn contact_forces(&self, _u: &[f64]) -> Result<Vec<f64>, JobError> {
        Ok(vec![])
    }

    /// Solves K u = f for one or several load cases, one after another in `f` and `u`. `u` holds the start vectors.
    /// Ends once the residual is `tolerance` times as large as for u = 0. Loads on fixed components are ignored. Returns the largest
    /// number of iterations.
    fn solve(&mut self, cx: &Context<'_>, tolerance: f64, f: &[f64], u: &mut [f64]) -> Result<usize, JobError>;

    /// Solves K u = f for one load from u = 0, only until the residual is `tolerance` times as large as at the start, with a `tolerance` of 1 in
    /// a single step. `left` is f - K u, 0 at fixed components.
    fn solve_roughly(
        &mut self,
        cx: &Context<'_>,
        tolerance: f64,
        f: &[f64],
        u: &mut [f64],
        left: &mut [f64],
    ) -> Result<(), JobError>;

    /// f = K u, 0 at fixed components, where u has to be 0 as well
    fn multiply(&mut self, cx: &Context<'_>, u: &[f64], f: &mut [f64]);

    /// Returns uᵀ K v of the material and of the springs over faces, without the springs per node, and adds `weight`
    /// times its derivative with respect to the physical nodal densities, at fixed u and v, to `derivative`. For the
    /// derivative of the compliance u = v and the weight is -1; its value is f·u, which includes all springs.
    fn add_energy(
        &self,
        cx: &Context<'_>,
        weight: f64,
        u: &[f64],
        v: &[f64],
        derivative: &mut [f64],
    ) -> Result<f64, JobError>;

    /// Hands the solver to a graphics card where that is possible.
    fn accelerate(&mut self, _accelerator: Box<dyn Accelerator>) {}

    /// Takes the graphics card back, for the solver that follows this one.
    fn release(&mut self) -> Option<Box<dyn Accelerator>> {
        None
    }

    /// Von Mises stress at each node, as solid material has it under the same strain; 0 at nodes without a cell. The
    /// density decides how much each cell around a node counts.
    fn von_mises(&self, cx: &Context<'_>, u: &[f64], to: &mut [f64]) -> Result<(), JobError>;

    /// For every cell, whether one of its nodes is not among the `spared`.
    fn cells_beside(&self, spared: &[bool]) -> Result<Vec<bool>, JobError>;

    /// For the density and a displacement `u`: a mean of the von Mises stress, whose square counts in each cell with one of
    /// the `weights`, above 0. Adds the derivatives of its logarithm with respect to `u` to `by_u`, and those with respect to
    /// the physical densities to `by_density`. `None` where there is no stress.
    fn stress_mean(
        &self,
        cx: &Context<'_>,
        weights: &[f64],
        u: &[f64],
        by_u: &mut [f64],
        by_density: &mut [f64],
    ) -> Result<Option<StressMean>, JobError>;

    /// What the material alone, without any springs, answers to the displacement `u`: three forces per node, right for
    /// [fixed](crate::problem::Problem::fixed) nodes only. Empty where the supports of a part are springs on its faces.
    fn answer(&self, _u: &[f64]) -> Result<Vec<f64>, JobError> {
        Ok(vec![])
    }

    /// Share of each node in the volume; they add up to 1. Volume fraction = shares · physical densities, so this is
    /// its derivative as well.
    fn volume_shares(&self) -> &[f64];
}

#[cfg(test)]
mod under_loads;

#[cfg(test)]
mod tests {
    use super::*;

    const GRID: Grid = Grid {
        cells: [60, 20, 1],
        size: [1.0; 3],
        origin: [0.0; 3],
    };

    #[test]
    fn a_grid_counts_its_cells_and_nodes() {
        assert_eq!(GRID.check(), Ok(()));
        assert_eq!((GRID.cell_count(), GRID.node_count()), (1200, 61 * 21 * 2));
    }

    #[test]
    fn an_impossible_grid_is_refused() {
        let refused = |grid: Grid| grid.check().is_err();
        let cells = |cells| Grid { cells, ..GRID };
        assert!(refused(cells([60, 0, 1])));
        assert!(refused(cells([2000, 2000, 2000])));
        assert!(refused(cells([usize::MAX, 1, 1])));
        assert!(refused(Grid {
            size: [1.0, 0.0, 1.0],
            ..GRID
        }));
        assert!(refused(Grid {
            size: [1.0, f64::NAN, 1.0],
            ..GRID
        }));
        assert!(refused(Grid {
            origin: [f64::INFINITY, 0.0, 0.0],
            ..GRID
        }));
    }
}
