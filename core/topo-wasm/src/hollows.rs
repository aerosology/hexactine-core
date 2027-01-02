//! What makes the inner edges of a result round.

use crate::arrays::{Float64Array, float64};
use crate::part::surface;
use crate::{Failure, context};
use topo_core::job::try_vec;
use topo_geom::struts::{Hollows, hollows};
use wasm_bindgen::prelude::*;

#[wasm_bindgen]
pub struct InnerEdges(Hollows);

#[wasm_bindgen]
impl InnerEdges {
    /// One step that the job `id` can cancel. `part`: its bodies joined, its pockets cut out. The result goes on beyond it. `taken`: three corners of each triangle
    /// with a support or a load
    #[wasm_bindgen(constructor)]
    pub fn new(
        id: u32,
        part_points: &js_sys::Float64Array,
        part_triangles: &js_sys::Uint32Array,
        points: &js_sys::Float64Array,
        triangles: &js_sys::Uint32Array,
        taken: &js_sys::Float64Array,
        round: f64,
    ) -> Result<Self, Failure> {
        let (part, result) = (surface(part_points, part_triangles)?, surface(points, triangles)?);
        let mut corners = try_vec([[0.0; 3]; 3], taken.length() as usize / 9)?;
        taken
            .slice(0, 9 * corners.len() as u32)
            .copy_to(corners.as_flattened_mut().as_flattened_mut());
        Ok(Self(hollows(&part, &result, corners, round, &context(id))?))
    }

    /// So many bodies to cut out
    pub fn count(&self) -> usize {
        self.0.count()
    }

    /// Of these bodies, as in `Smooth::numbers`
    pub fn zones(&self) -> Result<Float64Array, Failure> {
        float64(&self.0.numbers())
    }

    pub fn rounded(&self) -> u32 {
        self.0.rounded
    }

    pub fn sharp(&self) -> u32 {
        self.0.sharp
    }
}
