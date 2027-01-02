//! How the values of a box of cells lie in memory: rows along x in blocks of eight, with room behind them, so that eight
//! cells at a time need no special case at the end of a row. What lies beside the part takes no memory.

use crate::job::{JobError, room_for, try_vec};
use crate::pool::{Parts, Pool};
use std::ops::{Add, AddAssign, Mul, Neg, Range, Sub};
use std::simd::num::SimdFloat;
use std::simd::{Select, Simd, cmp::SimdPartialOrd};
use std::sync::Arc;

/// Unused values, all 0, before the first and behind the last row: a neighbor in x may be read from every row.
const PAD: usize = 8;

/// Several numbers computed at once, only with operations that round the same way everywhere.
pub trait Lanes:
    Copy + Sync + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self> + Neg<Output = Self> + AddAssign
{
    type Real: Copy + Send + Sync + Default;
    const N: usize;
    fn splat(x: f64) -> Self;
    fn load(from: &[Self::Real]) -> Self;
    fn load_single(from: &[f32]) -> Self;
    fn store(self, to: &mut [Self::Real]);
    /// # Safety
    /// `N` values can be read at `from`, and nobody writes them meanwhile.
    unsafe fn read(from: *const Self::Real) -> Self;
    /// Adds to the values at `to`.
    ///
    /// # Safety
    /// `N` values can be read and written at `to`, and nobody else uses them meanwhile.
    unsafe fn add_to(self, to: *mut Self::Real);
    fn first(count: usize) -> Self;
    fn positive(self) -> Self;
    fn total(self) -> f64;
}

macro_rules! lanes {
    ($real:ty, $n:literal) => {
        impl Lanes for Simd<$real, $n> {
            type Real = $real;
            const N: usize = $n;
            #[inline(always)]
            fn splat(x: f64) -> Self {
                Simd::splat(x as $real)
            }
            #[inline(always)]
            fn load(from: &[$real]) -> Self {
                Simd::from_slice(from)
            }
            #[inline(always)]
            fn load_single(from: &[f32]) -> Self {
                Simd::<f32, $n>::from_slice(from).cast()
            }
            #[inline(always)]
            fn store(self, to: &mut [$real]) {
                self.copy_to_slice(to);
            }
            #[inline(always)]
            unsafe fn read(from: *const $real) -> Self {
                // SAFETY: the caller's promise; a vector has the same bytes as an array.
                unsafe { from.cast::<Self>().read_unaligned() }
            }
            #[inline(always)]
            unsafe fn add_to(self, to: *mut $real) {
                // SAFETY: as above.
                unsafe { to.cast::<Self>().write_unaligned(Self::read(to) + self) }
            }
            #[inline(always)]
            fn first(count: usize) -> Self {
                Simd::from_array(std::array::from_fn(|i| if i < count { 1.0 } else { 0.0 }))
            }
            #[inline(always)]
            fn positive(self) -> Self {
                self.simd_gt(Simd::splat(0.0)).select(self, Simd::splat(0.0))
            }
            #[inline(always)]
            fn total(self) -> f64 {
                f64::from(self.reduce_sum())
            }
        }
    };
}
lanes!(f32, 8);
lanes!(f64, 4);

/// For x, y and z.
pub type Field<T> = [Vec<T>; 3];

/// Cells and nodes of a row come in blocks of this many, a multiple of every [`Lanes::N`].
pub const EIGHT: usize = 8;

/// Where the values of the nodes and cells lie. Only blocks with cells of the part have a place, and for each of them the
/// nodes around it: in the four rows of nodes around the cells the block with the same numbers and the next one. A full
/// box has all of them, one row after the other.
#[derive(Clone, Debug, PartialEq)]
pub struct Layout {
    pub cells: [usize; 3],
    /// Of an array with a value per node
    pub len: usize,
    /// Of an array with a value per cell
    pub cell_len: usize,
    /// Blocks of nodes in a row of the whole box; those of cells are one less.
    wide: usize,
    /// Rows of cells in a tile, along y and along z.
    tile: usize,
    tables: Arc<Tables>,
}

#[derive(Debug, PartialEq)]
struct Tables {
    /// Per block of nodes in the box the place of its first node, or [`NOWHERE`].
    nodes: Vec<u32>,
    /// The numbers in the box of the blocks of nodes that have a place, in the order of their places.
    there: Vec<u32>,
    /// How many blocks with a place come before each row of nodes, and at the end how many there are.
    node_rows: Vec<u32>,
    /// The same for the blocks of cells; here the place is the number of blocks before it, or [`ABSENT`].
    cells: Vec<u32>,
    cell_rows: Vec<u32>,
}

/// The place of all nodes that have none: every array is 0 there, and nobody writes to it.
pub const NOWHERE: usize = 0;
const ABSENT: u32 = u32::MAX;

/// A few cells side by side, from cell `i` on.
#[derive(Clone, Copy)]
pub struct Beam {
    pub i: usize,
    /// The places of the lower corners along x of cell `i`. Corner `c` of the cell `n` further lies at `around[c >> 1] + n +
    /// (c & 1)`: the bits of a corner say on which side it lies in x, y and z.
    pub around: [usize; 4],
    /// Of cell `i` in an array with a value per cell
    pub own: usize,
    /// Of its first eighth in an array with eight rows per row of cells, one per eighth
    pub eighth: usize,
    /// From one of these eight rows to the next
    pub row: usize,
}

impl Layout {
    /// Of a full box
    pub fn new(cells: [usize; 3]) -> Result<Self, JobError> {
        Self::of_blocks(cells, |_| true)
    }

    /// `filled([b, j, k])`: whether one of the [`EIGHT`] cells from `b * EIGHT` on in a row counts.
    pub fn of_blocks(cells: [usize; 3], filled: impl Fn([usize; 3]) -> bool) -> Result<Self, JobError> {
        let [nx, ny, nz] = cells;
        let wide = nx.div_ceil(EIGHT) + 1;
        let mut at_cells = try_vec(ABSENT, (wide - 1) * ny * nz)?;
        let mut cell_rows = try_vec(0, ny * nz + 1)?;
        let mut nodes = try_vec(NOWHERE as u32, wide * (ny + 1) * (nz + 1))?;
        let mut count = 0;
        for w in 0..ny * nz {
            let (j, k) = (w % ny, w / ny);
            for b in (0..wide - 1).filter(|b| filled([*b, j, k])) {
                at_cells[w * (wide - 1) + b] = count;
                count += 1;
                for corner in 0..4 {
                    let row = j + (corner & 1) + (ny + 1) * (k + (corner >> 1));
                    nodes[row * wide + b..][..2].fill(1);
                }
            }
            cell_rows[w + 1] = count;
        }
        let mut there = room_for(nodes.iter().filter(|n| **n > 0).count())?;
        let mut node_rows = try_vec(0, (ny + 1) * (nz + 1) + 1)?;
        for (w, row) in nodes.chunks_exact_mut(wide).enumerate() {
            for (b, place) in row.iter_mut().enumerate().filter(|(_, place)| **place > 0) {
                *place = (PAD + EIGHT * there.len()) as u32;
                there.push((w * wide + b) as u32);
            }
            node_rows[w + 1] = there.len() as u32;
        }
        Ok(Self {
            cells,
            len: EIGHT * there.len() + 2 * PAD,
            cell_len: EIGHT * count as usize,
            wide,
            tile: if nz <= 32 { 4 } else { 8 },
            tables: Arc::new(Tables {
                nodes,
                there,
                node_rows,
                cells: at_cells,
                cell_rows,
            }),
        })
    }

    /// For a grid with the directions `halved`, whose last cells may reach beyond this one.
    pub fn coarser(&self, cells: [usize; 3], halved: [bool; 3]) -> Result<Self, JobError> {
        let parts = |b: usize, d: usize| if halved[d] { 2 * b..2 * b + 2 } else { b..b + 1 };
        Self::of_blocks(cells, |[b, j, k]| {
            parts(k, 2).any(|k| parts(j, 1).any(|j| parts(b, 0).any(|b| self.beam(b * EIGHT, j, k).is_some())))
        })
    }

    /// Every block of nodes may have a place although one of cells has none.
    pub fn is_full(&self) -> bool {
        let tables = &self.tables;
        tables.there.len() == tables.nodes.len() && tables.cells.iter().all(|block| *block != ABSENT)
    }

    pub fn cell_count(&self) -> usize {
        self.cells.iter().product()
    }

    pub fn rows(&self) -> usize {
        (self.cells[1] + 1) * (self.cells[2] + 1)
    }

    /// In a full box every row of nodes has this many places.
    pub fn longest_row(&self) -> usize {
        EIGHT * self.wide
    }

    fn place_in_row(&self, w: usize, i: usize) -> usize {
        match self.tables.nodes[w * self.wide + i / EIGHT] as usize {
            NOWHERE => NOWHERE,
            first => first + i % EIGHT,
        }
    }

    #[inline(always)]
    pub fn node(&self, i: usize, j: usize, k: usize) -> usize {
        self.place_in_row(j + (self.cells[1] + 1) * k, i)
    }

    /// Of a node that has a place
    pub fn position(&self, place: usize) -> [usize; 3] {
        let block = self.tables.there[(place - PAD) / EIGHT] as usize;
        let (w, rows) = (block / self.wide, self.cells[1] + 1);
        [block % self.wide * EIGHT + place % EIGHT, w % rows, w / rows]
    }

    /// All nodes with a place: their numbers in the grid and their places.
    pub fn nodes(&self) -> impl Iterator<Item = (usize, usize)> + '_ {
        let count = self.cells[0] + 1;
        (0..self.rows()).flat_map(move |w| {
            let blocks = self.node_blocks(w);
            blocks.flat_map(move |(i, place)| (i..count.min(i + EIGHT)).map(move |n| (w * count + n, place + n - i)))
        })
    }

    /// The blocks of a row that have nodes, not only room behind the last one: their first nodes and the places of these.
    #[inline(always)]
    pub fn node_blocks(&self, w: usize) -> impl Iterator<Item = (usize, usize)> + '_ {
        let blocks = self.node_row(w).map(move |block| {
            let number = self.tables.there[block] as usize;
            ((number - w * self.wide) * EIGHT, PAD + block * EIGHT)
        });
        blocks.filter(|(i, _)| *i <= self.cells[0])
    }

    /// The blocks of a row of nodes among all that have a place.
    #[inline(always)]
    pub fn node_row(&self, w: usize) -> Range<usize> {
        self.tables.node_rows[w] as usize..self.tables.node_rows[w + 1] as usize
    }

    /// The place of the first of them
    #[inline(always)]
    pub fn first_place(&self, w: usize) -> usize {
        PAD + EIGHT * self.node_row(w).start
    }

    /// The places of a row of cells in an array with a value per cell
    pub fn cell_row(&self, j: usize, k: usize) -> Range<usize> {
        let w = j + self.cells[1] * k;
        EIGHT * self.tables.cell_rows[w] as usize..EIGHT * self.tables.cell_rows[w + 1] as usize
    }

    /// The cells from `i` on, unless they have no place.
    pub fn beam(&self, i: usize, j: usize, k: usize) -> Option<Beam> {
        let inside = [i, j, k].iter().zip(self.cells).all(|(at, count)| *at < count);
        if inside { self.in_row(j, k)(i) } else { None }
    }

    /// The cells of a row that have a place, `step` at a time.
    #[inline(always)]
    pub fn beams(&self, j: usize, k: usize, step: usize) -> impl Iterator<Item = Beam> + '_ {
        self.beams_in(j, k, 0..self.cells[0], step)
    }

    /// Those among the cells `part`, which starts at a multiple of `step`.
    #[inline(always)]
    pub fn beams_in(&self, j: usize, k: usize, part: Range<usize>, step: usize) -> impl Iterator<Item = Beam> + '_ {
        part.step_by(step).filter_map(self.in_row(j, k))
    }

    #[inline(always)]
    fn in_row(&self, j: usize, k: usize) -> impl Fn(usize) -> Option<Beam> + '_ {
        let (ny, blocks) = (self.cells[1], self.wide - 1);
        let (row, first) = (self.cell_row(j, k), j + (ny + 1) * k);
        let of_row = &self.tables.cells[(j + ny * k) * blocks..][..blocks];
        move |i| {
            let block = of_row[i / EIGHT];
            if block == ABSENT {
                return None;
            }
            let own = EIGHT * block as usize + i % EIGHT;
            Some(Beam {
                i,
                around: [0, 1, ny + 1, ny + 2].map(|step| self.place_in_row(first + step, i)),
                own,
                eighth: 7 * row.start + own,
                row: row.len(),
            })
        }
    }

    /// The values at the eight corners of the `L::N` cells of a beam.
    ///
    /// # Safety
    /// `values` has [`Layout::len`] elements, which nobody writes meanwhile; `around` comes from a [`Beam`] of this layout that
    /// starts at a multiple of `L::N`.
    #[inline(always)]
    pub unsafe fn corners<L: Lanes>(&self, values: *const L::Real, around: &[usize; 4]) -> [L; 8] {
        // SAFETY: L::N divides 8, and behind a block of cells with a place its rows of nodes have another block. So the
        // L::N values from the next node on are there.
        std::array::from_fn(|c| unsafe { L::read(values.add(around[c >> 1] + (c & 1))) })
    }

    /// Adds `sums` to the eight corners, with the same places as in [`Layout::corners`].
    ///
    /// # Safety
    /// As there, and nobody else uses the four rows meanwhile.
    #[inline(always)]
    pub unsafe fn add_to_corners<L: Lanes>(&self, sums: [L; 8], values: *mut L::Real, around: &[usize; 4]) {
        for (c, sum) in sums.into_iter().enumerate() {
            // SAFETY: as in `corners`.
            unsafe { sum.add_to(values.add(around[c >> 1] + (c & 1))) };
        }
    }

    /// Calls `task(j, k)` for every row of cells. Rows that run at the same time have no node in common, and the rows
    /// around a node always come in the same order. `cost` is roughly the nanoseconds per cell.
    pub fn cell_rows(&self, pool: &Pool, cost: usize, task: &(dyn Fn(usize, usize) + Sync)) {
        let [_, ny, nz] = self.cells;
        // Rows in a tile find each other's nodes in the cache, which hardly counts beside cells this expensive. They are those of the coarser grids,
        // where there may be a single tile for all threads.
        let t = if cost < 10_000 { self.tile } else { 1 };
        // Less work than this is not worth waking another thread for.
        let grain = if self.cell_len * cost < 40_000 { usize::MAX } else { 1 };
        for color in 0..4 {
            let (cj, ck) = (color & 1, color >> 1);
            let (across, up) = ((ny.div_ceil(t) + 1 - cj) / 2, (nz.div_ceil(t) + 1 - ck) / 2);
            pool.run(across * up, grain, &|tile| {
                let (a, b) = ((2 * (tile % across) + cj) * t, (2 * (tile / across) + ck) * t);
                for k in b..(b + t).min(nz) {
                    for j in a..(a + t).min(ny) {
                        task(j, k);
                    }
                }
            });
        }
    }

    pub fn node_rows(&self, pool: &Pool, task: &(dyn Fn(usize, usize, usize) + Sync)) {
        let (rows, across) = (self.rows(), self.cells[1] + 1);
        // A handful of rows is done before another thread wakes up.
        let grain = if self.len < 2500 { rows } else { (rows / 64).max(2) };
        pool.run(rows, grain, &|w| task(w, w % across, w / across));
    }

    /// From the numbering of the problem, `width` values per node, of which it takes `component`.
    pub fn gather(&self, pool: &Pool, width: usize, component: usize, scale: f64, from: &[f64], to: &mut [f64]) {
        let nodes = self.cells[0] + 1;
        assert!(from.len() == width * nodes * self.rows() && to.len() == self.len);
        let to = Parts::new(to);
        self.node_rows(pool, &|w, _, _| {
            let from = &from[width * nodes * w..][..width * nodes];
            for (i, place) in self.node_blocks(w) {
                // SAFETY: every item has its own row.
                let to = unsafe { to.part(place, EIGHT) };
                for (to, from) in to.iter_mut().zip(from[width * i..].chunks_exact(width)) {
                    *to = scale * from[component];
                }
            }
        });
    }

    /// The way back; adds to what is there if `add`. Nodes without a place get 0.
    #[allow(clippy::too_many_arguments)]
    pub fn scatter(
        &self,
        pool: &Pool,
        width: usize,
        component: usize,
        scale: f64,
        from: &[f64],
        to: &mut [f64],
        add: bool,
    ) {
        let nodes = self.cells[0] + 1;
        assert!(to.len() == width * nodes * self.rows() && from.len() == self.len);
        let to = Parts::new(to);
        self.node_rows(pool, &|w, _, _| {
            // SAFETY: every item has its own row.
            let to = unsafe { to.part(width * nodes * w, width * nodes) };
            if !add {
                to.iter_mut().skip(component).step_by(width).for_each(|to| *to = 0.0);
            }
            for (i, place) in self.node_blocks(w) {
                for (to, from) in to[width * i..].chunks_exact_mut(width).zip(&from[place..][..EIGHT]) {
                    to[component] += scale * from;
                }
            }
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pool::NativePool;
    use std::sync::Mutex;
    use std::sync::atomic::{AtomicU32, Ordering::SeqCst};

    #[test]
    fn rows_at_the_same_time_share_no_node() {
        let pool = NativePool::new(4).unwrap();
        let all = [[1, 1, 1], [7, 9, 1], [8, 13, 21], [3, 17, 40]];
        for (cells, cost) in all.iter().flat_map(|cells| [(*cells, 1000), (*cells, 10_000)]) {
            let layout = Layout::new(cells).unwrap();
            let users: Vec<AtomicU32> = (0..layout.len).map(|_| AtomicU32::new(0)).collect();
            let seen = Mutex::new(vec![]);
            layout.cell_rows(&pool, cost, &|j, k| {
                for row in layout.beam(0, j, k).unwrap().around {
                    assert_eq!(
                        users[row].fetch_add(1, SeqCst),
                        0,
                        "a row of nodes is used twice at once"
                    );
                }
                std::hint::spin_loop();
                for row in layout.beam(0, j, k).unwrap().around {
                    users[row].fetch_sub(1, SeqCst);
                }
                seen.lock().unwrap().push((k, j));
            });
            let mut seen = seen.into_inner().unwrap();
            seen.sort();
            let all: Vec<_> = (0..cells[2]).flat_map(|k| (0..cells[1]).map(move |j| (k, j))).collect();
            assert_eq!(seen, all);
        }
    }

    #[test]
    fn values_come_back_from_the_padded_numbering() {
        let layout = Layout::new([6, 2, 3]).unwrap();
        let pool = Pool::new();
        let nodes = 7 * 3 * 4;
        let from: Vec<f64> = (0..3 * nodes).map(|i| i as f64).collect();
        let mut back = vec![1.0; 3 * nodes];
        for c in 0..3 {
            let mut padded = vec![0.0; layout.len];
            layout.gather(&pool, 3, c, 2.0, &from, &mut padded);
            assert_eq!(padded[layout.node(5, 1, 2)], 2.0 * from[3 * (5 + 7 * (1 + 3 * 2)) + c]);
            layout.scatter(&pool, 3, c, 0.5, &padded, &mut back, true);
        }
        assert!(back.iter().zip(&from).all(|(b, f)| *b == f + 1.0));
    }
}
