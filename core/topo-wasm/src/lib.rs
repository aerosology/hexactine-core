//! What the browser sees of `topo-core` and `topo-geom`. The module (`module/src/`) is the only caller.

#![cfg_attr(not(test), warn(clippy::disallowed_methods))]

mod adjust;
mod arrays;
mod finished;
mod geometry;
mod graphics;
mod hollows;
#[cfg(target_arch = "wasm32")]
mod memory;
mod optimize;
mod part;
mod recalculate;
mod smooth;
mod struts;

use std::sync::{Mutex, PoisonError};
use topo_core::check::{Params, SystemCheck};
use topo_core::discretization::Grid;
use topo_core::job::{CancelWord, Context, Job, JobError, Status};
use topo_core::pool::Pool;
use wasm_bindgen::prelude::*;

static POOL: Pool = Pool::new();
static CANCEL: CancelWord = CancelWord::new();
static LAST_PANIC: Mutex<String> = Mutex::new(String::new());

/// Call once, in the engine worker, before anything else.
#[wasm_bindgen]
pub fn setup() {
    std::panic::set_hook(Box::new(|info| {
        let mut last = LAST_PANIC.lock().unwrap_or_else(PoisonError::into_inner);
        // The first panic is the cause; the engine's own trap follows from it.
        if last.is_empty() {
            *last = info.to_string();
        }
    }));
}

#[wasm_bindgen]
pub fn last_panic() -> String {
    LAST_PANIC.lock().unwrap_or_else(PoisonError::into_inner).clone()
}

#[wasm_bindgen]
pub fn version() -> String {
    format!(
        "{}+{}",
        env!("CARGO_PKG_VERSION"),
        option_env!("TOPO_GIT_HASH").unwrap_or("dev")
    )
}

/// Never returns: call it as the last thing in a pool worker.
#[wasm_bindgen]
pub fn pool_worker() {
    POOL.worker();
}

/// Including the engine worker. Call it once the pool workers run.
#[wasm_bindgen]
pub fn set_threads(threads: usize) {
    POOL.set_threads(threads);
}

/// The word a pool worker sets to 1 when it trapped.
#[wasm_bindgen]
pub fn pool_failed_ptr() -> *const u32 {
    POOL.failed_ptr()
}

/// The word that holds the id of the job to cancel.
#[wasm_bindgen]
pub fn cancel_ptr() -> *const u32 {
    CANCEL.as_ptr()
}

/// The same as writing `id` to `cancel_ptr`, for the build without shared memory.
#[wasm_bindgen]
pub fn cancel(id: u32) {
    CANCEL.request(id);
}

/// A [`JobError`] on its way to JavaScript: an `Error` whose `name` is the code.
#[derive(Debug)]
pub struct Failure(JobError);

impl From<JobError> for Failure {
    fn from(error: JobError) -> Self {
        Self(error)
    }
}

impl From<Failure> for JsValue {
    fn from(Failure(error): Failure) -> Self {
        let js = js_sys::Error::new(&error.to_string());
        js.set_name(error.code());
        js.into()
    }
}

fn bad(what: &str) -> Failure {
    Failure(JobError::BadInput(what.into()))
}

fn triple<T: Copy>(values: &[T], name: &str) -> Result<[T; 3], Failure> {
    values
        .try_into()
        .map_err(|_| bad(&format!("{name}: three values needed, not {}", values.len())))
}

fn grid(cells: &[u32], size: &[f64], origin: &[f64]) -> Result<Grid, Failure> {
    Ok(Grid {
        cells: triple(cells, "cells")?.map(|c| c as usize),
        size: triple(size, "cell size")?,
        origin: triple(origin, "origin")?,
    })
}

fn context(id: u32) -> Context<'static> {
    Context {
        pool: &POOL,
        cancel: &CANCEL,
        id,
    }
}

fn step(job: &mut impl Job, id: u32) -> Result<bool, Failure> {
    let status = job.step(&context(id))?;
    Ok(status == Status::Done)
}

#[wasm_bindgen]
pub struct SystemCheckJob {
    id: u32,
    job: SystemCheck,
    helped_before: u64,
}

#[wasm_bindgen]
pub struct SystemCheckOutcome {
    pub iterations: usize,
    pub residual: f64,
    pub center: f64,
    checksum: u64,
    /// Work items computed by the pool threads.
    pub helped: f64,
}

#[wasm_bindgen]
impl SystemCheckJob {
    #[wasm_bindgen(constructor)]
    pub fn new(id: u32, cells: usize, fault_at: Option<usize>) -> Result<Self, Failure> {
        let params = Params {
            fault_at,
            ..Params::new(cells)
        };
        let job = SystemCheck::new(params)?;
        Ok(Self {
            id,
            job,
            helped_before: POOL.helped(),
        })
    }

    pub fn step(&mut self) -> Result<bool, Failure> {
        step(&mut self.job, self.id)
    }

    pub fn iterations(&self) -> usize {
        self.job.iterations()
    }

    pub fn outcome(&self) -> SystemCheckOutcome {
        let o = self.job.outcome();
        SystemCheckOutcome {
            iterations: o.iterations,
            residual: o.residual,
            center: o.center,
            checksum: o.checksum,
            helped: (POOL.helped() - self.helped_before) as f64,
        }
    }
}

#[wasm_bindgen]
impl SystemCheckOutcome {
    /// 16 hexadecimal digits.
    pub fn checksum(&self) -> String {
        format!("{:016x}", self.checksum)
    }
}
