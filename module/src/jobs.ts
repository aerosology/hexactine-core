import { createSurfaceAdjustment } from './adjust';
import { createPartCheck } from './check';
import type { LoadedCore } from './core-load';
import { effectsOf } from './effects';
import { createFindBuckling, createFindFrequencies } from './finished';
import { issue } from './issue';
import {
  shownFrom, SYMMETRIES, type EvaluatedStress, type FaceCondition, type FindSymmetryResult, type HalfPart, type Hole, type Iteration, type JobId, type JobProgress, type JobResult, type JobSpec,
  type FitMeshResult, type OptimizeParameters, type OptimizePartSpec, type OptimizeResult, type OptimizeSpec, type Surface, type Symmetry,
} from '../../interface/protocol';
import { fromEarlier } from './load-cases/from-earlier';
import { describe, facesOf, gridOf, holesOf, meshOf, surfaceOf, type GridPlan, type OpenPart } from './opened-part';
import { hollowsOf, type HollowsIn } from './hollows';
import { upToPockets } from './pockets';
import { actTogether, add, badInput, counts, onGrid, onMasses, onMesh, onPart, whole, withoutWeight } from './problem';
import { createRecalculation } from './result-recalculate';
import { createSaving } from './result-save';
import { cellOf, smoothFacesOf } from './smooth';
import { createStrutDesign, createStrutReading, facesOfStruts, smoothStruts } from './struts';
import { isStep, loadKernel, readStep } from './step-file';
import { goOn, lastIteration, showKept, stateOf } from './run-state';
import type { Graphics } from './graphics';
import { ThreadChoice } from './thread-choice';

export interface RunningJob {
  /** True once the job is done. */
  step(): boolean;
  /** Whether the page may end the job after this step and still get a result. */
  canStop?(): boolean;
  /** Without `mayShow` the relay still reads the last density: its memory must not change. */
  progress(mayShow: boolean): JobProgress;
  /** Called once, when no density is being read. `stopped`: ended by the page. */
  result(stopped: boolean): JobResult;
  /** Called last; `failed` also after a cancel. */
  end(failed: boolean): void;
}

type Api = LoadedCore['api'];
type OptimizationJob = InstanceType<Api['OptimizationJob']>;
type PartProblem = InstanceType<Api['PartProblem']>;

function copy(view: Float32Array): Float32Array {
  try {
    return view.slice();
  } catch {
    throw issue('out-of-memory', `not enough memory for ${String(view.byteLength)} more bytes`);
  }
}

function parametersOf(api: Api, parameters: OptimizeParameters): InstanceType<Api['OptimizationParameters']> {
  const p = new api.OptimizationParameters();
  p.volume_fraction = parameters.volumeFraction;
  p.penalty = parameters.penalty;
  p.epsilon = parameters.epsilon;
  p.filter_radius = parameters.filterRadius;
  p.move_limit = parameters.moveLimit;
  p.beta_interval = parameters.betaInterval;
  p.beta_max = parameters.betaMax;
  p.max_iterations = parameters.maxIterations;
  p.tolerance = parameters.tolerance;
  p.max_compliance = parameters.maxCompliance;
  p.max_displacement = parameters.maxDisplacement;
  p.max_stress = parameters.maxStress;
  p.conservatism = parameters.conservatism;
  p.bending_modes = parameters.bendingModes ?? false;
  p.solver_tolerance = parameters.solverTolerance;
  p.keeps_best = parameters.keepsBest ?? false;
  return p;
}

const createOptimization = (api: Api, id: JobId, spec: OptimizeSpec): OptimizationJob => onGrid(api, spec, (problem) => {
  const { symmetry, parameters, from } = spec;
  const p = parametersOf(api, parameters);
  try {
    if (symmetry) problem.keep_symmetric(numbersOf(symmetry));
    if (from) goOn(api, p, 1, from);
    return new api.OptimizationJob(id, problem, p);
  } finally {
    p.free();
  }
});

const numbersOf = (symmetry: readonly Symmetry[]): Uint8Array => Uint8Array.from(symmetry, (s) => SYMMETRIES.indexOf(s));

/** In the order of the core. */
const HALVES: readonly (HalfPart[number])[] = [null, 'kept', 'reversed'];

const isHalf = (half: HalfPart | undefined): boolean => half?.some((like) => like !== null) ?? false;

/** An analysis does not use them, so they only have to be allowed. */
const OF_NO_ANALYSIS = { volumeFraction: 1, moveLimit: 1, betaInterval: 1, betaMax: 1, maxIterations: 1, tolerance: 1 };

function createPartOptimization(api: Api, id: JobId, spec: JobSpec<'optimize-part'> | JobSpec<'analyze-part'>): OptimizationJob {
  const { surface, grid, mesh, material, conditions, symmetry, parameters } = spec;
  const problem = new api.PartProblem(
    surface.points, surface.triangles, counts(grid.cells), Float64Array.from(grid.size), Float64Array.from(grid.origin),
    material.young, material.poisson,
  );
  const p = parametersOf(api, { ...OF_NO_ANALYSIS, ...parameters });
  try {
    if (mesh) onMesh(problem, mesh);
    const withForces = spec.kind === 'analyze-part' || actForces(spec);
    for (const condition of conditions) if (withForces || !isForce(condition)) add(problem, condition);
    if (symmetry) problem.keep_symmetric(numbersOf(symmetry));
    if (spec.kind === 'analyze-part') {
      actTogether(problem, withoutWeight(spec.loads));
      if (spec.half) problem.half(Uint8Array.from(spec.half, (like) => HALVES.indexOf(like)));
      p.for_evaluation = !isHalf(spec.half);
    } else {
      const { vibration } = spec;
      if (spec.cases?.length === 0 && !vibration) throw badInput('there is no load case');
      if (spec.cases && !spec.cases.every(({ weight }) => weight > 0)) throw badInput('the weight of a load case must be above 0');
      actTogether(problem, spec.cases);
      if (spec.worst && spec.cases) problem.worst();
      if (vibration) {
        onMasses(api, material, vibration.masses, (masses, pulls) => { problem.swinging(vibration.massDensity, masses, pulls); });
        p.least_frequency = vibration.leastFrequency;
        // The core takes no other one, and has nothing to keep without a limit.
        if (vibration.leastFrequency !== undefined) p.volume_fraction = 1;
        else p.keeps_best = false;
      }
      p.coarse_iterations = spec.continuation?.coarseIterations;
      p.near_material = spec.continuation?.nearMaterial;
      const loads = Math.max(1, spec.cases?.length ?? 1);
      if (spec.from) goOn(api, p, loads, isOfEarlier(spec) ? fromEarlier(spec.from, derivativesOf(spec), remembers(spec)) : spec.from);
    }
    if (spec.mirrorEach) problem.mirror_each();
    return api.OptimizationJob.on_part(id, problem, p);
  } finally {
    p.free();
    problem.free();
  }
}

const isForce = ({ type }: FaceCondition): boolean => type === 'force' || type === 'body-force';

/** With `vibration` alone they do only if a case names them. */
const actForces = ({ cases, vibration, parameters: { maxStress, maxDisplacement } }: OptimizePartSpec): boolean =>
  !vibration || !!cases?.length || maxStress !== undefined || maxDisplacement !== undefined;

/** The number of load cases, `null` if all forces act at the same time */
function countOf(spec: OptimizePartSpec): number | null {
  if (!actForces(spec)) return 0;
  return spec.cases && spec.cases.length > 0 ? spec.cases.length : null;
}

/** Whether an earlier version may have saved a run for it that `fromEarlier` has to convert */
const isOfEarlier = ({ cases, vibration, continuation, parameters }: OptimizePartSpec): boolean =>
  !!(cases ?? vibration) && parameters.maxDisplacement === undefined && !continuation?.nearMaterial;
/** As `fromEarlier` takes them */
function derivativesOf({ cases = [], worst, vibration, parameters: { maxStress } }: OptimizePartSpec): number {
  if (vibration) return vibration.leastFrequency === undefined ? 1 : 2;
  return maxStress !== undefined ? cases.length + 1 : worst ? cases.length : 1;
}
const remembers = ({ conditions, vibration }: OptimizePartSpec): boolean => !!vibration || conditions.some(({ type }) => type === 'body-force');

/** Left out when memory runs out: the design must not be lost for it. */
function meshDensityOf(job: OptimizationJob): Pick<OptimizeResult, 'meshDensity'> {
  try {
    const meshDensity = job.mesh_density();
    return meshDensity ? { meshDensity } : {};
  } catch (e) {
    if (e instanceof Error && e.name === 'out-of-memory') return {};
    throw e;
  }
}

/** The same */
function frequencyOf(job: OptimizationJob, level: number): Pick<OptimizeResult, 'frequency'> {
  try {
    return { frequency: job.finished_frequency(level) ?? null };
  } catch (e) {
    if (e instanceof Error && e.name === 'out-of-memory') return {};
    throw e;
  }
}

/** Comes after the design, which must not be lost when memory runs out here. */
function deformationOf(job: OptimizationJob, level: number, load = 0): OptimizeResult['deformation'] {
  try {
    const solid = job.solid(level, load);
    if (!solid) return 'not-carried';
    const { stress, displacement, output, effects } = solid;
    solid.free();
    return { stress, displacement, ...(output !== undefined && { output }), ...(effects.length > 0 && { effects: effectsOf(effects) }) };
  } catch (e) {
    if (e instanceof Error && e.name === 'out-of-memory') return 'no-memory';
    if (e instanceof Error && e.name === 'not-converged') return 'not-converged';
    throw e;
  }
}

/** What an iteration takes besides the solver, counted in iterations of the solver; measured with the examples. */
const BESIDES_SOLVER = 6;
/** The same for an evaluation with the mean of the stress, which takes 1.3 to 1.4 times as long */
const BESIDES_WITH_STRESS = 8;

export function createJobs({ api, memory, graphics, threads, mostThreads }: LoadedCore): (id: JobId, spec: JobSpec) => RunningJob | Promise<RunningJob> {
  let part: OpenPart | null = null;
  /** With the number of its load cases, null if it has none. */
  let kept: { readonly job: OptimizationJob; readonly cases: number | null; readonly swings: boolean } | null = null;
  /** For `evaluate` and `deform`, with the level of the design evaluated last. Never beside `kept`. */
  let analysis: { readonly job: OptimizationJob; readonly loads: number; readonly isHalf: boolean; readonly onMesh: boolean; level: number | null } | null = null;
  /** For the last optimization, also when that goes on. Each one starts anew, as the best number depends on its size. */
  let choice: ThreadChoice | null = null;
  /** The last iteration on large cells. Small ones may want another number. */
  let coarse = 0;
  const newChoice = () => (mostThreads === undefined ? null : new ThreadChoice(threads, mostThreads, api.set_threads));
  /** The threads have no part in what the card did. Without its steps, what is left is about the same in each iteration. */
  const tellChoice = (ms: number, solverIterations: number, waited: ReturnType<Graphics['takeWaited']> = { set: 0, solve: 0, givenUp: 0 }, besides = BESIDES_SOLVER) => {
    const own = ms - waited.set - waited.solve;
    // The wait can hold steps before this one, such as those that search for contacts.
    if (own > 0) choice?.took(own, waited.solve > 0 && waited.givenUp === 0 ? besides : solverIterations + besides);
  };

  function systemCheck(id: JobId, { cells, faultAt }: JobSpec<'system-check'>): RunningJob {
    const job = new api.SystemCheckJob(id, cells, faultAt);
    // Conjugate gradients need about 2.77 iterations per cell along an edge here (32 to 192 cells).
    const expected = 2.77 * cells;
    return {
      step: () => job.step(),
      progress: () => ({ fraction: Math.min(1, job.iterations() / expected), iterations: job.iterations() }),
      result() {
        const o = job.outcome();
        const { iterations, residual, center, helped } = o;
        const checksum = o.checksum();
        o.free();
        return { kind: 'system-check', iterations, residual, center, checksum, helped };
      },
      end: () => {
        job.free();
      },
    };
  }

  function openFile(id: JobId, spec: JobSpec<'open-file'>): RunningJob | Promise<RunningJob> {
    return isStep(spec.bytes) ? openStep(id, spec) : opening(new api.OpenFileJob(id, spec.name, new Uint8Array(spec.bytes)), spec, 0);
  }

  async function openStep(id: JobId, spec: JobSpec<'open-file'>): Promise<RunningJob> {
    // The kernel is not kept: its memory cannot shrink.
    const { points, triangles, faces, lostBodies } = readStep(await loadKernel(), spec.bytes, spec.roundness);
    return opening(api.OpenFileJob.from_step(id, points, triangles, faces), spec, lostBodies);
  }

  function opening(job: InstanceType<Api['OpenFileJob']>, { angle, repair = false, turn }: JobSpec<'open-file'>, lostBodies: number): RunningJob {
    if (repair) job.mend();
    try {
      if (turn) job.turn(...turn);
    } catch (e) {
      job.free();
      throw e;
    }
    return {
      step: () => job.step(),
      progress: () => ({ fraction: job.fraction() }),
      result() {
        const read = job.take();
        if (!read) throw new Error('the file was read without a part');
        try {
          const result = describe(read, facesOf(read, angle), lostBodies);
          part?.free();
          part = read;
          return result;
        } catch (e) {
          read.free(); // the part before it stays open
          throw e;
        }
      },
      end: () => {
        job.free();
      },
    };
  }

  function groupFaces({ angle }: JobSpec<'group-faces'>): RunningJob {
    const open = part;
    if (!open) throw badInput('no part is open');
    return {
      step: () => true,
      progress: () => {
        throw new Error('grouping faces takes one step');
      },
      result: () => ({ kind: 'group-faces', faces: facesOf(open, angle) }),
      end: () => undefined,
    };
  }

  function planGrid(id: JobId, { cellSize, symmetry, continuation = false, layer = false }: JobSpec<'plan-grid'>): RunningJob {
    const open = part;
    if (!open) throw badInput('no part is open');
    let plan: GridPlan | undefined;
    return {
      step() {
        plan = layer ? open.plan_layer(id, cellSize, numbersOf(symmetry)) : open.plan(id, cellSize, numbersOf(symmetry), continuation);
        return true;
      },
      progress: () => {
        throw new Error('planning a grid takes one step');
      },
      result() {
        if (!plan) throw new Error('there is no plan');
        return { kind: 'plan-grid', grid: gridOf(plan), cells: plan.cells(), thin: plan.thin() };
      },
      end: () => {
        plan?.free();
      },
    };
  }

  function fitMesh(id: JobId, { cellSize, angle, layer = false }: JobSpec<'fit-mesh'>): RunningJob {
    const open = part;
    if (!open) throw badInput('no part is open');
    let fitted: FitMeshResult | undefined;
    return {
      step() {
        const made = open.body_fitted(id, cellSize, angle, layer);
        const [liesOn, worst, leftOut] = [made.lies_on(), made.worst(), made.left_out()];
        const own = made.take();
        try {
          fitted = { kind: 'fit-mesh', surface: surfaceOf(own), mesh: meshOf(own, open, layer), liesOn, worst, leftOut };
        } finally {
          own.free();
        }
        return true;
      },
      progress: () => {
        throw new Error('making a mesh takes one step');
      },
      result() {
        if (!fitted) throw new Error('there is no mesh');
        return fitted;
      },
      end: () => undefined,
    };
  }

  function findHoles(id: JobId, { surface, triangles, within }: JobSpec<'find-holes'>): RunningJob {
    let found: readonly Hole[] = [];
    return {
      step() {
        found = holesOf(api.find_holes(id, surface.points, surface.triangles, triangles, within && Float64Array.from(within.from), within && Float64Array.from(within.to)));
        return true;
      },
      progress: () => {
        throw new Error('finding holes takes one step');
      },
      result: () => ({ kind: 'find-holes', holes: found }),
      end: () => undefined,
    };
  }

  function findSymmetry(id: JobId, spec: JobSpec<'find-symmetry'>): RunningJob {
    let found: FindSymmetryResult['found'] = [];
    const listed = (numbers: Uint8Array): FindSymmetryResult['found'] => SYMMETRIES.flatMap((symmetry, i) => (numbers[i] ? [{ symmetry, loaded: numbers[i] === 2 || numbers[i] === 3, ...(numbers[i] === 3 && { reversed: true }), ...(numbers[i] === 4 && { each: true }) }] : []));
    return {
      step() {
        const material = { young: 1, poisson: 0 }; // does not matter here, nor does the grid of a part
        if (!('surface' in spec)) {
          found = listed(onGrid(api, { ...spec, material }, (problem) => problem.symmetries()));
          return true;
        }
        const { mesh } = spec;
        onPart(api, { ...spec, material }, (problem) => {
          actTogether(problem, withoutWeight(spec.loads));
          found = listed(problem.symmetries(id));
          if (!mesh) return;
          onMesh(problem, mesh);
          const fits = problem.mesh_symmetries(id, numbersOf(found.map((f) => f.symmetry)));
          found = found.map((f, i) => ({ ...f, mesh: fits[i] === 2 ? 'divided' : fits[i] === 1 ? 'crossed' : 'other' }));
        });
        return true;
      },
      progress: () => {
        throw new Error('finding symmetries takes one step');
      },
      result: () => ({ kind: 'find-symmetry', found }),
      end: () => undefined,
    };
  }

  function saveMesh(id: JobId, spec: JobSpec<'save-mesh'>): RunningJob {
    let bytes: Uint8Array | undefined;
    const { density, stress, displacement } = spec.format === 'vtu' ? spec : {};
    const write = (problem: PartProblem): void => {
      if ('mesh' in spec) onMesh(problem, spec.mesh);
      bytes = problem.mesh_file(id, spec.format === 'vtu', density, stress, displacement);
    };
    return {
      step() {
        const about = { conditions: [], material: { young: 1, poisson: 0 } }; // without effect here
        if ('mesh' in spec) onPart(api, { ...about, surface: { points: new Float64Array(), triangles: new Uint32Array() } }, write);
        else onPart(api, { ...about, surface: spec.surface }, write, spec.grid);
        return true;
      },
      progress: () => {
        throw new Error('writing a mesh takes one step');
      },
      result() {
        if (!bytes) throw new Error('there is no file');
        return { kind: 'save-mesh', bytes };
      },
      end: () => undefined,
    };
  }

  function surfaceAround(id: JobId, { grid, density, level, pockets = [], ofMesh = false, around: given }: Pick<JobSpec<'save-result'>, 'grid' | 'density' | 'level' | 'pockets' | 'ofMesh' | 'around'>): Surface {
    if (given) return given;
    const around = new api.IsoSurface(id, counts(grid.cells), Float64Array.from(grid.size), Float64Array.from(grid.origin), pockets.length ? upToPockets(grid, density, pockets, ofMesh) : density, level);
    try {
      return { points: around.points(), triangles: around.triangles() };
    } finally {
      around.free();
    }
  }

  const hollowsIn = (id: JobId, { surface, held, loaded, moved }: Pick<JobSpec<'save-result'>, 'surface' | 'held' | 'loaded' | 'moved'>): HollowsIn => (sides, result, round) =>
    hollowsOf(api, id, sides, result, surface, Uint32Array.from([held, loaded, ...moved].flatMap((triangles) => [...triangles])), round);

  function recalculate(id: JobId, spec: JobSpec<'recalculate'>): Promise<RunningJob> {
    return createRecalculation(spec, () => surfaceAround(id, spec), hollowsIn(id, spec), ({ points, triangles }) =>
      onPart(api, spec, (problem) => new api.RecalculationJob(id, points, triangles, problem, spec.cellSize, spec.reach, false), spec.grid));
  }

  /** In the memory of the core. */
  const densityIn = (job: OptimizationJob): Float32Array => {
    const at = job.show_density();
    return new Float32Array(memory.buffer, at, job.nodes());
  };

  function release(): void {
    kept?.job.free();
    kept = null;
    analysis?.job.free();
    analysis = null;
  }

  function analyzePart(id: JobId, spec: JobSpec<'analyze-part'>): RunningJob {
    release();
    const job = createPartOptimization(api, id, spec);
    analysis = { job, loads: Math.max(1, spec.loads?.length ?? 1), isHalf: isHalf(spec.half), onMesh: spec.mesh !== undefined, level: null };
    if (graphics) job.accelerate(graphics.set, graphics.solve);
    choice = newChoice();
    return {
      step() {
        job.step();
        return job.started();
      },
      progress: () => ({}) as never,
      result: () => ({ kind: 'analyze-part', zones: job.zones() }),
      end: (failed) => {
        if (failed) release();
      },
    };
  }

  /** One step of what `analyze-part` has placed. */
  function analyzed(id: JobId, use: (of: NonNullable<typeof analysis>) => JobResult): RunningJob {
    const of = analysis;
    if (!of) throw badInput('there is no part that was placed for this');
    of.job.go_on_as(id);
    let result: JobResult | undefined;
    if (choice) api.set_threads(choice.threads);
    return {
      step() {
        result = use(of);
        return true;
      },
      progress: () => {
        throw new Error('an analysis takes one step');
      },
      result() {
        if (!result) throw new Error('there is no analysis');
        return result;
      },
      end(failed) {
        if (choice) api.set_threads(threads);
        if (failed) release();
      },
    };
  }

  const evaluate = (id: JobId, { design, beta, stress }: JobSpec<'evaluate'>): RunningJob => analyzed(id, (of) => {
    if (of.isHalf) throw badInput('half of a part is only for `place-density` and `displace`');
    const used = choice?.inUse ?? threads;
    if (choice) api.set_threads(used);
    const start = performance.now();
    const found = of.job.evaluate(design, beta, Boolean(stress));
    const { compliances, compliance_changes: changes, stresses, stress_changes: stressChanges, volume, volume_change: volumeDerivative, solver_iterations: solverIterations } = found;
    found.free();
    const density = copy(densityIn(of.job));
    of.level = shownFrom(density);
    const waited = graphics?.takeWaited();
    tellChoice(performance.now() - start, (stress ? 2 : 1) * solverIterations, waited, stress ? BESIDES_WITH_STRESS : BESIDES_SOLVER);
    // The choice does not hear of it: how long it takes has little to do with these iterations.
    const highest = stress?.finished ? of.job.finished_stress() : [];
    const after = graphics?.takeWaited();
    const stressOf = (i: number): EvaluatedStress | undefined => {
      const [meanDerivative, finished] = [stressChanges[i], highest[i]];
      return meanDerivative && { mean: stresses[i] ?? NaN, meanDerivative, ...(finished !== undefined && { finished: Number.isNaN(finished) ? 'not-carried' : finished }) };
    };
    const loads = changes.map((complianceDerivative, i) => {
      const own = stressOf(i);
      return { compliance: compliances[i] ?? NaN, complianceDerivative, ...(own && { stress: own }) };
    });
    return { kind: 'evaluate', loads, volume, volumeDerivative, density, ...meshDensityOf(of.job), solverIterations, threads: used, ...(waited && after && { graphics: { set: waited.set + after.set, solve: waited.solve + after.solve, givenUp: waited.givenUp + after.givenUp } }) };
  });

  const deform = (id: JobId): RunningJob => analyzed(id, ({ job, loads, level }) => {
    if (level === null) throw badInput('no design was evaluated');
    return { kind: 'deform', loads: Array.from({ length: loads }, (_, load) => deformationOf(job, level, load)) };
  });

  const placeDensity = (id: JobId, { density, level }: JobSpec<'place-density'>): RunningJob => analyzed(id, (of) => {
    if (of.onMesh) throw badInput('a density can only be placed in a grid of cubes, not on a mesh');
    of.level = null;
    const placed = of.job.place_density(density, level);
    const { volumes, filled } = placed;
    placed.free();
    return { kind: 'place-density', volumes, filled, loads: Array.from({ length: of.loads }, (_, load) => of.job.load(load)) };
  });

  const displace = (id: JobId, { forces, load = 0, inBalance = false, tolerance }: JobSpec<'displace'>): RunningJob => analyzed(id, ({ job, onMesh }) => {
    if (onMesh) throw badInput('any forces can only move a part in a grid of cubes, not on a mesh');
    const [number = 0] = whole([load], 'number of the load');
    if (tolerance !== undefined) {
      const all = forces.map((force) => {
        const moved = job.displace_roughly(number, force, tolerance);
        if (!moved) return { displacement: 'not-carried' as const, left: null };
        const { displacement, left } = moved;
        moved.free();
        return { displacement, left };
      });
      return { kind: 'displace', displacements: all.map((of) => of.displacement), left: all.map((of) => of.left) };
    }
    return { kind: 'displace', displacements: forces.map((force) => job.displace(number, force, inBalance) ?? 'not-carried') };
  });

  const differentiate = (id: JobId, { displacements, weights, byDensity, load = 0 }: JobSpec<'differentiate'>): RunningJob => analyzed(id, ({ job, onMesh }) => {
    if (onMesh) throw badInput('this derivative is only for a grid of cubes, not for a mesh');
    if (weights.length !== displacements.length || displacements.some(({ length }) => length !== 3 * byDensity.length)) throw badInput('each displacement needs a weight and three values for each node');
    const all = new Float32Array(3 * byDensity.length * displacements.length);
    displacements.forEach((one, i) => { all.set(one, i * one.length); });
    const [number = 0] = whole([load], 'number of the load');
    return { kind: 'differentiate', derivative: job.differentiate(number, Float64Array.from(weights), all, byDensity) };
  });

  function optimization({ job, cases, swings }: NonNullable<typeof kept>): RunningJob {
    const { set_threads } = api;
    if (choice) set_threads(choice.inUse);
    let done = false;
    let reported = lastIteration(job)?.number ?? 0;
    let fresh: Iteration[] = [];
    const takeFresh = () => {
      const taken = fresh;
      fresh = [];
      return taken;
    };
    /** The core's memory itself when shared; otherwise a copy, since a message would carry all of the memory. */
    const show = (): Float32Array => {
      const view = densityIn(job);
      return view.buffer instanceof ArrayBuffer ? copy(view) : view;
    };
    return {
      step() {
        const start = performance.now();
        const used = choice?.inUse ?? threads;
        done = job.step();
        const ms = performance.now() - start;
        const last = lastIteration(job);
        if (last && last.number !== reported) {
          reported = last.number;
          const waited = graphics?.takeWaited();
          fresh.push({ ...last, threads: used, ...(waited && { graphics: waited }) });
          if (choice && last.number === coarse) {
            choice = newChoice();
            set_threads(threads);
          } else if (!job.changed_cells()) tellChoice(ms, last.solverIterations, waited);
        }
        return done;
      },
      // No design exists while the part is being placed.
      canStop: () => reported > 0,
      progress(mayShow) {
        const density = mayShow && fresh.length > 0 ? show() : null;
        return { iterations: takeFresh(), density };
      },
      result(stopped) {
        if (choice) set_threads(choice.threads);
        const best = showKept(job);
        const density = copy(show());
        const level = shownFrom(density);
        // In the order of the command line, so that both agree in every digit
        const frequency = swings && frequencyOf(job, level);
        const deformations = Array.from({ length: cases ?? 1 }, (_, load) => deformationOf(job, level, load));
        return {
          kind: 'optimize',
          ended: stopped ? 'stopped' : job.converged() ? 'converged' : 'max-iterations',
          iterations: takeFresh(),
          density,
          ...meshDensityOf(job),
          ...frequency,
          ...(best && { kept: best }),
          state: stateOf(job),
          deformation: deformations[0] ?? 'not-carried',
          ...(cases !== null && { deformations }),
        };
      },
      end(failed) {
        if (choice) set_threads(threads);
        if (!failed) return;
        kept = null;
        job.free();
      },
    };
  }

  return (id, spec) => {
    // Not for this job: the last one ended with solving for the deformation, or was cancelled.
    graphics?.takeWaited();
    switch (spec.kind) {
      case 'system-check':
        return systemCheck(id, spec);
      case 'open-file':
        return openFile(id, spec);
      case 'group-faces':
        return groupFaces(spec);
      case 'plan-grid':
        return planGrid(id, spec);
      case 'fit-mesh':
        return fitMesh(id, spec);
      case 'find-holes':
        return findHoles(id, spec);
      case 'find-symmetry':
        return findSymmetry(id, spec);
      case 'save-result':
        return createSaving(
          spec, () => surfaceAround(id, spec), (around, struts) => facesOfStruts(api, id, around, struts, spec.deviation), (shape) => smoothStruts(api, id, shape),
          (cut, deviation) => smoothFacesOf(api, id, cut, spec.surface, spec.pockets ?? [], cellOf(spec.grid), deviation),
          hollowsIn(id, spec),
        );
      case 'save-mesh':
        return saveMesh(id, spec);
      case 'recalculate':
        return recalculate(id, spec);
      case 'check-part':
        return createPartCheck(api, id, spec);
      case 'read-struts':
        return createStrutReading(api, id, spec);
      case 'design-struts':
        return createStrutDesign(api, id, spec);
      case 'adjust-surface':
        return createSurfaceAdjustment(api, id, spec, () => surfaceAround(id, spec));
      case 'optimize':
      case 'optimize-part':
        release(); // first, so that there is room for the next one
        kept = spec.kind === 'optimize'
          ? { job: createOptimization(api, id, spec), cases: null, swings: false }
          : { job: createPartOptimization(api, id, spec), cases: countOf(spec), swings: !!spec.vibration };
        if (graphics) kept.job.accelerate(graphics.set, graphics.solve);
        choice = newChoice();
        coarse = spec.kind === 'optimize-part' ? (spec.continuation?.coarseIterations ?? 0) : 0;
        return optimization(kept);
      case 'find-buckling':
        release();
        return createFindBuckling(api, id, spec, graphics);
      case 'find-frequencies':
        release();
        return createFindFrequencies(api, id, spec, graphics);
      case 'analyze-part':
        return analyzePart(id, spec);
      case 'evaluate':
        return evaluate(id, spec);
      case 'deform':
        return deform(id);
      case 'place-density':
        return placeDensity(id, spec);
      case 'displace':
        return displace(id, spec);
      case 'differentiate':
        return differentiate(id, spec);
      case 'resume':
        if (!kept) throw badInput('there is no run to go on with');
        kept.job.resume(id, spec.maxIterations);
        return optimization(kept);
      default: // from a page that knows more kinds
        throw badInput(`this core has no job “${(spec as JobSpec).kind}”`);
    }
  };
}
