/**
 * The interface between a page and a compute core that runs in a worker: the messages, and what the jobs take and return. Nothing
 * else passes between them. Arrays are moved, not copied, wherever the sender does not need them any more; no memory is shared.
 * README.md describes the order of the messages.
 */
import type { CheckPartResult, CheckPartSpec } from './check';
import type { AdjustSurfaceProgress, AdjustSurfaceResult, AdjustSurfaceSpec } from './adjust';
import type { CasesOfPart, FindBucklingResult, FindBucklingSpec, FindFrequenciesResult, FindFrequenciesSpec, SearchProgress } from './cases';
import type { DesignStrutsProgress, DesignStrutsResult, DesignStrutsSpec, ReadStrutsResult, ReadStrutsSpec, Struts } from './struts';

/** Rises with every change that a page or a core written for the number before would not understand: not before version 2.0 of the core. */
export const INTERFACE = 3;

export interface SystemCheckSpec {
  readonly kind: 'system-check';
  /** Grid cells along each edge of the cube: even, 4 to 256. */
  readonly cells: number;
  /** Tests only: a pool thread crashes in this iteration. */
  readonly faultAt?: number;
}

export interface SystemCheckResult {
  readonly kind: 'system-check';
  readonly iterations: number;
  readonly residual: number;
  readonly center: number;
  /** Of the whole solution: equal on every machine. */
  readonly checksum: string;
  /** Pieces of work done by threads other than the first. */
  readonly helped: number;
}

export interface SystemCheckProgress {
  readonly fraction: number;
  readonly iterations: number;
}

export type Vec3 = readonly [number, number, number];

/** Triangles with shared points, counterclockwise seen from outside. */
export interface Surface {
  readonly points: Float64Array;
  readonly triangles: Uint32Array;
}

/** The numbers of the faces change with the angle, so selections and loads refer to triangles. */
export interface Faces {
  readonly ofTriangle: Uint32Array;
  readonly areas: Float64Array;
  /** Two points per edge between two faces, and per open edge. */
  readonly edges: Uint32Array;
}

export type LengthUnit = 'mm' | 'cm' | 'm' | 'in';

/** Lists of edges have two points per edge. */
export interface SurfaceReport {
  readonly min: Vec3;
  readonly max: Vec3;
  readonly area: number;
  /** Null unless the surface is closed and consistently oriented. */
  readonly volume: number | null;
  readonly bodies: number;
  /** Always mm for STEP files, which are converted; otherwise a guess from the size. */
  readonly unit: LengthUnit;
  /** Triangles without an area, left out. */
  readonly dropped: number;
  /** Triangles turned to fit their neighbors. */
  readonly turned: number;
  /** With one triangle only. */
  readonly openEdges: Uint32Array;
  /** With more than two triangles. */
  readonly crowdedEdges: Uint32Array;
  /** With triangles facing opposite ways. */
  readonly twistedEdges: Uint32Array;
}

/**
 * The engine keeps the part until the next file is read. Run this and `group-faces` on an engine of their own, so that they never
 * wait for a computation.
 */
export interface OpenFileSpec {
  readonly kind: 'open-file';
  readonly name: string;
  /** Moved to the engine: empty afterwards. */
  readonly bytes: ArrayBuffer;
  /** As in `group-faces`; without effect on STEP files, which bring their faces. */
  readonly angle: number;
  /** Mends the surface where that has a clear answer; without effect on mesh files, whose surface belongs to the cells. */
  readonly repair?: boolean;
  /**
   * From version 1.17.0 on, for STEP files: by how many degrees two triangles of a curved face differ at most, 3 when left out. With 6 a part with many
   * small faces has about a quarter of the triangles, which is enough for `check-part`.
   */
  readonly roundness?: number;
  /**
   * Turns the part in steps of 90° about the origin: for x, y and z the axis of the file that points there, 1 to 3, negative for its
   * opposite. As it is in the file: [1, 2, 3]. Triangles, faces and cells keep their numbers; mirror images are refused.
   * `save-result` does not know of it: its `bytes` have to be the part as it was computed.
   */
  readonly turn?: Vec3;
}

/** What was changed to mend a surface. What is still wrong is in the report. */
export interface SurfaceRepair {
  /** Doubled triangles, and sheets that hung on the surface by one side. */
  readonly removed: number;
  /** Points of open edges, joined with one very close by. */
  readonly joined: number;
  /** Filled with new triangles. */
  readonly holes: number;
  readonly holeArea: number;
  /** Holes too narrow to see. */
  readonly cracks: number;
  /** Edges that had more than two triangles and now belong to each piece on its own. */
  readonly separated: number;
  /** Two points per edge: the rims of the holes and the separated edges. */
  readonly places: Uint32Array;
}

export interface FreeMesh {
  readonly points: Float64Array;
  /** Nodes per cell: 4 a tetrahedron, 5 a pyramid, 6 a prism, 8 a hexahedron. */
  readonly cellSizes: Uint32Array;
  /** Cell after cell, each in the order of VTK. */
  readonly nodes: Uint32Array;
  readonly nodeOfPoint: Uint32Array;
  readonly cellOfTriangle: Uint32Array;
}

export interface PartMesh {
  readonly cells: FreeMesh;
  readonly nodes: number;
  /** Of all cells, also when the report has none. */
  readonly volume: number;
  /** About how many bytes an optimization on it takes. */
  readonly memory: number;
  /** Shows a density of the mesh in the whole part. */
  readonly grid: GridSpec;
}

export interface OpenFileResult {
  readonly kind: 'open-file';
  readonly format: 'stl' | 'msh' | 'vtu' | 'vtk' | 'inp' | 'bdf' | 'step';
  readonly surface: Surface;
  readonly faces: Faces;
  readonly report: SurfaceReport;
  /** Bodies in a STEP file that could not be read. */
  readonly lostBodies: number;
  readonly mesh: PartMesh | null;
  /** Only if the page asked for it and the file has no mesh. */
  readonly repair?: SurfaceRepair;
}

export interface OpenFileProgress {
  readonly fraction: number;
}

/** Like `plan-grid` and `fit-mesh` it needs an open part, which a crash or cancel that replaced the engine loses; `bad-input` without one. */
export interface GroupFacesSpec {
  readonly kind: 'group-faces';
  /** Neighbors belong together when their normals differ by less: degrees, above 0, at most 180. */
  readonly angle: number;
}

export interface GroupFacesResult {
  readonly kind: 'group-faces';
  readonly faces: Faces;
}

/** Cells and nodes are numbered x first, then y, then z. A plane problem has one layer along z. */
export interface GridSpec {
  readonly cells: Vec3;
  /** Of one cell. */
  readonly size: Vec3;
  /** The corner with the smallest coordinates. */
  readonly origin: Vec3;
}

/** Includes its surface. */
export interface Block {
  readonly min: Vec3;
  readonly max: Vec3;
}

/** Refused when it reaches nothing. */
export type Condition =
  /** Holds the chosen components. A plane problem fixes z everywhere. */
  | { readonly type: 'fixed'; readonly blocks: readonly Block[]; readonly components: readonly [boolean, boolean, boolean] }
  /** Force per area on the outer cell sides wholly in one of the blocks. */
  | { readonly type: 'load'; readonly blocks: readonly Block[]; readonly traction: Vec3 }
  /** Springs along x, y and z on such cell sides; the stiffness is that of all together. */
  | { readonly type: 'spring'; readonly blocks: readonly Block[]; readonly stiffness: Vec3 }
  /** Makes it a mechanism: the mean movement of such cell sides along `direction` is to become large. */
  | { readonly type: 'output'; readonly blocks: readonly Block[]; readonly direction: Vec3 }
  /** Cells with their center in the blocks. */
  | { readonly type: 'solid' | 'void'; readonly blocks: readonly Block[] };

export interface OptimizeParameters {
  /** How much of the material the part keeps; with `maxDisplacement` or `maxStress` it has to be 1. */
  readonly volumeFraction: number;
  readonly penalty: number;
  /** Stiffness of the void relative to the material. */
  readonly epsilon: number;
  /** A length. */
  readonly filterRadius: number;
  readonly moveLimit: number;
  /** β starts at 1 and doubles every so many iterations below `betaMax`. */
  readonly betaInterval: number;
  readonly betaMax: number;
  /** Counted from the very first iteration, also after going on. */
  readonly maxIterations: number;
  /**
   * Largest change of a cell density at which it counts as converged. With a limit, except `maxDisplacement` alone with one load, the densities may
   * change by less than `moveLimit` once β is large, and this becomes smaller in the same ratio. With any limit a run also goes on until β has
   * reached 8, or `betaMax` below that, and the finished part carries its loads.
   */
  readonly tolerance: number;
  /** For mechanisms only: the most compliance, forces times their movement. */
  readonly maxCompliance?: number;
  /**
   * The part then becomes as light as possible, and the finished part moves nowhere farther than this length; a run that ends early may
   * still be off. If even the full part moves farther, `bad-input` says by how much; with a `body-force` nothing does, and the part may end
   * beyond the limit, see `Iteration`. Not for mechanisms and forces of uncertain direction. From version 1.14.0 on it goes with `maxStress`, with
   * the `leastFrequency` of a `vibration` and with several `cases`: the part then keeps all limits in every one of them.
   */
  readonly maxDisplacement?: number;
  /**
   * The part becomes as light as possible, and the von Mises stress of the finished part comes close to this value from below, unless another limit
   * keeps it lower. Up to version 1.13.0 not together with `maxDisplacement`. The place of the highest stress jumps, so single iterations, also the last one, may be some percent above it. In a
   * part it does not count closer than one `filterRadius` to the faces of supports, springs, bolts and forces: at their edges the stress has
   * no value of its own and grows with every smaller cell. Faces that a support holds along their normal only are no such places, and in an
   * example of blocks it counts everywhere. If even the full part has more, the run ends with nearly all of the material and without an
   * error. The stress is that of the cells, and `recalculate` may find more, above all at sharp inner corners. Not for mechanisms and forces
   * of uncertain direction.
   */
  readonly maxStress?: number;
  /** For forces of uncertain direction, needed there and without effect otherwise, 0 to 1: weight of the scatter of the compliance beside its mean. */
  readonly conservatism?: number;
  /**
   * Off when left out. Needs `mesh`. Its hexahedra get displacements of their own to bend with (incompatible modes): one or two of them
   * through a thin wall are then more accurate than eight without. Other kinds of cells stay as they are.
   */
  readonly bendingModes?: boolean;
  /**
   * From version 1.6.0 on, 1e-10 to 1e-5, 1e-8 when left out: the solver of each iteration ends once its residual has fallen to this share. For
   * the stiffest part, 1e-6 saves up to a third of the time and shifts the compliance by less than 0.1 %. With `maxDisplacement` and
   * `maxStress` it saves as much; where the material still swings at the end of a run, every value leads to another part, on average as good.
   * A mechanism should keep the default: nobody has examined what a larger one does to it. The evaluation at the end always uses 1e-8.
   * Ignored up to version 1.13.0 with `vibration`, up to version 1.10.0 with `cases` and `maxStress`, and up to version 1.6.1 with all `cases`.
   */
  readonly solverTolerance?: number;
  /**
   * From version 1.8.0 on, only with `maxDisplacement`, `maxStress` or `leastFrequency`; off when left out. The result is then not the last design but the
   * lightest one whose finished part meets all limits, see `OptimizeResult.kept`: where struts are about as thin as the cells, the last one may be far off
   * by chance. Only designs with the largest β that has one count, from β = 8 on, and with `continuation` only those of the small cells. The
   * run itself stays the same. Without effect up to version 1.13.0 with `vibration`, and up to version 1.10.0 with `cases` and `maxStress`: there such a
   * run took up to 30 iterations more than `maxIterations` until its part met the limit, which a later version leaves to this option.
   */
  readonly keepsBest?: boolean;
}

/** Mesh refinement continuation: the design found with large cells is the start for the small ones. */
export interface MeshContinuation {
  /**
   * So many iterations, at least 1 and fewer than `maxIterations`, are computed with cells twice as large, or until they converge
   * there. Densities, design and deformation are those of the whole fine grid at any time. Where the part, its conditions or the
   * solver do not get along with the large cells, the run goes on with the small ones.
   */
  readonly coarseIterations: number;
  /**
   * From version 1.13.0 on, earlier ones ignore it. After the large cells only the small ones up to this distance from the material are computed,
   * in the length unit of the part, at least `filterRadius`. They move along with the material: every 10 iterations it is determined anew which
   * ones they are. A thin part in a large space takes less time and memory; the result changes slightly. What the large cells show only faintly
   * is lost, so they need enough iterations to form all struts; as long as the material does not join every load with a support, all cells are
   * computed. The small cells start with β = 2 or less and need enough iterations to reach `betaMax` again. Volumes remain those of the whole
   * part, and the `design` of a cell that is left out is 0.
   */
  readonly nearMaterial?: number;
}

/** What a later run needs to go on from here. */
export interface DesignState {
  /** One per computed cell: a symmetric part may need only a share of its grid or mesh. */
  readonly design: Float64Array;
  readonly iterations: number;
  readonly beta: number;
  /** Whether the part pushes on heads and nuts of bolts, 1 or 0 for each piece. Found anew when empty. */
  readonly contact?: Uint8Array;
  /** What the optimizer of a mechanism, with a limit, `vibration`, a `body-force` or `worst` remembers, a number of values per cell. */
  readonly asymptotes?: Float64Array;
  /**
   * With `maxDisplacement`: how many times as far as the design the finished part is taken to move. With `maxStress`: how many times the mean
   * stress of the design its highest one is taken to be. With `leastFrequency`: how many times 1 / frequency² of the design that of the finished
   * part is taken to be. 1 when left out. From version 1.11.0 on with several `cases` and `maxStress` one number for each of them. With several limits,
   * from version 1.14.0 on, for each case one of the displacement and one of the stress, and at the end that of the frequency. Below 0 as long as the finished
   * part does not carry the load or a mass, except with `maxDisplacement` alone.
   */
  readonly finished?: number | readonly number[];
  /**
   * With `keepsBest`: the best design so far. Leave it out for a run that goes on with other loads or supports, or that shall not end with this
   * design. One that does not meet the limit of that run is ignored.
   */
  readonly kept?: KeptDesign;
}

export interface KeptDesign {
  readonly iteration: Iteration;
  /** Physical densities, one per computed node */
  readonly density: Float64Array;
  /** As in `DesignState`, during this iteration */
  readonly contact?: Uint8Array;
}

/**
 * In the order of the core: mirror planes normal to an axis, mirror planes between two axes, turns by 90°; all through the middle
 * of the part.
 */
export const SYMMETRIES = ['x', 'y', 'z', 'x=y', 'x=-y', 'y=z', 'y=-z', 'z=x', 'z=-x', 'turn-x', 'turn-y', 'turn-z'] as const;
export type Symmetry = (typeof SYMMETRIES)[number];

/** Lays a grid of cubes around the open part, which must be closed. */
export interface PlanGridSpec {
  readonly kind: 'plan-grid';
  /** In the length of the file. */
  readonly cellSize: number;
  /** The grid falls onto itself under these. */
  readonly symmetry: readonly Symmetry[];
  /** For a run with `continuation`: the grid can then be divided into cells twice as large. */
  readonly continuation?: boolean;
  /** For a plane problem, without `continuation`: a single layer of cells, as thick as the part along z. */
  readonly layer?: boolean;
}

export interface PlanGridResult {
  readonly kind: 'plan-grid';
  readonly grid: GridSpec;
  readonly cells: number;
  /** Triangles behind which the part is thinner than three cells, and the nearly as thin ones connected to them. */
  readonly thin: Uint32Array;
}

/**
 * Makes hexahedra that follow the faces of the open part, which must be closed and in one piece. If the cells are too large for its
 * thin walls, `bad-input` says so. It is meant to be computed with `bendingModes`.
 */
export interface FitMeshSpec {
  readonly kind: 'fit-mesh';
  /** In the length of the file. */
  readonly cellSize: number;
  /** As in `group-faces`. */
  readonly angle: number;
  /**
   * For a plane problem: a single layer of cells, with one layer along z in `mesh.grid` too. The part has to be flat, of the same
   * thickness throughout, along z.
   */
  readonly layer?: boolean;
}

export interface FitMeshResult {
  readonly kind: 'fit-mesh';
  /**
   * That of the mesh, for `optimize-part`: two triangles after one another for each side of a cell. Its flat sides differ a little from
   * the round faces of the part.
   */
  readonly surface: Surface;
  readonly mesh: PartMesh;
  /** For each triangle of `surface` the one of the part that it lies on: conditions refer to the triangles of `surface`. */
  readonly liesOn: Uint32Array;
  /** The smallest scaled Jacobian: 1 is a right angle in every corner, 0 a flat one. */
  readonly worst: number;
  /** Share of the surface of the part in faces narrower than a cell, which the mesh leaves out. */
  readonly leftOut: number;
}

/**
 * Where a force of uncertain direction points; its size stays. Around an axis, 0 to 2 for x to z, its angle to `force` is normally
 * distributed, and ± `angle` degrees, at most 90, are two standard deviations.
 */
export type Aim = 'any' | { readonly normal: number; readonly angle: number };

/** What lies at most `radius` away from `center`, in the length of the surface: a circle on a flat face. */
export interface Spot {
  readonly center: Vec3;
  readonly radius: number;
}

/** What lies between the planes through both points, across the line from one to the other: in a hole, some of its depth. */
export interface Stretch {
  readonly from: Vec3;
  readonly to: Vec3;
}

/**
 * In the length of the surface of the part and its coordinates. A box along x, y and z, or a cylinder between the centers of its two
 * ends. From version 1.4.0 on also a cone, whose `radii` are those at `from` and `to`, one of which may be 0, and what a closed `surface`
 * encloses, such as that of another part from `open-file`.
 */
export type Body =
  | { readonly kind: 'box'; readonly min: Vec3; readonly max: Vec3 }
  | { readonly kind: 'cylinder'; readonly from: Vec3; readonly to: Vec3; readonly radius: number }
  | { readonly kind: 'cone'; readonly from: Vec3; readonly to: Vec3; readonly radii: readonly [number, number] }
  | { readonly kind: 'surface' } & Surface;

/**
 * Refers to triangles, which outlast a new angle between faces; refused without any. `per`: the value is for all of them together
 * or per area. `within`: acts only on what the spot or stretch has of the triangles, exactly, whatever the cells; refused if that is nothing.
 */
export type FaceCondition =
  | { readonly type: 'fixed'; readonly triangles: Uint32Array; readonly components: readonly [boolean, boolean, boolean]; readonly within?: Spot | Stretch }
  /**
   * `at`, from version 1.4.0 on: the place where the whole force acts, which may lie beside the part, as the center of gravity of something heavy that hangs
   * on these faces. They take its moment as well and do not become stiffer. Only for a total and without `aim`.
   */
  | { readonly type: 'force'; readonly triangles: Uint32Array; readonly force: Vec3; readonly per: 'total' | 'area'; readonly aim?: Aim; readonly at?: Vec3; readonly within?: Spot | Stretch }
  /** Makes the part a mechanism: the mean movement along `direction`, a unit vector, is to become large. */
  | { readonly type: 'output'; readonly triangles: Uint32Array; readonly direction: Vec3; readonly within?: Spot | Stretch }
  /** Springs against the ground along x, y and z, zero or more: force per length, or that per area. */
  | { readonly type: 'spring'; readonly triangles: Uint32Array; readonly stiffness: Vec3; readonly per: 'total' | 'area'; readonly within?: Spot | Stretch }
  /**
   * Loose bolts through round holes along x, y or z, whose walls the triangles are: head and nut only push, on the flat face
   * around the end or in its countersink. `head` is their diameter; null: twice that of the hole or the width of its countersink.
   * `ends`: whether something pushes at the end with the smaller coordinate and at the other. `within`: a stretch along the hole.
   * Where that ends inside of it, head or nut sit in a pocket as wide as they are, which stays empty up to the end of the hole
   * whatever the zones say.
   */
  | { readonly type: 'bolt'; readonly triangles: Uint32Array; readonly head: number | null; readonly ends: readonly [boolean, boolean]; readonly within?: Stretch }
  /**
   * What lies at most `depth` away from the triangles stays solid or void. `straight`: only what lies straight behind them, along
   * their normals and so around a hole along its radius, and not what lies beside their rim; a cell that the rim passes counts.
   * The last zone on a cell counts. Forces and outputs act only where nothing stays void behind their triangles; a total is that of
   * the rest, and refused if there is none.
   */
  | { readonly type: 'solid' | 'void'; readonly triangles: Uint32Array; readonly depth: number; readonly straight?: boolean; readonly within?: Spot | Stretch }
  /** The same for the cells of the part with their center in a body, which needs no faces and may reach beyond the part. */
  | { readonly type: 'solid' | 'void'; readonly body: Body }
  /**
   * A force per volume of solid material on the whole part: its density times an acceleration, such as its own weight. It follows the
   * density of the design, several add up, and with several loads it acts together with each, unless `loads` names it. An optimization of a part with
   * nothing else to carry needs a zone that stays solid. Not a rotation, whose acceleration differs from place to place.
   */
  | { readonly type: 'body-force'; readonly force: Vec3 };

/**
 * Like `optimize`. The volume fraction refers to the part; densities and design cover the whole grid, 0 outside of the part. With
 * `mesh` the design has a value per cell of that mesh, and the densities are read off at the nodes of the grid.
 *
 * No unit is assumed: force, material and stiffness have to fit the length of the surface.
 */
export interface OptimizePartSpec extends CasesOfPart {
  readonly kind: 'optimize-part';
  /** This job may run on another engine than the one with the open part. */
  readonly surface: Surface;
  /** From `plan-grid` with the same `symmetry`, or with `mesh` from `open-file` or `fit-mesh`. */
  readonly grid: GridSpec;
  readonly mesh?: FreeMesh;
  readonly material: OptimizeSpec['material'];
  readonly conditions: readonly FaceCondition[];
  /**
   * Mirror planes that loads and supports share halve what is computed: in a grid those normal to an axis, in a `mesh` all that
   * `find-symmetry` calls `divided`. From version 1.6.0 on also with an `aim`, across planes normal to an axis; a `from` of the whole part,
   * as older versions saved it then, goes on. From version 1.18.0 on also with `vibration`, across planes normal to an axis that map the masses onto
   * each other; where they do not, the whole is computed. A `from` of the whole part goes on as the whole.
   */
  readonly symmetry?: readonly Symmetry[];
  /** Needs a grid planned for it. Changes the result a little; the compliance jumps where the cells change. */
  readonly continuation?: MeshContinuation;
  readonly parameters: OptimizeParameters;
  readonly from?: DesignState;
}

/**
 * Along x, y and z: null for the whole, otherwise what forces and displacements are beyond the plane in the middle, their mirror image `kept` or
 * `reversed`. Any force on the whole is the sum of a kept and a reversed one, so both halves together say what it does.
 */
export type HalfPart = readonly ['kept' | 'reversed' | null, 'kept' | 'reversed' | null, 'kept' | 'reversed' | null];

/**
 * Places a part for an optimizer that is not in the core: `evaluate` then says what a design does under each of the loads. The engine
 * keeps it until the next one or the next optimization, a cancel, an error or a crash. What the fields mean is as in `optimize-part`.
 */
export interface AnalyzePartSpec extends Omit<OptimizePartSpec, 'kind' | 'continuation' | 'parameters' | 'from' | keyof CasesOfPart> {
  readonly kind: 'analyze-part';
  /**
   * Each load is the forces with these numbers, counted from 0 in `conditions`, and is solved for itself; what a bolt touches may differ
   * between them. A force may be in several and has to be in one. Without it all forces are one load. From version 1.3.0 on a `body-force`
   * may be named as well: then it acts only in the loads that name it, otherwise together with each. Refused: an `output`, and with
   * several loads an `aim`.
   */
  readonly loads?: readonly (readonly number[])[];
  /**
   * From version 1.2.0 on. With several `loads`, a mirror plane of `symmetry` also halves what is computed where it keeps or reverses each of them by itself,
   * as `find-symmetry` says with `each`. Without it the whole is computed there. The cells of the design differ, see `zones`.
   */
  readonly mirrorEach?: boolean;
  /**
   * Places only the half with the smaller coordinates along x, y and z, for `place-density` and `displace`, whose grid is then that half:
   * every value per node or cell is one of it, and on the plane a node has its share of volume and loads in this half only. For parts
   * whose loads and supports `find-symmetry` calls `loaded`; `bad-input` for others, with an uneven number of cells there, a grid whose
   * middle is not that of the part, a bolt, a `mesh` or a `symmetry`.
   */
  readonly half?: HalfPart;
  readonly parameters: Pick<OptimizeParameters, 'penalty' | 'epsilon' | 'filterRadius' | 'conservatism' | 'bendingModes'>;
}

export interface AnalyzePartResult {
  readonly kind: 'analyze-part';
  /** For each cell of the design 0 if it is free, 1 if it stays solid, 2 if it stays void or lies outside of the part. */
  readonly zones: Uint8Array;
}

/** `bad-input` without an `analyze-part` before it. A series of designs that change little from one to the next is the fastest. */
export interface EvaluateSpec {
  readonly kind: 'evaluate';
  /** A density from 0 to 1 for each cell. Those that are not free keep their own. Moved to the engine: empty afterwards. */
  readonly design: Float64Array;
  /** At least 1: how sharply the filtered densities are pushed to 0 or 1. */
  readonly beta: number;
  /**
   * From version 1.1.0 on. Returns the von Mises stress of each load as well, for one more solution each. `finished`: also that of the
   * finished part, solid from `shownFrom` on, for another one. `bad-input` with an `aim`, or as with `maxStress` where supports and loads
   * are so close to everything that the stress counts nowhere.
   */
  readonly stress?: { readonly finished: boolean };
}

/** Where it counts is as for `maxStress`. The faces of all loads are left out under each of them. */
export interface EvaluatedStress {
  /**
   * Of the design: its power mean with the exponent 12 over the volume of the part, in which the stress of solid material under the same
   * strain counts times the root of the density, and close to supports and loads only a part of it. 0 without any stress.
   */
  readonly mean: number;
  readonly meanDerivative: Float64Array;
  /**
   * The highest in the finished part, `not-carried` if that does not carry the load, also if only a support or a spring right at the load
   * holds it. 0 if the part carries the load, but has material only where the stress does not count. Left out unless asked for.
   */
  readonly finished?: number | 'not-carried';
}

/** Derivatives are those with respect to each value of the design, 0 where it is not free. */
export interface EvaluateResult extends Pick<Iteration, 'solverIterations' | 'threads' | 'graphics'> {
  readonly kind: 'evaluate';
  /** In the order of `loads`. */
  readonly loads: readonly { readonly compliance: number; readonly complianceDerivative: Float64Array; readonly stress?: EvaluatedStress }[];
  /** Share of the part that is filled. */
  readonly volume: number;
  readonly volumeDerivative: Float64Array;
  /** Physical densities at the nodes, as in `OptimizeResult`. */
  readonly density: Float32Array;
  readonly meshDensity?: Float32Array;
}

/** What each load does to the design evaluated last, solid from `shownFrom` on; `bad-input` without one. */
export interface DeformSpec {
  readonly kind: 'deform';
}

export interface DeformResult {
  readonly kind: 'deform';
  /** In the order of `loads`. The `force` of one that does not belong to a load is 0 there. */
  readonly loads: readonly OptimizeResult['deformation'][];
}

/**
 * Takes a finished part in place of a design, for what forces of any kind do to it: solid where the density exceeds `level`, as
 * `save-result` makes it without smoothing. `bad-input` without an `analyze-part` before it, or with one that had a `mesh` or a `symmetry`.
 */
export interface PlaceDensitySpec {
  readonly kind: 'place-density';
  /** At the nodes of the grid. */
  readonly density: Float32Array;
  readonly level: number;
}

export interface PlaceDensityResult {
  readonly kind: 'place-density';
  /**
   * Of the solid part, divided among the nodes with a density above `level`. Bodies that join no force with a support have none. With a
   * `body-force` those that are held along x, y and z have theirs as well.
   */
  readonly volumes: Float32Array;
  /**
   * The solid share, 0 to 1, of the eight eighths of each cell, x first, then y, then z; 0 in these bodies as well. The part is as stiff
   * as if this much of its material were at the Gauss point of each.
   */
  readonly filled: Float32Array;
  /**
   * In the order of `loads`: the forces of the conditions, x, y, z of each node, with those of `body-force` on the solid part, for `displace`. The nodes on which they act may lie in
   * the void, where they find no hold. With `half` they are its share, for the half that goes on as the loads do: `reversed` where
   * `find-symmetry` says so, otherwise `kept`. In the other one they have no share.
   */
  readonly loads: readonly Float32Array[];
}

/**
 * What forces at the nodes do to the part of the last `place-density` or to the design of the last `evaluate`, whichever came later, instead of
 * those in its conditions; `bad-input` without one. Since version 1.1.0 for a design: of an `analyze-part` without `mesh` and `symmetry`, and
 * whether the supports hold it is not looked at, as it has material of any density everywhere.
 */
export interface DisplaceSpec {
  readonly kind: 'displace';
  /** x, y, z of each node. Each list acts for itself. Moved to the engine: empty afterwards. */
  readonly forces: readonly Float32Array[];
  /** What bolts touch is as under this one of the `loads`, whatever the forces, so the displacement is linear in them. Without it as under the first. */
  readonly load?: number;
  /** Each list is in balance with itself, so no support has to hold the part against it: `not-carried` is then only one without a solution. */
  readonly inBalance?: boolean;
  /**
   * Between 0 and 1: solves only until about this share of each displacement is missing, for a method that improves on it, in a fraction of the time.
   * Whether the supports hold the part is not looked at then, as with `inBalance`. Without it the displacement is as exact as in every other job.
   */
  readonly tolerance?: number;
}

export interface DisplaceResult {
  readonly kind: 'displace';
  /**
   * For each list x, y, z of each node; `not-carried`: the supports do not hold the part against it, or after `place-density` it acts on a body
   * that is left out there. Up to version 1.18.0 such a body still moved, and stiffened the part where a cell touches both.
   */
  readonly displacements: readonly (Float32Array | 'not-carried')[];
  /**
   * With a `tolerance`: the displacement is exactly that under the forces without these; null for `not-carried`. They can be larger than the
   * forces themselves where they hardly move the part.
   */
  readonly left?: readonly (Float32Array | null)[];
}

/**
 * For an optimizer of the page whose goal depends on displacements under forces of its own: how wᵢ uᵢᵀ K uᵢ + gₙ ρₙ, summed over all displacements uᵢ
 * and all nodes n, changes with each value of the design evaluated last, while the uᵢ stay as they are. K is the stiffness, ρₙ the `density` that
 * `evaluate` returned. `bad-input` without an `evaluate` after the last `analyze-part` or `place-density`, and for a `mesh` or a `symmetry`.
 * Since version 1.1.0.
 */
export interface DifferentiateSpec {
  readonly kind: 'differentiate';
  /** uᵢ: x, y, z of each node of the grid. Moved to the engine: empty afterwards. */
  readonly displacements: readonly Float32Array[];
  /** wᵢ, one for each of them. */
  readonly weights: readonly number[];
  /** gₙ, one for each node of the grid. Moved to the engine as well. */
  readonly byDensity: Float32Array;
  /** As in `displace`. */
  readonly load?: number;
}

export interface DifferentiateResult {
  readonly kind: 'differentiate';
  /** With respect to each value of the design, 0 where it is not free. */
  readonly derivative: Float64Array;
}

/** The engine keeps it for `resume` until the next one, a cancel, an error or a crash. */
export interface OptimizeSpec {
  readonly kind: 'optimize';
  readonly grid: GridSpec;
  readonly material: { readonly young: number; readonly poisson: number };
  readonly conditions: readonly Condition[];
  /** Mirror planes that loads and supports share halve what is computed. A plane has to lie between cells. */
  readonly symmetry?: readonly Symmetry[];
  readonly parameters: OptimizeParameters;
  /** Equal to the uninterrupted run up to the tolerance of the solver. */
  readonly from?: DesignState;
}

/**
 * Goes on with the run the engine still has, bit for bit like the uninterrupted one; `bad-input` without one. At a limit already
 * reached it ends without iterations.
 */
export interface ResumeSpec {
  readonly kind: 'resume';
  readonly maxIterations: number;
}

/** Compliance and volume are those of the design the iteration started with, `change` is the largest change of a cell density at its end. */
export interface Iteration {
  readonly number: number;
  readonly compliance: number;
  /** How far the output of a mechanism moves; several outputs add up. */
  readonly output?: number;
  /**
   * With `maxDisplacement`: how far the place moves that moves farthest; once β has reached 8, in the finished part, and left out while
   * that does not carry the load, or the solver gave up on it.
   */
  readonly displacement?: number;
  /**
   * With `maxStress`: the highest stress where it counts, left out as `displacement`. An estimate before β has reached 8 and, from version 1.11.0 on
   * (with `cases` always), in two of three iterations after that; the last iteration looks at the finished part, unless the run was stopped.
   */
  readonly stress?: number;
  /** With `vibration`: the slowest natural frequency of the design. */
  readonly frequency?: number;
  /** From version 1.14.0 on, with `leastFrequency`: that of the finished part, estimated and left out as `stress`. */
  readonly finishedFrequency?: number;
  readonly volume: number;
  readonly change: number;
  readonly beta: number;
  /** With several loads, of the one that took the most. */
  readonly solverIterations: number;
  /** That computed it. */
  readonly threads?: number;
  /**
   * Milliseconds the core waited for the graphics card, to hand over the system and to solve it; 0 if that did not take part. And how many
   * systems the card began and left to the processor.
   */
  readonly graphics?: { readonly set: number; readonly solve: number; readonly givenUp: number };
}

export interface OptimizeProgress {
  /** Since the last report; none while a part is still being placed. */
  readonly iterations: readonly Iteration[];
  /**
   * Physical densities, one per node, of the last of these iterations; null without one, and while the page still reads the ones
   * before.
   */
  readonly density: Float32Array | null;
}

/**
 * The density from which on material is shown, saved and solid. At the start nothing is dense yet: then half of the largest
 * value.
 */
export function shownFrom(density: Float32Array): number {
  let largest = 0;
  for (const value of density) if (value > largest) largest = value;
  return Math.min(0.5, largest / 2);
}

/** Of the part as it is saved, solid from `shownFrom` on, at the nodes of the densities, in the units of the problem. */
export interface Deformation {
  /** Von Mises. */
  readonly stress: Float32Array;
  /** x, y, z of each node. */
  readonly displacement: Float32Array;
  /** Of a mechanism: the movement of its output. */
  readonly output?: number;
  /** One per condition of a part, in their order. Left out by `optimize`. */
  readonly effects?: readonly Effect[];
}

/** What a condition does to the part. `center` is the middle of its faces. */
export type Effect =
  /** Of a zone. */
  | { readonly type: 'none' }
  /** Of a load or an output: the mean displacement of its faces, and all that pulls at them; of an output `force` is its direction. Of a force with `at` its moment is not in it. */
  | { readonly type: 'moved'; readonly center: Vec3; readonly displacement: Vec3; readonly force: Vec3 }
  /** Of a support, spring or bolt: what it does to the part, the moment about `center`. All forces on a part add up to 0. */
  | { readonly type: 'holds'; readonly center: Vec3; readonly force: Vec3; readonly moment: Vec3 };

export interface OptimizeResult {
  /** Also after `optimize-part` and `resume`. */
  readonly kind: 'optimize';
  readonly ended: 'converged' | 'max-iterations' | 'stopped';
  readonly iterations: readonly Iteration[];
  /** Physical densities, one per node, of the last iteration or of the one in `kept`. */
  readonly density: Float32Array;
  /** Only with `mesh`, and if there is memory for it: the same at the nodes of that. */
  readonly meshDensity?: Float32Array;
  /** `not-carried`: the solid part is in pieces, or a load acts beside it. `not-converged`: the solver gave up, so nobody knows whether it carries the load. */
  readonly deformation: Deformation | 'not-carried' | 'not-converged' | 'no-memory';
  /** With `cases`: of each, in their order; `deformation` is then that of the first. */
  readonly deformations?: readonly OptimizeResult['deformation'][];
  /** With `vibration`: the slowest natural frequency of the finished part; null where a mass is no longer joined to a support, nothing of the part
   *  is left, or the solver cannot tell. */
  readonly frequency?: number | null;
  /** With `keepsBest`, if an iteration before the last one is the best: `density`, `meshDensity` and `deformation` are then of it. `state` is always that after the last one. */
  readonly kept?: Iteration;
  readonly state: DesignState;
}

/** A cylinder with a flat floor around `from`, open at `to`. */
export interface Pocket {
  readonly from: Vec3;
  readonly to: Vec3;
  readonly radius: number;
}

/**
 * Makes a file of the surface around the dense parts, cut where the part ends, in millimeters. Bodies that join no force with a
 * support, or of a mechanism also with what it moves, are left out.
 */
export interface SaveResultSpec {
  readonly kind: 'save-result';
  readonly format: 'stl' | 'step';
  /** Closed. For an example the sides of its box. */
  readonly surface: Surface;
  readonly grid: GridSpec;
  readonly density: Float32Array;
  readonly level: number;
  /** From version 1.9.0 on. A closed surface instead of the one around the dense parts, such as that of `design-struts`; it is cut in the same way. */
  readonly around?: Surface;
  /**
   * From version 1.12.0 on, for the format `step`: the struts of which `design-struts` made `around`. Their straight parts become true cylinders, and
   * the joints between them few flat faces, for which `deviation` has to be above zero. About a thirtieth of the thinnest diameter is a good one.
   */
  readonly struts?: Struts;
  /**
   * From version 1.15.0 on, with `struts`: `shape` of `design-struts`. All faces are then smooth: true cylinders, and a few curved ones at each joint. Where
   * that fails, from version 1.16.0 on many curved faces follow `around` as with `smooth`, and only where that fails as well the joints have flat faces as
   * without it, see `smooth` of the result.
   */
  readonly shape?: Float64Array;
  /**
   * From version 1.16.0 on, for the format `step` and without `struts`: the surface of the result becomes few curved faces. `deviation` has to be above
   * zero, about a fifth of a cell is a good one. A few places may be farther off, up to three quarters of a cell, or twice
   * `deviation` up to a whole cell. What cannot be followed that closely, or only with a tenth more or less volume, is refused. A result that fills the part is written as without `smooth`.
   */
  readonly smooth?: boolean;
  /** How far the surface may move to need fewer triangles. The sides of the part stay exact. */
  readonly deviation: number;
  /** Triangles with a support, and with a force. Without any force every body at a support is kept, without a support all are. */
  readonly held: Uint32Array;
  readonly loaded: Uint32Array;
  /** The triangles of each effector. A body has to reach one of them as well, and each has to be reached. */
  readonly moved: readonly Uint32Array[];
  /** Cut out of the part as well: those of its bolts, see `Hole`. Material under their floors reaches up to these. */
  readonly pockets?: readonly Pocket[];
  /**
   * From version 1.21.0 on: the radius that sharp inner edges of the part get where the result has them, such as around the floor of a blind hole. A
   * little more is then cut out of the part. An edge gets half or a quarter of the radius where there is no room for it, and stays sharp where there is
   * none for that either. Supports and loads keep their whole faces. Without effect with `struts`, which have their own.
   */
  readonly round?: number;
  /** Whether the density was read off a mesh, from the file or fitted: then emptied cells may end further beside a pocket. */
  readonly ofMesh?: boolean;
  /** For the format `step`, the original STEP file: what is left of its faces is then exact. Moved to the engine. */
  readonly bytes?: ArrayBuffer;
}

export interface SaveResultResult {
  readonly kind: 'save-result';
  readonly bytes: Uint8Array;
  /** Flat faces left of the surface of the result, and triangles of the part. With `struts` or `smooth` all faces of the file count as those of the result. */
  readonly faces: { readonly ofResult: number; readonly ofPart: number };
  readonly volume: number;
  readonly bodies: number;
  readonly loose: number;
  /** False: the bodies do not join all that they have to, and none was left out. */
  readonly joined: boolean;
  /** From version 1.15.0 on, for struts in the format `step`: whether the file has smooth faces instead of flat ones at the joints. True also for curved faces. */
  readonly smooth?: boolean;
  /** From version 1.16.0 on, for curved faces as with `smooth` of `SaveResultSpec`: the farthest that they are from the surface of the result. */
  readonly farthest?: number;
  /** Together with `farthest`: the share by which the file has more volume than the surface of the result, or less if it is negative. At most about 0.1. */
  readonly more?: number;
  /** With `round`: how many inner edges of the result became round, and how many stayed sharp. */
  readonly rounded?: number;
  readonly sharp?: number;
}

export interface SaveResultProgress {
  readonly fraction: number;
}

/**
 * Writes a mesh as a file that `open-file` reads again, in the length of what it is given: `mesh`, or the cells of `grid` that lie in the
 * part at least partly, as `plan-grid` counts them. `msh` is Gmsh 2.2, `vtu` is for ParaView.
 */
export type SaveMeshSpec = {
  readonly kind: 'save-mesh';
} & ({ readonly mesh: FreeMesh } | { readonly surface: Surface; readonly grid: GridSpec }) &
  (
    | { readonly format: 'msh' }
    /**
     * At the nodes of the mesh or the grid; `stress` is von Mises, `displacement` x, y, z of each. They are written for these, and the
     * density also for each cell as the mean of its nodes.
     */
    | { readonly format: 'vtu'; readonly density?: Float32Array; readonly stress?: Float32Array; readonly displacement?: Float32Array }
  );

export interface SaveMeshResult {
  readonly kind: 'save-mesh';
  readonly bytes: Uint8Array;
}

/**
 * Computes the surface that `save-result` would save once more, on hexahedra that follow it, first with larger cells and then with
 * smaller ones: what the values change between the two tells how far they can be trusted. The stress at the surface is then far more
 * exact than that of `Deformation`, above all for a smoothed density. At a sharp inner corner and at the border of a support it has
 * no final value and grows with every smaller cell.
 *
 * `bad-input` with the reason if no size of cells follows the surface, or nothing of it carries the load.
 */
export interface RecalculateSpec extends Omit<SaveResultSpec, 'kind' | 'format' | 'bytes'> {
  readonly kind: 'recalculate';
  readonly material: OptimizeSpec['material'];
  /** On the triangles of `surface`. They act on what is left of these; a total stays the same. Zones do not count. */
  readonly conditions: readonly FaceCondition[];
  /** To begin with, in the length of the surface; that of the optimization fits. Smaller ones follow where they are needed. */
  readonly cellSize: number;
  /** For `near` of the result, in the length of the surface. */
  readonly reach?: number;
}

/** On one mesh. */
export interface Recalculated {
  /** About; cells along the surface differ. */
  readonly cellSize: number;
  readonly cells: number;
  /** One per condition, in their order; `none` also for a support of which nothing is left. */
  readonly effects: readonly Effect[];
}

export interface RecalculateResult {
  readonly kind: 'recalculate';
  /** That of the mesh with the smaller cells. */
  readonly surface: Surface;
  /** Von Mises, at the points of `surface`. */
  readonly stress: Float32Array;
  /** x, y, z of each point. */
  readonly displacement: Float32Array;
  /**
   * With `reach`: 1 for each point of `surface` at most that far from the faces of a support, spring, bolt or force, 0 for the others. With
   * the `filterRadius` of a run with `maxStress` these are the places at which it did not limit the stress.
   */
  readonly near?: Uint8Array;
  /** That mesh, whose outside is `surface`, and both values at its nodes, for `save-mesh`. */
  readonly mesh: { readonly cells: FreeMesh; readonly stress: Float32Array; readonly displacement: Float32Array };
  /** The stress all through the result, at the nodes of `grid`; 0 beyond the cells of the grid that the result reaches into. */
  readonly stressInGrid: Float32Array;
  /** The displacement there, x, y, z of each node. */
  readonly displacementInGrid: Float32Array;
  readonly values: Recalculated;
  /** With larger cells; `stress` is read off at the same points. Null if only one size of cells follows the surface: then nothing tells how exact the values are. */
  readonly larger: (Recalculated & { readonly stress: Float32Array }) | null;
  /** With `round`: as in the saved file. */
  readonly rounded?: number;
  readonly sharp?: number;
}

export interface RecalculateProgress {
  readonly fraction: number;
}

/** `bad-input` with the reason when a hole is not round, along x, y or z, or cannot hold a bolt. */
export interface FindHolesSpec {
  readonly kind: 'find-holes';
  readonly surface: Surface;
  readonly triangles: Uint32Array;
  /** As for the bolt. */
  readonly within?: Stretch;
}

/** Where a hole that widens at its end is widest. */
export interface Rim {
  readonly radius: number;
  readonly at: number;
}

/** In the length of the file. */
export interface Hole {
  readonly axis: 0 | 1 | 2;
  readonly center: Vec3;
  readonly radius: number;
  /** Along the axis, the smaller coordinate first. */
  readonly ends: readonly [number, number];
  /** Where an end does not widen, the end of the wall. */
  readonly rims: readonly [Rim, Rim];
  /** Whether a flat face for a head or a nut lies around each rim. */
  readonly flat: readonly [boolean, boolean];
  readonly cones: readonly [boolean, boolean];
  /**
   * Whether an end lies inside the hole, as the stretch ends there: then a head has a pocket, from there to that end
   * of `whole`; whether it gets in there from further out is not checked.
   */
  readonly sunk: readonly [boolean, boolean];
  /** Where the hole itself ends, if `sunk` with its chamfer or countersink; the smaller coordinate first. */
  readonly whole: readonly [number, number];
}

export interface FindHolesResult {
  readonly kind: 'find-holes';
  readonly holes: readonly Hole[];
}

/** Of a part or of the grid of `optimize`; `bad-input` as there. With `loads` each of them has to share a symmetry. */
export type FindSymmetrySpec =
  | { readonly kind: 'find-symmetry'; readonly surface: Surface; readonly mesh?: FreeMesh; readonly conditions: readonly FaceCondition[]; readonly loads?: AnalyzePartSpec['loads'] }
  | { readonly kind: 'find-symmetry'; readonly grid: GridSpec; readonly conditions: readonly Condition[] };

export interface FoundSymmetry {
  readonly symmetry: Symmetry;
  readonly loaded: boolean;
  /** `loaded`, but the loads are reversed by it. */
  readonly reversed?: true;
  /** From version 1.2.0 on. Not `loaded`, but it keeps or reverses each of the `loads` by itself: see `mirrorEach`. */
  readonly each?: true;
  /**
   * With `mesh`. `divided`: a mirror plane with borders between cells on it, so with `loaded` or `each` a share of the cells is enough.
   * `crossed`: the mesh falls onto itself, but the plane goes through cells, or it is a turn. `other`: the mesh does not fall onto
   * itself, and `optimize-part` refuses this symmetry.
   */
  readonly mesh?: 'divided' | 'crossed' | 'other';
}

export interface FindSymmetryResult {
  readonly kind: 'find-symmetry';
  /**
   * Of the shape; `loaded`: the supports have it as well, and the loads have it or are reversed by it. Zones do not count. From version 1.6.0 on
   * also with an `aim`, where only `optimize-part` and `half` use it: `analyze-part` with `symmetry` still computes the whole then.
   */
  readonly found: readonly FoundSymmetry[];
}

/** A new kind of job needs a line here and a case in `jobs.ts`. */
export interface Jobs {
  readonly 'system-check': { readonly spec: SystemCheckSpec; readonly progress: SystemCheckProgress; readonly result: SystemCheckResult };
  readonly 'open-file': { readonly spec: OpenFileSpec; readonly progress: OpenFileProgress; readonly result: OpenFileResult };
  readonly 'group-faces': { readonly spec: GroupFacesSpec; readonly progress: never; readonly result: GroupFacesResult };
  readonly 'plan-grid': { readonly spec: PlanGridSpec; readonly progress: never; readonly result: PlanGridResult };
  readonly 'fit-mesh': { readonly spec: FitMeshSpec; readonly progress: never; readonly result: FitMeshResult };
  readonly 'find-holes': { readonly spec: FindHolesSpec; readonly progress: never; readonly result: FindHolesResult };
  readonly 'find-symmetry': { readonly spec: FindSymmetrySpec; readonly progress: never; readonly result: FindSymmetryResult };
  readonly optimize: { readonly spec: OptimizeSpec; readonly progress: OptimizeProgress; readonly result: OptimizeResult };
  readonly 'optimize-part': { readonly spec: OptimizePartSpec; readonly progress: OptimizeProgress; readonly result: OptimizeResult };
  readonly 'save-result': { readonly spec: SaveResultSpec; readonly progress: SaveResultProgress; readonly result: SaveResultResult };
  readonly 'save-mesh': { readonly spec: SaveMeshSpec; readonly progress: never; readonly result: SaveMeshResult };
  readonly recalculate: { readonly spec: RecalculateSpec; readonly progress: RecalculateProgress; readonly result: RecalculateResult };
  readonly 'analyze-part': { readonly spec: AnalyzePartSpec; readonly progress: never; readonly result: AnalyzePartResult };
  readonly evaluate: { readonly spec: EvaluateSpec; readonly progress: never; readonly result: EvaluateResult };
  readonly deform: { readonly spec: DeformSpec; readonly progress: never; readonly result: DeformResult };
  readonly 'place-density': { readonly spec: PlaceDensitySpec; readonly progress: never; readonly result: PlaceDensityResult };
  readonly displace: { readonly spec: DisplaceSpec; readonly progress: never; readonly result: DisplaceResult };
  readonly differentiate: { readonly spec: DifferentiateSpec; readonly progress: never; readonly result: DifferentiateResult };
  readonly 'find-frequencies': { readonly spec: FindFrequenciesSpec; readonly progress: SearchProgress; readonly result: FindFrequenciesResult };
  readonly 'find-buckling': { readonly spec: FindBucklingSpec; readonly progress: SearchProgress; readonly result: FindBucklingResult };
  readonly 'read-struts': { readonly spec: ReadStrutsSpec; readonly progress: never; readonly result: ReadStrutsResult };
  readonly 'design-struts': { readonly spec: DesignStrutsSpec; readonly progress: DesignStrutsProgress; readonly result: DesignStrutsResult };
  readonly 'check-part': { readonly spec: CheckPartSpec; readonly progress: RecalculateProgress; readonly result: CheckPartResult };
  readonly 'adjust-surface': { readonly spec: AdjustSurfaceSpec; readonly progress: AdjustSurfaceProgress; readonly result: AdjustSurfaceResult };
  readonly resume: { readonly spec: ResumeSpec; readonly progress: OptimizeProgress; readonly result: OptimizeResult };
}
export type JobKind = keyof Jobs;
export type JobSpec<K extends JobKind = JobKind> = Jobs[K]['spec'];
export type JobProgress<K extends JobKind = JobKind> = Jobs[K]['progress'];
export type JobResult<K extends JobKind = JobKind> = Jobs[K]['result'];

export type IssueCode =
  | 'cancelled'
  | 'bad-input'
  | 'out-of-memory'
  | 'not-converged'
  | 'busy'
  | 'crashed'
  /** The engine or a library it needs could not be loaded. */
  | 'unavailable';

export interface Issue {
  readonly code: IssueCode;
  readonly message: string;
}

export interface Capabilities {
  /** Of the core. */
  readonly name: string;
  readonly version: string;
  readonly license: string;
  /** Where the source code of this version is. */
  readonly source: string;
  readonly build: 'threaded' | 'single';
  /** An optimization may choose others, see `Iteration`. */
  readonly threads: number;
  /** Logical processors of the computer. */
  readonly cores: number;
  readonly note?: string;
  /** Only if the page asked for it: the graphics card that solves, or why none does. */
  readonly graphics?: { readonly name: string } | { readonly error: string };
}

export type JobId = number;

export type ToEngine =
  /**
   * First and once. `single`: one thread, also where more are possible. `threads`: exactly so many, at most one for each logical processor;
   * without it the core chooses, and an optimization changes the number while it runs. The result is the same. `graphics`: grids of cubes are solved on the graphics card if there is one;
   * the result is as exact, but not the same bit for bit. A card that the browser
   * imitates on the processor counts only with `software-too`, for tests.
   */
  | { readonly type: 'init'; readonly build?: 'single'; readonly threads?: number; readonly graphics?: true | 'software-too' }
  | { readonly type: 'start'; readonly id: JobId; readonly spec: JobSpec }
  | { readonly type: 'cancel'; readonly id: JobId }
  /**
   * Ends an optimization after the running iteration with a `done`, at the earliest after its first one, and `design-struts` and `adjust-surface`
   * with the best part so far. Other jobs ignore it.
   */
  | { readonly type: 'stop'; readonly id: JobId }
  /** The page took the last density of the job. Until then the core sends null instead of the next one, so none pile up. */
  | { readonly type: 'density-read'; readonly id: JobId };

/** Each job ends with exactly one `done` or `failed`, or with a `fatal` of the whole engine. */
export type FromEngine =
  | { readonly type: 'ready'; readonly interface: number; readonly capabilities: Capabilities }
  | { readonly type: 'progress'; readonly id: JobId; readonly progress: JobProgress }
  | { readonly type: 'done'; readonly id: JobId; readonly result: JobResult; readonly ms: number }
  | { readonly type: 'failed'; readonly id: JobId; readonly issue: Issue }
  /** The page replaces the engine. */
  | { readonly type: 'fatal'; readonly message: string };
