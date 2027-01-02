/** Manifold does the cut: its answer is closed whatever the triangles are. */
import type { Manifold, ManifoldToplevel } from 'manifold-3d';
import { issue, messageOf } from './issue';
import { pocketIn } from './pockets';
import type { Pocket, Surface } from '../../interface/protocol';
import { hollowIn } from './hollows';
import type { Hollow } from './strut-shape';

export type Point = readonly [number, number, number];

/** Triangles that hang together, by their numbers. */
export interface Body {
  readonly shells: readonly (readonly number[])[];
  readonly volume: number;
  readonly center: Point;
}

export interface CutResult {
  readonly surface: Surface;
  readonly kept: readonly Body[];
  /** Bodies that join no force with a support, or without any force touch no support, or do not reach what a mechanism moves, unlike the ones that are kept. */
  readonly loose: readonly Body[];
  readonly joined: boolean;
  readonly faces: { readonly ofResult: number; readonly ofPart: number };
  /** The result before the cut, which reaches beyond the part. */
  readonly uncut: Surface;
  /** With `hollows`: the part that it was cut with, one body where bodies touch. */
  readonly sides?: Surface;
  /** With at least one of them: the part with them, but with its pockets still filled, which are known as cylinders. */
  readonly rounded?: Surface;
}

export interface CutSpec {
  readonly result: Surface;
  readonly part: Surface;
  /** How far the triangles may move to become fewer, before the cut. */
  readonly deviation: number;
  /** Triangles of the part. Without any of the first two kinds every body is kept. */
  readonly held: Uint32Array;
  readonly loaded: Uint32Array;
  /** Of each effector. */
  readonly moved: readonly Uint32Array[];
  /** Cut out of the part. */
  readonly pockets: readonly Pocket[];
  /** Cut out of it after that, which makes its inner edges round. Even without any the result tells `sides`. */
  readonly hollows?: readonly Hollow[];
}

export async function loadCutter(): Promise<ManifoldToplevel> {
  try {
    const [{ default: load }, { default: wasm }] = await Promise.all([import('manifold-3d'), import('manifold-3d/manifold.wasm?url')]);
    const cutter = await load({ locateFile: () => wasm });
    cutter.setup();
    return cutter;
  } catch (e) {
    throw issue('unavailable', `What cuts the result could not be loaded (${messageOf(e)}). Check the connection and try again.`);
  }
}

export const pointOf = ({ points }: Surface, p: number): Point => [points[3 * p] ?? NaN, points[3 * p + 1] ?? NaN, points[3 * p + 2] ?? NaN];
export const cornersOf = ({ triangles }: Surface, t: number): [number, number, number] => [triangles[3 * t] ?? NaN, triangles[3 * t + 1] ?? NaN, triangles[3 * t + 2] ?? NaN];
export const minus = (a: Point, b: Point): Point => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
export const dot = (a: Point, b: Point): number => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
export const cross = (a: Point, b: Point): Point => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];

function shellsOf(surface: Surface): number[][] {
  const first = Uint32Array.from({ length: surface.points.length / 3 }, (_, p) => p);
  const root = (p: number): number => {
    let at = p;
    while (first[at] !== at) {
      first[at] = first[first[at] ?? at] ?? at;
      at = first[at] ?? at;
    }
    return at;
  };
  const count = surface.triangles.length / 3;
  for (let t = 0; t < count; t++) {
    const [a, b, c] = cornersOf(surface, t);
    for (const other of [b, c]) {
      const [r, s] = [root(a), root(other)];
      first[Math.max(r, s)] = Math.min(r, s);
    }
  }
  const shells = new Map<number, number[]>();
  for (let t = 0; t < count; t++) {
    const r = root(cornersOf(surface, t)[0]);
    const shell = shells.get(r);
    if (shell) shell.push(t);
    else shells.set(r, [t]);
  }
  return [...shells.values()];
}

/** The volume is negative for a hollow. */
export function volumeOf(surface: Surface, triangles: Iterable<number>): { readonly volume: number; readonly center: Point } {
  let origin: Point | null = null;
  let volume = 0;
  const sum = [0, 0, 0];
  for (const t of triangles) {
    const corners = cornersOf(surface, t).map((p) => pointOf(surface, p));
    origin ??= corners[0] ?? null;
    const [a, b, c] = corners.map((p) => minus(p, origin ?? p)) as [Point, Point, Point];
    const part = dot(a, cross(b, c)) / 6;
    volume += part;
    for (const d of [0, 1, 2] as const) sum[d] = (sum[d] ?? 0) + (part * (a[d] + b[d] + c[d])) / 4;
  }
  const [x, y, z] = origin ?? [0, 0, 0];
  return { volume, center: [x + (sum[0] ?? 0) / volume, y + (sum[1] ?? 0) / volume, z + (sum[2] ?? 0) / volume] };
}

/** The solid angles under which the point sees the triangles add up to a full turn. It must lie on none of them. */
function isAround(surface: Surface, triangles: readonly number[], point: Point): boolean {
  let half = 0;
  for (const t of triangles) {
    const [a, b, c] = cornersOf(surface, t).map((p) => minus(pointOf(surface, p), point)) as [Point, Point, Point];
    const [x, y, z] = [Math.hypot(...a), Math.hypot(...b), Math.hypot(...c)];
    half += Math.atan2(dot(a, cross(b, c)), x * y * z + dot(a, b) * z + dot(b, c) * x + dot(c, a) * y);
  }
  return half > Math.PI;
}

export function bodiesOf(surface: Surface): Body[] {
  const shells = shellsOf(surface).map((triangles) => ({ triangles, ...volumeOf(surface, triangles) }));
  const bodies = shells.filter(({ volume }) => volume > 0).sort((a, b) => b.volume - a.volume).map((outer) => ({ outer, hollows: [] as typeof shells }));
  for (const hollow of shells.filter(({ volume }) => volume < 0)) {
    const inside = pointOf(surface, cornersOf(surface, hollow.triangles[0] ?? 0)[0]);
    // The smallest around it: a body can lie in the hollow of another one.
    bodies.findLast(({ outer }) => outer.volume > -hollow.volume && isAround(surface, outer.triangles, inside))?.hollows.push(hollow);
  }
  return bodies.map(({ outer, hollows }) => {
    const shells = [outer, ...hollows].map(({ triangles }) => triangles);
    return hollows.length ? { shells, ...volumeOf(surface, shells.flat()) } : { shells, volume: outer.volume, center: outer.center };
  });
}

/** For each triangle also the mesh it comes from and its number there. */
function meshOf(solid: Manifold): { readonly surface: Surface; readonly from: Uint32Array; readonly numbers: Uint32Array } {
  const mesh = solid.getMesh64();
  // Points where two meshes meet are there twice.
  const joined = Uint32Array.from({ length: mesh.numVert }, (_, p) => p);
  mesh.mergeFromVert.forEach((p, i) => {
    joined[p] = mesh.mergeToVert[i] ?? p;
  });
  const from = new Uint32Array(mesh.numTri);
  mesh.runOriginalID.forEach((id, run) => from.fill(id, (mesh.runIndex[run] ?? 0) / 3, (mesh.runIndex[run + 1] ?? 0) / 3));
  return { surface: compact(mesh.vertProperties, mesh.triVerts.map((p) => joined[p] ?? p)), from, numbers: mesh.faceID };
}

export function compact(points: Float64Array, triangles: Uint32Array): Surface {
  const numbers = new Int32Array(points.length / 3).fill(-1);
  let count = 0;
  const renumbered = triangles.map((p) => {
    if (numbers[p] === -1) numbers[p] = count++;
    return numbers[p] ?? 0;
  });
  const used = new Float64Array(3 * count);
  numbers.forEach((to, p) => {
    if (to >= 0) used.set(points.subarray(3 * p, 3 * p + 3), 3 * to);
  });
  return { points: used, triangles: renumbered };
}

export function cutResult(cutter: ManifoldToplevel, { result, part, deviation, held, loaded, moved, pockets, hollows }: CutSpec): CutResult {
  const { Manifold: Solid, Mesh64 } = cutter;
  const id = Solid.reserveIDs(2);
  const made: Manifold[] = [];
  const keep = (solid: Manifold): Manifold => {
    made.push(solid);
    return solid;
  };
  const numbered = (surface: Surface, original: number, numbers = Array.from({ length: surface.triangles.length / 3 }, (_, t) => t)) => {
    const triVerts = Uint32Array.from({ length: 3 * numbers.length }, (_, i) => surface.triangles[3 * (numbers[Math.floor(i / 3)] ?? 0) + (i % 3)] ?? 0);
    return keep(new Solid(new Mesh64({
      numProp: 3, vertProperties: surface.points, triVerts, runIndex: Uint32Array.of(0, triVerts.length), runOriginalID: Uint32Array.of(original), faceID: Uint32Array.from(numbers),
    })));
  };
  try {
    const whole = keep(new Solid(new Mesh64({ numProp: 3, vertProperties: result.points, triVerts: result.triangles })));
    const uncut = meshOf(keep(whole.simplify(deviation))).surface;
    // Bodies of the part may touch or overlap; the computation takes them as one.
    const inside = bodiesOf(part).map(({ shells }) => shells.flat());
    const sides = inside.length > 1 ? keep(Solid.union(inside.map((triangles) => numbered(part, id + 1, triangles)))) : numbered(part, id + 1);
    const rounding = (hollows ?? []).map((hollow) => keep(keep(hollowIn(cutter, hollow)).asOriginal()));
    const ofHollows = new Set(rounding.map((solid) => solid.originalID()));
    const out = [...pockets.map((pocket) => keep(pocketIn(cutter, pocket))), ...rounding];
    const limits = out.length ? keep(sides.subtract(keep(Solid.union(out)))) : sides;
    const { surface, from, numbers } = meshOf(keep(numbered(uncut, id).intersect(limits)));
    const bodies = bodiesOf(surface);
    if (bodies.length === 0) throw issue('bad-input', 'nothing of the result is dense enough yet: let it compute longer');

    // Taken before the cut, as the computation joins cells across gaps too narrow for them.
    const around = bodiesOf(uncut);
    const aroundTriangle = new Map(around.flatMap((body) => body.shells.flatMap((shell) => shell.map((t) => [t, body] as const))));
    const groups = Map.groupBy(bodies, ({ shells }) => {
      const [outer = []] = shells;
      const free = outer.find((t) => from[t] === id);
      if (free !== undefined) return aroundTriangle.get(numbers[free] ?? -1);
      const corner = pointOf(surface, cornersOf(surface, outer[0] ?? 0)[0]);
      return around.findLast((body) => isAround(uncut, body.shells[0] ?? [], corner));
    });
    const [isHeld, isLoaded, ...effectors] = [held, loaded, ...moved].map((triangles) => new Set(triangles));
    const touches = (some: readonly Body[], faces: ReadonlySet<number> = new Set()) =>
      some.some(({ shells }) => shells.some((shell) => shell.some((t) => from[t] === id + 1 && faces.has(numbers[t] ?? -1))));
    const carries = [...groups.values()]
      .filter((group) => touches(group, isHeld) && (loaded.length === 0 || touches(group, isLoaded)) && (effectors.length === 0 || effectors.some((faces) => touches(group, faces))))
      .flat();
    const complete = carries.length > 0 && effectors.every((faces) => touches(carries, faces));
    const kept = complete ? carries : bodies;
    const left = [new Set<number>(), new Set<number>()] as const;
    for (const { shells } of kept) for (const shell of shells) for (const t of shell) {
      // Of a pocket, each triangle for itself. Hollows make the part another one.
      if (from[t] === id + 1) left[1].add(numbers[t] ?? -1);
      else if (ofHollows.has(from[t] ?? -1)) left[1].add(-1 - t);
      else left[0].add(from[t] === id ? numbers[t] ?? -1 : -1 - t);
    }
    return {
      surface,
      kept,
      loose: bodies.filter((body) => !kept.includes(body)),
      joined: complete || held.length === 0,
      faces: { ofResult: left[0].size, ofPart: left[1].size },
      uncut,
      ...(hollows && { sides: meshOf(limits).surface }),
      ...(rounding.length > 0 && { rounded: meshOf(keep(sides.subtract(keep(Solid.union(rounding))))).surface }),
    };
  } catch (e) {
    if (e instanceof cutter.ManifoldError) throw issue('bad-input', `the part has no clear inside and outside, so nothing can be cut with it (${e.message})`);
    throw e;
  } finally {
    for (const solid of made) solid.delete();
  }
}

/** Binary, single precision. */
export function stlOf(surface: Surface): ArrayBuffer {
  const count = surface.triangles.length / 3;
  const bytes = new ArrayBuffer(84 + 50 * count);
  new Uint8Array(bytes).set(new TextEncoder().encode('Made with Hexactine, in millimeters'));
  const view = new DataView(bytes);
  view.setUint32(80, count, true);
  for (let t = 0; t < count; t++) {
    const [a, b, c] = cornersOf(surface, t).map((p) => pointOf(surface, p)) as [Point, Point, Point];
    const normal = cross(minus(b, a), minus(c, a));
    const length = Math.hypot(...normal) || 1;
    [...normal.map((x) => x / length), ...a, ...b, ...c].forEach((x, n) => {
      view.setFloat32(84 + 50 * t + 4 * n, x, true);
    });
  }
  return bytes;
}
