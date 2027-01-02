/** The sharp inner edges of the part where a result has them: made round by cutting a little more out of the part. */
import type { Manifold, ManifoldToplevel } from 'manifold-3d';
import type { OcctKernel } from 'occt-wasm';
import type { JobId, Surface } from '../../interface/protocol';
import type { LoadedCore } from './core-load';
import { frameOf } from './pockets';
import { cutResult, type CutResult, type CutSpec } from './result-mesh';
import { zoneInStep, zoneReader, type Hollow } from './strut-shape';

type Shape = ReturnType<OcctKernel['importStep']>;

/** Around an axis, and around the bar of a ring */
const SIDES = [64, 24] as const;
/** What OpenCascade takes out of the part for one of them, in shares of what it is by triangles. It is less where another one was before, and more where a hole of triangles has corners. */
const [LEAST, MOST] = [0.3, 1.3];
/** Of the volume of the part, as OpenCascade tells it */
const EXACT = 1e-7;

export interface Hollows {
  readonly zones: readonly Hollow[];
  /** Inner edges that the result has: how many become round, and how many do not. */
  readonly rounded: number;
  readonly sharp: number;
}

/** `sides`: what the result is cut with. */
export type HollowsIn = (sides: Surface, result: Surface, round: number) => Hollows;

export interface RoundedCut extends Pick<Hollows, 'rounded' | 'sharp'> {
  readonly cut: CutResult;
  readonly hollows: readonly Hollow[];
  /** What it is cut with without these */
  readonly sides: Surface;
}

/** `sides`: what the result is cut with. `taken`: triangles of the part with a support or a load. */
export function hollowsOf(api: LoadedCore['api'], id: JobId, sides: Surface, result: Surface, part: Surface, taken: Uint32Array, round: number): Hollows {
  const corners = Float64Array.from({ length: 9 * taken.length }, (_, i) => part.points[3 * (part.triangles[3 * (taken[Math.floor(i / 9)] ?? 0) + (Math.floor(i / 3) % 3)] ?? 0) + (i % 3)] ?? NaN);
  const found = new api.InnerEdges(id, sides.points, sides.triangles, result.points, result.triangles, corners, round);
  try {
    const { zone } = zoneReader(found.zones());
    return { zones: Array.from({ length: found.count() }, zone) as Hollow[], rounded: found.rounded(), sharp: found.sharp() };
  } finally {
    found.free();
  }
}

export function hollowIn({ Manifold: Solid }: ManifoldToplevel, hollow: Hollow): Manifold {
  const made: Manifold[] = [];
  const keep = (solid: Manifold): Manifold => {
    made.push(solid);
    return solid;
  };
  const isRing = hollow.kind === 'ring';
  const { u, v, along, length } = frameOf(isRing ? { from: [0, 0, 0], to: hollow.way } : hollow);
  try {
    let upright: Manifold;
    if (isRing) {
      const { radius, round } = hollow;
      const bar = Array.from({ length: SIDES[1] }, (_, k): [number, number] => {
        const angle = (2 * Math.PI * k) / SIDES[1];
        return [radius + round * Math.cos(angle), round * Math.sin(angle)];
      });
      upright = keep(Solid.revolve([bar], SIDES[0]));
    } else {
      const { radii: [low, high], inner } = hollow;
      const full = keep(Solid.cylinder(length, low, high, SIDES[0]));
      upright = inner > 0 ? keep(full.subtract(keep(keep(Solid.cylinder(3 * length, inner, inner, SIDES[0])).translate([0, 0, -length])))) : full;
    }
    return upright.transform([...u, 0, ...v, 0, ...along, 0, ...(isRing ? hollow.center : hollow.from), 1]);
  } finally {
    for (const solid of made) solid.delete();
  }
}

/** Cuts a result with the part. `find`: which hollows, from what it is cut with without them; null leaves the edges sharp. */
export function cutRounded(cutter: ManifoldToplevel, spec: CutSpec, find: ((sides: Surface) => Hollows) | null): RoundedCut {
  const cut = cutResult(cutter, find ? { ...spec, hollows: [] } : spec);
  const sides = cut.sides ?? spec.part;
  const { zones: hollows, rounded, sharp } = find?.(sides) ?? { zones: [], rounded: 0, sharp: 0 };
  if (hollows.length === 0) return { cut, sides, hollows, rounded, sharp };
  const round = cutResult(cutter, { ...spec, hollows });
  // A thin place may have come apart. Crumbs may also be gone.
  if (round.kept.length > cut.kept.length || round.joined !== cut.joined) return { cut, sides, hollows: [], rounded: 0, sharp: rounded + sharp };
  return { cut: round, sides, hollows, rounded, sharp };
}

/** How much each of them takes out of a part, as if there were no others */
export function takenBy(cutter: ManifoldToplevel, { points, triangles }: Surface, hollows: readonly Hollow[]): number[] {
  const part = new cutter.Manifold(new cutter.Mesh64({ numProp: 3, vertProperties: points, triVerts: triangles }));
  try {
    return hollows.map((hollow) => {
      const solid = hollowIn(cutter, hollow);
      const shared = part.intersect(solid);
      const volume = shared.volume();
      shared.delete();
      solid.delete();
      return volume;
    });
  } finally {
    part.delete();
  }
}

/** `wanted`: of `takenBy`. Null where OpenCascade fails or leaves one out, which it does without any other sign. */
export function withoutHollows(kernel: OcctKernel, whole: Shape, hollows: readonly Hollow[], wanted: readonly number[]): Shape | null {
  let solid = whole;
  let volume = kernel.getVolume(whole);
  const exact = EXACT * volume;
  try {
    for (const [n, hollow] of hollows.entries()) {
      solid = kernel.cut(solid, zoneInStep(kernel, hollow));
      const left = kernel.getVolume(solid);
      const [taken, share] = [volume - left, wanted[n] ?? 0];
      if (taken < LEAST * share - exact || taken > MOST * share + exact) return null;
      volume = left;
    }
    return kernel.isValid(solid) ? solid : null;
  } catch (e) {
    if (e instanceof Error && e.name === 'OcctError' && (e as Error & { code: string }).code !== 'OUT_OF_MEMORY') return null;
    throw e;
  }
}
