import type { OcctKernel } from 'occt-wasm';
import { issue } from './issue';
import type { Pocket, Surface } from '../../interface/protocol';
import { pocketInStep } from './pockets';
import { tidy } from './result-tidy';
import { bodiesOf, compact, cornersOf, type Body, type CutResult } from './result-mesh';
import { brepOf, type Bar } from './step-brep';
import { withoutRoundHoles } from './round-holes';

export type Shape = ReturnType<OcctKernel['importStep']>;

/** Flat regions become one face; sometimes that goes wrong with very small faces, and the body keeps its triangles. */
function withFlatSides(kernel: OcctKernel, solid: Shape): Shape {
  const merged = kernel.unifySameDomain(solid);
  return kernel.isValid(merged) ? merged : solid;
}

/** Round sides stay in flat pieces. */
export function solidOf(kernel: OcctKernel, surface: Surface, bodies: readonly Body[]): Shape {
  const [points, triangles]: [number[][], number[][]] = [[], []];
  let [pointCount, triangleCount] = [0, 0];
  const cleaned = bodies.map((body) => ({
    ...body,
    // Each shell for itself: bodies may touch.
    shells: body.shells.map((shell) => {
      const clean = tidy(surface, shell);
      points.push([...clean.points]);
      triangles.push([...clean.triangles].map((p) => p + pointCount));
      pointCount += clean.points.length / 3;
      const from = triangleCount;
      triangleCount += clean.triangles.length / 3;
      return Array.from({ length: triangleCount - from }, (_, t) => from + t);
    }).filter((shell) => shell.length > 0),
  })).filter(({ shells }) => shells.length > 0);
  const joined = { points: Float64Array.from(points.flat()), triangles: Uint32Array.from(triangles.flat()) };
  const solids = kernel.getSubShapes(kernel.fromBREP(brepOf(joined, cleaned)), 'solid');
  return kernel.makeCompound(solids.map((solid) => withFlatSides(kernel, solid)));
}

/** For struts with flat facets: before the cut, as true cylinders have up to 2.7 % more than the triangles on them, and few triangles less than many; and after it. */
const STRUTS_OFF = [0.05, 0.02] as const;
/** Faces that are joined into one lie on the same surface, so the volume stays. */
const MERGED_OFF = 1e-4;

/** What the core made of a part of struts */
export interface StrutFaces {
  readonly surface: Surface;
  readonly bars: readonly Bar[];
}

/** The bodies of a part of triangles, their round holes as true cylinders if the kernel can cut them out. */
export function roundBodiesOf(kernel: OcctKernel, part: Surface): Shape[] {
  return bodiesOf(part).flatMap(({ shells }) => {
    const body = compact(part.points, Uint32Array.from(shells.flat().flatMap((t) => cornersOf(part, t))));
    const { surface, holes } = withoutRoundHoles(body);
    if (holes.length > 0) {
      const filled = bodiesOf(surface);
      const solid = kernel.cutAll(solidOf(kernel, surface, filled), holes.map((hole) => pocketInStep(kernel, hole)));
      const expected = filled.reduce((sum, { volume }) => sum + volume, 0) - holes.reduce((sum, { volume }) => sum + volume, 0);
      const least = holes.reduce((least, { volume }) => Math.min(least, volume), Infinity);
      // No hole may be missing.
      if (kernel.isValid(solid) && Math.abs(kernel.getVolume(solid) - expected) < least / 2) return kernel.getSubShapes(solid, 'solid');
    }
    return kernel.getSubShapes(solidOf(kernel, body, bodiesOf(body)), 'solid');
  });
}

/** A result for OpenCascade that goes on beyond the sides of the part, unless it `isWithin` them. */
export interface Uncut {
  readonly shape: Shape;
  readonly isWithin?: boolean;
  /** Volumes that the part cut out of it may have: others mean that the cut went wrong. */
  readonly least: number;
  readonly most: number;
  /** Less is no body but a crumb that the cut leaves at a side of the part. */
  readonly leastBody: number;
  /** Whether pieces of the same plane or cylinder become one face. */
  readonly joinsFaces: boolean;
}

const volumeOf = (bodies: readonly Body[]) => bodies.reduce((sum, { volume }) => sum + volume, 0);

/** Every triangle is a flat face. */
export function uncutOf(kernel: OcctKernel, { uncut, kept }: CutResult): Uncut {
  const volume = volumeOf(kept);
  return { shape: kernel.fromBREP(brepOf(uncut, bodiesOf(uncut))), least: 0.99 * volume, most: 1.01 * volume, leastBody: 0, joinsFaces: false };
}

/** Struts as true cylinders between flat facets */
export function uncutStruts(kernel: OcctKernel, { surface, bars }: StrutFaces, { uncut, kept }: CutResult, leastBody: number): Uncut {
  const shape = kernel.fromBREP(brepOf(surface, bodiesOf(surface), bars));
  const share = kernel.getVolume(shape) / volumeOf(bodiesOf(uncut));
  const volume = Math.abs(share - 1) < STRUTS_OFF[0] ? share * volumeOf(kept) : NaN;
  return { shape, least: (1 - STRUTS_OFF[1]) * volume, most: (1 + STRUTS_OFF[1]) * volume, leastBody, joinsFaces: true };
}

/** The original part, or that of triangles, without its pockets. Bodies that touch or overlap are one: they were computed as one. */
export function partInStep(kernel: OcctKernel, original: ArrayBuffer | Surface, pockets: readonly Pocket[]): Shape {
  const bodies = 'points' in original ? roundBodiesOf(kernel, original) : kernel.getSubShapes(kernel.importStep(new TextDecoder().decode(original)), 'solid');
  const whole = bodies.length > 1 ? kernel.fuseAll(bodies) : bodies[0];
  if (whole === undefined) throw issue('bad-input', 'the part has no clear inside and outside, so nothing can be cut with it');
  return pockets.length ? kernel.cutAll(whole, pockets.map((pocket) => pocketInStep(kernel, pocket))) : whole;
}

/** What is left of the faces of the part stays exact. May take seconds and yields how far the work is once most of it is done. */
export function* cutWithPart(
  kernel: OcctKernel, part: Shape, { shape, isWithin, least, most, leastBody, joinsFaces }: Uncut, { kept, loose }: Pick<CutResult, 'kept' | 'loose'>,
): Generator<number, Shape> {
  const cut = isWithin ? shape : kernel.common(shape, part);
  yield 0.8;
  const solids = kernel.getSubShapes(cut, 'solid').map((solid) => ({ solid, volume: kernel.getVolume(solid) })).filter(({ volume }) => volume > leastBody);
  // The nearest body of the same cut through the triangles tells which ones are loose.
  const wanted = loose.length === 0 ? solids : solids.filter(({ solid, volume: own }) => {
    const { x, y, z } = kernel.getCenterOfMass(solid);
    const size = Math.cbrt(own);
    const off = ({ center, volume }: Body) => Math.hypot(center[0] - x, center[1] - y, center[2] - z) + Math.abs(Math.cbrt(volume) - size);
    return Math.min(...kept.map(off)) <= Math.min(...loose.map(off));
  });
  const volume = wanted.reduce((sum, { volume }) => sum + volume, 0);
  const isWhole = volume > least && volume < most;
  const joined = wanted.map(({ solid, volume: own }) => {
    const merged = isWhole && joinsFaces ? kernel.unifySameDomain(solid) : solid;
    return [merged, solid].find((of) => kernel.isValid(of) && Math.abs(kernel.getVolume(of) / own - 1) < MERGED_OFF);
  });
  const valid = joined.filter((solid) => solid !== undefined);
  if (!isWhole || valid.length < joined.length) throw issue('bad-input', 'the solid could not be cut cleanly. Another largest deviation may help');
  return valid.length === 1 && valid[0] !== undefined ? valid[0] : kernel.makeCompound(valid);
}
