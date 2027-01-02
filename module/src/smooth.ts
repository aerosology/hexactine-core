import type { OcctKernel } from 'occt-wasm';
import type { GridSpec, JobId, Pocket, Surface } from '../../interface/protocol';
import type { LoadedCore } from './core-load';
import { compact, cornersOf, type Body, type CutResult } from './result-mesh';
import { brepOfSmooth, type SmoothBodies } from './step-brep';
import type { Uncut } from './step-save';

type Api = LoadedCore['api'];

/** What the core made of the surface of a result. */
export interface SmoothFaces {
  readonly bodies: SmoothBodies;
  /** Cut out of them. */
  readonly hollows: SmoothBodies;
  /** From a place on the faces to the surface of the result. */
  readonly farthest: number;
  /** About the volume that they enclose more than the surface of the result */
  readonly more: number;
}

/** Loose bodies get none, and there are none at all if the result fills the part. */
export function smoothFacesOf(api: Api, id: JobId, { surface, kept: bodiesKept, uncut, rounded }: CutResult, whole: Surface, pockets: readonly Pocket[], cell: number, deviation: number): SmoothFaces {
  const cylinders = Float64Array.from(pockets.flatMap(({ from, to, radius }) => [...from, ...to, radius]));
  const kept = compact(surface.points, Uint32Array.from(bodiesKept.flatMap(({ shells }) => shells.flat().flatMap((t) => cornersOf(surface, t)))));
  const part = rounded ?? whole;
  const made = new api.SmoothFaces(id, kept.points, kept.triangles, uncut.points, uncut.triangles, part.points, part.triangles, cylinders, cell, deviation);
  try {
    const [poles, ends, hollow] = [made.poles(), made.edges(), made.hollow()];
    const sides = new Int32Array(made.sides().buffer);
    const edges = Array.from({ length: ends.length / 12 }, (_, e) => ends.subarray(12 * e, 12 * e + 12));
    const patches = Array.from(hollow, (isHollow, f) => {
      const [a = 0, b = 0, c = 0, d = 0] = sides.subarray(4 * f, 4 * f + 4);
      return { isHollow: isHollow === 1, count: [4, 4], poles: poles.subarray(48 * f, 48 * f + 48), sides: [a, b, c, d] } as const;
    });
    const bodies = (ofHollows: boolean): SmoothBodies => {
      const own = patches.filter(({ isHollow }) => isHollow === ofHollows);
      const numbers = [...new Set(own.flatMap((patch) => patch.sides.map(Math.abs)))].sort((x, y) => x - y);
      const places = new Map(numbers.map((number, n) => [number, n + 1]));
      const renumber = (side: number) => Math.sign(side) * (places.get(Math.abs(side)) ?? 0);
      return {
        degree: 3,
        edges: numbers.map((number) => edges[number - 1] ?? new Float64Array()),
        patches: own.map(({ count, poles, sides: [a, b, c, d] }) => ({ count, poles, sides: [renumber(a), renumber(b), renumber(c), renumber(d)] })),
        tubes: [],
      };
    };
    return { bodies: bodies(false), hollows: bodies(true), farthest: made.farthest(), more: made.more() };
  } finally {
    made.free();
  }
}

/** The largest side of a cell. That of a single layer across does not count: it is as thick as the plate. */
export const cellOf = ({ cells, size: [x, y, z] }: GridSpec): number => (cells[2] === 1 ? Math.max(x, y) : Math.max(x, y, z));

/** In cubes of a cell. Less is a splinter at a side of the part, which may have no faces. */
const SPLINTER = 0.1;

/** The bodies that have to be in the file */
export const withoutSplinters = (kept: readonly Body[], cell: number): readonly Body[] => {
  const whole = kept.filter(({ volume }) => volume > SPLINTER * cell ** 3);
  return whole.length > 0 ? whole : kept;
};

/** A larger relative difference in volume means that a cut went wrong. */
const VOLUME_OFF = 0.03;

export function uncutSmooth(kernel: OcctKernel, { bodies, hollows, more }: SmoothFaces, kept: readonly Body[]): Uncut {
  const volumes = kept.map(({ volume }) => volume);
  const whole = volumes.reduce((a, b) => a + b, 0);
  const around = kernel.fromBREP(brepOfSmooth(bodies));
  const cutOut = hollows.patches.length > 0 ? kernel.getSubShapes(kernel.fromBREP(brepOfSmooth(hollows)), 'solid').map((solid) => ({ solid, volume: kernel.getVolume(solid) })) : [];
  // A body inside of a hollow is smaller than it, and stays.
  const shape = cutOut.length === 0 ? around : kernel.makeCompound(kernel.getSubShapes(around, 'solid').map((solid) => {
    const own = kernel.getVolume(solid);
    const smaller = cutOut.filter(({ volume }) => volume < own);
    return smaller.length > 0 ? kernel.cutAll(solid, smaller.map((hollow) => hollow.solid)) : solid;
  }));
  const volume = whole + more;
  return { shape, least: (1 - VOLUME_OFF) * volume, most: (1 + VOLUME_OFF) * volume, leastBody: Math.min(...volumes) / 2, joinsFaces: true };
}
