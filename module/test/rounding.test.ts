/** Inner edges of the part that a result has become round: in files, and in the calculation of the finished part. */
import { readFileSync } from 'node:fs';
import loadManifold, { type ManifoldToplevel } from 'manifold-3d';
import { OcctKernel } from 'occt-wasm';
import { beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import type { JobSpec, RecalculateResult, SaveResultResult, Surface, Vec3 } from '../../interface/protocol';
import { cutRounded } from '../src/hollows';
import { compact } from '../src/result-mesh';
import * as api from '../src/wasm/single/topo_wasm';
import { startEngine } from './support/start-engine';

vi.setConfig({ testTimeout: 60_000 }); // OpenCascade takes over 5 s on a slow computer

// Vite gives the address of these files, Node needs their path.
vi.mock('manifold-3d/manifold.wasm?url', () => ({ default: `${process.cwd()}/../node_modules/manifold-3d/manifold.wasm` }));
vi.mock('occt-wasm/dist/occt-wasm.wasm?url', () => ({ default: `${process.cwd()}/../node_modules/occt-wasm/dist/occt-wasm.wasm` }));

let kernel: OcctKernel;
let cutter: ManifoldToplevel;
let memory: WebAssembly.Memory;
let engine: Awaited<ReturnType<typeof startEngine>>;
beforeAll(async () => {
  kernel = await OcctKernel.init();
  cutter = await loadManifold();
  cutter.setup();
  ({ memory } = api.initSync({ module: readFileSync(new URL('../src/wasm/single/topo_wasm_bg.wasm', import.meta.url)) }));
});
beforeEach(async () => {
  engine = await startEngine({ api, memory, build: 'single', threads: 1, cancelWord: null });
});

const SIZE: Vec3 = [20, 14, 12];
/** A blind hole from above: its radius, and its floor */
const [HOLE, FLOOR] = [3, 5];

/** A block with the hole in its middle */
function part(scale: number, sides = 64): Surface {
  const { Manifold: Solid } = cutter;
  const mesh = Solid.cube([...SIZE]).subtract(Solid.cylinder(20, HOLE, HOLE, sides).translate([10, 7, FLOOR])).scale(scale).getMesh64();
  return compact(mesh.vertProperties, mesh.triVerts);
}

/** Positive inside: all of the part below a height, or but one end of it, or a thin shell around the hole */
const low = ([, , z]: Vec3) => 10 - z;
const beside = ([x]: Vec3) => 5 - x;
const shell = ([x, y, z]: Vec3) => 0.8 - Math.abs(Math.hypot(x - 10, y - 7) - 3.5) + Math.min(0, z - 4);

let id = 10;
function specOf(shape: (p: Vec3) => number, scale = 1) {
  const cells = SIZE;
  const density: number[] = [];
  for (let k = 0; k <= cells[2]; k++) for (let j = 0; j <= cells[1]; j++) for (let i = 0; i <= cells[0]; i++) density.push(Math.min(1, Math.max(0, 0.5 + shape([i, j, k]) / 2)));
  return {
    surface: part(scale), grid: { cells, size: [scale, scale, scale], origin: [0, 0, 0] }, density: Float32Array.from(density), level: 0.5, deviation: 0.2 * scale,
    held: new Uint32Array(), loaded: new Uint32Array(), moved: [],
  } as const;
}
async function save(shape: (p: Vec3) => number, more: Partial<JobSpec<'save-result'>>, scale = 1): Promise<SaveResultResult> {
  const end = await engine.finish(++id, { type: 'start', id, spec: { kind: 'save-result', format: 'stl', ...specOf(shape, scale), ...more } });
  if (end?.type === 'done' && end.result.kind === 'save-result') return end.result;
  throw new Error(JSON.stringify(end));
}

/** Triangles of the part all of whose corners are at such a place */
const trianglesAt = ({ points, triangles }: Surface, is: (p: Vec3) => boolean) => Uint32Array.from(Array.from({ length: triangles.length / 3 }, (_, t) => t)
  .filter((t) => [0, 1, 2].every((n) => { const p = triangles[3 * t + n] ?? 0; return is([points[3 * p] ?? 0, points[3 * p + 1] ?? 0, points[3 * p + 2] ?? 0]); })));
const isInHole = ([x, y]: Vec3) => Math.hypot(x - 10, y - 7) < HOLE + 0.01;

describe('inner edges', () => {
  it('become round where the result has them, in any unit, and only there', async () => {
    for (const scale of [1, 1e-2, 50]) {
      const [sharp, round] = [await save(low, {}, scale), await save(low, { round: scale }, scale)];
      expect(round).toMatchObject({ rounded: 1, sharp: 0, bodies: 1 });
      // Half the bar of the ring lies in the wall, and above it the wall comes back along a cone.
      const ring = Math.PI ** 2 * (HOLE + 4 / (3 * Math.PI));
      const taken = (sharp.volume - round.volume) / scale ** 3;
      expect(taken).toBeGreaterThan(0.95 * ring);
      expect(taken).toBeLessThan(1.6 * ring);
    }
    expect(await save(low, {})).not.toHaveProperty('rounded');
    expect(await save(beside, { round: 1 })).toMatchObject({ rounded: 0, sharp: 0 });
  });

  it('get a smaller radius where there is no room, and stay sharp at a support, a load or a thin wall', async () => {
    const taken = async (round: number, more = {}) => {
      const [sharp, { volume, ...counts }] = [await save(low, more), await save(low, { ...more, round })];
      return { ...counts, taken: sharp.volume - volume };
    };
    const wide = await taken(2.9); // there are 4 mm behind the wall, two radii are needed
    expect(wide).toMatchObject({ rounded: 1, sharp: 0 });
    expect(wide.taken).toBeCloseTo((await taken(1.45)).taken, 6);
    const wall = trianglesAt(part(1), isInHole);
    expect(wall.length).toBeGreaterThan(64);
    for (const at of [{ held: wall }, { loaded: wall }]) expect(await taken(1, at)).toMatchObject({ rounded: 0, sharp: 1, taken: 0 });
    expect(await save(shell, { round: 2.9 })).toMatchObject({ rounded: 0, sharp: 1 });
    expect(await save(shell, { round: 1.5 })).toMatchObject({ rounded: 1, sharp: 0 });
  });

  it('stay sharp where the result would come apart', () => {
    const result = part(1);
    const none = new Uint32Array();
    const spec = { result, part: result, deviation: 0, held: none, loaded: none, moved: [], pockets: [] };
    const across = (x: number) => ({ kind: 'round', from: [x, -9, 6], to: [x, 29, 6], radii: [7, 7], inner: 0 }) as const;
    const cut = (x: number) => cutRounded(cutter, spec, () => ({ zones: [across(x)], rounded: 1, sharp: 2 }));
    expect(cut(0)).toMatchObject({ rounded: 1, sharp: 2, cut: { kept: [{}] } });
    expect(cut(0).hollows).toHaveLength(1);
    expect(cut(10)).toMatchObject({ rounded: 0, sharp: 3, hollows: [] });
    expect(cut(10).cut.surface).toEqual(cutRounded(cutter, spec, null).cut.surface);
  });

  it('are exact in a STEP file, with flat and with curved faces', async () => {
    const block = kernel.cut(kernel.makeBox(...SIZE), kernel.translate(kernel.makeCylinder(HOLE, 20), 10, 7, FLOOR));
    const original = new TextEncoder().encode(kernel.exportStep(block)).buffer;
    const all: readonly Partial<JobSpec<'save-result'>>[] = [{}, { smooth: true }, { bytes: original }, { bytes: original, smooth: true }];
    for (const more of all) {
      const { bytes, rounded, volume } = await save(low, { format: 'step', round: 1, ...more });
      expect(rounded).toBe(1);
      const solid = kernel.importStep(new TextDecoder().decode(bytes));
      const faces = kernel.getSubShapes(solid, 'face').map((face) => kernel.surfaceData(face));
      expect(kernel.isValid(solid)).toBe(true);
      expect(kernel.getVolume(solid) / volume).toBeCloseTo(1, 2);
      // One surface, which OpenCascade may divide where its parameters begin
      const rings = new Set(faces.flatMap((face) => (face.kind === 'torus' ? [face.majorRadius, face.minorRadius].map((r) => r.toFixed(6)).join() : [])));
      if (Object.keys(more).length > 0) expect([...rings]).toEqual(['3.000000,1.000000']);
    }
  });

  it('leave bolt holes the cylinders that they are among curved faces', async () => {
    const pockets = [{ from: [3, 3.5, -1], to: [3, 3.5, 13], radius: 1.5 }] as const;
    const facesOf = async (more: Partial<JobSpec<'save-result'>>) => {
      const { faces, rounded, volume } = await save(low, { format: 'step', smooth: true, pockets, ...more });
      return { count: faces.ofResult, rounded, volume };
    };
    const held = trianglesAt(part(1), isInHole);
    expect(await facesOf({ round: 1, held })).toEqual({ ...await facesOf({ held }), rounded: 0 });
    // The round edge itself adds the ring and its cone.
    const [sharp, round] = [await facesOf({}), await facesOf({ round: 1 })];
    expect(round).toMatchObject({ count: sharp.count + 2, rounded: 1 });
  });

  it('are as round in a STEP file of a hole with few corners as in STL', async () => {
    for (const format of ['stl', 'step'] as const) expect(await save(low, { surface: part(1, 20), format, smooth: format === 'step', round: 1 })).toMatchObject({ rounded: 1, sharp: 0 });
  });

  it('are round in the calculation of the finished part too', async () => {
    const spec = specOf(low);
    const conditions = [
      { type: 'fixed', triangles: trianglesAt(spec.surface, ([x]) => x < 0.01), components: [true, true, true] },
      { type: 'force', triangles: trianglesAt(spec.surface, ([x]) => x > 19.99), force: [0, 0, 100], per: 'total' },
    ] as const;
    const run = async (round?: number): Promise<RecalculateResult> => {
      const end = await engine.finish(++id, { type: 'start', id, spec: { kind: 'recalculate', ...spec, material: { young: 1000, poisson: 0.3 }, conditions, cellSize: 1.5, held: conditions[0].triangles, loaded: conditions[1].triangles, ...(round !== undefined && { round }) } });
      if (end?.type === 'done' && end.result.kind === 'recalculate') return end.result;
      throw new Error(JSON.stringify(end));
    };
    const widest = ({ surface: { points } }: RecalculateResult) => {
      let most = 0;
      for (let p = 0; p < points.length; p += 3) if (Math.abs((points[p + 2] ?? 0) - 6) < 0.6 && Math.abs((points[p] ?? 0) - 10) < 5 && Math.abs((points[p + 1] ?? 0) - 7) < 5) most = Math.max(most, Math.hypot((points[p] ?? 0) - 10, (points[p + 1] ?? 0) - 7));
      return most;
    };
    expect(widest(await run())).toBeCloseTo(HOLE, 1);
    expect(widest(await run(1))).toBeGreaterThan(HOLE + 0.7);
  });
});
