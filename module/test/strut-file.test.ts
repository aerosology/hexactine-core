import { readFileSync } from 'node:fs';
import { OcctKernel } from 'occt-wasm';
import { beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import type { JobSpec, SaveResultResult, Surface, Vec3 } from '../../interface/protocol';
import type { Struts } from '../../interface/struts';
import * as api from '../src/wasm/single/topo_wasm';
import { compact, loadCutter, type Body } from '../src/result-mesh';
import { isLike } from '../src/step-check';
import type { Shape } from '../src/step-save';
import { readShape, shapeInStep } from '../src/strut-shape';
import { startEngine } from './support/start-engine';

vi.setConfig({ testTimeout: 30_000 }); // OpenCascade takes over 5 s on a slow computer

// Vite gives the address of these files, Node needs their path.
vi.mock('manifold-3d/manifold.wasm?url', () => ({ default: `${process.cwd()}/../node_modules/manifold-3d/manifold.wasm` }));
vi.mock('occt-wasm/dist/occt-wasm.wasm?url', () => ({ default: `${process.cwd()}/../node_modules/occt-wasm/dist/occt-wasm.wasm` }));

let kernel: OcctKernel;
let memory: WebAssembly.Memory;
let engine: Awaited<ReturnType<typeof startEngine>>;
beforeAll(async () => {
  kernel = await OcctKernel.init();
  ({ memory } = api.initSync({ module: readFileSync(new URL('../src/wasm/single/topo_wasm_bg.wasm', import.meta.url)) }));
});
beforeEach(async () => {
  engine = await startEngine({ api, memory, build: 'single', threads: 1, cancelWord: null });
});

/** Two struts of diameter 1 stand on the floor of the part and meet; a third one goes on through its ceiling. */
const ENDS: readonly (readonly [Vec3, Vec3])[] = [[[-5, 0, 0], [0, 0.3, 7]], [[5, 1, 0], [0, 0.3, 7]], [[0, 0.3, 7], [0.5, -0.4, 14]]];
const PART = [[-8, -4, 0], [8, 4, 12]] as const;

const minus = (a: Vec3, b: Vec3): Vec3 => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
const dot = (a: Vec3, b: Vec3) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
/** `beyond`: as a share of their length, how far those on the floor go on */
function distance(p: Vec3, [from, to]: readonly [Vec3, Vec3], beyond: number): number {
  const [way, off] = [minus(to, from), minus(p, from)];
  const at = dot(way, off) / dot(way, way);
  const along = Math.min(1, Math.max(from[2] === 0 ? -beyond : 0, at));
  return Math.hypot(...minus(off, [along * way[0], along * way[1], along * way[2]])) - 0.5;
}

/** What `design-struts` gives for them, in other units. `round`: how smoothly they go over into each other */
function designed(scale: number, all = ENDS, round = 0.1, beyond = 0.2): { readonly around: Surface; readonly struts: Struts } {
  const [size, cells, origin] = [0.2, [70, 30, 90], [-7.03, -2.51, -2.02]] as const;
  const density: number[] = [];
  for (let k = 0; k <= cells[2]; k++) for (let j = 0; j <= cells[1]; j++) for (let i = 0; i <= cells[0]; i++) {
    const p: Vec3 = [origin[0] + i * size, origin[1] + j * size, origin[2] + k * size];
    const sum = all.reduce((sum, ends) => sum + Math.exp(-distance(p, ends, beyond) / round), 0);
    density.push(Math.min(2, Math.max(0, 1 + (round / 2) * Math.log(sum) / size)));
  }
  const surface = new api.IsoSurface(1, Uint32Array.from(cells), Float64Array.of(size, size, size), Float64Array.from(origin), Float32Array.from(density), 1);
  return {
    around: { points: surface.points().map((x) => x * scale), triangles: surface.triangles() },
    struts: {
      joints: Float64Array.from(all.flat(2), (x) => x * scale), ends: Uint32Array.from({ length: 2 * all.length }, (_, e) => e),
      diameters: new Float64Array(all.length).fill(scale), added: new Uint8Array(all.length),
    },
  };
}

/** The struts as they are in the formula of the core: up to the sides of the part, and from there on through them as others, as far as this share of them */
const rodsOf = (beyond: number) => ENDS.flatMap(([from, to]): (readonly [Vec3, Vec3])[] => {
  const at = (share: number): Vec3 => [from[0] + share * (to[0] - from[0]), from[1] + share * (to[1] - from[1]), from[2] + share * (to[2] - from[2])];
  const ceiling = (PART[1][2] - from[2]) / (to[2] - from[2]);
  return from[2] === PART[0][2] ? [[from, to], [from, at(-beyond)]] : [[from, at(ceiling)], [at(ceiling), at(ceiling + beyond)]];
});
/** As `shape` of `design-struts`, see `Form` in `core/topo-geom/src/struts/form.rs`. `zones`: what is joined with the struts, what is cut out, and so on */
function shapeOf(scale: number, zones: readonly (readonly (readonly number[])[])[] = [], beyond = 0.5): Float64Array {
  const rods = [0, 1].flatMap((odd) => rodsOf(beyond).filter((_, n) => n % 2 === odd)).map(([from, to]) => {
    const way = minus(to, from);
    const long = Math.hypot(...way);
    return [...from.map((x) => scale * x), ...way.map((x) => x / long), scale * long, 0.5 * scale, 0.5 * scale, 0.5 * scale];
  });
  const turns = zones.flatMap((turn) => [turn.length, ...turn.flat()]);
  return Float64Array.from([1, 0, 0, 0, 0, 0, 0, rods.length / 2, rods.length, ...rods.flat(), zones.length, ...turns]);
}
/** Both belong together. */
const formed = (scale: number) => ({ ...designed(scale, rodsOf(0.1), 0.175, 0), struts: designed(scale).struts, shape: shapeOf(scale) });

function box([from, to]: readonly [Vec3, Vec3], scale: number): Surface {
  const points = Float64Array.from([0, 1, 2, 3, 4, 5, 6, 7].flatMap((c) => [0, 1, 2].map((d) => scale * ((c >> d & 1 ? to : from)[d] ?? NaN))));
  const sides = [[0, 4, 6, 2], [1, 3, 7, 5], [0, 1, 5, 4], [2, 6, 7, 3], [0, 2, 3, 1], [4, 5, 7, 6]] as const;
  return { points, triangles: Uint32Array.from(sides.flatMap(([a, b, c, d]) => [a, b, c, a, c, d])) };
}

/** Too coarse for curved faces that follow the surface */
const COARSE = { cells: [1, 1, 1], size: [5, 5, 5], origin: [0, 0, 0] } as const;

let id = 10;
async function save(scale = 1, more: Partial<JobSpec<'save-result'>> = {}): Promise<SaveResultResult> {
  const none = new Uint32Array();
  const grid = { cells: [1, 1, 1], size: [1, 1, 1], origin: [0, 0, 0] } as const;
  const spec = { kind: 'save-result', format: 'step', surface: box(PART, scale), grid, density: new Float32Array(8), level: 0.5, deviation: scale / 30, held: none, loaded: none, moved: [], ...designed(scale), ...more } as const;
  const end = await engine.finish(++id, { type: 'start', id, spec });
  if (end?.type === 'done' && end.result.kind === 'save-result') return end.result;
  throw new Error(JSON.stringify(end));
}

function read(bytes: Uint8Array) {
  const shape = kernel.importStep(new TextDecoder().decode(bytes));
  const surfaces = kernel.getSubShapes(shape, 'face').map((face) => kernel.surfaceData(face));
  const radii = surfaces.flatMap((surface) => (surface.kind === 'cylinder' ? [surface.radius] : []));
  return { shape, radii, isValid: kernel.isValid(shape), solids: kernel.subShapeCount(shape, 'solid'), faces: surfaces.length, volume: kernel.getVolume(shape) };
}

describe('a STEP file of struts', () => {
  it('is one solid of true cylinders with few faces between them, cut with the part', async () => {
    const [step, stl] = [await save(), await save(1, { format: 'stl', deviation: 0 })];
    const { shape, radii, ...file } = read(step.bytes);
    expect(file).toMatchObject({ isValid: true, solids: 1, faces: step.faces.ofResult });
    expect(radii.map((r) => r.toFixed(9))).toEqual(['0.500000000', '0.500000000', '0.500000000']);
    expect(file.faces).toBeLessThan((stl.bytes.length - 84) / 50 / 10);
    // Flat triangles on a round strut enclose a little less.
    expect(file.volume / stl.volume).toBeGreaterThan(1);
    expect(file.volume / stl.volume).toBeLessThan(1.03);
    const { zmin, zmax } = kernel.getBoundingBox(shape);
    expect([zmin, zmax]).toEqual([expect.closeTo(0, 5), expect.closeTo(12, 5)]);
  });

  it('is the same in other units', async () => {
    const { faces } = read((await save()).bytes);
    for (const scale of [0.125, 32]) {
      const file = read((await save(scale)).bytes);
      expect(file).toMatchObject({ isValid: true, solids: 1, faces });
      expect(file.radii).toHaveLength(3);
      expect(file.volume / scale ** 3).toBeCloseTo(read((await save()).bytes).volume, 4);
    }
  });

  it('opens again as a closed surface', async () => {
    const { bytes } = await save();
    const spec = { kind: 'open-file', name: 'struts.step', bytes: Uint8Array.from(bytes).buffer, angle: 30 } as const;
    const end = await engine.finish(++id, { type: 'start', id, spec });
    if (end?.type !== 'done' || end.result.kind !== 'open-file') throw new Error(JSON.stringify(end));
    const { openEdges, crowdedEdges, twistedEdges, volume } = end.result.report;
    expect([openEdges, crowdedEdges, twistedEdges].map(({ length }) => length)).toEqual([0, 0, 0]);
    expect(volume).toBeCloseTo(read(bytes).volume, 1);
  });

  it('is saved also if no strut is round anywhere', async () => {
    const beside = designed(1, [[[-3, 0, 2], [3, 0, 2]], [[-3, 1.3, 2], [3, 1.3, 2]]]);
    const { radii, ...file } = read((await save(1, beside)).bytes);
    expect(file).toMatchObject({ isValid: true, solids: 2 });
    expect(radii).toEqual([]);
    const stl = await save(1, { ...beside, format: 'stl', deviation: 0 });
    expect(Math.abs(file.volume / stl.volume - 1)).toBeLessThan(0.02);
  });

  it('has true cylinders for the round holes of a part of triangles too', async () => {
    const { Manifold: Solid } = await loadCutter();
    const drilled = Solid.cube([16, 8, 12]).translate(-8, -4, 0).subtract(Solid.cylinder(4, 0.3, 0.3, 32).translate(-5, 0, -1));
    const meshOf = (solid: typeof drilled): Surface => {
      const mesh = solid.getMesh64();
      const same = new Map(Array.from(mesh.mergeFromVert, (p, i) => [p, mesh.mergeToVert[i] ?? p] as const));
      return compact(mesh.vertProperties, mesh.triVerts.map((p) => same.get(p) ?? p));
    };
    const pinned = drilled.add(Solid.cylinder(2, 0.2, 0.2, 32).translate(-5, 0, 0));
    const [one, two] = [read((await save(1, { surface: meshOf(drilled) })).bytes), read((await save(1, { surface: meshOf(pinned) })).bytes)];
    expect(one).toMatchObject({ isValid: true, solids: 1 });
    expect(one.radii.map((r) => r.toFixed(6)).sort()).toEqual(['0.300000', '0.500000', '0.500000', '0.500000']);
    // The pin is a body of its own, and stays.
    expect(two).toMatchObject({ isValid: true, solids: 2 });
    expect([...new Set(two.radii.map((r) => r.toFixed(6)))].sort()).toEqual(['0.300000', '0.500000']);
    expect(two.volume).toBeGreaterThan(one.volume);
  });

  it('keeps the true faces of a part that came as STEP, and of the pockets in it', async () => {
    const [from, to] = PART;
    const bytes = new TextEncoder().encode(kernel.exportStep(kernel.cut(
      kernel.makeBoxFromCorners({ x: from[0], y: from[1], z: from[2] }, { x: to[0], y: to[1], z: to[2] }),
      kernel.translate(kernel.makeCylinder(0.3, 2), -5, 0, -1),
    ))).buffer;
    const file = read((await save(1, { bytes, pockets: [{ from: [5, 1, 0.5], to: [5, 1, -1], radius: 0.2 }] })).bytes);
    expect(file).toMatchObject({ isValid: true, solids: 1 });
    expect(file.radii.map((r) => r.toFixed(3)).sort()).toEqual(['0.200', '0.300', '0.500', '0.500', '0.500']);
  });

  it('has smooth faces everywhere with the shape of the struts, in any unit', async () => {
    const { around, struts, shape } = formed(1);
    const [flat, one] = [await save(1, { around, struts }), await save(1, { around, struts, shape })];
    const first = read(one.bytes);
    expect([flat.smooth, one.smooth, one.faces.ofResult]).toEqual([false, true, first.faces]);
    expect(first).toMatchObject({ isValid: true, solids: 1 });
    expect(first.faces).toBeLessThan(50);
    expect(first.radii.map((r) => r.toFixed(9))).toEqual(['0.500000000', '0.500000000', '0.500000000']);
    expect(Math.abs(first.volume / read(flat.bytes).volume - 1)).toBeLessThan(0.01);
    for (const scale of [0.125, 32]) {
      const { smooth, bytes } = await save(scale, formed(scale));
      const file = read(bytes);
      expect([smooth, file.isValid, file.faces]).toEqual([true, true, first.faces]);
      expect(file.volume / scale ** 3).toBeCloseTo(first.volume, 4);
    }
  });

  it('has curved faces that follow its surface if those of the joints do not fit, and flat facets if these do not either', async () => {
    // A joint cannot be seen from its middle if its zone is a thin needle.
    const needle = [1, 0, 0.3, 7, 0, 0.3, 8, 0.01, 0.01, 0, 0, 0];
    const broken = { ...formed(1), shape: shapeOf(1, [[needle]]) };
    const curved = await save(1, broken);
    expect(curved.smooth).toBe(true);
    expect(curved.farthest).toBeLessThan(0.75);
    expect(read(curved.bytes)).toMatchObject({ isValid: true, solids: 1 });
    const flat = await save(1, { ...broken, grid: COARSE });
    expect(flat.smooth).toBe(false);
    expect(flat.farthest).toBeUndefined();
    expect(read(flat.bytes)).toMatchObject({ isValid: true, solids: 1 });
  });

  it('has flat facets with numbers that are no shape, or that have another body', async () => {
    const shape = shapeOf(1);
    const newer = shape.with(0, 2);
    // A ball of its own in a corner, as a zone
    const beside = shapeOf(1, [[[1, 6, 3, 2, 6, 3, 2.5, 0.2, 0.2, 0, 0, 0]]]);
    for (const other of [newer, new Float64Array(), shape.with(7, 99), beside]) {
      const { smooth, bytes, bodies } = await save(1, { ...formed(1), shape: other, grid: COARSE });
      expect([smooth, bodies]).toEqual([false, 1]);
      expect(read(bytes)).toMatchObject({ isValid: true, solids: 1 });
    }
  });

  it('ends at its face if the part begins again behind a gap', async () => {
    const { Manifold: Solid } = await loadCutter();
    for (const gap of [1.5, 3]) {
      const [[x, y, low], [right, back, high]] = PART;
      const wall = (from: number, to: number) => Solid.cube([right - x, back - y, to - from]).translate(x, y, from);
      const post = Solid.cube([0.2, back - y, gap]).translate(x, y, high);
      const mesh = wall(low, high).add(post).add(wall(high + gap, high + gap + 0.2)).getMesh64();
      const surface = compact(mesh.vertProperties, mesh.triVerts);
      const { smooth, bytes, bodies } = await save(1, { ...formed(1), shape: shapeOf(1, [], gap / 2 / 7), surface });
      expect([gap, smooth, bodies]).toEqual([gap, true, 1]);
      const { shape, ...file } = read(bytes);
      expect(file).toMatchObject({ isValid: true, solids: 1 });
      expect(kernel.getBoundingBox(shape).zmax).toBeCloseTo(high, 5);
    }
  });
});

describe('the faces of a solid', () => {
  it('are where the triangles of the same part are, or a piece is missing, too much, or not cut', async () => {
    // A plate of 40 x 20 x 2 with a post of 1 x 1 x 3 on it, two thousandths of its volume
    const { Manifold: Solid } = await loadCutter();
    const mesh = Solid.cube([40, 20, 2]).add(Solid.cube([1, 1, 4]).translate(30, 5, 1)).getMesh64();
    const surface = compact(mesh.vertProperties, mesh.triVerts);
    const body: Body = { shells: [Array.from({ length: surface.triangles.length / 3 }, (_, t) => t)], volume: NaN, center: [NaN, NaN, NaN] };
    const solid = (...[from, to]: [Vec3, Vec3]) => kernel.translate(kernel.makeBox(...minus(to, from)), ...from);
    const plate = solid([0, 0, 0], [40, 20, 2]);
    const both = kernel.fuseAll([plate, solid([30, 5, 1], [31, 6, 5])]);
    const cut = (min: Vec3, max: Vec3) => kernel.cut(both, solid(min, max));
    const check = (shape: Shape) => isLike(kernel, shape, surface, [body], 0.25);
    expect(check(both)).toBe(true);
    expect(check(cut([-1, -1, 1.9], [41, 4, 3]))).toBe(true);
    expect(check(plate)).toBe(false);
    expect(check(cut([-1, -1, 1.7], [41, 4, 3]))).toBe(false);
    expect(check(kernel.fuseAll([both, solid([3, 3, 2], [5, 5, 3])]))).toBe(false);
  });
});

describe('zones of a part made of struts', () => {
  it('become exact bodies that are joined, cut out and joined again in this order', () => {
    /** Cylinders and cones between two ends, without what is nearer to the axis than `inner`, and how far they may go on */
    const round = (from: Vec3, to: Vec3, radii: readonly [number, number], inner = 0, open = [0, 0]) => [1, ...from, ...to, ...radii, inner, ...open];
    const block = (min: Vec3, max: Vec3, open = [0, 0, 0, 0, 0, 0]) => [0, ...min, ...max, ...open];
    // A square of side 4 with a round hole and a square of side 1 in it, 2 deep behind a face that looks along y
    const square = (half: number) => [4, -half, -half, half, -half, half, half, -half, half];
    const behind = [2, 100, 0, 0, 0, 0, 1, 1, 0, 0, 2, 3, ...square(2), 0, 0, 0, 1.5, ...square(0.5)];
    const numbers = api.smooth_struts(++id, shapeOf(1, [
      [round([50, 0, 0], [50, 3, 4], [2, 1]), round([60, 0, 0], [60, 0, 5], [2, 2], 1, [0, 1]), block([70, 0, 0], [71, 2, 3], [0, 0, 0, 0, 0, 2]), behind],
      [block([69, 1, -1], [72, 3, 6])],
      [round([70.5, 1.5, 0], [70.5, 1.5, 1], [0.2, 0.2]), block([80, -5, 0], [90, 5, 3])],
      // Half a ring below its top, the other half above it
      [[3, 85, 0, 3, 0.6, 0, 0.8, 3, 0.5], [3, 85, 0, 3, 0, 0, 1, 1, 0.5]],
    ]));
    if (!numbers) throw new Error('no faces');
    const solids = kernel.getSubShapes(shapeInStep(kernel, readShape(numbers), kernel.translate(kernel.makeBox(400, 400, 400), -200, -200, -200)), 'solid');
    expect(solids.every((solid) => kernel.isValid(solid))).toBe(true);
    const volumes = solids.map((solid) => ({ x: kernel.getCenterOfMass(solid).x, volume: kernel.getVolume(solid) })).filter(({ x }) => x > 40);
    const of = (from: number, to: number) => volumes.filter(({ x }) => x > from && x < to).map(({ volume }) => volume).sort((a, b) => b - a);
    const near = (...all: number[]): unknown[] => all.map((volume): unknown => expect.closeTo(volume, 5));
    expect(of(45, 55)).toEqual(near((5 * Math.PI * (4 + 2 + 1)) / 3));
    expect(of(55, 65)).toEqual(near(6 * Math.PI * 3));
    expect(of(65, 75)).toEqual(near(5, 0.04 * Math.PI));
    expect(of(79, 91)).toEqual(near(300 - Math.PI ** 2 * 0.5 ** 2 * (3 + 1)));
    // A hundredth longer, in front of its face
    expect(of(95, 105)).toEqual(near(2.02 * (16 - 2.25 * Math.PI), 2.02));
  });
});
