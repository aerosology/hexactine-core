/** Where the part has room for round inner edges: everything that comes near one counts, along the whole edge. */
import { readFileSync } from 'node:fs';
import loadManifold, { type Manifold, type ManifoldToplevel } from 'manifold-3d';
import { OcctKernel } from 'occt-wasm';
import { beforeAll, expect, it, vi } from 'vitest';
import type { Surface, Vec3 } from '../../interface/protocol';
import { cutRounded, hollowsOf, takenBy, withoutHollows } from '../src/hollows';
import { compact, type CutSpec } from '../src/result-mesh';
import * as api from '../src/wasm/single/topo_wasm';

vi.mock('occt-wasm/dist/occt-wasm.wasm?url', () => ({ default: `${process.cwd()}/../node_modules/occt-wasm/dist/occt-wasm.wasm` }));

let cutter: ManifoldToplevel;
beforeAll(async () => {
  cutter = await loadManifold();
  cutter.setup();
  api.initSync({ module: readFileSync(new URL('../src/wasm/single/topo_wasm_bg.wasm', import.meta.url)) });
});

const surfaceOf = (solid: Manifold): Surface => {
  const mesh = solid.getMesh64();
  return compact(mesh.vertProperties, mesh.triVerts);
};
const box = (from: Vec3, to: Vec3) => cutter.Manifold.cube([to[0] - from[0], to[1] - from[1], to[2] - from[2]]).translate(from);
/** An angle with its inner edge along y at x = z = 8 */
const angle = (wide = 60, long = 40) => box([0, 0, 0], [long, wide, long]).subtract(box([8, -1, 8], [long + 1, wide + 1, long + 1]));
/** Along z, in the middle of the block below */
const rod = (radius: number, from: number, to: number) => cutter.Manifold.cylinder(to - from, radius, radius, 64).translate([10, 10, from]);
/** With a blind hole */
const block = (radius = 3) => box([0, 0, 0], [20, 20, 20]).subtract(rod(radius, 5, 30));
const join = (...parts: Surface[]): Surface => ({
  points: Float64Array.from(parts.flatMap(({ points }) => [...points])),
  triangles: Uint32Array.from(parts.flatMap(({ triangles }, n) => {
    const before = parts.slice(0, n).reduce((sum, { points }) => sum + points.length / 3, 0);
    return [...triangles].map((p) => p + before);
  })),
});

/** What is cut out of a part that the result fills: the radii, and how many edges there are */
function roundedIn(part: Surface | Manifold, round: number, more: Partial<CutSpec> = {}, taken: (corner: Vec3) => boolean = () => false) {
  const surface = 'triangles' in part ? part : surfaceOf(part);
  const { points, triangles } = surface;
  const on = Uint32Array.from({ length: triangles.length / 3 }, (_, t) => t)
    .filter((t) => [0, 1, 2].every((n) => taken([...points.subarray(3 * (triangles[3 * t + n] ?? 0), 3 * (triangles[3 * t + n] ?? 0) + 3)] as unknown as Vec3)));
  const none = new Uint32Array();
  const spec = { result: surfaceOf(box([-50, -50, -50], [90, 90, 90])), part: surface, deviation: 0, held: none, loaded: none, moved: [], pockets: [], ...more };
  const { hollows, rounded, sharp, cut, sides } = cutRounded(cutter, spec, (inside) => hollowsOf(api, 1, inside, spec.result, surface, on, round));
  const radii = hollows.filter((hollow) => hollow.kind === 'ring' || hollow.inner === 0).map((hollow) => (hollow.kind === 'ring' ? hollow.round : hollow.radii[0]));
  return { rounded, sharp, radii, hollows, cut, sides, on: on.length };
}

it('a bore, a boss or a recess beside a straight edge counts wherever it is', () => {
  const along = (y: number) => cutter.Manifold.cylinder(100, 3, 3, 48).translate([13, y, -20]);
  const boss = (y: number) => cutter.Manifold.cylinder(20, 3, 3, 48).translate([12, y, 7]);
  const recess = (from: number) => box([-1, from, -1], [7, from + 16, 50]); // leaves 1 mm behind the wall
  for (const y of [7, 30, 50]) {
    expect(roundedIn(angle().subtract(along(y)), 2)).toMatchObject({ rounded: 1, sharp: 0, radii: [0.5] });
    expect(roundedIn(angle().add(boss(y)), 2)).toMatchObject({ sharp: 0, radii: [0.5] });
  }
  expect(roundedIn(angle(), 2)).toMatchObject({ rounded: 1, sharp: 0, radii: [2] });
  for (const from of [2, 22, 42]) {
    expect(roundedIn(angle().subtract(recess(from)), 2)).toMatchObject({ rounded: 3, radii: [0.5, 0.5, 0.5] }); // the recess has two edges of its own
    expect(roundedIn(angle().subtract(recess(from)), 3)).toMatchObject({ rounded: 0, sharp: 3 });
  }
});

it('a support keeps its whole face', () => {
  const part = surfaceOf(angle().refine(40)); // 0.8 mm from one corner on the floor to the next one
  const isHeld = ([x, y, z]: Vec3) => z === 8 && x >= 9 && y >= 40;
  const marked = (round: number) => roundedIn(part, round, {}, isHeld);
  expect(roundedIn(part, 2).radii).toEqual([2]);
  expect(marked(2)).toMatchObject({ rounded: 1, radii: [1] });
  expect(roundedIn(part, 8)).toMatchObject({ rounded: 1 });
  expect(marked(8)).toMatchObject({ rounded: 0, sharp: 1 });
});

it('in a blind hole a support on the floor leaves the edge round, one on the wall does not', () => {
  expect(roundedIn(block(), 1, {}, ([, , z]) => z === 5)).toMatchObject({ rounded: 1, sharp: 0 });
  const isOnWall = ([x, y]: Vec3) => Math.hypot(x - 10, y - 10) < 3.01;
  const wall = roundedIn(block(), 1, {}, isOnWall);
  expect(wall.on).toBeGreaterThan(64);
  expect(wall).toMatchObject({ rounded: 0, sharp: 1 });
});

it('bodies that overlap or touch are one', () => {
  const filling = box([4, 2, 4], [20, 58, 20]);
  const apart = roundedIn(join(surfaceOf(angle()), surfaceOf(filling)), 1);
  const joined = roundedIn(angle().add(filling), 1);
  expect(joined.rounded + joined.sharp).toBeGreaterThan(1);
  expect(apart).toMatchObject({ rounded: joined.rounded, sharp: joined.sharp });
  expect(apart.cut.kept).toHaveLength(1);
  expect(apart.cut.kept[0]?.volume).toBeCloseTo(joined.cut.kept[0]?.volume ?? NaN, 6);
});

it('what a pocket takes away is not there any more, and its own edge is', () => {
  const pocket = (radius: number, x: number) => ({ from: [x, 10, 5] as const, to: [x, 10, 20] as const, radius });
  const wide = roundedIn(block(), 1, { pockets: [pocket(4, 10)] as unknown as CutSpec['pockets'] });
  expect(wide).toMatchObject({ rounded: 1, sharp: 0 });
  expect(wide.hollows.map((hollow) => hollow.kind === 'ring' && hollow.radius)).toContainEqual(expect.closeTo(4, 2));
});

it('a plate has room in its plane however thin it is, and a finer surface changes nothing', () => {
  for (const thick of [0.5, 1, 4]) for (const round of [2, 3]) expect(roundedIn(angle(thick), round)).toMatchObject({ rounded: 1, radii: [round] });
  const [coarse, fine] = [angle(), angle().refine(8)].map((part) => roundedIn(part, 2));
  expect(fine).toMatchObject({ rounded: 1, sharp: 0, radii: [2] });
  const volume = (of: typeof coarse) => of?.cut.kept[0]?.volume ?? NaN;
  expect(volume(fine)).toBeCloseTo(volume(coarse), 6);
  expect(roundedIn(angle(), 100)).toMatchObject({ rounded: 0, sharp: 1 });
});

it('a crumb that is gone is no reason to keep an edge sharp', () => {
  const crumb = surfaceOf(box([8.1, 20, 8.1], [8.3, 20.2, 8.3]));
  const part = surfaceOf(box([0, 0, 0], [40, 60, 40]));
  const result = join(surfaceOf(angle()), crumb);
  const zone = { kind: 'round', from: [8.5, -1, 8.5], to: [8.5, 61, 8.5], radii: [1, 1], inner: 0 } as const;
  const none = new Uint32Array();
  const rounding = cutRounded(cutter, { result, part, deviation: 0, held: none, loaded: none, moved: [], pockets: [] }, () => ({ zones: [zone], rounded: 1, sharp: 0 }));
  expect(rounding).toMatchObject({ rounded: 1, sharp: 0 });
  expect(rounding.cut.kept).toHaveLength(1);
});

it('a hollow that OpenCascade left out is noticed among many', async () => {
  const kernel = await OcctKernel.init();
  const places = Array.from({ length: 12 }, (_, n): Vec3 => [10 + 20 * (n % 4), 10 + 20 * Math.floor(n / 4), 5]);
  const holes = places.map(([x, y]) => kernel.translate(kernel.makeCylinder(3, 20), x, y, 5));
  const whole = holes.reduce((solid, hole) => kernel.cut(solid, hole), kernel.makeBox(80, 60, 20));
  const part = cutter.Manifold.cube([80, 60, 20]).subtract(cutter.Manifold.union(places.map((at) => cutter.Manifold.cylinder(20, 3, 3, 64).translate(at))));
  const { hollows, sides, rounded } = roundedIn(part, 1);
  expect(rounded).toBe(12);
  const taken = takenBy(cutter, sides, hollows);
  expect(withoutHollows(kernel, whole, hollows, taken)).not.toBeNull();
  const twice = hollows.map((hollow, n) => (n === 6 ? (hollows[0] ?? hollow) : hollow)); // takes nothing any more
  expect(withoutHollows(kernel, whole, twice, taken)).toBeNull();
}, 60_000);

it('a hundred holes need neither much memory nor minutes', () => {
  const places = Array.from({ length: 100 }, (_, n): Vec3 => [10 + 20 * (n % 10), 10 + 20 * Math.floor(n / 10), 5]);
  const part = box([0, 0, 0], [200, 200, 20]).subtract(cutter.Manifold.union(places.map((at) => cutter.Manifold.cylinder(20, 3, 3, 64).translate(at))));
  const { rounded, sharp, cut } = roundedIn(part, 0.5, { result: surfaceOf(box([-1, -1, -1], [201, 201, 21])) });
  expect({ rounded, sharp }).toEqual({ rounded: 100, sharp: 0 });
  expect(cut.faces.ofResult).toBeLessThan(20); // those of the hollows count as sides of the part
}, 60_000);

it('where OpenCascade fails the edges stay sharp, but not without memory', async () => {
  const kernel = await OcctKernel.init();
  const { hollows, sides } = roundedIn(block(), 1);
  const cut = (code: string) => {
    vi.spyOn(kernel, 'cut').mockImplementationOnce(() => {
      throw Object.assign(new Error('failed'), { name: 'OcctError', code });
    });
    return withoutHollows(kernel, kernel.makeBox(20, 20, 20), hollows, takenBy(cutter, sides, hollows));
  };
  expect(cut('OPERATION_FAILED')).toBeNull();
  expect(() => cut('OUT_OF_MEMORY')).toThrow('failed');
});

it('a wall that is very thin against the radius stays as it is', () => {
  for (const round of [100, 280, 400]) expect(roundedIn(angle(), round)).toMatchObject({ rounded: 0, sharp: 1 });
});

it('a hole of few triangles stays sharp where the ring would miss its edge', () => {
  const hole = (sides: number, radius: number) => box([-80, -80, 0], [80, 80, 20]).subtract(cutter.Manifold.cylinder(20, radius, radius, sides).translate([0, 0, 8]));
  const of = (sides: number, radius: number, round: number) => {
    const result = surfaceOf(box([-90, -90, -10], [90, 90, 30]));
    return roundedIn(hole(sides, radius), round, { result });
  };
  for (const [sides, radius, round] of [[12, 10, 0.3], [12, 10, 0.5], [24, 50, 0.5], [32, 50, 0.5]] as const) expect(of(sides, radius, round)).toMatchObject({ rounded: 0 });
  expect(of(24, 5, 1)).toMatchObject({ rounded: 1, sharp: 0, radii: [1] });
});

it('a cross bore far above the floor of a hole does not matter', () => {
  const bore = cutter.Manifold.cylinder(60, 1, 1, 24).rotate([90, 0, 0]).translate([10, 40, 15]);
  for (const sides of [24, 64]) {
    const part = box([0, 0, 0], [20, 20, 20]).subtract(cutter.Manifold.cylinder(30, 3, 3, sides).translate([10, 10, 5])).subtract(bore);
    expect(roundedIn(part, 1).radii).toEqual([1]);
  }
});

it('a rib on a larger plate and oblique ends leave room', () => {
  const plate = box([0, 0, -10], [60, 60, 0]);
  const rib = plate.add(box([25, 10, -1], [35, 50, 20]));
  expect(roundedIn(rib, 2)).toMatchObject({ rounded: 4, sharp: 0, radii: [2, 2, 2, 2] });
  const ribOf = (thick: number, more = plate) => more.add(box([30, 10, -1], [30 + thick, 50, 20]));
  for (const [thick, radius] of [[3, 1], [1.5, 0.5]] as const) expect(roundedIn(ribOf(thick), 2)).toMatchObject({ rounded: 4, radii: [radius, radius, radius, radius] });
  expect(roundedIn(ribOf(0.9), 2)).toMatchObject({ rounded: 0, sharp: 4 }); // and none that ends beside a sharp one
  // A bore or the end of the plate right behind the end of the rib
  for (const gap of [0.5, 1]) {
    const bore = cutter.Manifold.cylinder(40, 3, 3, 48).translate([30, 53 + gap, -20]);
    for (const radius of roundedIn(ribOf(10, plate.subtract(bore)), 2).radii) expect(radius).toBeLessThan(gap);
  }
  for (const tilt of [-30, -10, 2, 30]) {
    const end = box([-100, 0, -100], [100, 100, 100]).rotate([tilt, 0, 0]).translate([0, 50, 8]);
    expect(roundedIn(angle(90).subtract(end), 2)).toMatchObject({ rounded: 1, sharp: 0, radii: [2] });
  }
  // A slot right behind the channel would leave a web as thin as paper.
  const tilted = box([-100, 0, -100], [100, 100, 100]).rotate([-10, 0, 0]).translate([0, 50, 0]);
  const slotted = plate.subtract(box([20, 52.11, -20], [50, 56, 20])).add(box([30, 10, -1], [40, 60, 20]).subtract(tilted));
  expect(roundedIn(slotted, 2).radii.sort()).toEqual([1, 1, 1, 2, 2, 2, 2]); // and the corners of the slot
  // Another block right behind the open end would be cut.
  expect(roundedIn(angle().add(box([0, 61, 0], [40, 70, 40])), 2).radii).not.toEqual([2]);
});

it('an angle that is held at its end face gets a round edge', () => {
  expect(roundedIn(angle(), 2, {}, ([, y]) => y === 0)).toMatchObject({ rounded: 1, sharp: 0, radii: [2] });
});

it('a milled pocket with round corners keeps its edges, without notches', () => {
  const corner = (x: number, y: number) => cutter.Manifold.cylinder(20, 3, 3, 48).translate([x, y, 8]);
  const pocket = cutter.Manifold.hull([corner(13, 13), corner(47, 13), corner(13, 37), corner(47, 37)]);
  for (const round of [0.5, 1, 2]) expect(roundedIn(box([0, 0, 0], [60, 50, 20]).subtract(pocket), round)).toMatchObject({ rounded: 0 });
  const square = roundedIn(box([0, 0, 0], [60, 50, 20]).subtract(box([10, 10, 8], [50, 40, 30])), 1);
  expect(square).toMatchObject({ rounded: 8, sharp: 0 });
});

it('a result that is thin along most of an edge is not cut away by a large radius', () => {
  const skin = box([7.2, -1, 7.2], [41, 46, 41]);
  const result = surfaceOf(skin.add(box([-1, 44, -1], [41, 61, 41])));
  for (const round of [2, 4, 7, 10]) for (const radius of roundedIn(angle(60, 80), round, { result }).radii) expect(radius).toBeLessThan(0.41);
});
