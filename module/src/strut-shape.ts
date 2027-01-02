/** A part made of struts for OpenCascade: smooth bodies, and the zones that are joined with them or cut out of them. */
import type { OcctKernel } from 'occt-wasm';
import { frameOf, LONGER } from './pockets';
import { cross, type CutResult, type Point } from './result-mesh';
import { brepOfSmooth, type SmoothBodies } from './step-brep';
import type { Shape, Uncut } from './step-save';

type Flat = readonly [number, number];

/** A circle, or corners */
type Line = { readonly center: Flat; readonly radius: number } | readonly Flat[];

/** See `Exact` in `core/topo-geom/src/struts/exact.rs`. */
type Zone =
  | { readonly kind: 'box'; readonly min: Point; readonly max: Point }
  | { readonly kind: 'round'; readonly from: Point; readonly to: Point; readonly radii: Flat; readonly inner: number }
  /** A round bar bent to a ring. `radius`: of the middle of the bar, `round`: of the bar */
  | { readonly kind: 'ring'; readonly center: Point; readonly way: Point; readonly radius: number; readonly round: number }
  /** Behind what an odd number of lines in a plane surrounds */
  | { readonly kind: 'behind'; readonly origin: Point; readonly axes: readonly [Point, Point]; readonly depth: number; readonly lines: readonly Line[] };

/** What makes an inner edge round */
export type Hollow = Extract<Zone, { readonly kind: 'round' | 'ring' }>;

export interface StrutShape {
  /** Everything else is seen from there. */
  readonly middle: Point;
  readonly bodies: SmoothBodies;
  /** What is joined with the bodies, what is cut out of both, what is joined all the same, and so on in turns */
  readonly zones: readonly (readonly Zone[])[];
}

/** Takes one thing after the other out of numbers of the core. Zones are written by `write_zone` in `core/topo-geom/src/struts/exact.rs`. */
export function zoneReader(numbers: Float64Array) {
  let at = 0;
  const next = (): number => numbers[at++] ?? NaN;
  const list = <T>(one: () => T): T[] => Array.from({ length: next() }, one);
  const flat = (): Flat => [next(), next()];
  const point = (): Point => [next(), next(), next()];
  const poles = (count: number): Float64Array => numbers.slice(at, at += 3 * count);
  const line = (): Line => {
    const corners = list(flat);
    return corners.length > 0 ? corners : { center: flat(), radius: next() };
  };
  const zone = (): Zone => {
    const kind = next();
    if (kind === 0) return { kind: 'box', min: point(), max: point() };
    if (kind === 1) return { kind: 'round', from: point(), to: point(), radii: flat(), inner: next() };
    if (kind === 3) return { kind: 'ring', center: point(), way: point(), radius: next(), round: next() };
    return { kind: 'behind', origin: point(), axes: [point(), point()], depth: next(), lines: list(line) };
  };
  return { next, list, flat, point, poles, zone, isAtEnd: () => at === numbers.length };
}

/** Of `Smooth::numbers` in `core/topo-geom/src/struts/smooth.rs` */
export function readShape(numbers: Float64Array): StrutShape {
  const { next, list, flat, point, poles, zone, isAtEnd } = zoneReader(numbers);
  const rings = () => [list(next), list(next)] as const;
  const shape = {
    middle: point(),
    bodies: {
      degree: next(),
      edges: list(() => poles(next())),
      patches: list(() => {
        const count = flat();
        return { count, sides: [next(), next(), next(), next()] as const, poles: poles(count[0] * count[1]) };
      }),
      tubes: list(() => ({ ends: [point(), point()] as const, radius: next(), rings: rings() })),
      meetings: list(() => ({ center: point(), way: point(), rings: rings() })),
    },
    zones: list(() => list(zone)),
  };
  if (!isAtEnd()) throw new Error('these are not the numbers of a part made of struts');
  return shape;
}

function surrounds(line: Line, [x, y]: Flat): boolean {
  if ('radius' in line) return Math.hypot(x - line.center[0], y - line.center[1]) < line.radius;
  return line.reduce((inside, a, k) => {
    const b = line[(k + 1) % line.length] ?? a;
    return a[1] > y !== b[1] > y && x < a[0] + ((y - a[1]) / (b[1] - a[1])) * (b[0] - a[0]) ? !inside : inside;
  }, false);
}

const along = (from: Point, way: Point, by: number): Point => [from[0] + by * way[0], from[1] + by * way[1], from[2] + by * way[2]];

export function zoneInStep(kernel: OcctKernel, zone: Zone): Shape {
  if (zone.kind === 'box') {
    const size = zone.max.map((high, d) => high - (zone.min[d] ?? 0));
    return kernel.translate(kernel.makeBox(size[0] ?? 0, size[1] ?? 0, size[2] ?? 0), ...zone.min);
  }
  const inFrame = (shape: Shape, { u, v, along: way }: ReturnType<typeof frameOf>, from: Point) => {
    const row = (d: 0 | 1 | 2) => [u[d], v[d], way[d], from[d]];
    return kernel.transform(shape, [...row(0), ...row(1), ...row(2)]);
  };
  if (zone.kind === 'ring') return inFrame(kernel.makeTorus(zone.radius, zone.round), frameOf({ from: [0, 0, 0], to: zone.way }), zone.center);
  if (zone.kind === 'round') {
    const { radii: [low, high], inner } = zone;
    const frame = frameOf(zone), { length } = frame;
    const full = low === high ? kernel.makeCylinder(low, length) : kernel.makeCone(low, high, length);
    const wider = LONGER * length;
    const own = inner > 0 ? kernel.cut(full, kernel.translate(kernel.makeCylinder(inner, length + 2 * wider), 0, 0, -wider)) : full;
    return inFrame(own, frame, zone.from);
  }
  const { origin, axes: [x, y], depth, lines } = zone;
  const out = cross(x, y);
  const bottom = along(origin, out, -depth);
  const place = ([a, b]: Flat) => along(along(bottom, x, a), y, b);
  const vector = ([x, y, z]: Point) => ({ x, y, z });
  // A little in front of the face: no skin may stay there.
  const way = along([0, 0, 0], out, (1 + LONGER) * depth);
  const prism = (line: Line): Shape => {
    const edges = 'radius' in line
      ? [kernel.makeCircleEdge(vector(place(line.center)), vector(out), line.radius)]
      : line.map((corner, k) => kernel.makeLineEdge(vector(place(corner)), vector(place(line[(k + 1) % line.length] ?? corner))));
    return kernel.extrude(kernel.makeFace(kernel.makeWire(edges)), ...way);
  };
  // Within one line there is material, within two a hole, within three material again.
  const levels = lines.map((line) => {
    const first = 'radius' in line ? [line.center[0] + line.radius, line.center[1]] as const : line[0] ?? [0, 0];
    return { line, level: lines.filter((other) => other !== line && surrounds(other, first)).length };
  });
  const prisms = (level: number) => levels.filter((of) => of.level === level).map(({ line }) => prism(line));
  const [first, ...others] = prisms(0);
  if (first === undefined) throw new Error('a zone has no outline');
  let all = others.length > 0 ? kernel.fuseAll([first, ...others]) : first;
  for (let level = 1; levels.some((of) => of.level === level); level++) {
    all = level % 2 === 1 ? kernel.cutAll(all, prisms(level)) : kernel.fuseAll([all, ...prisms(level)]);
  }
  return all;
}

/**
 * In the place of the part, and cut with it. OpenCascade does this piece by piece: cut all at once, a bracket of 20 struts lost its whole body, although
 * it was valid before. What struts leave free comes first: after the cut, one of 24 such places stayed as it was.
 */
export function shapeInStep(kernel: OcctKernel, { middle, bodies, zones }: StrutShape, part: Shape): Shape {
  const [x, y, z] = middle;
  const around = kernel.translate(part, -x, -y, -z);
  const within = (shape: Shape) => kernel.common(shape, around);
  const firstJoined = zones.findIndex((turn, n) => n % 2 === 0 && turn.length > 0);
  let all = kernel.fromBREP(brepOfSmooth(bodies));
  zones.forEach((turn, n) => {
    if (turn.length === 0) return;
    if (n === firstJoined) all = within(all);
    const own = turn.map((zone) => zoneInStep(kernel, zone));
    all = n % 2 === 1 ? kernel.cutAll(all, own) : kernel.fuseAll([all, ...own.map(within)]);
  });
  if (firstJoined < 0) all = within(all);
  return kernel.translate(all, x, y, z);
}

/** `kept`: the same part of triangles, which has up to 3 % less: their corners lie on the surface. */
export function shapeWithin(kernel: OcctKernel, shape: StrutShape, part: Shape, { kept }: CutResult, leastBody: number): Uncut {
  const volume = kept.reduce((sum, body) => sum + body.volume, 0);
  return { shape: shapeInStep(kernel, shape, part), isWithin: true, least: 0.99 * volume, most: 1.04 * volume, leastBody, joinsFaces: true };
}
