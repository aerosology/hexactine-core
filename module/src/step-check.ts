import type { OcctKernel } from 'occt-wasm';
import type { Surface } from '../../interface/protocol';
import { cornersOf, cross, minus, pointOf, type Body, type Point } from './result-mesh';

/** So many places are looked at, evenly over the surface. Each takes about a millisecond at a part of 1,500 faces. */
const PLACES = 3000;
/** Of a place from a border of its triangle, as a share of the way to the opposite corner: between two faces a ray may slip through. */
const INWARD = 0.01;

/** Places on triangles, with their normals: the same ones each time */
function placesOn(surface: Surface, bodies: readonly Body[]): { readonly at: Point; readonly out: Point }[] {
  const triangles = bodies.flatMap(({ shells }) => shells.flat()).map((t) => {
    const [a, b, c] = cornersOf(surface, t).map((p) => pointOf(surface, p)) as [Point, Point, Point];
    const across = cross(minus(b, a), minus(c, a));
    return { corners: [a, b, c] as const, across, area: Math.hypot(...across) };
  });
  const each = triangles.reduce((sum, { area }) => sum + area, 0) / PLACES;
  const places = [];
  let before = 0.5 * each;
  for (const { corners: [a, b, c], across, area } of triangles) {
    for (before += area; before >= each; before -= each) {
      // Spread evenly in large triangles
      const [s, t] = [0.7549, 0.5698].map((step) => INWARD + (1 - 3 * INWARD) * ((places.length * step) % 1)) as [number, number];
      const [u, v] = s + t < 1 - INWARD ? [s, t] : [1 - INWARD - s, 1 - INWARD - t];
      const at = ([0, 1, 2] as const).map((d) => a[d] + u * (b[d] - a[d]) + v * (c[d] - a[d])) as [number, number, number];
      places.push({ at, out: across.map((x) => x / area) as [number, number, number] });
    }
  }
  return places;
}

/**
 * Whether the solid has a face, at most `off` away, wherever these bodies of triangles have one. OpenCascade may lose a piece or leave out a cut without any
 * other sign.
 */
export function isLike(kernel: OcctKernel, solid: ReturnType<OcctKernel['importStep']>, surface: Surface, bodies: readonly Body[], off: number): boolean {
  /** Whether a line through a place, `off` long to both sides, meets a face. A ray is as long as its direction. */
  const meets = (lines: readonly (readonly [at: Point, way: Point])[]) => kernel.castRays(solid, lines.map(([[x, y, z], [a, b, c]]) => ({
    origin: { x: x + off * a, y: y + off * b, z: z + off * c }, direction: { x: -2 * off * a, y: -2 * off * b, z: -2 * off * c },
  }))).map((hit) => hit !== null);
  const places = placesOn(surface, bodies);
  const found = meets(places.map(({ at, out }) => [at, out]));
  const missed = places.filter((_, n) => !found[n]);
  if (missed.length === 0) return true;
  // Beside an edge that is a little off, only a slanted line meets a face.
  const ways = [-1, 0, 1].flatMap((x) => [-1, 0, 1].flatMap((y) => [-1, 0, 1].map((z): Point => [x, y, z]))).slice(0, 13).map((way) => way.map((x) => x / Math.hypot(...way)) as [number, number, number]);
  const slanted = meets(missed.flatMap(({ at }) => ways.map((way) => [at, way] as const)));
  return missed.every((_, n) => slanted.slice(n * ways.length, (n + 1) * ways.length).includes(true));
}
