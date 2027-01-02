import type { OcctKernel } from 'occt-wasm';
import { issue } from './issue';
import type { RunningJob } from './jobs';
import type { SaveResultResult, SaveResultSpec, Surface } from '../../interface/protocol';
import type { Struts } from '../../interface/struts';
import { cutRounded, takenBy, withoutHollows, type HollowsIn } from './hollows';
import { cutResult, loadCutter, stlOf, type CutResult } from './result-mesh';
import { tidy } from './result-tidy';
import { cellOf, uncutSmooth, withoutSplinters, type SmoothFaces } from './smooth';
import { isLike } from './step-check';
import { kernelIssue, loadKernel } from './step-file';
import { cutWithPart, partInStep, solidOf, uncutOf, uncutStruts, type Shape, type StrutFaces } from './step-save';
import { shapeWithin, type StrutShape } from './strut-shape';

/** A JavaScript string ends at 512 MB. STEP takes about 2.7 kB per free face, the surface for OpenCascade 0.5 kB per triangle. */
const MOST = { faces: 170_000, triangles: 700_000 };
const tooLarge = () => issue('bad-input', 'the file would become too large. Allow a larger deviation, or save as STL');

/** In cells: what curved faces may deviate from struts of which they follow the surface. */
const CURVED = 0.2;

const thinnestOf = ({ diameters }: Struts) => diameters.reduce((a, b) => Math.min(a, b), Infinity);
/** What a cut leaves at a side of the part is no body but a crumb if it is smaller than that. */
const leastBodyOf = (struts: Struts) => (thinnestOf(struts) / 3) ** 3;
/** How far the smooth faces of struts may be from the triangles, in diameters of the thinnest strut: twice as far as they were at the worst place of a part */
const AWAY = 0.25;

/** `facesOf`: a part made of struts with flat facets, `smoothOf`: with smooth faces, if it can have them, `curvedOf`: curved faces for any result, `hollowsIn`: what makes its inner edges round */
export async function createSaving(
  { format, surface: part, grid, deviation, held, loaded, moved, pockets = [], bytes: original, struts, shape, smooth = false, round }: SaveResultSpec,
  resultOf: () => Surface, facesOf: (around: Surface, struts: Struts) => StrutFaces, smoothOf: (shape: Float64Array) => StrutShape | null,
  curvedOf: (cut: CutResult, deviation: number) => SmoothFaces, hollowsIn: HollowsIn,
): Promise<RunningJob> {
  const isCurved = format === 'step' && !struts && smooth;
  if (isCurved && !(deviation > 0)) throw issue('bad-input', 'curved faces need a largest deviation above zero');
  // The libraries are not kept: their memory cannot shrink.
  const [cutter, kernel] = await Promise.all([loadCutter(), format === 'step' ? loadKernel() : null]);
  let fraction = 0;
  let result: SaveResultResult | undefined;

  /** The part with which the result is cut, once it is known */
  let whole: Shape | undefined;
  const wholeIn = (kernel: OcctKernel): Shape => (whole ??= partInStep(kernel, original ?? part, pockets));

  function* solidOfStruts(kernel: OcctKernel, around: Surface, struts: Struts, cut: CutResult): Generator<number, { readonly solid: Shape; readonly isSmooth: boolean; readonly farthest?: number }> {
    const whole = wholeIn(kernel);
    yield 0.2;
    const smooth = shape ? smoothOf(shape) : null;
    if (smooth) {
      try {
        const uncut = shapeWithin(kernel, smooth, whole, cut, leastBodyOf(struts));
        yield 0.35;
        const solid = yield* cutWithPart(kernel, whole, uncut, cut);
        const bodies = cut.kept.filter(({ volume }) => volume > uncut.leastBody);
        const isWhole = kernel.subShapeCount(solid, 'solid') === bodies.length;
        if (isWhole && isLike(kernel, solid, cut.surface, bodies, AWAY * thinnestOf(struts))) return { solid, isSmooth: true };
      } catch {
        // Other smooth faces may do.
      }
    }
    if (shape) {
      try {
        const faces = curvedOf(cut, CURVED * cellOf(grid));
        return { solid: yield* solidOfCurves(kernel, faces, cut), isSmooth: true, farthest: faces.farthest };
      } catch (e) {
        // Not after a cancel or without enough memory
        if (!(e instanceof Error && (e.name === 'bad-input' || e.name === 'OcctError'))) throw e;
        // Flat facets are a file all the same.
      }
    }
    const faces = facesOf(around, struts);
    if ((faces.surface.triangles.length + (original ? 0 : part.triangles.length)) / 3 > MOST.faces) throw tooLarge();
    const uncut = uncutStruts(kernel, faces, cut, leastBodyOf(struts));
    yield 0.35;
    return { solid: yield* cutWithPart(kernel, whole, uncut, cut), isSmooth: false };
  }

  function* solidOfCurves(kernel: OcctKernel, faces: SmoothFaces, cut: CutResult): Generator<number, Shape> {
    if (faces.bodies.patches.length + faces.hollows.patches.length + (original ? 0 : part.triangles.length / 3) > MOST.faces) throw tooLarge();
    const kept = withoutSplinters(cut.kept, cellOf(grid));
    yield 0.2;
    const whole = wholeIn(kernel);
    yield 0.35;
    const solid = yield* cutWithPart(kernel, whole, uncutSmooth(kernel, faces, kept), { kept, loose: [] }); // the loose ones have no faces
    if (kernel.subShapeCount(solid, 'solid') !== kept.length) throw issue('bad-input', 'curved faces join or divide bodies of this result. A smaller largest deviation may help');
    return solid;
  }

  function* solidOfResult(kernel: OcctKernel, cut: CutResult): Generator<number, Shape> {
    if (cut.faces.ofResult + (original ? 0 : cut.faces.ofPart) > MOST.faces || cut.uncut.triangles.length / 3 > MOST.triangles) throw tooLarge();
    if (!original) return solidOf(kernel, cut.surface, cut.kept);
    const whole = wholeIn(kernel);
    yield 0.2;
    const uncut = uncutOf(kernel, cut);
    yield 0.35;
    return yield* cutWithPart(kernel, whole, uncut, cut);
  }

  function* work(): Generator<number, SaveResultResult> {
    const around = resultOf();
    if (around.triangles.length === 0) throw issue('bad-input', 'nothing of the result is dense enough yet: let it compute longer');
    yield 0.05;
    const ofStruts = format === 'step' ? struts : undefined;
    const spec = { result: around, part, deviation: ofStruts || isCurved ? 0 : deviation, held, loaded, moved, pockets };
    let rounding = cutRounded(cutter, spec, round === undefined || struts ? null : (sides) => hollowsIn(sides, around, round));
    if (kernel && rounding.hollows.length > 0) {
      const { faces: { ofResult, ofPart } } = rounding.cut;
      let isRound: boolean;
      if (original || isCurved) {
        // Without a STEP file of it, each triangle of the part is a face.
        const isSmall = Boolean(original) || part.triangles.length / 3 <= MOST.faces;
        const rounded = isSmall ? withoutHollows(kernel, wholeIn(kernel), rounding.hollows, takenBy(cutter, rounding.sides, rounding.hollows)) : null;
        if (rounded) whole = rounded;
        isRound = rounded !== null;
      } else isRound = ofResult + ofPart <= MOST.faces;
      if (!isRound) rounding = { ...rounding, cut: cutResult(cutter, spec), hollows: [], rounded: 0, sharp: rounding.rounded + rounding.sharp };
    }
    const { cut } = rounding;
    const { surface, kept, loose, joined, faces } = cut;
    const about = { kind: 'save-result', volume: kept.reduce((sum, { volume }) => sum + volume, 0), bodies: kept.length, loose: loose.length, joined, faces, ...(round !== undefined && !struts && { rounded: rounding.rounded, sharp: rounding.sharp }) } as const;
    if (!kernel) return { ...about, bytes: new Uint8Array(stlOf(tidy(surface, kept.flatMap(({ shells }) => shells.flat())))) };
    yield 0.1;
    const made = isCurved ? curvedOf(cut, deviation) : null;
    // A result that fills the part has nothing to smooth.
    const curved = made && made.bodies.patches.length > 0 ? made : null;
    const { solid, isSmooth, farthest } = ofStruts ? yield* solidOfStruts(kernel, around, ofStruts, cut)
      : curved ? { solid: yield* solidOfCurves(kernel, curved, cut), isSmooth: true, farthest: curved.farthest }
      : { solid: yield* solidOfResult(kernel, cut), isSmooth: false, farthest: undefined };
    // A body may have kept all its triangles.
    const count = kernel.subShapeCount(solid, 'face');
    if (count > MOST.faces) throw tooLarge();
    yield 0.9;
    const ofSolid = { faces: { ofResult: count, ofPart: 0 }, bodies: kernel.subShapeCount(solid, 'solid'), smooth: isSmooth };
    const volume = kernel.getVolume(solid);
    return { ...about, ...((ofStruts ?? curved) && ofSolid), ...(farthest !== undefined && { volume, farthest, more: volume / about.volume - 1 }), bytes: new TextEncoder().encode(kernel.exportStep(solid)) };
  }

  const steps = work();
  return {
    step() {
      try {
        const { done, value } = steps.next();
        if (done) result = value;
        else fraction = Math.max(fraction, value);
        return done ?? false;
      } catch (e) {
        throw kernelIssue(e, 'OpenCascade cannot make a solid of this result');
      }
    },
    progress: () => ({ fraction }),
    result() {
      if (!result) throw new Error('there is no file');
      return result;
    },
    end: () => undefined,
  };
}
