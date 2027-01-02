import type { Swinging } from './cases';
import type { AnalyzePartSpec, RecalculateResult } from './protocol';

/**
 * From version 1.17.0 on. Calculates a finished part, such as the one that a STEP file has, on hexahedra that follow its surface: nothing of it is
 * optimized or cut. Finds the size of the cells itself, and takes a second mesh with smaller ones if the part allows it: what the values change
 * between the two tells how far they can be trusted. The conditions are on the triangles of this part, and zones among them do not count.
 *
 * `bad-input` with the reason if no size of cells follows the surface, or nothing of it carries the load.
 */
export interface CheckPartSpec extends Pick<AnalyzePartSpec, 'surface' | 'material' | 'conditions' | 'loads'> {
  readonly kind: 'check-part';
  /** For `near` of the result, in the length of the surface. */
  readonly reach: number;
  /** Finds the slowest natural frequency as well. */
  readonly vibration?: Swinging;
}

/** With several `loads` the stress is the highest of them at each point, and the displacement and the effects are those of the last one. */
export interface CheckPartResult extends Omit<RecalculateResult, 'kind' | 'near' | 'stressInGrid' | 'displacementInGrid' | 'rounded' | 'sharp'> {
  readonly kind: 'check-part';
  /** 1 for each point of `surface` at most `reach` away from the faces of a support, spring, bolt or force, 0 for the others. */
  readonly near: Uint8Array;
  /**
   * 1 for each point at most two cells away from a sharp inner edge, of 30 degrees or more. The stress there grows with every smaller cell: a limit
   * that is exceeded there says that the edge needs a rounding, and one that holds does not say that the part does.
   */
  readonly sharp: Uint8Array;
  /** Of the place that moves farthest, under any load. */
  readonly farthest: number;
  /** In Hz with the units of `Swinging`; null without `vibration`. */
  readonly frequency: number | null;
}
