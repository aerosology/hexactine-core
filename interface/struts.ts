import type { AnalyzePartSpec, OptimizePartSpec, SaveResultSpec, Surface } from './protocol';

/** Round struts of a part, in the length of its surface. */
export interface Struts {
  /** x, y, z of each. */
  readonly joints: Float64Array;
  /** Two joints for each strut. */
  readonly ends: Uint32Array;
  readonly diameters: Float64Array;
  /** 1 for a strut that the result does not have. */
  readonly added: Uint8Array;
}

export interface FoundStruts extends Struts {
  /** The same number for struts that are mirror images of each other. A page changes or removes them together. */
  readonly images: Uint32Array;
}

/**
 * From version 1.9.0 on. Reads struts off the result of `optimize-part`: the lines through its middle, straightened. It uses the mirror planes that
 * the result, its supports and each of the `loads` have. `bad-input` with the reason for an `output`, a `spring` and an `aim`, and if the result does not
 * join its loads with its supports.
 */
export interface ReadStrutsSpec extends Pick<OptimizePartSpec, 'surface' | 'conditions' | 'material' | 'grid'> {
  readonly kind: 'read-struts';
  /** Numbers of `conditions` from 0 on. Each force has to belong to a load, else `bad-input`; supports are not listed. */
  readonly loads?: AnalyzePartSpec['loads'];
  readonly density: Float32Array;
  /** What is denser is solid. */
  readonly level: number;
  /** The least diameter that struts will have. */
  readonly thickness: number;
}

export interface ReadStrutsResult {
  readonly kind: 'read-struts';
  readonly struts: FoundStruts;
  /** Share of the result that lies in the struts, without what is in solid zones or right beside supports and loads. */
  readonly covered: number;
  /** Length in diameters, the mean over their volume. */
  readonly slenderness: number;
  /**
   * Thickness of the struts in cells, the median. With two or less the result has often left out struts that would have made it lighter: more material or
   * smaller cells in the optimization help.
   */
  readonly cellsAcross: number;
  /** Whether the result consists of struts at all. Otherwise a part made of them has little to do with it. */
  readonly suitable: boolean;
}

/**
 * From version 1.9.0 on. Finds the lightest struts that keep the limits, makes a smooth part of them, calculates it as a solid, and strengthens joints and
 * struts where the stress is too high, until it is allowed or several rounds did not help.
 *
 * Under each force the part gets a plate of `thickness`, and it keeps its solid zones. `stop` ends the search for struts, and later the rounds: the
 * best part so far is the result.
 */
export interface DesignStrutsSpec extends Omit<ReadStrutsSpec, 'kind'>, Pick<SaveResultSpec, 'held' | 'loaded' | 'pockets'> {
  readonly kind: 'design-struts';
  /** Von Mises, above zero, in the unit of Young's modulus. */
  readonly maxStress: number;
  /** So many times each load may grow before the struts buckle. */
  readonly buckling: number;
  /** Whether struts are added, removed and joined otherwise. Without it those there are only get their thickness and the best places of their joints. */
  readonly search: boolean;
  /** To begin with, instead of those of the result: for the whole part. Ends in a support, a force or a solid zone are joined with it. */
  readonly struts?: Struts;
}

export type DesignStrutsProgress =
  | { readonly stage: 'search'; readonly fraction: number; readonly struts: FoundStruts | null }
  /** `round` counts from 1. */
  | { readonly stage: 'check'; readonly fraction: number; readonly round: number };

export interface DesignStrutsResult {
  readonly kind: 'design-struts';
  readonly struts: FoundStruts;
  /** Before it is cut with the part: `around` of `save-result` and `recalculate`. That one calculates a single load: with several, pass the conditions of one at a time. */
  readonly around: Surface;
  /** From version 1.15.0 on. What `around` is made of, for `save-result`: numbers to keep as they are. Null if a zone of the part has no exact faces. */
  readonly shape?: Float64Array | null;
  /** The part, and the highest stress of all loads at its points. */
  readonly surface: Surface;
  readonly stress: Float32Array;
  readonly volume: number;
  /**
   * The highest that counts: not right beside supports and not in solid zones. From version 1.20.0 on it is more than the calculated stress at round inner
   * edges and in the throats between struts, where the cells are too coarse for it: up to a third more with cells of the usual size.
   */
  readonly highest: number;
  /** Of the struts as bars, not of the solid: a part has about 10 to 15 % less. */
  readonly buckling: number;
  /**
   * Whether the stress is allowed, and the buckling factor as high as asked for. Without `space` struts are cut off a little at the sides of the part, at
   * empty zones or where sharp inner edges of the part get round ones: `highest` is that of the part as it is then, while `buckling` is that of whole struts.
   */
  readonly holds: { readonly stress: boolean; readonly buckling: boolean; readonly space: boolean };
  /** So many times the part was calculated to the end. */
  readonly rounds: number;
}
