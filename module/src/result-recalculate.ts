import type { RecalculateResult, RecalculateSpec, Surface } from '../../interface/protocol';
import type { LoadedCore } from './core-load';
import { effectsOf } from './effects';
import { issue } from './issue';
import type { RunningJob } from './jobs';
import { cutRounded, type HollowsIn } from './hollows';
import { loadCutter } from './result-mesh';
import { tidy } from './result-tidy';

type RecalculationJob = InstanceType<LoadedCore['api']['RecalculationJob']>;
type Values = NonNullable<ReturnType<RecalculationJob['take']>>;

/** What is known of every part that was calculated on its surface. */
export function onBothMeshes(values: Values): Omit<RecalculateResult, 'kind' | 'stressInGrid' | 'displacementInGrid'> {
  const [cellSize, cells, stress, effects] = [values.larger_size(), values.larger_cells(), values.larger_stress(), values.larger_effects()];
  const near = values.near();
  return {
    surface: { points: values.points(), triangles: values.triangles() },
    stress: values.stress(),
    displacement: values.displacement(),
    ...(near && { near }),
    mesh: {
      cells: { points: values.mesh_points(), cellSizes: values.mesh_cell_sizes(), nodes: values.mesh_nodes(), nodeOfPoint: values.node_of_point(), cellOfTriangle: values.cell_of_triangle() },
      stress: values.stress_at_nodes(),
      displacement: values.moved_at_nodes(),
    },
    values: { cellSize: values.size(), cells: values.cells(), effects: effectsOf(values.effects()) },
    larger: cellSize && cells && stress && effects ? { cellSize, cells, stress, effects: effectsOf(effects) } : null,
  };
}

/** Cuts the result in the first step, as for a file. */
export async function createRecalculation(
  { surface: part, deviation, held, loaded, moved, pockets = [], cellSize, struts, round }: RecalculateSpec, resultAround: () => Surface,
  hollowsIn: HollowsIn, start: (result: Surface) => RecalculationJob,
): Promise<RunningJob> {
  const cutter = await loadCutter();
  let job: RecalculationJob | undefined;
  let edges: Pick<RecalculateResult, 'rounded' | 'sharp'> = {};
  return {
    step() {
      if (job) return job.step();
      const result = resultAround();
      if (result.triangles.length === 0) throw issue('bad-input', 'nothing of the result is dense enough yet: let it compute longer');
      const { cut: { surface, kept, joined }, rounded, sharp } = cutRounded(cutter, { result, part, deviation, held, loaded, moved, pockets }, round === undefined || struts ? null : (sides) => hollowsIn(sides, result, round));
      if (round !== undefined && !struts) edges = { rounded, sharp };
      if (!joined) throw issue('bad-input', 'the result does not join its loads with its supports yet: let it compute longer');
      // The cut may leave crumbs at the sides of the part, which no cell fits into.
      const bodies = kept.filter(({ volume }) => volume > cellSize ** 3);
      job = start(tidy(surface, bodies.flatMap(({ shells }) => shells.flat())));
      return false;
    },
    progress: () => ({ fraction: job?.fraction() ?? 0 }),
    result() {
      const values = job?.take();
      if (!values) throw new Error('there are no values');
      try {
        return { kind: 'recalculate', ...onBothMeshes(values), ...edges, stressInGrid: values.in_grid(), displacementInGrid: values.moved_in_grid() };
      } finally {
        values.free();
      }
    },
    end() {
      job?.free();
    },
  };
}
