# Working notes: optimization

These notes supplement [Optimization](../architecture/optimization.md). They describe the interface between optimizer and solver, how the limits on
displacement and stress are met, and functions of the core for external optimizers.

## Optimizer and discretization

The optimizer accesses grids and free meshes only through the trait `Discretization` in `core/topo-core/src/discretization.rs`. Projection, update
and the chain rule therefore exist only once. The filter equation, in contrast, is solved by each discretization itself (`grid/filter.rs`,
`mesh/filter.rs`). The trait makes the following assumptions:

- **Numbering.** All arrays use the numbering of the problem, with the three components of a node side by side. Each discretization converts them
  to its internal order.
- **Several loads.** The load vectors of one call of `solve` are stored one after another, so their solutions can share work.
- **Energy.** `add_energy` evaluates products of two displacement fields with a weight. This covers the derivative of the compliance, the adjoint
  derivative of a displacement and the mixed products for loads of uncertain direction.
- **Start vectors** belong to the caller, one for each quantity, also for the filter equation and its transpose.
- **Volume** is linear in the physical density. `volume_shares` is therefore both the weights of the volume and its derivative.

## Accuracy of the solutions

All solutions of an iteration end at the relative residual `solverTolerance`, which is $`10^{-8}`$ unless a job sets it: the solution for the
loads, the adjoint solution for a mechanism or for a limit on displacement or stress, and the analysis of the solid part that such a limit needs.
Finding the contacts and the evaluation at the end of a run always use $`10^{-8}`$.

**$`10^{-6}`$ compared with the default.** Native, 1 thread, symmetric half of the bracket with 1.6 mm and 60 iterations unless stated otherwise,
largest relative difference of the compliance in any iteration:

| Case | Time, default | Time, $`10^{-6}`$ | Compliance |
|---|--:|--:|--:|
| Minimum compliance | 16.5 s | 11.7 s | $`6 \cdot 10^{-7}`$ |
| Minimum compliance, quarter of a beam of 24 × 72 × 24 cells, 400 iterations, in Chromium on 3 threads | 28.7 s | 23.2 s | $`5 \cdot 10^{-4}`$, up to iteration 366 $`10^{-5}`$ |
| Uncertain load direction | 42.9 s | 28.7 s | $`4 \cdot 10^{-7}`$ |
| Displacement limit | 56.0 s | 38.7 s | $`8 \cdot 10^{-7}`$ |
| Stress limit | 54.6 s | 38.9 s | $`4 \cdot 10^{-7}`$ |
| Minimum compliance, body-fitted mesh of the whole part with 16,616 cells | 15.8 s | 14.6 s | $`2 \cdot 10^{-6}`$ |
| Mechanism | 76.5 s | 54.3 s | $`2 \cdot 10^{-2}`$, in the last iteration $`2 \cdot 10^{-5}`$ |

On the reference cases of `fixtures/reference/` the difference stays below $`7.1 \cdot 10^{-5}`$.

**Limits on displacement and stress react to small differences when struts are only a few cells wide.** A strut that is present or missing in
the solid part changes the ratio of the next section abruptly, so a run can take another path. The jobs of `fixtures/jobs/` with cells of 2.5 mm,
last iteration:

| Job | Quantity | $`10^{-10}`$ | $`10^{-8}`$ | $`10^{-6}`$ |
|---|---|--:|--:|--:|
| `bracket.json`, volume fraction 0.12, 100 iterations | Compliance | 21.42710 | 21.42713 | 21.42702 |
| `bracket-symmetric.json` with a force of uncertain direction, same settings | Compliance | | 1.62318 | 1.62325 |
| `bracket-light.json`, `betaInterval` 25, 200 iterations | Volume fraction | 0.1007 | 0.1140 | 0.0815 |
| | Displacement, limit 0.1 | 0.0956 | 0.1016 | 0.1306 |
| `bracket-safe.json`, `betaInterval` 25, 200 iterations | Volume fraction | 0.3534 | 0.3199 | 0.2824 |

These two runs do not settle, because their struts are too thin for cells of 2.5 mm. In the last 25 iterations of `bracket-light.json` the default
itself varies between 0.092 and 0.131 in volume and between 0.075 and 0.119 in displacement, so part of the difference depends on the iteration
in which the run ends, and $`10^{-10}`$ gives another part again.

Single runs therefore say nothing about a tolerance. In several runs of each job, whose forces differ by less than one part in a million, $`10^{-6}`$
gave parts as good as the default:

| Job | Runs | Volume fraction, default | Volume fraction, $`10^{-6}`$ | Solver steps |
|---|--:|--:|--:|--:|
| `bracket-light.json`, `betaInterval` 25, 200 iterations, mean of the last 25 | 4 and 4 | 0.1016 ± 0.0027 | 0.0997 ± 0.0040 | −34 % |
| `bracket-safe.json`, the same | 7 and 7 | 0.330 ± 0.023 | 0.325 ± 0.023 | −40 % |
| Displacement limit, half of the bracket with 1.5 mm, 160 iterations; it settles, so the last iteration | 2 and 2 | 0.0964 | 0.0964 | −31 % |
| Stress limit, the same | 2 and 2 | 0.0404 | 0.0405 | −29 % |

$`10^{-6}`$ is recommended for minimum compliance, also with uncertain load directions, and for limits on displacement or stress. Mechanisms should
keep the default.

## Minimum volume under a displacement limit

**Displacement of the solid part.** Cells of intermediate density at the boundary make the design softer than the solid part, by 10 to 50 %, and
more with larger cells. From $`\beta = 8`$ on, the displacement of the design is therefore multiplied by the ratio of both displacements
(`State::finished`).

**Damping of this ratio.** A thin strut whose density is close to the threshold can belong to the solid part in one iteration and be missing in
the next, so the ratio can change abruptly. An increase is adopted immediately. A decrease is adopted by only a fifth of the difference per
iteration, on a logarithmic scale. Without this damping the volume oscillated in some runs, and the final design had up to 40 % more material than
necessary. If the solid part does not carry the load at all, or the solver does not converge on it, the ratio is increased, which adds material.

**Loss of the load path.** If the displacement exceeds 1.5 times the limit, the design is considered to have come apart. The remaining material
then carries no load and would be removed as well. Until the displacement is again below 1.5 times the limit, the displacement itself is
minimized.

**Validation.**

| Case | Displacement relative to the limit | Material |
|---|--:|--:|
| Plate, limit twice the displacement of the full plate, 16 cells across, 200 iterations | 1.015 | 37.9 % |
| The same with 32 cells across | 0.999 | 37.9 % |
| Stiffest plate with the same volume | 1.022 | 37.9 % |
| Angle bracket with solid zones, 400 iterations | 0.999 | 54 % |

**Limitations.**

- If the limit allows struts thinner than cell size and filter can represent, the part does not reach the limit or does not carry the load.
- On coarse grids thin struts can appear and disappear until the end. The displacement of single iterations then exceeds the limit several times.
- Without solid zones at the loads, runs are less steady.
- The displacement jumps by a few percent when $`\beta`$ doubles. A run should not end immediately afterwards.

## Minimum volume under a stress limit

**Projection threshold.** A threshold of 0.52 in place of 0.5 was tried as well. It makes the parts heavier: in a plane beam and an L-shaped
bracket the volume rose by 10 to 45 %, while the stress of the recalculated surface stayed about the same. To analyze the finished part at the
density 0.7 in place of 0.5 has a similar effect: plane beams became 10 to 25 % heavier.

**Update.** The constants are in `opt/update.rs`. A change was compared on 72 plane problems (a beam, a bridge and an L-shaped bracket, with one and with several
loads, each with two limits, three cell sizes and two lengths of the run), and on a bracket in 3D:

- **Solid part in every third iteration** (`LOOKS` in `opt/lightest.rs`). Its stress divided by the mean stress of the design changes little from one iteration to the next.
  An additional analysis whenever the estimate exceeds the limit made the parts heavier.
- **Curvature.** The approximation from the derivatives of two designs (`Curvature::Fitted`) gave parts between 5 % lighter and 2 % heavier, which is less than the scatter,
  and needs another array for each goal.
- **Slow decrease.** With at most 5 % less volume per iteration, but without the second limit of 1 % of the full part (`FALLS_AT_ONCE`), the parts became between 4 %
  lighter and 10 % heavier, with at most 3 % between 1 % lighter and 4 % heavier.
- **Part that has come apart** (`GROWS_APART`). Its stress is unknown, and an estimate let the volume fall before it carried its loads again. With 5 % more volume per
  iteration, 6 of 24 runs on the bracket with cells of 4 and 5 mm ended without such a part; with 10 % it was 2 of 24, and the best designs were 14 % lighter. 20 % gave the
  same volume, but in short runs the volume rose far above what is needed. Analyzing the solid part in every iteration until then gave no lighter parts either.

Compared with version 1.8.0 on `bracket-symmetric.json` with one load, three limits and cells of 3, 4 and 5 mm, the lightest design within the limit has 47, 28 and 5 % less
volume after 40, 80 and 160 iterations. The last iteration exceeds the limit in 9 of these 27 runs, by up to 5 %, and two runs with cells of 5 mm end in an iteration without
a part that carries the load. Version 1.8.0 exceeded it in one run, by 36 %. `keepsBest` avoids both.

**Cut cells.** At a curved surface some nodes touch only slivers of cells, and the strain there grows without a limit as the sliver gets thinner.
A full plate with holes showed 2.6 to 4.8 at cell sizes from 2 to 0.75, against 1.8 to 1.9 on a body-fitted mesh, and its lightest part kept
0.86 of the volume. Nodes without an eighth of a cell that lies at least half inside the part are therefore not limited (`spare_slivers`). The
full plate then has 1.38, 1.54, 1.72 and 1.82 with decreasing cell size, and the lightest part keeps 0.58 to 0.63.

**Scatter.** The problem has many local minima, and the maximum of the stress is a value at one point. After 200 iterations the same plane beam
therefore ends at a volume fraction between 0.25 and 0.39, depending on the cell size. A comparison of two variants needs several problems and
cell sizes; one run says nothing.

**Accuracy of the limit.** The optimization limits the stress of the cells. The smoothed surface, recalculated on a body-fitted mesh, deviates
from it in both directions. A caller that needs the limit on the recalculated part recalculates it, continues the run with the limit reduced by
the excess, and recalculates again. The page hexactine.de does this up to three times with 40 iterations each and reduces the limit by a factor
of at most 1.5 at once. Its examples, 200 iterations, safety as the yield strength divided by the largest von Mises stress farther than one filter
radius from supports and forces:

| Example | Safety required | Recalculated | Volume fraction | Corrections |
|---|--:|--:|--:|--:|
| Beam 2D | 2 | 2.3 | 0.128 | 0 |
| Beam 2D | 4 | 4.2 | 0.165 | 0 |
| Beam 3D | 2 | 2.8 | 0.054 | 1 |
| Bracket | 3.9 | 3.9 | 0.042 | 0 |
| Bracket | 8 | 8.0 | 0.069 | 1 |

**Limitations.** If the limit allows struts thinner than cell size and filter can represent, a strut can disappear from one iteration to the next,
also in a correction. The volume then varies by several percent, and the part may not carry the load at the end. In the example "Beam 2D" this
happens with a safety of 1.2: the struts are about one cell thick, and the recalculated surface has necks with ten times the permitted stress.

## Best design of a run

`Optimization::keep_best` remembers one design: its physical densities at the nodes, the contacts that held in its iteration, and the record of that
iteration. This takes 8 bytes per node and no analysis: with a limit on the stress only the designs count whose solid part is analyzed anyway. The record
belongs to the design an iteration starts with, as do the physical densities; the design variables are already those of the next iteration.

Applied to 56 runs of the bracket, among them those of the comparison [above](#accuracy-of-the-solutions), with both tolerances:

| Runs | Last iteration over the limit | Largest excess | Volume fraction, last | Volume fraction, best |
|---|--:|--:|--:|--:|
| `bracket-light.json`, 200 iterations | 6 of 13 | 34 % | 0.098 | 0.097 |
| `bracket-safe.json`, 200 iterations | 4 of 17 | 4 % | 0.321 | 0.288 |
| The same limits with 1.5 to 3 mm in the symmetric half | 5 of 26 | 42 % | 0.071 | 0.069 |

Every kept design meets the limit. Where a run settles, the best design is as heavy as the last one. In one run with 1.6 mm no design with
$`\beta = 128`$ met the limit, and one with $`\beta = 64`$ was kept.

A caller that continues a run with a reduced limit, as described under [accuracy of the limit](#minimum-volume-under-a-stress-limit), has to leave
out the kept design: it would otherwise end with the same design again, as long as that meets the reduced limit as well.

## Loads of uncertain direction

Several uncertain forces vary independently of each other, so all combinations of their twelve quadrature directions are evaluated, at most
$`12^4`$. The analysis of the solid part at the end of a run uses the nominal directions.

On a [reduced model](../architecture/symmetry.md#loads-of-uncertain-direction) `set_load` distinguishes four loads: 0 is the nominal load, which the
fixed loads and the body force follow, 1 to 3 are forces along x, y and z. `Directions::solve` takes the equations with the same conditions on the
planes together, so the matrix is set up at most twice per iteration for one plane and three times for two. The slopes need no exception for pairs of
loads with different conditions, because the quadrature directions are mapped onto each other by the reflection.

## Body forces

The method is described under [Body forces](../architecture/optimization.md#body-forces). The body force (`Problem::body_force`, `opt/weight.rs`)
is added to the loads immediately before each solution. There is one for all loads or one for each (`of_load`); `Weight` keeps the volume that
weighs at each node once and multiplies it with the force of the load. `Problem::load` therefore contains only the forces on faces. For a part from
`place_density`, `Optimization::load` returns both.

**Choice of the interpolation.** Several interpolations of the weight were compared for a deck fixed at both ends (192 × 96 cells, 160
iterations), with the weight only and with an additional load. The linear interpolation was used down to a threshold of the density, below which
the weight decreases faster.

| Interpolation | Compliance of the solid part, weight only | Observation |
|---|--:|---|
| Linear above a density of 0.1 | 0.0385 | A thin arch remains that carries nothing but itself; the same at 0.15 |
| Linear above a density of 0.3 | 0.0315 | At 0.25 such an arch remained in one of two runs |
| Exponent $`p/2`$ = 1.5 | 0.0309 | No such arch |
| Exponent 1.75 | 0.0325 | Intermediate densities remain |

With an additional load the compliances differ by at most 1.5 %. The exponent $`p/2`$ was therefore adopted.

**Update.** The method of moving asymptotes gives practically the same result as the optimality criteria: for the bracket with cells of 2.5 mm the
compliance after 160 iterations is 0.24862 with a negligible weight and 0.24863 without weight.

With the curvature from the asymptotes alone, as for the other objectives, the densities of a part whose weight predominates keep oscillating. The
approximation therefore also takes the derivatives of the previous design (`Curvature::Fitted`, `opt/asymptotes.rs`). For a bracket with three load
cases, 20 runs of 100 iterations with cells of 3 and 4 mm, the compliance became up to 4.6 % lower where the weight is most of the load and changed by
less than 0.2 % where it is small. The derivatives are kept as a fifth array, for the worst of several load cases as one more array for each of them, times the
number of cells, so that a run that changes to smaller cubes can use them. A state saved by version 1.6.1 or before has four arrays and goes
on without them for one iteration.

A density that has hardly moved (`MOVED`) has no usable curvature, since the difference of both derivatives is then rounding. Taken as it is, a
density at its optimum jumped by the whole move limit from time to time, at different iterations in different units. Such a density makes a very small
step instead, which shows the curvature again.

**Unsupported cells and bodies.**

- Cutting the part by the grid can produce groups of cells that are connected to nothing. They would move without limit under their weight and are
  therefore treated as weightless (`Problem::weightless`, `place/groups.rs`).
- A body of the original part that is not held along x, y and z is refused, whatever the direction of its weight.
- An unsupported body of the solid part has no weight (`bodies.rs`).

**Minimum volume.** With a body force the full part is not necessarily the stiffest one. A run is therefore not refused if the full part exceeds
the limit on the displacement. In this case it starts from the full part and can end with the limit violated, without an error.

A box of cubes without a part (job `optimize`) does not accept a body force.

## External optimizers

A page can use its own optimizer and let the core analyze each design, see the [interface](../../interface/README.md). The underlying functions of
`Optimization` are:

| Function | Purpose |
|---|---|
| `evaluate` | Compliance of each load, volume and their derivatives for a given design, on request also the stress. Filter, projection, zones and symmetry are those of a normal optimization. |
| `finished_stress` | Highest stress of the solid part under each load, for the design evaluated last with its stress |
| `place_density` | Replaces the design by a solid part given by a density and a threshold |
| `solid` | Stress, displacement and reactions of the solid part derived from the design. The state of a run is not changed: a run that goes on afterwards is bit for bit the same. |
| `load` | Nodal forces of the conditions |
| `displace` | Exact displacement of the solid part under any nodal forces |
| `displace_roughly` | Approximate displacement and the forces that are not yet balanced |

An iteration through `evaluate` takes 1 to 7 % longer than one of the internal optimizer (21,378 and 164,368 cells, 4 threads, Chromium). `evaluate` refuses mechanisms and a displacement limit, and it accepts forces of uncertain
direction only with a single load.

**Stress of each load** (`opt/stress.rs`). On request `evaluate` returns the same quantities that a [limit of the
stress](../architecture/optimization.md#minimum-volume-under-a-stress-limit) uses, computed by the same code: the power mean $`\sigma_m`$ with its
derivative, and the highest stress of the solid part. For the same designs, the latter is the stress of those iterations with `maxStress` that analyze
the solid part, bit for bit if both series start from the full part.

- **Solutions.** The derivative of the mean requires one adjoint solution for each load. It uses the matrix of this load, and thus the contacts of
  the bolts under it, and has its own start vector for each load. The solid part requires another solution for each load. It is analyzed after
  all loads, because it replaces the matrix.
- **No influence on the rest.** Compliance, volume and their derivatives are bit for bit the same with and without the stress, also in the
  evaluations that follow. All additional arrays are created with the first request. A `deform` after an evaluation with `finished` may differ
  within the tolerance of the solver, which then goes on with the eigenvalue estimates it already has for the solid part.
- **Where the stress counts.** `Problem::spared` must be known before the part is discretized. `Start::for_evaluation` therefore requests it for every
  `analyze-part`. The places near the faces of all loads are excluded for each load, as the solid part has material there under every load.
- **Symmetry.** The mean is an average over the volume, so a computed share has the same value as the whole. Its derivative is therefore not
  multiplied by the number of copies, in contrast to that of the compliance.
- **Mirror planes of each load.** With `mirror_each` of `PartInGrid` the computed share is held differently on its planes under each load
  (`Discretization::set_load`). The density stays, only other contacts of bolts need it to be set again. Everything that is read off for the whole
  part needs the number of its load. On a grid all loads share the memory for the levels of the multigrid method, which are set up again after each
  change; only the [kinds of movements](eigenvalues.md) of a search have levels of their own. On a free mesh each different set of conditions on the
  planes has its own levels, because the aggregation depends on the supports.
- **Solid part without support.** If the solid part does not carry a load, or the solver does not converge on it, there is no highest stress
  (`not-carried`). The mean of the design still exists.
- **Loads held without a part.** Nodes with a load count as solid, so a spring or a support right there can hold them without any material of the
  design. `has_material` therefore requires material of the design in every body the load acts on. If the stress does not count at any of this
  material, it must also reach the nodes where the load acts. Only then is the highest stress 0.
- **Choice of the number of threads.** The module measures the time of an evaluation without `finished_stress`, whose duration says little
  about the other solutions. With a graphics card, the part of the processor takes 1.3 to 1.4 times as long with the mean as without it (15,360 and
  73,440 cells, Chromium), which `BESIDES_WITH_STRESS` in `module/src/jobs.ts` takes into account.

Time of an evaluation with one load, for the designs of an optimization of the bracket (4 threads, command line):

| Cells | Without stress | With the mean | With the mean and the finished part |
|--:|--:|--:|--:|
| 15,056 | 0.07 s | 0.12 s | 0.24 s |
| 118,176 | 0.4 s | 0.7 s | 1.0 to 9 s up to $`\beta = 4`$, 2.1 to 2.8 s from $`\beta = 8`$ on |

The solution for the finished part takes the longest, above all in early designs: struts that hang together only loosely need many steps of the
solver. Finding the places near supports and loads takes 0.02 to 0.04 s of every `analyze-part`.

**Forces on the solid part.**

- The active contacts of bolts are those under a selected load of the problem. The displacement is therefore linear in the force.
- `place_density` returns the volume of material around each node, which allows a force to be distributed over the material. Only solid nodes
  receive a share: at a node in the void, a force would mainly deform the void.
- `Volumes::in_cells` contains the solid share at each integration point. With it the integrals of the stiffness matrix can be reproduced outside
  the core.

**Approximate displacements.** `displace_roughly` stops when about the specified share of the displacement is missing. The result is the exact
displacement under the requested forces minus the returned residual forces, up to rounding. The residual forces can be larger than the requested
ones, because opposing forces on neighboring nodes hardly displace the part. An approximate solution does not show whether the part is
sufficiently supported; only `displace` does.

**Half of a symmetric part** (`PartInGrid::half`, `Symmetry::moving`). Any force on a symmetric part is the sum of a symmetric and an
antisymmetric one. Each can be analyzed on one half with the corresponding [condition on the
plane](../architecture/symmetry.md#symmetric-and-antisymmetric-loads). Bolts are excluded, because their contact depends on the load on the whole
part.
