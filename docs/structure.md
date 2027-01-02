# Where things are

One line for each source file: its task and the names to search for. How it works is in [ARCHITECTURE.md](ARCHITECTURE.md) and its pages.

`module/test/structure.test.ts` fails when a file is missing here or gone, and when a name in its line is no longer in it. Whether the words are
still right is for whoever changes the file and for the review.

## Where do I start

| To change | Start at |
|---|---|
| a message or a kind of job | `interface/protocol.ts`; `module/src/jobs.ts` has one case per kind; its struct in `core/topo-wasm/src/`; `INTERFACE` only with version 2.0 |
| a parameter of an optimization | `Parameters` in `core/topo-core/src/problem.rs`; `core/topo-wasm/src/optimize.rs`; `OptimizeParameters` in `interface/protocol.ts` and `parametersOf` in `module/src/jobs.ts`; for the command line `core/topo-cli/src/job_file.rs` and `core/topo-cli/src/part.rs` |
| the loop of an optimization, or its goal | `core/topo-core/src/opt.rs` and the files in `opt/` |
| load cases | `core/topo-core/src/opt/analysis.rs`, `Problem::weights` and `Problem::worst` in `core/topo-core/src/problem.rs`; the worst of them also `core/topo-core/src/opt/multipliers.rs`; a limited stress also in `core/topo-core/src/opt/lightest.rs` and `core/topo-core/src/opt/update.rs`; for the command line `core/topo-cli/src/job_file.rs` and `core/topo-cli/src/part.rs` |
| the goals of a frequency | `core/topo-core/src/opt/vibration.rs`, `Problem::swinging` in `core/topo-core/src/problem.rs`; the search `core/topo-core/src/eigen.rs`; what swings `core/topo-geom/src/place/masses.rs`; `interface/cases.ts` |
| struts of a result | `core/topo-geom/src/struts/design.rs` and the files beside it; their way in: `interface/struts.ts`, `module/src/struts.ts`, `core/topo-wasm/src/struts.rs`, `core/topo-cli/src/struts.rs` |
| the surface moved to its limits | `core/topo-geom/src/shift/search.rs` and the files beside it; its way in: `interface/adjust.ts`, `module/src/adjust.ts`, `core/topo-wasm/src/adjust.rs`, `core/topo-cli/src/adjust.rs` |
| natural frequencies, buckling | `core/topo-geom/src/finished.rs`, `core/topo-core/src/finished/vibrations.rs`, `core/topo-core/src/finished/buckling.rs`; the search of both: `core/topo-core/src/eigen.rs`; their way in: `interface/cases.ts`, `module/src/finished.ts`, `core/topo-wasm/src/finished.rs` |
| the solver for grids of cubes | `core/topo-core/src/grid.rs`; its preconditioner `core/topo-core/src/grid/multigrid.rs` |
| the solver for free meshes | `core/topo-core/src/mesh.rs`; its preconditioner `core/topo-core/src/mesh/multigrid.rs` |
| the solver for a single layer | `core/topo-core/src/fronts.rs`, `core/topo-core/src/grid/plane.rs`, `core/topo-core/src/mesh/sheet.rs` |
| the graphics card | `core/topo-core/src/accelerator.rs`, `core/topo-wasm/src/graphics.rs`, `module/src/graphics.ts`, `module/src/graphics-worker.ts`, `module/src/graphics-shaders.ts` |
| loads, supports, zones and bolts on faces | `core/topo-geom/src/place.rs` and the files in `place/`; on a mesh `core/topo-geom/src/place/on_mesh.rs`; their way in: `FaceCondition` in `interface/protocol.ts`, `module/src/problem.ts`, `core/topo-wasm/src/part.rs`, `core/topo-cli/src/job_file.rs`, `core/topo-cli/src/part.rs` |
| the analysis for an optimizer outside | `core/topo-core/src/opt/evaluate.rs`, `core/topo-core/src/opt/stress.rs`; `evaluate` in `core/topo-wasm/src/optimize.rs` and `module/src/jobs.ts` |
| stress and what a support holds | `Optimization::solid` in `core/topo-core/src/opt.rs`, `core/topo-core/src/stress.rs`; `core/topo-geom/src/place/acts.rs`; for the command line `core/topo-cli/src/evaluate.rs` |
| cutting a result with the part | `module/src/result-mesh.ts`, `module/src/result-tidy.ts`, `module/src/pockets.ts`, and the same in Rust: `core/topo-cli/src/cut.rs`, `core/topo-cli/src/tidy.rs`, `core/topo-cli/src/pockets.rs` |
| reading a file | `Format` and `recognize` in `core/topo-geom/src/lib.rs`; the readers `core/topo-geom/src/stl.rs` and `core/topo-geom/src/mesh/`; STEP: `module/src/step-file.ts` |
| round inner edges of a result | `core/topo-geom/src/struts/inner_edges.rs` and `core/topo-geom/src/struts/hollows.rs`; their way in: `round` in `interface/protocol.ts`, `module/src/hollows.ts`, `core/topo-wasm/src/hollows.rs` |
| curved faces of a result for STEP | `core/topo-geom/src/smooth/mod.rs` and the files beside it; their way in: `smooth` in `interface/protocol.ts`, `module/src/smooth.ts`, `core/topo-wasm/src/smooth.rs` |
| finding or mending faces | `core/topo-geom/src/surface.rs`; `core/topo-geom/src/repair.rs` |
| meshes that follow the surface | `core/topo-geom/src/fitted/mod.rs` |
| saving a result or a mesh | `module/src/result-save.ts`; `core/topo-geom/src/mesh/write.rs` |
| cancel, crash, threads | `core/topo-core/src/job.rs`, `module/src/relay.ts`, `interface/client.ts`; `core/topo-core/src/pool.rs`, `module/src/thread-choice.ts` |

## `interface`

| File | Task |
|---|---|
| `protocol.ts` | Every message and every kind of job with what it takes and returns: `Jobs`, `JobSpec`, `INTERFACE`. |
| `cases.ts` | Load cases, natural frequencies and buckling: what their jobs take and return. |
| `check.ts` | A finished part calculated on its surface: what its job takes and returns. |
| `struts.ts` | Struts of a result: what their jobs take and return. |
| `adjust.ts` | The surface moved to its limits: what its job takes and returns. |
| `client.ts` | The page's side, `EngineClient`: runs jobs and replaces a core that crashed or hangs. |

## `module/src`

The core for the browser.

| File | Task |
|---|---|
| `worker.ts` | What a page loads. |
| `serve.ts` | `serve` answers the page in that worker. |
| `relay.ts` | `createRelay` between it and the core: always answers, passes on messages, writes the cancel word; `connectRelay`, `coreWorker`. |
| `core-worker.ts` | The worker that computes: loads the core and serves the engine. |
| `host.ts` | `serveEngine` connects the engine to its worker. |
| `engine.ts` | `createEngine`: one job at a time, in steps. |
| `jobs.ts` | `createJobs`: one case per kind of job, from message to WebAssembly and back. |
| `run-state.ts` | What a run reports and goes on from: `lastIteration`, `stateOf`, `goOn`. |
| `finished.ts` | `createFindFrequencies`, `createFindBuckling`: the jobs that examine a finished part. |
| `opened-part.ts` | For `jobs.ts` the faces, holes, mesh and report of an opened part, as the messages have them. |
| `problem.ts` | The conditions, loads and the grid or mesh of a job for the core: `onGrid`, `onMesh`, `onPart`, `actTogether`. |
| `core-load.ts` | `loadThreaded`, `loadSingle`, `defaultThreads`. |
| `pool-worker.ts` | A thread of the pool. |
| `thread-choice.ts` | `ThreadChoice` looks for the fastest number of threads during a run. |
| `graphics.ts` | `startGraphics`: lets the waiting core use the graphics card. |
| `graphics-worker.ts` | The solver on the card. |
| `graphics-shaders.ts` | The programs of the card. |
| `graphics-profile.ts` | `Profile`: times of each step, for measuring. |
| `result-save.ts` | `createSaving`: a result as STL or STEP. |
| `result-mesh.ts` | `cutResult` cuts the surface of a result with the part (Manifold); `stlOf`. |
| `hollows.ts` | `cutRounded`: a result cut with the part, its sharp inner edges made round; `withoutHollows`: the same for the part in STEP. |
| `pockets.ts` | The way out behind a head inside of its hole: as a body to cut with (`pocketIn`, `pocketInStep`), and the density beside it (`upToPockets`). |
| `result-tidy.ts` | `tidy` keeps a surface closed when points fall together in a file. |
| `result-recalculate.ts` | `createRecalculation`: the job that recalculates a result. |
| `adjust.ts` | `createSurfaceAdjustment`: the job that moves the surface of a result until its limits just hold. |
| `check.ts` | `createPartCheck`: the job that calculates a finished part. |
| `smooth.ts` | `smoothFacesOf`: the curved faces of a result from the core; `uncutSmooth`: a body of them for the cut with the part. |
| `struts.ts` | `createStrutReading`, `createStrutDesign`: the jobs that read struts off a result and make a part of them. |
| `step-file.ts` | `readStep` with OpenCascade, `loadKernel`. |
| `step-save.ts` | `solidOf` and `cutWithPart`: a result as a body for STEP, and its cut with the original part. |
| `step-check.ts` | `isLike`: whether a solid has a face wherever the triangles have one. |
| `strut-shape.ts` | `readShape` and `shapeWithin`: a part of struts with smooth faces and its zones for STEP. |
| `step-brep.ts` | `brepOf`: triangles and true cylinders in OpenCascade's own text format; `brepOfSmooth`: bodies of B-spline faces and cylinders between them. |
| `round-holes.ts` | `withoutRoundHoles`: finds and fills the round holes of a part of triangles, which then become true cylinders in STEP. |
| `effects.ts` | `effectsOf` unpacks what each condition does. |
| `issue.ts` | `issue`: an error with its code. |

## `module/src/load-cases`

| File | Task |
|---|---|
| `from-earlier.ts` | `fromEarlier`: goes on with runs that an earlier version has saved: for the mean or the worst of load cases up to 1.6.1, with a limited stress up to 1.10.0, for the goals of a frequency up to 1.13.0. |

## `module/config`

| File | Task |
|---|---|
| `delivery.ts` | `delivery`: licenses and compressed files of the build. |
| `occt-without-eval.ts` | `occtWithoutEval`: OpenCascade without functions made from text. |

## `core/topo-core/src`

The computations.

| File | Task |
|---|---|
| `lib.rs` | The modules. |
| `bodies.rs` | `Bodies`: what hangs together; `around`: which nodes are at the bodies that something acts on. |
| `problem.rs` | What is solved: `Problem`, `Material`, `Zone`, `FaceSpring`, `Contact`, `Turning`, `Parameters`. |
| `discretization.rs` | `Discretization`, the trait between optimizer and solvers; `Grid`, `Mesh`, `Volumes`. |
| `opt.rs` | `Optimization`: the loop as a job (`on_grid`, `on_mesh`), `solid` for stress, `place_density`, `displace` and `displace_roughly` for the outside; `State`. |
| `opt/analysis.rs` | `analyze`: densities, displacement, compliance and volume of the current design, with derivatives; `Analysis`. |
| `opt/evaluate.rs` | `evaluate`: compliance, volume and, on request, the stress of a design from outside, with derivatives; `Evaluation`. |
| `opt/stress.rs` | Where the stress counts (`Counted`), its mean with the derivative, and the highest of the finished part (`finished_stress`). |
| `opt/adjoint.rs` | `Adjoint`: the derivative of a value that depends on the displacement, for one more solution. |
| `opt/differentiate.rs` | The design evaluated last, kept for `displace` and for the derivatives of other goals: `differentiate`. |
| `opt/criteria.rs` | Optimality criteria, the update of stiff parts. |
| `opt/asymptotes.rs` | Moving asymptotes, the update of mechanisms, of the lightest part, for the worst load case and with a body force; any number of limits. |
| `opt/multipliers.rs` | `Balance`: how much each of several goals and limits counts, so that the highest goal becomes as low as possible; `Place` of a density between its asymptotes. |
| `opt/contact.rs` | Finds which contacts hold. |
| `opt/kept.rs` | `Kept`: the best design of a run with such a limit. |
| `opt/lightest.rs` | `Lightest`: as light as possible with limits on the displacement, the stress and the lowest natural frequency. |
| `opt/vibration.rs` | `Vibration`: the slowest vibrations of a design as one value with its derivative, and the lowest frequency of its finished part. |
| `opt/directions.rs` | `Directions`: forces of uncertain direction, on a share each with what it becomes beyond the planes. |
| `opt/near.rs` | `Near`: which cells are computed if it is only those near the material. |
| `opt/update.rs` | One update of the design, by the criteria or the asymptotes. |
| `opt/weight.rs` | `Weight`: a body force, which follows the density. |
| `opt/projection.rs` | `project`: pushes densities to 0 and 1. |
| `grid.rs` | `Cubes`: a grid of cubes as a `Discretization`. |
| `grid/elasticity.rs` | `Elasticity`: stiffness times displacement without a matrix. |
| `grid/multigrid.rs` | `Multigrid` for it, `cycle_twice`. |
| `grid/stencil.rs` | The matrices of the coarser grids, `Stencil`: `assemble`, `multiply`, `invert_diagonal`. |
| `grid/coarsen.rs` | `Coarsening`: from one grid to the next coarser one. |
| `grid/filter.rs` | `Filter` of the density. |
| `grid/plane.rs` | `Sheet`: a single layer of cells, solved directly; `Plane`, the solver under it. |
| `grid/solid.rs` | `volumes`: what of a grid is solid above a level; `around_bodies`. |
| `grid/stress_forces.rs` | `StressForces`: what the stress in a finished part does to it while it bends, and how much the cells are too stiff for that. |
| `grid/stress_forces/tests.rs` | Tests of these forces. |
| `grid/layout.rs` | `Layout`: how values lie in memory, and which blocks of the grid have a place there. |
| `grid/card.rs` | `Accelerated`: hands the whole box to a graphics card, also where the processor has only some blocks of it. |
| `grid/tests.rs` | Tests of the grid. |
| `grid/tests/sparse.rs` | The same for a grid that stores only some blocks, against the whole box. |
| `mesh.rs` | `Free`: a mesh of any cells as a `Discretization`. |
| `mesh/cells.rs` | The kinds of cells: `Shape`, `Stiffness`, `Bending`. |
| `mesh/multigrid.rs` | `Multigrid` by smoothed aggregation. |
| `mesh/filter.rs` | `Filter` of the density. |
| `mesh/sheet.rs` | `Sheet`: a single layer of cells, solved directly. |
| `mesh/folded.rs` | `Folded`: the share of a symmetric mesh that is enough. |
| `mesh/solid.rs` | `supported`, `volumes`: what of a mesh is held, and solid above a level; `around_bodies`. |
| `mesh/sorted.rs` | `Sorted`: the mesh checked and in an order good for memory. |
| `mesh/sparse.rs` | `Pattern`, `Graph`: sparse matrices on the nodes. |
| `mesh/stressed.rs` | `stress_mean`: the mean of the stress with its derivatives. |
| `mesh/tests.rs` | Tests of the mesh. |
| `gradients.rs` | `Gradients`: conjugate gradients for both. |
| `fronts.rs` | `Fronts`: the direct solver for nodes in a plane. |
| `banded.rs` | `Banded`: the direct solver for the coarsest level. |
| `accelerator.rs` | `Accelerator`: what a graphics card takes over. |
| `eigen.rs` | `Search`: the largest values of a part and their movements, after Davidson, over all kinds of movements of a symmetric share; `eigen` of a small symmetric matrix; `smooth_of_all_kinds`: movements to begin with. |
| `eigen/vectors.rs` | Sums and products of many long vectors at once: `products`, `combine`, `replace`. |
| `eigen/tests.rs` | Tests of the search, with rows of masses in place of a part. |
| `finished.rs` | `Moving`: a finished part in a grid as the search sees it; `with_material`: its cells and nodes. |
| `finished/vibrations.rs` | `Vibrations`: its slowest vibrations, and the share of the masses that swings along. |
| `finished/buckling.rs` | `Buckling`: how many times the load it carries before it buckles, and where it gives way. |
| `at_part.rs` | `AtPart`: of the nodes of a grid or mesh those at the part, for vectors that need no others. |
| `masses.rs` | `Masses` of the material and of a `Component`, which moves with its faces without stiffening them; `Bearers`: the nodes of these faces, also those beyond the planes of a share. |
| `masses/tests.rs` | Tests of the masses. |
| `faces.rs` | Springs over faces and contacts. |
| `stress.rs` | `Fit`: von Mises stress at the nodes. |
| `symmetry.rs` | `Symmetry`, `Turn`: symmetric designs, and computing half of a grid, each load with its own mirroring. |
| `job.rs` | `Job`, `Context` with `check_cancelled`, `JobError`, `try_vec`. |
| `pool.rs` | `Pool`: the threads. |
| `vector.rs` | `dot`, `sum` and other loops with a fixed order. |
| `math.rs` | `exp`, `tanh`, `pow`, `powi`, the same everywhere. |
| `check.rs` | `SystemCheck`. |

## `core/topo-geom/src`

Parts, their files and conditions.

| File | Task |
|---|---|
| `lib.rs` | `OpenFile`, the job that reads a part; `Part`, `Surface`, `Faces`, `Report`. |
| `run.rs` | `Run`: a part with its conditions, from the grid to the densities; `PartInGrid`, `OnMesh`. |
| `run/near.rs` | `Around`: small cubes near the material only; how one optimization takes over from another. |
| `run/refined.rs` | From large cubes to small ones, for mesh continuation. |
| `finished.rs` | `FinishedPart`: a part with its density, of which a symmetric share is enough; `Find`: the search for its vibrations or its buckling. |
| `finished/around.rs` | `Around`: goes on with a movement from the nodes of the part to the end of the grid. |
| `finished/around/tests.rs` | Tests of it. |
| `recalculate.rs` | `Recalculation`: analyzes a result again, on two meshes along its surface. |
| `recalculate/bolted.rs` | `Bolted`: finds the holes of a bolt on the mesh of a result. |
| `recalculate/finished.rs` | What a finished part needs in addition: `first_size` of its cells, and `near_sharp`, which places are at a sharp inner edge. |
| `recalculate/swinging.rs` | `Swing`: the lowest natural frequency on that mesh, with what the part carries. |
| `recalculate/conditions.rs` | `On`: the conditions on the triangles of that mesh; `by_load`; `is_mirrored`: whether both halves have the same. |
| `shift/mod.rs` | The modules. |
| `shift/field.rs` | `Shape`; `Shifting`: distances to the free surface of a result, and the surface moved by a shift. |
| `shift/thickness.rs` | `inwards`: how far each place may move inwards. |
| `shift/search.rs` | `Limits`; `Adjustment`: the next shift from what the last ones gave; `check` for what is refused. |
| `shift/tests.rs` | Tests of the moved surface. |
| `smooth/mod.rs` | `smooth`: the surface of a result as curved faces, the `Skin`, each a bicubic patch. |
| `smooth/beyond.rs` | The surface of a result going on beyond the sides of the part: `surface`; `shells`. |
| `smooth/quads.rs` | `layout`: quadrilaterals all over a closed surface. |
| `smooth/regions.rs` | `regions`: the part of the surface around each grid point of a layout; `cut`: regions cut in two until the layout is closed. |
| `smooth/patches.rs` | `Rules`: patches from a mesh of control points; `fitted`: the control points for a surface. |
| `struts/mod.rs` | The modules. |
| `struts/read.rs` | `read`: struts off a result, with their `Quality`. |
| `struts/thin.rs` | `thin`: from a solid of cubes to the lines through its middle. |
| `struts/pads.rs` | What struts end at: supports, loads and solid zones, and the planes of symmetry; `check` for what is refused. |
| `struts/groups.rs` | `Contact`, `Group`: fixed cubes that hang together, and what their supports hold. |
| `struts/region.rs` | `Region`: distances to zones; `Plate` under a load; `Zones` that overlap or are mirrored. |
| `struts/triangles.rs` | `Triangles`: distances to the sides of the part and to faces. |
| `struts/space.rs` | `Space`: where struts may be. |
| `struts/inner_edges.rs` | `inner_edges`: sharp ones of the part, and what struts leave free there to get a round edge. |
| `struts/hollows.rs` | `hollows`: what is cut out of the part so that the sharp inner edges of a result of any shape become round. |
| `struts/room.rs` | `InnerEdge::hollow`: what is cut out along one edge, if everything of the part near it leaves room. |
| `struts/whole.rs` | `whole`: all struts from those of the computed share, and back. |
| `struts/frame.rs` | `Case`, `Layout`; the struts as a frame: stress, buckling and their derivatives. |
| `struts/beam.rs` | One beam of it. |
| `struts/frame_tests.rs` | Tests of the frame. |
| `struts/dense.rs` | Small dense matrices, and the largest eigenvalues. |
| `struts/linear.rs` | Linear programs whose limits may be broken at a price. |
| `struts/size.rs` | The lightest joints and diameters for given struts. |
| `struts/search.rs` | The search for other struts. |
| `struts/tangled.rs` | `price` of struts that overlap, `joined` gives two of them a joint in common. |
| `struts/shape.rs` | `Shape`: the formula of the struts and the joints between them; `images` across the planes of symmetry. |
| `struts/solid.rs` | `solid`: the struts as a smooth surface. |
| `struts/form.rs` | `Form`: what a part of struts is made of, as numbers that a page keeps. |
| `struts/exact.rs` | `Exact`: zones with exact faces, and their distances. |
| `struts/smooth.rs` | `smooth`: a part of struts from cylinders, curved faces at the joints and exact zones, for STEP. |
| `struts/divide.rs` | Where a strut is nothing but a cylinder, and what it meets in between. |
| `struts/joints.rs` | `Joints`: which struts meet in a joint, and which joints are images of each other. |
| `struts/joint.rs` | `Joint`: its division into faces. |
| `struts/borders.rs` | The borders between the struts of a joint, and where it meets a zone. |
| `struts/shares.rs` | The directions that belong to each strut of a joint. |
| `struts/near.rs` | `Near`: the formula close to one place; `leaves`: where a ray leaves the solid. |
| `struts/fit.rs` | The poles of the faces of a joint, as many as they need. |
| `struts/spline.rs` | `Spline`: curves of degree 5 through given points. |
| `struts/flat.rs` | Directions in a plane. |
| `struts/bars.rs` | `with_bars`: the smooth surface with true cylinders along the struts and few triangles between them, for STEP. |
| `struts/design.rs` | `Design`, the job from struts to a part; `learn`: thicker where the recalculation finds too high a stress. |
| `surface.rs` | `examine` a surface; `Links` between its triangles, from which the faces come. |
| `chords.rs` | `part`: gives a chord that OpenCascade has in two faces at once a point of its own in one of them. |
| `repair.rs` | `repair` a surface. |
| `weld.rs` | `Welder`: loose triangles to shared points. |
| `iso.rs` | `iso_surface` around the density. |
| `fewer.rs` | `fewer`: a closed surface with fewer triangles, nowhere farther from the given one than allowed. |
| `stl.rs` | Reads STL. |
| `scan.rs` | `Scanner`: words and numbers of a file, errors with their place. |
| `memory.rs` | Arrays and a `Table` that report missing memory. |
| `vector.rs` | `Vec3`. |
| `angle.rs` | `sin`, `cos` and others, the same everywhere. |
| `mesh/mod.rs` | What all mesh files share: `Raw`, `Element`, the sides of cells. |
| `mesh/msh.rs` | Reads Gmsh. |
| `mesh/vtk.rs` | Reads old VTK. |
| `mesh/vtu.rs` | Reads VTK in XML. |
| `mesh/inp.rs` | Reads Abaqus and CalculiX. |
| `mesh/bdf.rs` | Reads Nastran. |
| `mesh/write.rs` | Writes `msh` and `vtu`, the latter with values at the nodes, `AtNodes`. |
| `place.rs` | `plan` a grid around a part, `place` the part and its conditions in it; `FaceCondition`, `Placed`. |
| `place/on_mesh.rs` | `place_on_mesh`: the same on a mesh. |
| `place/shares.rs` | How much of each cell lies in the part. |
| `place/spread.rs` | `Spread`: triangles cut at the borders of cells, for loads and springs. |
| `place/clip.rs` | `Polygon`: cutting one triangle. |
| `place/spot.rs` | `Spot`: a condition on a circle or a stretch of its faces. |
| `place/spared.rs` | `Held`: what lies close to supports and loads, where the stress may be higher than a limit and does not count. |
| `place/masses.rs` | `Swinging`: what swings with a part; `Mass` of a device; `Together` splits what is placed into loads, and the places of the devices. |
| `place/lever.rs` | `turning`: what the moment of a force beside the part puts on the nodes of its faces. |
| `place/enclosed.rs` | `Enclosed`: the cells inside of a surface, for a zone. |
| `place/zone.rs` | `Body`, `Reach`: the cells of a zone. |
| `place/straight.rs` | `Straight`: what lies along the normals of faces, for a zone. |
| `place/bolt.rs` | `holes` for bolts, and where head and nut push. |
| `place/bolts.rs` | `bolts`: the springs of heads and walls, and the pockets of heads inside of their holes. |
| `place/acts.rs` | `Acts`, `Effect`: what each condition does to the finished part. |
| `place/symmetry.rs` | `symmetries`: which ones a part and its loads have, all alike or each load by itself; `masses_fall_onto_themselves`; `turns`; `mirrored_loads`; `half_alone` for one half. |
| `place/thin.rs` | `thin`: walls with fewer than three cells. |
| `place/groups.rs` | `Groups`: which cells hang together. |
| `place/cubes.rs` | `cubes`: the cells of a part as a mesh. |
| `place/sampling.rs` | `Sampling`: the density of a mesh, sampled on a grid. |
| `place/shape.rs` | `Shape`: the surface as the computations need it. |
| `place/tree.rs` | `Tree`: boxes around triangles, for searching. |
| `fitted/mod.rs` | `body_fitted`, `flat_fitted`, `closely_fitted`: hexahedra along the surface; `is_nearly_mirrored` for a result. |
| `fitted/tube.rs` | `Tube`: walls of round tubes. |
| `fitted/blocks.rs` | Flat faces and cylinders along three directions. |
| `fitted/overlay.rs` | Any other part: cubes inside, a layer around them. |
| `fitted/voxels.rs` | `Voxels`: those cubes. |
| `fitted/ledges.rs` | `ledges` about a cell wide. |
| `fitted/smooth.rs` | `smooth` moves the points until the cells are good. |
| `fitted/skin.rs` | `Skin`: the closest place on a face. |
| `fitted/shapes.rs` | `shapes`: which faces are flat or round. |
| `fitted/rows.rs` | `divide`: how many cells along each stretch. |
| `fitted/mirror.rs` | `planes`, `halve`, `unfold` for mirrored parts. |
| `fitted/plate/mod.rs` | `Plate`: flat parts with any outline. |
| `fitted/plate/pose.rs` | `Pose`: coordinates that hardly depend on the position. |
| `fitted/plate/outline.rs` | `Outline`. |
| `fitted/plate/triangles.rs` | `triangles` in it. |
| `fitted/plate/field.rs` | `Field`: the directions of the rows. |
| `fitted/plate/map.rs` | `Map`: coordinates along the rows. |
| `fitted/plate/squares.rs` | `squares`: the cells from them. |
| `fitted/plate/cholesky.rs` | `Cholesky`, the solver for `field.rs` and `map.rs`. |

## `core/topo-wasm/src`

What the module calls.

| File | Task |
|---|---|
| `lib.rs` | `setup`, threads, cancel, `Failure`, `SystemCheckJob`. |
| `geometry.rs` | `OpenFileJob`, `OpenPart`, `FittedPart`. |
| `part.rs` | `PartProblem`: a part with its conditions, call by call; `GridPlan`, `IsoSurface`. |
| `optimize.rs` | `OptimizationJob`, `OptimizationParameters`, `GridProblem`; what a run returns. |
| `recalculate.rs` | `RecalculationJob`. |
| `finished.rs` | `FindFrequenciesJob`, `FindBucklingJob`. |
| `struts.rs` | `ReadStruts`, `StrutLayout`, `DesignJob`, `StrutFaces`. |
| `adjust.rs` | `SurfaceAdjustment`. |
| `smooth.rs` | `SmoothFaces`. |
| `hollows.rs` | `InnerEdges`: what makes the inner edges of a result round. |
| `graphics.rs` | `Graphics`: the card as an `Accelerator`. |
| `arrays.rs` | Copies of arrays for JavaScript. |
| `memory.rs` | The allocator: lets the memory grow in large steps. |

## `core/topo-cli/src`

| File | Task |
|---|---|
| `main.rs` | The commands of `hexactine`. |
| `part.rs` | Own parts: `faces`, `optimize` a job file, `mesh_file`. |
| `job_file.rs` | The entries of a job file, `read`; `cases` counts its load cases. |
| `evaluate.rs` | Stress and displacement of a result: `evaluate` on the cells of the run, `recalculate` along its surface. |
| `struts.rs` | `rebuild`: a part made of the struts of a result, as `struts.ts` of the module. |
| `adjust.rs` | `adjust`: the surface of a result moved to its limits, as `adjust.ts` of the module. |
| `cut.rs` | `cut`: the surface of a result cut with the part, as `result-mesh.ts` does; `bodies_of`. |
| `threads.rs` | `Look`: the number of threads that computes an optimization fastest. |
| `tidy.rs` | `tidy`, as `result-tidy.ts`. |
| `pockets.rs` | `up_to_pockets`, `pocket_in`, as `pockets.ts`. |
| `case.rs` | `Case`: the reference cases, and how far a result is from them. |

## Tests and the rest

| Where | What |
|---|---|
| `core/topo-core/tests/`, `core/topo-geom/tests/` | One file per topic, against exact solutions and `fixtures/`. |
| `module/test/` | The module under Node, partly with `support/stand-in-core.ts` in place of the core. |
| `module/test/browser/` | The finished module in browsers. |
| `module/bench/` | Times the graphics card against the processor. |
| `core/build.mjs` | Builds the WebAssembly. |
| `reference/` | The Python scripts of the reference values. |
