# Working notes: natural frequencies and buckling

These notes supplement [Natural frequencies and buckling](../architecture/eigenvalues.md), which describes the problem, the method and its
validation. They contain what has to be known in order to change the code. Symbols are those of that page.

The search in `core/topo-core/src/eigen.rs` knows neither grid nor part. It asks a `Part` for the displacements under given forces and for the
forces of given displacements. There are two such parts: a finished one (`core/topo-core/src/finished.rs`) and the design of an
[optimization](../architecture/frequency-goal.md) (`core/topo-core/src/opt/vibration.rs`). `core/topo-geom/src/finished.rs` places a finished part with
its conditions in the grid and finds its planes of symmetry.

## Accuracy of approximate solutions

The architecture page explains why a single iteration of the solver per force is enough. Four details are essential:

- **Nodes without mass take part.** Unbalanced forces also remain at the corners of cells that contain material but contribute no mass there. If
  these nodes are left out, the search does not converge.
- **Double precision.** All vectors of the search have 64 bits per value. A displacement without its components along all others is small, and in
  single precision its forces no longer belong to it. On slender struts this changed values by up to 20 %.
- **Soft springs and mechanisms.** A part that can move freely has no accurate shape, so the search would go on until its limit of 300 rounds. If no shape
  is accurate after 30 rounds, one force is therefore solved exactly. Only that shows whether the supports hold the part: on very soft springs a
  correct search can also take longer.
- **Loose pieces.** Nodes of a piece that is left out also get density 0. Otherwise a piece one empty node away from the part would stiffen it through
  the cell between them, but have no mass.

## Kinds of shapes

- **Every kind is necessary.** For an angle bracket of 80 × 50 × 60 mm, the example part of the core up to version 0.19.1, the symmetric shapes alone
  would have given 2.2 times the correct lowest frequency and 4 times the correct buckling factor.
- **End of the search.** At first the largest value of a kind can look far too small. An estimate is therefore not sufficient to close a kind, only its
  residual is. With a margin of four residuals instead of six, 2 of 6000 random rows of masses missed a shape. With one shape per kind instead of two,
  5 of 6000 rows with a few heavy masses ended with a value that was 1 % too small.
- **Changes of the order.** A new shape can appear in front of accurate ones. A shape whose value has grown by more than $`10^{-4}`$ of itself, or of
  the smallest value that is wanted if that is larger, is therefore looked at again, and with it its kind. In an optimization this growth is weighted
  like the accuracy. Otherwise shapes that contribute nothing to the power mean caused all others to be solved for again, and a half took more than
  twice as many forces as the whole part.
- **Multigrid levels for each kind.** Every kind is another stiffness matrix. Up to version 1.19.0 a change of the kind required a new setup of the
  multigrid levels on a grid, which took up to two thirds of an optimization with a frequency goal. `core/topo-core/src/grid/multigrid/kept.rs`
  therefore keeps those of every kind until the density changes. For loads, which are solved one after another, nothing is kept. The forces of a round
  are still sorted by kind: with each change a free mesh assembles the matrix of its finest level again, and a graphics card gets all levels anew.
- **Buckling.** Strain and thickness are determined as on the whole part. On a half, a strut that lies on the plane of symmetry would otherwise
  appear only half as thick.

## Buckling

**Correction of the bending stiffness.** The matrix $`\mathbf D`$ is part of the eigenvalue problem and not a correction of its result, because it
affects which strut buckles first. In a cell crossed by the surface, only the share common to all eight octants of the cell is applied. With the
full correction, the thin layer of material in such a cell would buckle by itself.

**End of the search.** Every search gives up after 300 rounds. For natural frequencies this is an error, in an optimization the values are taken as they
are. For buckling, the result contains the factors found so far, and `atMost` the last estimate as an upper limit of the next one.

**Reliability.** Of 2500 random blocks with holes that were pulled, bent or compressed, each gave the same factors as a whole and by its share. At
least one factor was found in 1423 of them. The search is a numerical method without a proof, though: of 1700 random rows of 20 masses with both signs,
10 ended without a factor that exists. In 8 of these, nine of ten masses had the sign that does not buckle.

**Several loads.** Only the chosen load acts. The conditions of the others stay in place with a force of 0, so that every condition keeps its number.

**Loads beside the part.** Where a load acts on a gap in the finished part, the gap is filled, as in the evaluation of the stress.

**Stiffness of the void.** In a cell crossed by the surface the void has a millionth of the stiffness of the material, and cells without material are
left out. For a layer much thinner than a cell even this is a support. In an angle bracket held by bolts the first factor belonged to four nodes at a
layer of 0.016 cells: 88.3 with this stiffness, 85.0 with a hundredth of it, and 97.7 up to version 1.18.0, where the cells without material were
computed as well. The struts of the same part buckled at 105.37 in all three cases.

**Effect of the cell size.** The following factors belong to the same design of this angle bracket, analyzed with different cells:

| Cell size | 4 mm | 3 mm | 1.6 mm | 1.33 mm |
|---|--:|--:|--:|--:|
| Buckling factor | 1852 | 1859 | 1696 | 1649 |

The value for 4 mm is 12 % above that for 1.33 mm. The estimate from the thickness of the strut allows for 28 % there. Designs optimized
separately with these cell sizes differ by more than that.

## Display of the shapes

A surface on which a page shows a shape can lie several cells outside the part, for example after smoothing. `core/topo-geom/src/finished/around.rs`
therefore continues the displacement of the outermost nodes of the part to the boundary of the grid. Otherwise some triangles of such a surface would
not move.

## Computing times

Measured in Chromium in a cloud environment with 4 processors, for the example bracket with cells of 1.25 mm and 15 % of the material, symmetric with
respect to one plane. The memory is what the browser process needs beyond the 150 MB of the test page. Up to version 1.18.0 the search was written in
TypeScript, a second core computed the other kind of shapes, and a part with bolts was computed as a whole.

| Case | Up to 1.18.0 | Now |
|---|--:|--:|
| Natural frequencies | 9.2 s, 320 MB | 0.8 s, 60 MB |
| Buckling | 10.9 s, 340 MB | 1.5 s, 60 MB |
| Natural frequencies, held by bolts | 12.8 s, 270 MB | 1.9 s, 120 MB |
| Buckling, held by bolts | 46.5 s, 300 MB | 3.9 s, 110 MB |
