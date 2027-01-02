# Rebuilding a result as struts

[Overview](../ARCHITECTURE.md)

With little material an optimization yields a framework of struts that are only a few cells thick. Such struts are rough, thicker than necessary,
and their stress and buckling can hardly be calculated on the same cells. This function replaces them by round struts: it reads their layout from the
result, determines their diameters and the positions of their joints, adds cross braces against buckling, and returns a smooth part that has been
recalculated as a solid.

```mermaid
flowchart LR
    A["Result of the<br>optimization"] --> B["Read the<br>struts"] --> C["Diameters and<br>joints"] --> D["Search for<br>other struts"]
    D --> E["Smooth<br>solid"] --> F["Recalculation"] -- "stress too high" --> G["Thicker joints<br>and struts"] --> E
    F -- "limits kept" --> H["Part"]
```

The job `read-struts` performs the first step, `design-struts` all of them. On the command line both are part of
[`--struts`](../command-line.md#a-part-made-of-struts).

## Reading the struts

The density is sampled on cubes with half the cell size, or with the whole cell size above 60 million cubes. Cubes on supports and loads and in solid
zones are fixed. The others are removed one after another from the outside, as long as the connection of the remaining ones does not change
[[1]](#references), until only lines through the middle of the material are left. Dead ends vanish in this step.

Lines between two branches become struts. A line that leaves the straight connection by more than half a strut diameter is divided at the farthest
point. Joints closer to each other than 1.3 diameters are merged, and joints near a plane of symmetry are moved onto it.

Fixed cubes that touch each other form a *pad*, a rigid body to which the struts are attached. A pad on a support is held, a pad on a load receives its
force and moment. Solid zones are pads as well, so struts can end anywhere on them. Their weight acts under body forces. In a solid zone or under a
load a strut ends away from the sides of the part. Otherwise a strut along a side would be cut off lengthwise.

A support holds a rotation if the faces that hold the movement belonging to it are wide enough together. A bolt holds the wall across its axis, and
along its axis and against tilting where a head or nut lies on the part. In the model it holds in both directions, although it only pushes in reality.

Three numbers describe how well struts represent the result:

| Number | Meaning | Limit |
|---|---|---|
| Covered share | Share of the material outside of the pads that lies within the struts | At least 80 % |
| Slenderness | Length in diameters, averaged over the volume of the struts | At least 3 |
| Thickness in cells | Median diameter along all struts | Above 2 recommended |

Below one of the first two limits the result hardly consists of struts (`suitable` is `false`). With two cells or less the optimization has often
omitted struts that would have made the part lighter.

## Model

The struts are modeled as a frame of Euler-Bernoulli beams that are rigidly connected at the joints, with two beams per strut. The unknowns of the
design are the positions of all joints that are not on a pad and the diameter $`d_b`$ of each strut $`b`$. The problem is

```math
\begin{aligned}
\min_{\mathbf x,\, \mathbf d} \quad & V = \sum_b \tfrac{\pi}{4}\, d_b^2\, \ell_b \\
\text{subject to} \quad & \sigma_{\mathrm v,\,b} \le \sigma_{\max}, \qquad \lambda_{\min} \ge \lambda^*, \qquad d_b \ge d_{\min}
\end{aligned}
```

where $`\sigma_{\mathrm v,\,b}`$ is the von Mises stress at both ends of every beam from axial force, bending and torsion, and $`\lambda_{\min}`$ the lowest
buckling factor from

```math
\left( \mathbf K + \lambda\, \mathbf K_\sigma \right) \boldsymbol\varphi = \mathbf 0 .
```

Both limits apply to every load. The struts also have to stay inside the original part and outside of empty zones. At the end on a pad the sides of
the part at this pad do not count, over a length of two diameters: there a strut has to reach the side.

**Symmetry.** Only the share of the part between its mirror planes is computed. A plane counts if the supports and each load permit it and if at least
97 % of the result has its mirror image. A zone then counts for its image as well, as in the optimization. Buckling shapes need not have the symmetry of
the part: they are computed for every combination of symmetric and antisymmetric movement, so no shape is missed. A quarter of a part needs four small
eigenvalue problems instead of a large one.

## Diameters and joints

The problem is solved by a sequence of linear programs. Each step linearizes volume and limits with analytic derivatives and is restricted to a trust
region. A limit may be exceeded at a price, so the method can start from a design that violates it. The linear programs are solved by an interior-point
method.

## Search for other struts

An optimization on coarse cells does not notice buckling and omits thin braces. The search therefore modifies the layout at random and determines the
diameters and joints again after each modification:

- adding a strut between two joints, or between a joint and the mirror image of another one,
- holding a slender strut at its middle,
- removing a strut, replacing two struts in a row by one, merging two joints,
- giving two struts that pass through each other a joint in common.

The frame model does not notice where struts overlap: it counts the shared material twice, and it does not know that the part connects them there.
Three kinds of such places therefore count as extra volume, 2 to 12 % of that of a good design each, depending on how much is missing: struts that meet
at less than 20°, struts that are clear of what stays solid at their ends for less than 1.5 diameters, and struts without a joint in common with less
than half of `thickness` between them.
This did not cost weight: four designs of a bracket with different settings became 1 to 6 % lighter, since the search no longer got stuck in layouts of
this kind.

A modification that makes the part heavier is accepted with a probability that decreases during the search (simulated annealing
[[2]](#references), [[3]](#references)). Eight searches with 60 modifications each run side by side. After half and after three quarters of the
modifications the four worse searches continue from the designs of the four better ones. A design that keeps all limits always counts as better than one
that does not. The random numbers are fixed, so the same input yields the same struts with any number of threads. In another unit of length, rounding
can lead the search to another layout.

`stop` ends the search with the best struts found so far.

## Smooth solid

The surface is an isosurface of a distance function. The distances to all struts, solid zones and load plates are combined by a smooth minimum

```math
s(\mathbf p) = -r \ln \sum_i \exp \left( -\frac{s_i(\mathbf p)}{r} \right),
```

which rounds the transitions at the joints. Zones and plates enter with one common distance, that of the nearest. The radius $`r`$ is proportional to the
smallest diameter $`d_{\min}`$.

Between two struts at an acute angle, or between a strut and a zone, this minimum alone would leave a sharp throat: at 24° its radius is only
$`0.04\, d_{\min}`$. In a bracket the stress there exceeded 900 N/mm², with a limit of 587 N/mm². The cells of the recalculation are too large to show
this. From version 1.15.0 on the throat is therefore filled up to a radius of $`0.5\, d_{\min}`$. This applies fully to angles below 55° and fades out
up to 75°. Half this radius would not be sufficient: the stress stays as high as without it.

**Sharp inner edges of the original part.** Where such an edge cuts a strut, the stress has no limit: the finer the mesh, the higher it is. From version
1.20.0 on a hollow along these edges therefore stays free, which gives struts a round edge there:

- **Straight edges** between two flat sides get a channel with a radius of $`\rho = 0.5\, d_{\min}`$. It is 0.4 $`\rho`$ deep on both sides.
- **The floor of a round pocket,** as for the head of a screw, gets a ring around it, a round bar of radius $`\rho`$ bent to a circle. The floor stays
  where it is, and the wall moves back by at most $`\rho`$. Above the ring it returns to its place along a cone up to a height of 3 $`\rho`$, if nothing
  of the part, no support and no load is in the way there. Without the cone a strut that is hardly higher than the ring would keep a sharp lip above it.

Nothing is added, so the part never leaves the space of the original one, and a screw head keeps its room. An edge stays sharp where there is no room for
this: if the sides are not square to each other or narrower than the radius, if the wall or the floor behind is thinner than 2 $`\rho`$, if something else
of the part is in the way, or if a support or a load lies there. What has to stay solid keeps its sharp edges as well.

Struts keep away from the hollows as from empty zones, so that none of them is cut to half its thickness there. Only a strut that ends at one of the two
sides of an edge may begin in its hollow. Within two diameters of any other support or load a hollow may take up to a quarter of the diameter of a strut,
since the joint there cannot move out of the way; the recalculation uses the cut shape. Since $`\rho`$ depends on the thinnest strut, the diameters are
determined again whenever it changes by more than 5 %, at most four times in a row.

**Struts through a solid zone.** If a joint lies right below the surface of a solid zone and a strut leads from there through the whole zone, the strut ends
where it is deepest in the zone. It would only bulge the surface otherwise. This applies to zones of a simple shape and to holes, not to zones from a file.

Empty zones are subtracted, and the result is intersected with the original part, as for [saving a result](results.md#export). Where
a zone or a side cuts a strut, a rim thinner than about a third of the smallest diameter is left out: it would be sharp, and no mesh could follow it. Under
each load the part receives a plate, at first of the least thickness, which distributes the force. It lies straight behind the loaded face and ends where the
load ends. Where zones overlap, the last one counts, as in the optimization.

## Recalculation and strengthening

The part is analyzed on a [body-fitted mesh](cells.md#body-fitted-meshes) with about three cells across the thinnest strut. At the joints the stress is
up to twice that of the frame model. Where it exceeds the limit, the joint is made thicker with a smooth transition into the struts, up to 1.9 times the
diameter of its thickest strut. If this is not sufficient, or if the stress occurs along a strut, the strut is designed for a lower stress. Joints that
are thicker than necessary become thinner again. A plate under a load becomes up to 30 % thicker in each round where the stress in it is too high, and
stays so. The diameters are then determined anew.

This is repeated until a part keeps the limit and the next one is not lighter, at most eight times. The result is the lightest part that keeps the limit,
or the one with the lowest stress if none does; `holds` states which case applies. If no mesh fits a part, all joints become 5 % thicker and the
recalculation is repeated.

`holds` also states whether the buckling factor is reached, and whether struts are cut off at the sides of the part, at empty zones or at the hollows
along sharp inner edges. In the latter case the stress belongs to the cut shape, and the buckling factor to whole struts.

The stress directly at supports and within solid zones is not evaluated: at the edge of a rigid support it depends on the mesh.

Where the surface is bent inwards, as in the throats between struts and at the [round inner edges](#smooth-solid), the cells are too coarse for the
stress: with a radius $`R`$ of $`0.5\, d_{\min}`$ it drops by 40 % within a tenth of the diameter below the surface. The calculated stress is therefore
multiplied by $`1 + 0.5\, h / R`$, where $`h`$ is the size of the cells and $`R`$ the smallest radius at this place, at least $`0.5\, d_{\min}`$. The factor is
1.33 in the throats with the usual cells, and 1 on the struts. Where an empty zone cuts a strut, it is that of the throats. A joint that a side of the part
cuts gets it as well, although the cut is flat.

In a bracket the stress was compared with that of tetrahedra of second order at the 60 places where it was highest. Their edges were half a diameter long, and
a fifth of a diameter at the highest places. Without the factor the stress there was up to 1.45 times as high as calculated, with it up to 1.15 times. The
highest one of all was 5 to 9 % above `highest`, so the allowed stress should leave as much room. `highest` contains
this factor, the stress at the points of the surface does not.

## STEP file

As plane facets the smooth surface would yield a STEP file of 70 to 240 MB, in which no strut can be selected or measured. For
[saving a STEP file](results.md#export) the part is therefore composed anew, from the same formula as the smooth solid. `design-struts` returns what
this requires as `shape`. All faces are then smooth and can be selected one by one:

```mermaid
flowchart LR
    A["Struts:<br>cylinders"] --> C["Closed<br>solid"]
    B["Joints:<br>B-spline faces"] --> C
    C --> E["Cut with the<br>original part"] --> D["Zones joined<br>or cut out"] --> F["Check against<br>the triangles"]
    F -- "passed" --> G["STEP file"]
    F -- "failed" --> H["Other faces"] --> G
```

1. **Struts.** Where the formula differs from a strut by less than 0.2 % of its diameter, the surface is a true cylinder of exactly the designed
   diameter.
2. **Joints.** Around a joint every direction belongs to the strut that is nearest to it, which divides the surface between the struts like a Voronoi
   diagram on a sphere. Between each border of such a share and the circle where the cylinder begins lies one B-spline face of degree 5. Its points are
   found on rays from the middle of the joint. Each face gets as many control points as it needs to follow the formula within 0.2 % of the smallest
   diameter and 1° of its direction. The finest faces may deviate by 1 % and 4°, and by 1 % and 10° where a joint goes around the edge of a zone.
   Neighboring faces share their edge exactly and have the same tangent plane along it.
3. **Joints close to each other.** If no cylinder fits between two joints, their faces meet in a plane section across the strut.
4. **Zones.** Boxes, cylinders, cones, tubes and plates under loads are exact solids. They are joined with the struts or cut out of them in the order in
   which they count. In the formula the edges of a zone are rounded where a joint reaches it, so that the joint stays smooth there; the edges of the zone
   itself are sharp.
5. **Sides of the part.** The solid and each zone that is joined with it are intersected with the original part before they are joined. If that was a
   STEP file, its faces keep their exact geometry. In a part of triangles the round holes are recognized and become true cylinders again: holes with
   at least 12 sides that are open at both ends or have a flat floor. A hole keeps its plane sides if its wall is interrupted or something else of the
   part stands in it, and all do if the CAD kernel cannot cut them out.

With symmetry only the joints of the computed share are determined, the others are their mirror images.

Afterwards the solid is compared with the part of triangles:

- It needs as many bodies, and its volume has to lie between 99 and 104 % of the volume of that part, which has a little less because its corners lie on
  the surface.
- At 3,000 places spread over the triangles, a face of the solid has to lie within a quarter of the smallest diameter. The CAD kernel can lose a piece
  without an error, and a small piece hardly changes the volume.

If one of them is wrong, if the faces of a joint do not fit, or if a zone has no exact faces, `smooth` of the result is `false`, and the part is saved with
[curved faces](smooth.md) as any other result or, if that fails too, with plane facets at the joints. Without `shape` this is always the case.

Two parts:

| Part | Faces in the STEP file | Of these cylinders | File size |
|---|---|---|---|
| Frame, thinnest strut 5 mm | 358 | 48 | 9 MB |
| Bracket, thinnest strut 1 mm | 1,319 | 142 | 19 MB |

The volume of the bracket is 1.1 % larger than that of its part of triangles.

The smooth faces do not fit every layout: a joint fails if its surface cannot be seen from one place, for example where several struts meet at a ring, or
if it is very close to another joint. They fitted five of six designs of this bracket with different settings, but only two of nine of the frame.

The file of the bracket was analyzed independently, with tetrahedra of 0.5 mm. In the struts and joints the stress was at most 564 N/mm², with a limit
of 587 N/mm². It was higher at sharp inner edges of the original part, see [Accuracy and limits](#accuracy-and-limits).

### Plane facets at the joints

Without smooth faces the surface of the smooth solid itself is simplified:

1. **Struts.** In each strut the longest section in which the surface lies within 2 % of the diameter from the ideal cylinder becomes a true cylinder with
   exactly the designed diameter. It has to be at least 1.8 diameters long. Struts that are too short between the roundings of their joints get none.
2. **Joints.** The remaining surface is reduced to fewer, larger triangles by shrinking its edges to points, beginning where the enclosed volume changes
   least [[4]](#references). No point of the old surface lies farther than `deviation` from the new one, and no new point farther than that from the old
   one. Each triangle becomes a plane facet. A thirtieth of the thinnest diameter is a good value for `deviation`.
3. **Transitions.** A facet needs a straight edge, a cylinder has none. Flat faces lead from these edges outward at an angle of 3.8° or less, and the
   cylinder ends in the arcs of ellipses in which they meet it.

A similar design of this bracket then had 12,500 faces and 36 MB. It is up to 3 % heavier than the part of triangles. The blunt edges between the
facets raise the stress at the joints by about a tenth, to 607 N/mm²; a part that is made from such a file needs this reserve in `maxStress`.

## Accuracy and limits

- **Buckling** is calculated for the frame, not for the solid. The factor of the solid was 10 to 15 % lower on the brackets that were compared. Two
  beams per strut contribute up to 2.5 % of this.
- **Sharp inner edges of the original part.** Struts get a round edge there only between two flat sides that are square to each other, and at round pockets
  with a flat floor. At other inner edges, around pins, and in what has to stay solid the edge stays sharp. The stress there grows with every smaller
  cell, so the recalculation states too little. `holds` does not apply to these places.
- **Weight of the struts.** Under body forces the weight of a strut acts at its ends and its middle. The bending stress caused by its own weight is thus
  up to a quarter too low in the frame model. The recalculation contains it completely.
- **Stress** varies by a few percent from one mesh to another. For a part that is to be manufactured, a recalculation with two meshes is recommended,
  which also estimates the error.
- The search finds a good layout, not necessarily the lightest one. Searches with other random numbers differed by about 3 % in volume.
- Mechanisms, elastic supports and forces of uncertain direction are refused.
- Time depends above all on the ratio of part size to least thickness, since the cells of the recalculation are about a third of this thickness.

## References

1. G. Bertrand, G. Malandain: A new characterization of three-dimensional simple points. *Pattern Recognition Letters* 15 (1994), 169–175.
   [doi:10.1016/0167-8655(94)90046-9](https://doi.org/10.1016/0167-8655(94)90046-9)
2. S. Kirkpatrick, C. D. Gelatt, M. P. Vecchi: Optimization by simulated annealing. *Science* 220 (1983), 671–680.
   [doi:10.1126/science.220.4598.671](https://doi.org/10.1126/science.220.4598.671)
3. K. Shea, J. Cagan, S. J. Fenves: A shape annealing approach to optimal truss design with dynamic grouping of members. *Journal of Mechanical Design*
   119 (1997), 388–394. [doi:10.1115/1.2826360](https://doi.org/10.1115/1.2826360)
4. P. Lindstrom, G. Turk: Fast and memory efficient polygonal simplification. *IEEE Visualization* (1998), 279–286.
   [doi:10.1109/VISUAL.1998.745314](https://doi.org/10.1109/VISUAL.1998.745314)
