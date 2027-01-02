# Natural frequency as the goal

[Overview](../ARCHITECTURE.md)

With `vibration` in the [job file](../command-line.md#natural-frequency) or in `optimize-part` the program looks for the part that, with a given
amount of material, has the highest lowest natural frequency. Devices that the part carries swing along. The loads have no influence on the shape;
stress and displacement are only evaluated for them at the end. With `leastFrequency` it looks for the lightest part whose lowest natural frequency is
at least as high as asked for, see [Least frequency](#least-frequency). This limit can be combined with limits on stress and displacement.

## Problem statement

```math
\begin{aligned}
\max_{\boldsymbol\rho}\ \min_i\quad & \omega_i^2 \\
\text{subject to}\quad & \mathbf K(\bar{\boldsymbol\rho})\, \boldsymbol\varphi_i = \omega_i^2\, \mathbf M(\bar{\boldsymbol\rho})\, \boldsymbol\varphi_i , \\
& V(\bar{\boldsymbol\rho}) / V_0 \le v_{\max}, \qquad 0 \le \rho_e \le 1 ,
\end{aligned}
```

with the symbols of [Load cases](load-cases.md#problem-statement) and the mass matrix $`\mathbf M`$ of
[Natural frequencies](eigenvalues.md#natural-frequencies). The optimizer works with $`\mu_i = 1/\omega_i^2`$, the largest of which becomes as small as
possible.

**Several frequencies.** In the course of an optimization the lowest frequencies approach each other, and a repeated one has no derivative. The
objective is therefore the power mean of the four largest values,

```math
\bar\mu = \Big( \sum_{i=1}^{4} \mu_i^{\,8} \Big)^{1/8} \ge \mu_1 ,
```

which does not depend on which shapes represent a repeated frequency and can therefore be differentiated. If all four frequencies were equal,
$`\bar\mu`$ would be 19 % above $`\mu_1`$, and the frequency belonging to it 8 % below the lowest one.

**Derivative.** With shapes scaled to $`\boldsymbol\varphi_i^{\mathsf T} \mathbf K \boldsymbol\varphi_i = 1`$ [[1]](#references),

```math
\frac{\partial \mu_i}{\partial \rho_e} = \boldsymbol\varphi_i^{\mathsf T} \Big( \frac{\partial \mathbf M}{\partial \rho_e}
 - \mu_i\, \frac{\partial \mathbf K}{\partial \rho_e} \Big) \boldsymbol\varphi_i .
```

The first term is evaluated for each node and the second one for each cell; both pass the same filter and projection as every other
[derivative](optimization.md#sensitivities).

**Nearly empty regions.** The stiffness of a cell decreases with the third power of its density. If its mass decreased only linearly, nearly empty
regions would swing by themselves at very low frequencies. Below a density of 0.1 the mass therefore decreases faster than the stiffness, with the
sixth power and continuous derivative at 0.1 [[2]](#references).

## Carried masses

A device is a point mass $`m`$ at its center of gravity, which may lie beside the part. It follows the nodes of its faces as a rigid body: its
displacement and rotation are those that fit the displacements of these nodes best in the weighted least-squares sense, each node weighted by its
share of the faces. The faces are not stiffened. Finite element programs offer the same as RBE3 [[3]](#references). The moment of inertia of the
device about its own center of gravity is not included.

Masses count in this goal and in the [analysis of a finished part](eigenvalues.md#natural-frequencies). Their weight is not a load.

## Course of an iteration

```mermaid
flowchart LR
    A["Design"] --> B["Stiffness and masses"]
    B --> C["Slowest vibrations"]
    C --> D["Derivative of their mean"]
    D --> E["Update"]
    E --> A
```

The shapes are found with the [method for finished parts](eigenvalues.md#solution-method), but for the partly dense design. The search starts from the
shapes of the previous design together with displacements without any symmetry, because a shape of another symmetry would never be found from the
former alone. These are added in every third iteration only; in the others a kind of shape without a former one is not looked at. A shape needs to be
the less accurate, the less its $`\mu_i`$ counts in the power mean: one with $`\mu_i = 0.7\,\mu_1`$ may be off about four times as far as the lowest.
In each round the search solves only for those shapes that are still too inaccurate, on average for 16 forces in all per iteration. The residual of
the lowest shape has to be below $`10^{-4}`$. With $`10^{-3}`$ a fifth fewer forces would do, but the derivatives would be off by up to 0.03 %. The
next design is determined by the [method of moving asymptotes](load-cases.md#approximation), because additional material can lower a frequency. At the
end the run determines the lowest frequency of the solid part. Unless stress or displacement are limited as well, the compliance of an iteration has
no influence on the part. It is then solved less accurately and may be off by a few hundredths of a percent.

**Symmetry.** With mirror planes normal to an axis only one [share](symmetry.md) of the part is computed: a half, a quarter or an eighth. A symmetric
part also has antisymmetric shapes, and the lowest is often one of them. Each shape can however be divided into movements that every plane either
keeps or reverses, and neither $`\mathbf K`$ nor $`\mathbf M`$ joins two of these kinds: two with one plane, four with two. The share is therefore
supported in each of these ways in turn, and a single search looks for the four lowest frequencies among all kinds together. When displacements
without symmetry are added, it ends only when the slowest shapes of every kind are either accurate or clearly faster than those found, as in the
[analysis of a finished part](eigenvalues.md#solution-method). On a half the search solves for about as many forces as on the whole part, and on a
quarter for a tenth more, each of them on the share alone. The multigrid levels of each kind are set up once per design and kept while the search
goes to and fro between the kinds. Together they take about as much time and memory as those of the whole part. Device masses act on the faces of the
whole part: the movement of the share is continued beyond the planes, and the forces are returned to the share.

A plane only divides the part if it maps the devices onto devices of the same mass as well. The program checks that itself, since `find-symmetry` does
not know the masses. Any other chosen symmetry only keeps the design symmetric by averaging the derivatives of equivalent cells. That also applies to
diagonal planes and quarter turns, under which a shape need not be kept or reversed. A run that a version up to 1.17.0 has saved continues on the
whole part.

## Least frequency

```math
\min_{\boldsymbol\rho}\ V(\bar{\boldsymbol\rho}) / V_0 \quad \text{subject to}\quad r\, \bar\mu\, (2\pi f_{\min})^2 \le 1 , \qquad 0 \le \rho_e \le 1 .
```

The limit is one of those that `optimize-part` and the job file can combine. What they have in common is described under [several
limits](optimization.md#several-limits): the update looks for the stiffest part of a volume, and the volume follows the limit that is closest.
Without loads the stiffest part is the one with the smallest $`\bar\mu`$. The run starts from a uniform density that follows from the frequency of the
full part. If even the full part is too slow, the volume grows until nearly all of it is solid, and the `frequency` of the result says so.

**Finished part.** The limit applies to the solid part that is saved, whose frequency can differ clearly from that of its partly dense design; in the
examples below it was up to 40 % higher. From $`\beta = 8`$ on, every third iteration therefore determines the frequency of the finished part as well.
Only its value is needed and no derivative, so a residual of 0.003 is enough, as in the [analysis of a finished
part](eigenvalues.md#solution-method): it changes the value by about its square.
$`r`$ is the ratio of its $`\mu_1`$ to the $`\bar\mu`$ of the design, and 1 before. Where the finished part does not join every mass to a support, it has
no frequency; the volume then grows by 10 % per iteration until it does. $`r`$ is saved with the design, so that a run that is resumed continues
unchanged.

**Result.** The volume settles where the frequency is 1 % above the limit. With little material the struts can become about as thin as a cell. Single
ones then appear and disappear until the end, and the frequency jumps with them: of the arm below, with cells of 1.67 mm and a limit of 150 Hz, about
one design in 15 after iteration 100 was up to 20 % too slow. [`keepsBest`](optimization.md#best-design-of-a-run-with-a-limit) returns the lightest
design that meets the limit in place of the last one.

## Validation

| Case | Reference | Result |
|---|---|---|
| Beam of 8 × 1 m clamped at both ends, half of the material [[2]](#references): even density | 146.1 rad/s | 145.4 rad/s |
| The same, optimized, filter radius 0.1 m | 456.4 rad/s, without a filter | 426 rad/s for the design with its partly dense edges, 446 rad/s for the finished part |
| Cantilever with a device of 5 kg beside its end, cells of 2.5 and 1.25 mm | Beam theory | Deviation up to 2 % |
| Derivative for a cantilever with a device, on a grid, with cut cells and on a mesh | Differences | Deviation up to 0.005 % |
| Arm with a device beside its end, 30 % of the material: meters instead of millimeters | 207.6 Hz | 207.6 Hz |
| The same with cells of 1.67 mm instead of 2.5 mm | 207.6 Hz | 209.0 Hz |
| A half and a quarter of the arm, with one device and with two, also with loads, a contact and on a mesh | The whole part | Deviation of the frequency up to 0.003 % in the first four iterations. Later the two designs drift apart, because many designs are nearly equally good. Each increase of $`\beta`$ enlarges the difference to up to 13 % for a few iterations. After 90 iterations it is at most 1 % in 12 pairs of runs, in either direction |
| Least frequency of 150 Hz for this arm, 130 iterations | 150 Hz | 151.4 Hz with 18.2 % of the material |
| The same in meters, and with cells of 1.67 mm, with `keepsBest` | 18.1 % | 18.1 % and 18.1 % |
| Least frequency of 250 Hz | 250 Hz | 252.6 Hz with 40.2 % |
| Highest frequency with this material after 130 iterations | 252.6 Hz | 243.4 Hz |
| Least frequency of 100 Hz with a light device of 0.1 kg and `keepsBest` | 100 Hz | 156 Hz with 10.0 %; the last design has only 89 Hz |

"The arm" is a block of 80 × 20 × 20 mm held at one end, with a device of 2 kg whose center of gravity is 20 mm beside the other end.

## Limitations

- Neither for compliant mechanisms nor with forces of uncertain direction.
- Diagonal mirror planes and quarter turns do not reduce what is computed.
- In a plane problem only vibrations in the plane count; a thin plate usually bends out of it at a lower frequency.
- Bolts need a force: where they touch is determined under it, not by the vibration.
- With struts of about one cell, as with light devices, the part can be much faster and heavier than necessary; finer cells help.
- The influence of the loads and of the weight on the stiffness is not included, nor is damping.
- With a large amount of material and without a device the optimum may be a part that hardly reaches beyond its supports. A page should therefore ask
  for a mass or for material that is kept solid.

## References

1. R. T. Haftka, Z. Gürdal: *Elements of Structural Optimization*. 3rd edition, Kluwer, 1992, section 7.3.
2. J. Du, N. Olhoff: Topological design of freely vibrating continuum structures for maximum values of simple and multiple eigenfrequencies and
   frequency gaps. *Structural and Multidisciplinary Optimization* 34 (2007), 91–110.
   [doi:10.1007/s00158-007-0101-y](https://doi.org/10.1007/s00158-007-0101-y)
3. MSC Software: *MSC Nastran Quick Reference Guide*, entry RBE3.
