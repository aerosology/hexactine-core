# Interface between a page and a compute core

This page describes how a web page uses Hexactine Core. The core runs in a web worker and communicates with the page exclusively by messages; the
two share neither memory nor functions. A page can therefore use any core that understands these messages, and the core can be used by any page.
This folder is under the MIT license.

| File | Content |
|---|---|
| [protocol.ts](protocol.ts) | Types of all messages and jobs, and the version number `INTERFACE` |
| [cases.ts](cases.ts) | Types for load cases, natural frequencies and buckling, used by `protocol.ts` |
| [adjust.ts](adjust.ts), [check.ts](check.ts), [struts.ts](struts.ts) | Types of single jobs |
| [client.ts](client.ts) | `EngineClient`, a ready-to-use implementation of the page's side. A page can use its own instead. |

## Getting started

The module of the core is a folder with static files. The page loads `worker.js` from its own origin:

```ts
const engine = new EngineClient(() => new Worker('/core/1.21.0/worker.js', { type: 'module' }));
const { result } = await engine.run({ kind: 'system-check', cells: 64 });
```

`run` accepts an `AbortSignal` for cancellation and a function that receives the progress.

### HTTP headers

| Purpose | Header |
|---|---|
| Several threads; without these headers the core uses one thread | `Cross-Origin-Opener-Policy: same-origin` for the page, `Cross-Origin-Embedder-Policy: require-corp` for the page and the files of the core |
| Pages with a Content-Security-Policy | `script-src 'self' 'wasm-unsafe-eval'`, `worker-src 'self'`, `connect-src 'self'` |

### Options

| Option of `init` | Effect | Change with `client.ts` |
|---|---|---|
| `threads` | Fixed number of threads. Without it an optimization can change the number during the run to find the fastest. Each `Iteration` states the number used; the result does not depend on it. | `setThreads` |
| `graphics` | Allows the graphics card (WebGPU) to solve problems on grids of cubes. `ready` states the name of the card or why none is used. The result is equally accurate, but not identical bit for bit. A page should therefore only activate it if the user has chosen it. | `setGraphics` |
| `build` | `single` selects the variant with one thread. | – |

`setThreads` and `setGraphics` restart the core. The opened part and the last optimization are lost.

## Course of a job

```mermaid
sequenceDiagram
    participant P as Page
    participant C as Core
    P->>C: init {build?, threads?, graphics?}
    C-->>P: ready {interface, capabilities}
    P->>C: start {id, spec}
    loop any number of times
        C-->>P: progress {id, progress}
        P->>C: density-read {id}, if a density was included
    end
    C-->>P: done {id, result, ms} or failed {id, issue}
```

Each job ends with exactly one message `done` or `failed`, unless the core as a whole fails with `fatal`. The core processes one job at a time and
refuses another one with the code `busy`. The page numbers the jobs in ascending order from 1.

| Message | Meaning |
|---|---|
| `cancel {id}` | Cancels the job, which then ends with `failed` and the code `cancelled`. If the core takes too long, the page can terminate the worker and start a new one. |
| `stop {id}` | Ends an optimization after the current iteration. It returns `done` with the design reached so far, which `resume` can continue. `design-struts` and `adjust-surface` return the best part found so far. |
| `fatal {message}` | The core cannot continue. It can occur at any time, also instead of `ready`. The page has to start a new worker. |

## Jobs

The interface `Jobs` in [protocol.ts](protocol.ts) defines input, progress and result of each job. If a core does not support a job, it answers
with the code `bad-input`.

| Purpose | Jobs |
|---|---|
| Open a part and examine it | `open-file`, `group-faces`, `find-holes`, `find-symmetry` |
| Prepare a grid or a mesh | `plan-grid`, `fit-mesh` |
| Optimize | `optimize-part`, `resume`; `optimize` for a problem that is already discretized |
| Evaluate and save | `recalculate`, `save-result`, `save-mesh` |
| Examine a finished part | `find-frequencies`, `find-buckling` |
| Calculate a finished part, for example from a STEP file | `check-part` |
| Rebuild a result as struts | `read-struts`, `design-struts` |
| Move the surface of a result to its limits | `adjust-surface` |
| Analyze designs for an optimizer of the page | `analyze-part`, `evaluate`, `deform` |
| Displacements under given forces | `analyze-part`, then `place-density` for a finished part or `evaluate` for a design, `displace` |
| Derivatives for an optimizer whose goal uses such displacements | `differentiate` |
| Test the installation | `system-check` |

**State of the core.** Between jobs the core keeps two things: the part opened last, which `group-faces`, `plan-grid` and `fit-mesh` use, and the
last optimization or the last `analyze-part`, whichever came later. All other data is contained in the job. Files and optimizations can therefore
be processed by two workers. An error or a cancellation also discards the kept optimization or analysis.

### Load cases, natural frequencies and buckling

From version 1.5.0 on `optimize-part` takes the fields of [cases.ts](cases.ts):

- **Load cases.** With `cases` the forces act in groups, each with a weight. The goal is the weighted mean of their compliances, with `worst` the
  highest of them, or with limits the lightest part that keeps them in every case. The result has one entry of `deformations` for each
  case. See [load cases](../docs/architecture/load-cases.md).
- **Natural frequency.** With `vibration` the slowest natural frequency becomes high, or the part light with a `leastFrequency`. `frequency` of
  the result is that of the finished part. See [natural frequency as the goal](../docs/architecture/frequency-goal.md).
- **Several limits.** From version 1.14.0 on `maxStress`, `maxDisplacement` and `leastFrequency` can be combined, with and without `cases`. An older
  core refuses the combinations with `bad-input`. See [several limits](../docs/architecture/optimization.md#several-limits).

`find-frequencies` and `find-buckling` examine a finished part given by its density, see
[natural frequencies and buckling](../docs/architecture/eigenvalues.md). Both replace the kept optimization, also the one whose result they examine.
`stop` has no effect on them.

An older core refuses the two jobs, but ignores `cases` and `vibration` and lets all forces act together, so the page has to check
`capabilities.version`. A saved state of a run with load cases or a frequency fits only a run with the same fields.

### Struts

From version 1.9.0 on a result can be rebuilt as round struts. Input and results are defined in [struts.ts](struts.ts):

1. `read-struts` takes the density of a result and returns its struts and how well they represent it.
2. `design-struts` determines diameters and joints, searches for other struts on request, and returns a smooth part with its stress. With `struts` it
   starts from a layout that the user has changed.

Both keep the optimization of the core, so `resume` is still possible afterwards. To save the part, its surface `around` is passed to `save-result`. For a
STEP file `struts` of the result should be passed as well: from version 1.12.0 on the struts then become true cylinders, with few plane facets at the joints
between them. An older core ignores the field and writes every triangle of `around` as a facet, which yields a file several times as large. With `shape` of
the result, from version 1.15.0 on, the joints get smooth faces instead of facets, and `smooth` of the saved file tells whether this succeeded. A page that
keeps the struts keeps `shape` with them, as it is: the numbers have no other use, and a core that does not know them falls back to facets. The method is
described in [Rebuilding a result as struts](../docs/architecture/struts.md).

### Surface

From version 1.10.0 on `adjust-surface` moves the surface of a result evenly until the strictest of its limits just holds: a stress, a displacement or a
natural frequency. Input and result are defined in [adjust.ts](adjust.ts). It takes the same result as `recalculate`, keeps the optimization of the core, and
its surface `around` is passed to `save-result`. The method is described in [Adjusting the surface](../docs/architecture/adjust.md).

### Curved faces

From version 1.16.0 on `save-result` with `smooth` writes a STEP file whose free surface consists of curved faces instead of triangles. `deviation` is then how
far these may be from the surface of the result and has to be above zero; a fifth of a cell is a good value. A few places can be farther off, and `farthest`
of the result tells how far. Thin struts can gain or lose some volume, and `more` tells how much. An older core ignores the field and writes plane facets, so the page has to check `capabilities.version`. The method is
described in [Curved faces for STEP](../docs/architecture/smooth.md).

### Round inner edges

From version 1.21.0 on `save-result` and `recalculate` take `round`, a radius in the length of the surface. Sharp inner edges of the part that the result
contains then become round where there is room, by cutting a little more out of the part. `rounded` and `sharp` of the saved file tell how many did and how
many did not. A page should pass the same value to both jobs, so that the calculated part is the saved one. An older core ignores the field. The
method is described in [Round inner edges](../docs/architecture/results.md#round-inner-edges).

### Finished part

From version 1.17.0 on `check-part` calculates stress, displacement and the slowest natural frequency of a finished part whose surface is given, for
example a STEP file that was saved before. Input and result are defined in [check.ts](check.ts). It finds the size of the cells itself and states which
points lie at a sharp inner edge, where the stress has no final value. To open the file, `open-file` with `repair` and `roundness: 6` is sufficient.
See [Recalculation on a body-fitted mesh](../docs/architecture/results.md#recalculation-on-a-body-fitted-mesh).

### Using an optimizer of the page

A page can determine the designs itself and use the core only for the analysis:

1. `analyze-part` discretizes the part once with its conditions and loads.
2. `evaluate` takes a design and returns compliance and volume with their derivatives, for one or several loads. It is repeated for each
   iteration. With `stress` it also returns a mean of the von Mises stress under each load with its derivative, and on request the highest
   stress of the finished part.
3. `deform` returns stress and displacement of the solid part under each load.

The mean of `stress` belongs to the design and has a derivative. The value `finished` belongs to the solid part and has none, because the place of
the highest stress can change from one design to the next. The mean costs one more solution for each load and `finished` another one, so each
iteration can ask for what it needs. The solution for `finished` can take several times as long as the others, above all for designs with many
intermediate densities. Compliance, volume, their derivatives and the density are the same with and without `stress`, in this and in later
evaluations. `solverIterations` is not: it is the largest number of iterations of a single solution, and with `stress` the solutions for the
derivative of the mean count as well. The solutions for `finished` do not count.

`finished` is `not-carried` if the finished part does not carry the load. This includes a part that is practically not there, where only a support
or a spring right at the load holds it. The value is 0 if the part carries the load, but has material only where the stress does not count. The
field requires version 1.1.0; an older core ignores it, and the field `stress` is then missing in the result.

**Body forces of single loads.** A `body-force` acts together with every load. From version 1.3.0 on `loads` may name it like a force; then it acts only
in the loads that name it, for example one acceleration along each axis. A load may consist of body forces alone. An older core refuses such an
`analyze-part` with `bad-input`, while its `find-symmetry` takes the body force as one that acts with every load.

**Symmetric parts.** With `symmetry` only a share of the part is computed. If a mirror plane keeps some of the loads and reverses others,
`find-symmetry` reports it with `each` instead of `loaded`, and the share is only used with the field `mirrorEach`. The design then has fewer cells than
without it, so a stored design fits only an `analyze-part` with the same value. Both fields require version 1.2.0; an older core ignores
`mirrorEach` and computes the whole part. See [symmetry](../docs/architecture/symmetry.md#several-loads).
With a force of uncertain direction (`aim`) `analyze-part` always computes the whole part, also where `find-symmetry` says `loaded`.

**Goals of its own.** An optimizer whose goal is not the compliance can move the design evaluated last with `displace` and any nodal forces. For the
displacements $`\mathbf u_i`$ of a goal it derives from them, `differentiate` returns the derivative of

```math
\sum_i w_i\, \mathbf u_i^{\mathsf T} \mathbf K \mathbf u_i + \sum_n g_n\, \bar\rho_n
```

with respect to the design at fixed $`\mathbf u_i`$, with the weights $`w_i`$ and the factors $`g_n`$ of the densities at the nodes, both chosen by the page.
This is the explicit part of an adjoint derivative; projection and filter are included. Both need version 1.1.0 and a grid of cubes without
`symmetry`.

### Obstacles and forces beside the part

From version 1.4.0 on a zone can be a cone or the interior of a closed surface, and a `force` can act `at` a point beside its faces. The surface of an
obstacle comes from `open-file`, like that of a part, but that job replaces the part that the core keeps. The page should therefore open an obstacle
before the part or in a second worker. An older core refuses the new bodies, but ignores `at` and applies the force without its moment, so the page has to check
`capabilities.version`.

### Displacements of a finished part

After `analyze-part`, `place-density` takes a finished part instead of a design. It returns the solid share of the cells and the nodal forces of
the conditions. `displace` then computes the displacements for any given nodal forces.

- **Approximate solutions.** With `tolerance` the computation ends early. The core then also returns the forces `left` that are missing for an
  exact solution. This is several times faster and suitable for methods that improve the solution themselves.
- **Symmetric parts.** With `half`, a part that is symmetric about a plane together with its loads and supports is placed as one half: once for
  symmetric and once for antisymmetric forces. Each half requires about half the time and memory, and two cores can compute them in parallel.

## Transfer of arrays

Arrays are transferred, not copied. The time for the page is thus independent of their size, but the sender can no longer use them. A page that
still needs an array has to omit it from the transfer list. `client.ts` transfers the content of a file, the design of `evaluate`, the forces
of `displace` and the arrays of `differentiate`.

An optimization reports its progress up to about 20 times per second. A report contains the density only if the page has confirmed the previous
one with `density-read`; otherwise it contains `null`. A slow page thus receives the newest state and never a queue of outdated ones.

Transfer from the core to the page, measured in Chromium with 4 processors:

| Number of values | Total time | Time on the page's thread | Copy instead of transfer |
|--:|--:|--:|--:|
| 343,000 | 0.6 ms | 0.01 ms | 1.4 ms |
| 1,000,000 | 1.2 ms | 0.01 ms | 3.9 ms |
| 5,100,000 | 6.5 ms | 0.02 ms | 21 ms |

## Versions

`INTERFACE` is the number of the interface. The core states it in `ready`, and the client refuses a different one with an error message. It is
not the version of the core, but stays the same in all versions 1.x: **a page that works with one version 1.x of the core also works
with every later one.** A change that the other side would not understand requires version 2.0 of the core and a new number: a message or field
that is renamed, removed, newly required or changed in meaning, or a different effect of leaving a field out.

| Subject | Rule within 1.x |
|---|---|
| New jobs, conditions and optional fields | Can be added in any version. An older core refuses jobs and conditions it does not know, but ignores unknown fields, so a page that uses an addition has to check `capabilities.version`. |
| New fields in results | Can be added; a page ignores those it does not know. |
| New values, for example a file format in `open-file` or a code in `Issue` | A page has to expect them and treat an unknown code as a failure. In other places they only occur if the page uses something new. |
| `DesignState` | A state from an earlier version is accepted as `from` with the same job, including its grid or mesh. `plan-grid` and `fit-mesh` can return different ones in a later version, so a page that stores a state has to store them as well. |
| Numbers of triangles and faces | Can change for the same file. A page that stores them has to check them, for example by the area and center of the faces. |
| Loading | `worker.js` stays the entry, and no further [HTTP headers](#http-headers) become necessary. The names of the other files can change. |
| Computed values | Can change when an error is corrected or a method improved, but not their meaning or unit. Results are only identical bit for bit within one version. |
| Input that contradicts its description | Can be refused later even if it is accepted today. |

Not covered are the text of messages and everything marked as being for tests, such as `faultAt` and `software-too`.
