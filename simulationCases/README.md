# Simulation cases

<!-- documentation-boundary-v1 -->

## Stationary initial flow

[`run_initial_flow.py`](run_initial_flow.py) accepts one external JSON case
for a fixed-boundary, axisymmetric Laplace problem. It does not evolve the
free surface, and a potential initial field does not automatically satisfy
finite-viscosity free-surface stress conditions. No production case is supplied.

The `pyoomph-case-v1` envelope has the following fields:

| Field | Accepted value |
| --- | --- |
| `schema` | `pyoomph-case-v1` |
| `case_id` | 1–80 ASCII letters, digits, `.`, `_` or `-`, starting with a letter or digit |
| `geometry.kind`, `geometry.coordinates` | `axisymmetric`, `["r", "z"]` |
| `geometry.frame` | `laboratory` |
| `geometry.shape` | Exactly the fields in the shape table below |
| `nondimensionalization` | Nonempty object of nonempty scale strings or finite positive numbers |
| `physics.problem` | `initial_flow` |
| `physics.model` | `prescribed_normal` or `point_source_verification` |
| `physics.flow` | Exactly the fields in the flow table below |

The runner's `CASE_FIELDS_USED` is `schema`, `case_id`, `geometry.kind`,
`geometry.coordinates`, `geometry.frame`, `geometry.shape`,
`nondimensionalization`, `physics.problem`, `physics.model` and `physics.flow`.

| `geometry.shape` field | Meaning and constraints |
| --- | --- |
| `kind` | `cone` or `paraboloid` |
| `depth`, `width`, `closure_width`, `rounding` | Finite positive cavity depth, inner width, closure width and geometric rounding length |
| `beta0_deg` | Finite initial gas-cone semiangle in degrees, strictly between 0 and 90 |
| `domain_radius` | Finite outer radius greater than `width + closure_width` |
| `bottom_z` | Finite lower boundary below `-depth` |

The inner profile must remain below the flat level at the end of the join.
`rounding` is a geometric length; it is independent of the flow core.

| `physics.flow` field | Meaning and constraints |
| --- | --- |
| `kind` | `cone_mode` or `line_sink` |
| `flux` | Finite positive volume flux out of the liquid towards the cavity, compensated by inflow |
| `core_length` | Finite positive flow-core length |
| `reference_beta_deg` | Finite reference angle in degrees, strictly between 0 and 90; it sets the cone-mode reference degree |
| `arclength_bounds` | Two finite values `[0, s1]`, with `s1` inside the unblended inner profile |
| `compensation_radii` | Two finite radii ordered strictly between the join end and `domain_radius` |

The arclength patch starts at zero to avoid an inner-edge flux jump. Both
angles remain required for every case. For `cone_mode`, the profile includes
$(s^2+b^2)^{(\nu_{ref}-1)/2}$, with arclength $s$, flow core
$b=\texttt{core_length}$ and degree $\nu_{ref}$ set by the reference angle.
Hold this angle fixed when varying the geometry angle. The `line_sink` profile
uses exponent $-1/2$. Both models require a complete valid flow object. The
`point_source_verification` model replaces the prescribed normal profile with
boundary data from $\phi_{ref}=1/\sqrt{r^2+(z-1)^2}$ and subtracts an
independently integrated mean for the reference comparison.

From the repository root, replace the placeholders with an external case path
and mesh sizes. The output directory must be outside the component and new or
empty. This check imports no pyoomph and creates no output:

```sh
python3.13 -B simulationCases/run_initial_flow.py CASE_JSON \
  --out ../initial-flow-output --mesh-size MESH_SIZE --apex-size APEX_SIZE --check
```

| Option | Meaning |
| --- | --- |
| `--out` | Required external, new or empty output directory |
| `--mesh-size`, `--apex-size` | Required finite positive values, with apex size no greater than mesh size |
| `--solver` | `superlu`; the default |
| `--compiler` | `system` or `tcc`; default `system` |
| `--max-reference-relative-error` | Positive finite manufactured-reference limit; default `0.1` |
| `--check` | Validate the case, options and output path without a native solve or output |

The reference-error limit marks a manufactured result as failed when its
potential or gradient relative error is undefined, nonfinite or exceeds the
limit. It is an implementation guard, not a scientific convergence criterion.
Native execution additionally requires separate resource admission, clean
committed source and installed pyoomph at the exact pin. The runner creates
an immutable manifest before field output. It reports mesh and field,
prescribed and recovered boundary fluxes, energy, gauge, and annular integrals
with origin and bounds. The reported window is a diagnostic definition, not
evidence of similarity. There is no stationary restart interface.

## Free-surface evolution

[`run_evolution.py`](run_evolution.py) accepts an external JSON case for a
one-phase, axisymmetric inviscid potential flow with zero gravity and surface
tension and uniform zero gas pressure. The interface is a graph on a
fixed-radial, Laplace-smoothed ALE mesh; nonlinear Bernoulli and kinematic
conditions govern the free surface. Numerical verification is required before
interpreting a trajectory. `accelerating_plug` and `rest` are intended verification modes,
not physical validation. `stationary_snapshot` releases the prepared scalar
potential; the preparation flux is not maintained. Cavity runs impose zero
normal velocity on the wall, axis and bottom.

The evolution case uses the following `pyoomph-case-v1` fields:

| Field | Accepted value |
| --- | --- |
| `schema` | `pyoomph-case-v1` |
| `case_id` | 1–80 ASCII letters, digits, `.`, `_` or `-`, starting with a letter or digit |
| `geometry.kind`, `geometry.coordinates`, `geometry.frame` | `axisymmetric`, `["r", "z"]`, `laboratory` |
| `geometry.shape` | Unit cylinder for `accelerating_plug`; rounded cone otherwise, as specified below |
| `nondimensionalization` | Nonempty object of nonempty scale strings or finite positive numbers |
| `physics.problem`, `physics.model` | `evolution`, `inviscid_graph` |
| `physics.density`, `physics.gravity`, `physics.surface_tension`, `physics.gas_pressure` | `1`, `0`, `0`, `0` |
| `physics.initial_kind` | `accelerating_plug`, `rest` or `stationary_snapshot` |
| `physics.source` | Explicit `null` for plug and rest; snapshot binding object below otherwise |
| `numerics` | Exactly the fields in the numerical table below |

For `accelerating_plug`, `geometry.shape` is exactly `{"kind": "cylinder",
"radius": 1, "height": 1}`. For `rest` and `stationary_snapshot`, it contains
exactly the rounded-cone fields in the stationary shape table, with
`kind = "cone"`, `domain_radius <= 10` and `abs(bottom_z) <= 12`. The same shape
constraints apply. The analytic plug uses axial speed `1 + t` and height
`1 + t + t²/2` as its reference.

All numeric limits below are inclusive and values must be finite. The last
three fields must be integers, not booleans.

| `numerics` field | Accepted range or meaning |
| --- | --- |
| `mesh_size` | `0.1` to `1` |
| `apex_size` | `1e-5` to `1`, no greater than `mesh_size` |
| `dt` | `1e-7` to `0.01`, no greater than `t_end` |
| `t_end` | `1e-7` to `0.1`; at most `0.05` for cavity cases |
| `max_wall_s` | `1` to `3600` |
| `max_steps` | `1` to `2000`; sufficient to reach `t_end` at the declared `dt` |
| `threads` | `1` to `2`; must not exceed the enforced CPU affinity when available |
| `output_every` | `1` to `2000` time steps |

For a cavity, the inner-join subdivision count `max(128, ceil((width +
closure_width) / sqrt(apex_size)))` must not exceed 4096. The runner may reduce
the snapshot timestep according to
surface spacing and speed. It applies sampled mesh, graph, axis and balance
guards and an apex-resolution cutoff. These are run limits, not continuum
bounds; topology change and restart are not implemented.

For `stationary_snapshot`, `physics.source` contains exactly:

| Field | Accepted value |
| --- | --- |
| `case_file`, `manifest_file`, `vtu_file`, `summary_file` | Absolute paths to existing preparation files |
| `case_sha256`, `manifest_sha256`, `vtu_sha256`, `summary_sha256` | The matching file hashes as 64 lowercase hexadecimal characters |
| `component_commit` | 40 lowercase hexadecimal characters matching the preparation manifest |
| `pyoomph_commit` | The pinned pyoomph commit recorded in the preparation manifest |

The source case must describe the same cone and a non-manufactured stationary
preparation with unit cavity-patch flux. The manifest must bind that case, its hash, case ID, component
commit and pyoomph pin. The VTU and summary must be `liquid/liquid_000000.vtu`
and `summary.json` under the manifest's run directory; the summary must record
`reached_stop`, `manufactured: false` and matching mesh sizes. Native
initialisation additionally checks coincident, bijective quadratic nodes,
matching element incidence and scalar potential coefficients. It also checks
the sampled initial axis defect and graph and apex-resolution limits.

From the repository root, replace the placeholder with an external case path:

```sh
python3.13 -B simulationCases/run_evolution.py CASE_JSON \
  --out ../evolution-output --check
```

`--out` is required and must name a new or empty directory outside the
component. `--check` validates the case, source hashes and attribution, output
path and available CPU affinity without native imports or creating output. It
does not read the VTU mesh or establish a native solution. Native execution
requires clean committed source, installed pyoomph at the exact pin and
separate resource admission; it writes a manifest before field output.

## Collapse envelope

[`run_collapse.py`](run_collapse.py) remains disabled; its `solve()` is not
implemented. [`collapse.json`](collapse.json) is an envelope example, not a
physical case. It uses `physics.problem = collapse`; the collapse validator
continues to require that label. Its `--check` validates the envelope and
options without output. Its restart-attribution checks do not implement or
verify a dynamic restart.
