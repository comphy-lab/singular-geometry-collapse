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

## Two-fluid paraboloid candidate

`run_paraboloid.py` accepts one external `pyoomph-case-v1` input and a required
external `--out`. `--check` performs no native imports and creates no output.
Native execution requires clean committed source, the exact pyoomph pin,
the locked `topology` extra and separate resource admission.
This candidate has no restart or post-pinch evolution. Native cavity execution
requires the verification gate described below; a neck alone is not entrainment.

```sh
python3.13 -B simulationCases/run_paraboloid.py PARABOLOID_CASE_JSON \
  --out ../paraboloid-output --check
```

| Object | Required fields and accepted values |
| --- | --- |
| `geometry` | `kind=axisymmetric`, `coordinates=[r,z]`, `frame=laboratory`, `shape` |
| `geometry.shape` | `kind=paraboloid` or `flat`; `aspect_ratio` positive through 4 for paraboloid, zero for flat; `outer_radius`, `bottom_clearance`, `gas_height` each in [2,4] |
| `nondimensionalization` | Exactly `length=1`, `density=1`, `surface_tension=1`, `time=sqrt(rho*R^3/sigma)` |
| `physics` | `problem=paraboloid`, `model=two_fluid_navier_stokes`, `initial_kind=release_from_rest`; `Oh` in [0.001,1], `Bo` in [0,10]; `gas_density_ratio=0.001`, `gas_viscosity_ratio=0.018`, `surface_tension=1`, `gas_roof=ambient_traction`, `walls=impermeable_free_slip` |
| `numerics` | `mesh_size` in [0.05,0.3], `interface_size` in [0.005,0.1], `min_mesh_size` in [1e-4,0.01], `dt` in [1e-7,0.01], `minimum_dt` in [1e-10,1e-6], `t_end` in [1e-5,2], `max_steps` in [1,20000], `max_wall_s` in [1,1800], `threads=1`, `output_every` in [1,1000], `max_dofs` in [1,200000], `topology_radius` in [0.005,0.05] |
| `limits` | Exactly `phase_volume_relative=1e-4`, `energy_budget_relative=0.01`, `min_scaled_jacobian=0.02`, `min_neck_elements=8`, `min_curvature_elements=8`, `boundary_margin=0.02` |

Mesh sizes satisfy minimum ≤ interface ≤ bulk; minimum timestep ≤ timestep
cap ≤ final time. The step budget must permit the final time at the cap.
The surgery radius must span at least eight minimum-size elements. These
input constraints do not establish the realised mesh resolution. Runtime
records use full element lengths and sampled quadratic geometry; gas volume
and total mechanical energy include flux through the open roof.
Initial apex height must match within `1e-8`; the analytic cavity-volume
comparison permits a relative deficit error of `1e-3`. Both flat phase volumes
must match within `1e-8`. A baseline balance does not replace these checks.

Native paraboloid evolution requires `--verification-gate GATE_JSON`; flat
operator verification can run before this gate exists. The flat protocol fixes
the container to radius four and depths four, `Oh=0.1`, `Bo=1`, bulk/interface/
minimum mesh sizes `0.15/0.04/0.00125`, and five steps of `0.01` to `0.05`.
`hydrostatic_flat_case` constructs the exact input; shortened or coarsened
variants cannot supply the gate. This rest check does not establish convergence
over the full cavity observation interval.
The gate binds all four native operator checks to the
exact current solver commit and dependency pin. It rehashes each verifier's
summary, runner manifest and case file; it grants no compute resources. The
gate schema is `paraboloid-verification-gate-v1`, containing `source_commit`,
`pyoomph_commit` and exactly four `checks`: `hydrostatic_flat`, `viscous_decay`,
`laplace_bubble` and `gas_neck_surgery`. Each check supplies `operator`,
`summary_file`, `summary_sha256`, `manifest_file` and `manifest_sha256`, with
absolute artifact paths. A valid gate enables finite-cutoff event acceptance
only when the current meshes, balances, resolved pre-event neck, interface
conformity and measured detached gas component also pass.
The surgery fixture retains suggested sizes for the topology remesh, as
evolution does. Its additional ordinary remesh uses bulk-cap point sizes;
evolution retains inherited point sizes on ordinary remeshes. The gate does
not establish the accuracy of those ordinary evolution remeshes or convergence
of an unsteady trajectory.
An ambiguous neck-plane partition stops as `ambiguous_neck_partition`, retains
the interface polyline and complete step diagnostics, and remains unresolved.
Finiteness, mesh quality, DOF and phase/energy-balance checks take precedence;
a failed numerical guard is never converted to a clean geometric stop.
A later output failure clears
the final entrainment flag even if an earlier event passed its local checks.

## Collapse envelope

[`run_collapse.py`](run_collapse.py) remains disabled; its `solve()` is not
implemented. [`collapse.json`](collapse.json) is an envelope example, not a
physical case. It uses `physics.problem = collapse`; the collapse validator
continues to require that label. Its `--check` validates the envelope and
options without output. Its restart-attribution checks do not implement or
verify a dynamic restart.
