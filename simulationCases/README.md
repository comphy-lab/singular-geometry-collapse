# Simulation cases

<!-- documentation-boundary-v1 -->

## Stationary initial flow

[`run_initial_flow.py`](run_initial_flow.py) accepts one external JSON case
for a fixed-boundary, axisymmetric Laplace problem. This draft path has not
been run or verified natively. It does not evolve the free surface, and a
potential initial field does not automatically satisfy finite-viscosity
free-surface stress conditions. No production case is supplied.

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

## Collapse scaffold

[`run_collapse.py`](run_collapse.py) remains disabled; its `solve()` is not
implemented. [`collapse.json`](collapse.json) is an envelope example, not a
physical case. It uses `physics.problem = collapse`; the collapse validator
continues to require that label. Its `--check` validates the envelope and
options without output. Its restart-attribution checks do not implement or
verify a dynamic restart.
