# collapse

[`run_collapse.py`](run_collapse.py) is a runner scaffold: its `solve()`
function is not implemented. [`collapse.json`](collapse.json) is an envelope
example, not a prepared physical case. It specifies axisymmetric coordinates,
a laboratory frame and project-defined scale strings, but no geometry shape,
incoming flow, boundary conditions, mesh or physical parameters.

From the repository root, use an already provisioned Python 3.13 to check the
example without importing pyoomph or creating output:

```sh
python3.13 -B simulationCases/run_collapse.py simulationCases/collapse.json --out example-output --check
```

The output path must be absent or empty. `--check` validates the portable case
envelope, the axisymmetric geometry and collapse problem labels, scale values,
runner options and output path; it does not validate a physical model or an
incompressible flow. Normal execution is refused before output while the
solver is unimplemented. The runner's option values are an interface
scaffold, not implemented numerical methods or a stop condition for a real
solve. See `--help` for the options.

**Case file** (`pyoomph-case-v1`). The following table describes the intended
roles of the envelope fields; it does not imply that a physical solver exists.

| Field | Meaning |
|---|---|
| `schema` | `pyoomph-case-v1` |
| `case_id` | 1–80 ASCII letters, digits, `.`, `_` or `-`, starting with a letter or digit |
| `geometry.kind`, `.coordinates` | `axisymmetric` with `["r", "z"]` for this runner |
| `geometry.frame` | `laboratory`, `lagrangian` or `co-moving` |
| `nondimensionalization` | a nonempty object whose scale values are nonempty strings or finite positive numbers |
| `physics.problem` | `collapse` |

The runner's `CASE_FIELDS_USED` lists these validated envelope fields.

The runner refuses an invalid case or option and a nonempty output folder
before writing. For `--restart-from`, it checks that the state exists, is not
run metadata, and is attributable to a parent record with the expected schema
and same case hash. The output folder must be separate, new or empty, and
outside the parent. These checks do not implement or verify a dynamic restart.
