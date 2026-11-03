# Solver development

<!-- documentation-boundary-v1 -->

Read `README.md` for the scaffold status. `collapse.json` is a schema example;
`solve()` is unimplemented and normal execution is refused before output.
`--check` verifies the envelope, axisymmetric geometry and collapse labels,
scale values and runner options, not the physical problem, boundary conditions
or a solution. Keep the runner's recorded case fields aligned with its
validated envelope.

- Keep reusable code in `src/singular_geometry/`, the runner and case schema
  in `simulationCases/`, and each future verification or validation study in
  its own folder. Do not add a root runner or a second cases tree.
- Put source, case inputs and run scripts in this component. Keep computed
  output, research reports, result figures and plot-input bundles outside it.
  All component documentation is public-candidate and must avoid private
  operational details and unsupported result claims.
- Extend case validation with the actual physical and numerical constraints
  as they are implemented. Check incompressibility, flux and interface-stress
  compatibility; distinguish a valid envelope from an admissible flow.
- A restart must refer to a state attributable to a parent record with the
  expected schema and the same case, and use its own new or empty output folder. Run
  metadata cannot serve as a state. These checks do not establish a
  dynamically equivalent continuation or topology change.
- Provenance marks nonignored untracked files and a live `COMMIT` marker
  inconsistent with the checkout as dirty. Preserve that distinction when
  modifying source or case records.
- Keep `pyproject.toml` and `uv.lock` consistent. They record a pyoomph pin;
  neither file establishes an installed environment or a native solver choice.
  Use an already provisioned Python 3.13 for software tests.
- Treat analytic or independent-discretisation checks as verification and
  independent published comparisons as validation. Report code-to-code
  agreement as such; do not infer physical validity from a passing software
  check or a singularity from the smallest numerical scale.
