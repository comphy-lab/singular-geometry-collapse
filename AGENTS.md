# Solver development

<!-- documentation-boundary-v1 -->

Read `README.md` for the stationary initial-flow and draft free-surface
evolution paths. Require numerical verification before interpreting evolution.
`collapse.json` remains an envelope example and the collapse solver is
disabled. An input `--check` does not verify a physical state or native solution.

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
- Keep geometric rounding separate from flow-core length. Hold the flow's
  reference angle and degree fixed when comparing initial geometry angles.
  A potential field is not automatically compatible with finite-viscosity
  free-surface stresses.
- The stationary runner has no restart. It accepts an external case and a new
  or empty external output directory; native execution requires clean committed
  source, the exact installed pyoomph pin and separate resource admission. It
  creates an immutable manifest before field output. The collapse runner's
  restart checks do not establish a dynamically equivalent continuation.
- The evolution runner likewise requires a new or empty external output and
  has no restart. Its source snapshot supplies an initial scalar potential,
  not maintained boundary flux. Mesh and graph limits are sampled guards, not
  proof that the interface remains regular between samples. Do not interpret a
  software check or an analytic reference as physical validation.
- The manufactured-reference error limit is an implementation refusal guard,
  not a scientific convergence criterion. Assess mesh, domain, flux, gauge
  and annular-window sensitivity before interpreting a field.
- Provenance marks nonignored untracked files and a live `COMMIT` marker
  inconsistent with the checkout as dirty. Preserve that distinction when
  modifying source or case records.
- Keep `pyproject.toml` and `uv.lock` consistent. They record a pyoomph pin;
  neither file establishes an installed environment or a native solver choice.
  Use an already provisioned Python 3.13 for software tests. Native BVP tests
  require installed pyoomph and `SJS_NATIVE_TESTS=1`; enable them only within
  a separately admitted shared-compute reservation, never in ordinary tests.
- Treat analytic or independent-discretisation checks as verification and
  independent published comparisons as validation. Report code-to-code
  agreement as such; do not infer physical validity from a passing software
  check or a singularity from the smallest numerical scale.
