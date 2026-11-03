# Geometry and flow selection of singular jets

<!-- documentation-boundary-v1 -->

## Problem

This component addresses how axisymmetric cavity geometry and incoming flow
select a matching field. It contains a draft stationary initial-potential
problem on a fixed cavity. The native path has not been run or verified and
is not ready for launch. It does not evolve the free surface; the separate
collapse solver remains disabled.

## Layout

| Path | Contents |
| --- | --- |
| `src/singular_geometry/` | Geometry, initial-flow model, case validation and provenance. |
| `simulationCases/` | Initial-flow and collapse runners, case schema and collapse-envelope example. |
| `verificationCases/` | Space for analytic or independent-discretisation checks. |
| `validationCases/` | Space for independent comparison cases and reference data. |
| `postProcess/` | Space for tools that read run output. |
| `testCases/` | Software-contract tests. |

Each study owns its case inputs and scripts. No production initial-flow case
is supplied. Computed output, research reports and result figures stay outside
this code component.

## Method

The initial-flow path formulates Laplace's equation for a potential on a
fixed, C²-joined axisymmetric cavity. Prescribed normal flux is compensated
and the volume-mean potential is fixed to zero; the potential uses pyoomph's
`C2` finite-element space. A separate point-source model supplies a
manufactured reference with an independently integrated mean. Neither model
establishes that a potential initializer satisfies finite-viscosity
free-surface stress conditions.

Geometry rounding and flow-core length are independent. The cone-mode flow's
profile exponent is set by its own reference angle, which remains fixed when
the initial geometry angle changes. The proposed output includes the mesh and
field, prescribed and recovered boundary fluxes, energy, gauge and annular
integrals with their origin and bounds. These are diagnostic definitions, not
verified results.

`pyproject.toml` and `uv.lock` pin pyoomph at commit
`f912ac10cdbb170e58aca3a337f0aa4ed13cf1e0`, corresponding to release
`comphy-2026.09.21.1`. A pin does not establish an installed environment.

## Running

With Python 3.13 from an already provisioned environment, replace the
placeholders with an external case path and positive mesh sizes, then check
the case without importing pyoomph or creating output:

```sh
python3.13 -B simulationCases/run_initial_flow.py CASE_JSON \
  --out ../initial-flow-output --mesh-size MESH_SIZE --apex-size APEX_SIZE --check
env -u SJS_NATIVE_TESTS python3.13 -B -m unittest discover -s testCases -t .
```

The output directory must be outside the component and new or empty; the apex
size must not exceed the mesh size. `--check` validates inputs, not the native
solution. The tests exercise software contracts and may skip unavailable
dependencies. Native execution requires separate resource admission, clean
committed source and installed pyoomph at the exact pin. It writes an immutable
manifest before field output. There is no stationary restart. The collapse
example remains an envelope only, and its normal execution is refused.
