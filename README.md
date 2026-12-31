# Geometry and flow selection of singular jets

<!-- documentation-boundary-v1 -->

## Problem

This component addresses how axisymmetric cavity geometry and incoming flow
select a matching field. It contains a stationary initial-potential problem on
a fixed cavity and a draft evolving free-surface path that requires numerical
verification before interpretation. The separate collapse solver remains
disabled.

## Layout

| Path | Contents |
| --- | --- |
| `src/singular_geometry/` | Geometry, initial-flow and evolution models, case validation and provenance. |
| `simulationCases/` | Initial-flow, evolution and collapse runners, case schemas and collapse-envelope example. |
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

The draft evolution path formulates one-phase, axisymmetric inviscid potential
flow with zero gravity and surface tension, and uniform zero gas pressure. A
fixed-radial ALE mesh represents the free surface as a graph, with nonlinear Bernoulli and
kinematic conditions. The scalar potential from a stationary snapshot is an
initial condition: the preparation flux is not maintained during evolution.
Analytic accelerating-plug and rest modes provide intended verification cases.
Sampled mesh and graph guards limit a run; topology change and restart are not
implemented. These modes do not establish physical validation.

The pinned pyoomph implementation provides the
[`PotentialFlowFreeInterface`](https://github.com/comphy-lab/pyoomph/blob/f912ac10cdbb170e58aca3a337f0aa4ed13cf1e0/pyoomph/equations/potential_flow.py#L379)
and [`LaplaceSmoothedMesh`](https://github.com/comphy-lab/pyoomph/blob/f912ac10cdbb170e58aca3a337f0aa4ed13cf1e0/pyoomph/equations/ALE.py#L153)
equations; its [moving-mesh example](https://github.com/comphy-lab/pyoomph/blob/f912ac10cdbb170e58aca3a337f0aa4ed13cf1e0/docs/source/tutorial/ale/laplace_smoothed_mesh.py)
illustrates mesh smoothing.

`pyproject.toml` and `uv.lock` pin pyoomph at commit
`f912ac10cdbb170e58aca3a337f0aa4ed13cf1e0`, corresponding to release
`comphy-2026.09.21.1`. A pin does not establish an installed environment. A
published figure states the solver commit and pinned dependency version that
produced it; reproduction requires rerunning those versions.

## Running

With Python 3.13 from an already provisioned environment, replace the
placeholders with an external case path and positive mesh sizes, then check
the case without importing pyoomph or creating output:

```sh
python3.13 -B simulationCases/run_initial_flow.py CASE_JSON \
  --out ../initial-flow-output --mesh-size MESH_SIZE --apex-size APEX_SIZE --check
python3.13 -B simulationCases/run_evolution.py EVOLUTION_CASE_JSON \
  --out ../evolution-output --check
env -u SJS_NATIVE_TESTS python3.13 -B -m unittest discover -s testCases -t .
```

Output directories must be outside the component and new or empty; the apex size must not exceed the mesh
size. See the [case schemas](simulationCases/README.md) for evolution inputs
and snapshot bindings. `--check` validates inputs, not the native solution.
The tests exercise software contracts and may skip unavailable dependencies.
Native execution requires separate resource admission, clean committed source
and installed pyoomph at the exact pin. It writes an immutable manifest before
field output. Neither implemented runner has a restart interface. The collapse
example remains an envelope only, and its normal execution is refused.

## Licence

GPL-3.0, see `LICENSE`.
