# Geometry and flow selection of singular jets

<!-- documentation-boundary-v1 -->

## Problem

This component is intended to study axisymmetric cavity collapse with
controlled geometry and compatible incoming liquid flow. The aim is to test
how they select the matching field and the dynamics of an emerging jet.

The component is a software scaffold. `simulationCases/collapse.json` is a
schema example: it names axisymmetric `(r, z)` coordinates in the laboratory
frame and uses project-defined scale strings. It does not specify a prepared
geometry, flow, boundary conditions or a physical case. The runner's
`solve()` is not implemented and no physical solution is available.

## Layout

| Path | Contents |
| --- | --- |
| `src/singular_geometry/` | Case-envelope validation and provenance scaffolding. |
| `simulationCases/` | `run_collapse.py`, the example case and its schema. |
| `verificationCases/` | Space for analytic or independent-discretisation checks. |
| `validationCases/` | Space for independent comparison cases and reference data. |
| `postProcess/` | Space for tools that read run output. |
| `testCases/` | Software-contract tests. |

Each future study owns its case inputs and scripts. Computed output, research
reports and result figures stay outside this code component.

## Method

The intended implementation uses pyoomph. Governing equations, physical
parameters, initial and boundary conditions, mesh and numerical methods
remain to be specified and verified. `pyproject.toml` and `uv.lock` pin
pyoomph at commit `f912ac10cdbb170e58aca3a337f0aa4ed13cf1e0`, corresponding
to release `comphy-2026.09.21.1`. The pin and lock do not by
themselves provide an installed environment or select a native solver setup.

## Running

With Python 3.13 from an already provisioned environment, check the example
envelope and options without importing pyoomph or creating output:

```sh
python3.13 -B simulationCases/run_collapse.py simulationCases/collapse.json --out example-output --check
python3.13 -B -m unittest discover -s testCases -t .
```

The proposed output path must be absent or empty. `--check` validates the
portable envelope, axisymmetric geometry label and coordinates, collapse
problem label, scale values and runner options; it does not validate physical
compatibility or a solver. The tests check software contracts; checks needing
unavailable dependencies or study scripts may skip. Normal execution is
refused before output until `solve()` and the physical model are implemented.
