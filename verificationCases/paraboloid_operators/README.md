# Two-fluid operator fixtures

Run one explicit input at a time:

```sh
python3.13 -B verificationCases/paraboloid_operators/run_operators.py CASE_JSON \
  --out ../operator-output --check
```

`--check` validates the input without native imports or output. Native work
requires separately admitted resources, a clean committed component and the
exact pyoomph pin. Gas-neck surgery also requires the Shapely topology extra.
Computed outputs remain outside the component.

`singular_geometry.operator_cases.operator_case` defines one of three finite
inputs: `viscous_decay`, `laplace_bubble` or `gas_neck_surgery`. It does not
dispatch cases. Geometry, physics and error limits are fixed for each protocol;
mesh size can be refined from 0.04 down to 0.01. No list or implicit sweep is
accepted by the runner.

- The planar shear fixture uses a periodic unit-width two-layer domain with
  no-slip walls. `reference.py` independently brackets the first diffusion
  eigenvalue and constructs the continuous velocity and traction traces.
  The native fixture advances 100 steps through one decay time and retains
  raw squared-error integrals, actual steps and interface traces. Its two
  phase velocity errors and relative traction errors must not exceed `1e-3`.
- The axisymmetric gas-bubble fixture uses a unit-radius sphere at rest,
  zero gravity and a single liquid pressure datum. The reference pressure
  jump is two. Over five steps of `0.001`, relative pressure-jump error must
  not exceed `1e-3`, sampled maximum nodal speed `1e-6`, or gas-volume drift
  `1e-6`. Initial geometric approximation error is retained.
- The gas-neck fixture is a geometry and field-transfer check. A prescribed
  reservoir neck is rebuilt as one axis-to-axis gas fragment and one anchored
  reservoir, followed by one ordinary remesh. Fields are measured directly
  after transfer without re-solving their projection. It requires valid
  sampled quadratic elements, interface conformity within `1e-9`, positive
  independently reconstructed detached volume, geometric volume change within
  `1e-6`, and phase-mesh volume discrepancies within `1e-3`. It has no dynamic
  post-pinch trajectory or time-history verification claim.
  Surgery remeshes retain the plan's suggested interface point sizes. The extra
  ordinary remesh sets these point sizes to the bulk cap; curvature and
  interface/axis Restrict fields remain independent size sources, of which
  Gmsh applies the smallest. The summary records the request and actual input
  point sizes and requires the ordinary interface point sizes to match the cap.
  This additional fixture check does not verify evolution's inherited-size
  ordinary-remesh policy or establish unsteady accuracy.

The surgery geometry adapts the GPL-3.0-or-later pinned pyoomph reservoir test
at `tests/test_axisymm_reservoir_closure.py`; remeshing uses the API illustrated
by `tests/axisymm_reconnection_worker.py`, with the ordinary-remesh point-size
policy specified above. These source examples establish API
usage, not passing results for these fixtures.
