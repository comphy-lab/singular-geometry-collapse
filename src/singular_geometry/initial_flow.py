"""Stationary axisymmetric potential-flow preparation on a fixed cavity boundary.

The Neumann data specify initial normal velocity. They impose no equipotential
condition and make no assertion about subsequent free-surface evolution.
"""

from __future__ import annotations

import math
from pathlib import Path

from .preparation import Cavity, NormalFlow, integrate


def mesh_radii(cavity: Cavity, apex_size: float) -> list[float]:
    """Use exact endpoints rather than relying on cancellation in a floating-point sum."""
    join_end = cavity.width + cavity.closure_width
    count = max(128, math.ceil(join_end / math.sqrt(apex_size)))
    values = [join_end * (index / count)**2 for index in range(count)]
    values.append(join_end)
    values.extend(join_end + (cavity.domain_radius - join_end) * index / 32
                  for index in range(1, 32))
    values.append(cavity.domain_radius)
    return values


def reference_mean(cavity: Cavity, panels: int = 8192) -> float:
    """Independent cylindrical integral of an exterior point-source potential."""
    def column(radius):
        if radius == 0:
            return 0.0
        return 2 * math.pi * radius * (
            math.asinh((cavity.height(radius) - 1) / radius)
            - math.asinh((cavity.bottom_z - 1) / radius))

    value = integrate(column, 0, cavity.domain_radius, panels)
    volume = integrate(lambda r: 2 * math.pi * r * (cavity.height(r) - cavity.bottom_z),
                       0, cavity.domain_radius, panels)
    return value / volume


def solve_initial_flow(cavity: Cavity, flow: NormalFlow, output: Path, *,
                       mesh_size: float, apex_size: float, manufactured: bool = False,
                       solver: str = "superlu", compiler: str = "system") -> dict:
    """Solve one fixed-boundary Laplace problem; call in a fresh process per mesh."""
    from pyoomph import (Problem, GmshTemplate, MeshFileOutput, AverageConstraint,
                         IntegralObservables, NeumannBC, LocalExpressions, TextFileOutput)
    from pyoomph.equations.poisson import PoissonEquation
    from pyoomph.expressions import (axisymmetric, var, grad, dot, vector,
                                     square_root, CustomMathExpression)

    class FlowExpression(CustomMathExpression):
        def eval(self, arguments):
            radius = min(cavity.domain_radius, max(0.0, float(arguments[0])))
            return flow(radius)

    class AnnulusMask(CustomMathExpression):
        def eval(self, arguments):
            radius, height = map(float, arguments)
            origin = cavity.virtual_apex_z
            if origin is None:
                origin = -cavity.depth
            distance = math.hypot(radius, height-origin)
            return 1.0 if 0.15 <= distance <= 0.75 else 0.0

    class CavityMesh(GmshTemplate):
        def __init__(self):
            super().__init__()
            self.default_resolution = mesh_size
            self.mesh_mode = "tris"

        def define_geometry(self):
            radii = mesh_radii(cavity, apex_size)
            points = [self.point(r, cavity.height(r),
                                 size=min(mesh_size, apex_size + 0.15 * r)) for r in radii]
            self.spline(points, name="surface")
            lower_right = self.point(cavity.domain_radius, cavity.bottom_z)
            lower_axis = self.point(0, cavity.bottom_z)
            self.create_lines(points[-1], "wall", lower_right, "bottom", lower_axis,
                              "axis", points[0])
            self.plane_surface("surface", "wall", "bottom", "axis", name="liquid")

    class InitialFlowProblem(Problem):
        def define_problem(self):
            self.set_coordinate_system(axisymmetric)
            self.set_c_compiler(compiler)
            self.set_linear_solver(solver)
            self.set_num_threads(2)
            self.add_mesh(CavityMesh())
            phi = var("phi")
            velocity = grad(phi)
            r, z = var(["coordinate_x", "coordinate_y"])
            distance = square_root(r*r + (z - 1)**2)
            exact = 1 / distance
            exact_velocity = vector(-r, 1 - z) / distance**3
            equations = PoissonEquation(name="phi", source=0, space="C2")
            equations += AverageConstraint(phi=0)
            equations += MeshFileOutput()
            equations += LocalExpressions(velocity_r=velocity[0], velocity_z=velocity[1])
            integrals = {"volume": 1, "potential_integral": phi,
                         "kinetic_energy": dot(velocity, velocity)/2}
            if manufactured:
                shifted = exact - reference_mean(cavity)
                integrals.update(gradient_error_sq=dot(velocity-exact_velocity, velocity-exact_velocity),
                                 reference_gradient_sq=dot(exact_velocity, exact_velocity),
                                 potential_error_sq=(phi-shifted)**2,
                                 reference_potential_sq=shifted**2)
            equations += IntegralObservables(**integrals)
            normal_flow = FlowExpression()
            mask = AnnulusMask()
            for boundary in ["surface", "wall", "bottom", "axis"]:
                if manufactured:
                    rb, zb = var(["coordinate_x", "coordinate_y"])
                    d = square_root(rb*rb + (zb-1)**2)
                    prescribed = dot(vector(-rb, 1-zb)/d**3, var("normal"))
                else:
                    prescribed = normal_flow(var("coordinate_x")) if boundary == "surface" else 0
                bulk_gradient = grad(var("phi", domain=".."))
                equations += (NeumannBC(phi=-prescribed)
                              + IntegralObservables(prescribed_flux=prescribed,
                                                    recovered_flux=dot(bulk_gradient, var("normal")),
                                                    flux_error_sq=(dot(bulk_gradient, var("normal"))-prescribed)**2,
                                                    prescribed_flux_sq=prescribed**2)) @ boundary
                if boundary == "surface":
                    r_surface, z_surface = var(["coordinate_x", "coordinate_y"])
                    window = mask(r_surface, z_surface)
                    un = dot(bulk_gradient, var("normal"))
                    equations += (TextFileOutput()
                                  + IntegralObservables(annular_area=window,
                                                        annular_normal_sq=window*un**2,
                                                        annular_tangent_sq=window*(dot(bulk_gradient, bulk_gradient)-un**2),
                                                        annular_phi_integral=window*var("phi"),
                                                        annular_phi_sq=window*var("phi")**2)) @ boundary
            self.add_equations(equations @ "liquid")

    with InitialFlowProblem() as problem:
        problem.set_output_directory(str(output))
        problem.solve()
        problem.output()
        mesh = problem.get_mesh("liquid")
        names = ["volume", "potential_integral", "kinetic_energy"]
        if manufactured:
            names += ["gradient_error_sq", "reference_gradient_sq",
                      "potential_error_sq", "reference_potential_sq"]
        values = {name: float(mesh.evaluate_observable(name)) for name in names}
        boundaries = {name: {quantity: float(problem.get_mesh("liquid/"+name).evaluate_observable(quantity))
                             for quantity in ["prescribed_flux", "recovered_flux",
                                              "flux_error_sq", "prescribed_flux_sq"]}
                      for name in ["surface", "wall", "bottom", "axis"]}
        surface = problem.get_mesh("liquid/surface")
        annular = {name: float(surface.evaluate_observable(name)) for name in
                   ["annular_area", "annular_normal_sq", "annular_tangent_sq",
                    "annular_phi_integral", "annular_phi_sq"]}
        return {"status": "reached_stop", "model": "stationary_initial_potential",
                "manufactured": manufactured, "degrees_of_freedom": problem.ndof(),
                "integrals": values, "boundaries": boundaries, "annular_integrals": annular,
                "annular_window": {"distance_bounds": [0.15, 0.75],
                                   "origin_z": cavity.virtual_apex_z if cavity.virtual_apex_z is not None else -cavity.depth,
                                   "status": "resolved_area" if annular["annular_area"] > 0 else "empty"},
                "mesh_size": mesh_size, "apex_size": apex_size,
                "flow": {"kind": flow.kind, "flux": flow.flux,
                         "core_length": flow.core_length, "reference_degree": flow.degree,
                         "patch_integral": flow.patch_integral,
                         "compensation_integral": flow.compensation_integral},
                "mean_potential": values["potential_integral"] / values["volume"]}
