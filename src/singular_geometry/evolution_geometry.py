"""Sample quadratic geometry and the direct potential gradient during graph evolution."""

from collections import defaultdict
import math

import numpy as np


def basis_derivative(x, y):
    bary = np.array([1-x-y, x, y])
    derivative = np.array([[-1., -1.], [1., 0.], [0., 1.]])
    return np.vstack([(4*bary[i]-1)*derivative[i] for i in range(3)] +
                     [4*(bary[a]*derivative[b]+bary[b]*derivative[a])
                      for a, b in ((0, 1), (1, 2), (2, 0))])


def edge_reference(edge, t):
    return (((t+1)/2, 0.), ((1-t)/2, (1+t)/2), (0., (1-t)/2))[edge]


def quadratic_signature(cells):
    """Orientation-independent incidence, preserving which midpoint belongs to each edge."""
    return sorted((tuple(sorted(int(i) for i in cell[:3])),
                   tuple(sorted((min(int(cell[a]), int(cell[b])),
                                 max(int(cell[a]), int(cell[b])), int(cell[m]))
                                for a, b, m in ((0, 1, 3), (1, 2, 4), (2, 0, 5)))))
                  for cell in cells)


class QuadraticGeometry:
    """Record initial topology, then check Jacobians and sampled boundary gradients.

    Maxima and determinant minima are sampled diagnostics, not continuum bounds.
    The scalar potential is differentiated on each bulk triangle, not recovered
    from averaged nodal velocity arrays.
    """

    samples = ((0., 0.), (1., 0.), (0., 1.), (.5, 0.), (.5, .5), (0., .5), (1/3, 1/3))

    def __init__(self, points, cells, *, radius, bottom):
        self.points = np.asarray(points, dtype=float).copy()
        self.cells = np.asarray(cells, dtype=int).copy()
        self.radius, self.bottom = radius, bottom
        if (self.points.ndim != 2 or self.points.shape[1] != 2 or self.cells.ndim != 2
                or self.cells.shape[1] != 6 or not np.all(np.isfinite(self.points))):
            raise ValueError("quadratic geometry requires finite 2d points and triangle6 cells")
        self.reference_determinants = self.determinants(self.points)
        signs = np.sign(self.reference_determinants)
        if np.any(signs == 0) or np.any(signs != signs[0, 0]):
            raise ValueError("initial quadratic mesh is folded or singular")
        occurrences = defaultdict(list)
        for number, triangle in enumerate(self.cells):
            for edge, (a, b, middle) in enumerate(((0, 1, 3), (1, 2, 4), (2, 0, 5))):
                key = tuple(sorted((int(triangle[a]), int(triangle[b]))))
                occurrences[key].append((number, edge, (triangle[a], triangle[b], triangle[middle])))
        self.surface, self.axis = [], []
        tolerance = 1e-10*max(1., radius, abs(bottom))
        for entries in occurrences.values():
            if len(entries) > 2:
                raise ValueError("nonmanifold quadratic mesh")
            if len(entries) == 2:
                if entries[0][2][2] != entries[1][2][2]:
                    raise ValueError("nonconforming quadratic midpoint")
                continue
            number, edge, ids = entries[0]
            coords = self.points[list(ids)]
            if np.max(np.abs(coords[:, 0])) <= tolerance:
                self.axis.append((number, edge, ids))
            elif (np.max(np.abs(coords[:, 0]-radius)) > tolerance and
                  np.max(np.abs(coords[:, 1]-bottom)) > tolerance):
                self.surface.append((number, edge, ids))
        if not self.surface or not self.axis:
            raise ValueError("surface or axis boundary absent")
        self.surface_nodes = np.array(sorted({int(i) for _, _, ids in self.surface for i in ids},
                                            key=lambda i: self.points[i, 0]))

    def determinants(self, points):
        coords = np.asarray(points)[self.cells]
        return np.array([np.linalg.det(np.einsum("eic,ij->ecj", coords, basis_derivative(x, y)))
                         for x, y in self.samples])

    def measure(self, points, potential):
        points = np.asarray(points, dtype=float)
        potential = np.asarray(potential, dtype=float).reshape(-1)
        if (points.shape != self.points.shape or len(potential) != len(points)
                or not np.all(np.isfinite(points)) or not np.all(np.isfinite(potential))):
            raise ValueError("nonfinite or changed mesh/field dimensions")
        if np.max(np.abs(points[:, 0]-self.points[:, 0])) > 1e-10*max(1., self.radius):
            raise ValueError("fixed radial mesh moved")
        ratios = self.determinants(points)/self.reference_determinants
        minimum_ratio = float(np.min(ratios))
        if minimum_ratio <= 0:
            raise ValueError("quadratic element inverted")
        surface_nz, surface_speed, minimum_spacing = 1., 0., math.inf
        axis_ur, axis_uz = 0., 0.
        apex_edge = None
        nodes, weights = np.polynomial.legendre.leggauss(5)
        tests = (-1., 0., 1., *nodes)
        for label, edges in (("surface", self.surface), ("axis", self.axis)):
            for number, edge, ids in edges:
                triangle = self.cells[number]
                coords = points[triangle]
                field = potential[triangle]
                edge_points = points[list(ids)]
                quadratic = (edge_points[0]+edge_points[1])/2-edge_points[2]
                linear = (edge_points[1]-edge_points[0])/2
                length = sum(float(weight*np.linalg.norm(linear+2*t*quadratic))
                             for t, weight in zip(nodes, weights))
                if label == "surface":
                    minimum_spacing = min(minimum_spacing, length)
                    if min(edge_points[:, 0]) < 1e-10:
                        apex_edge = length
                for t in tests:
                    derivative = basis_derivative(*edge_reference(edge, t))
                    gradient = np.linalg.solve((coords.T @ derivative).T, field @ derivative)
                    if label == "axis":
                        axis_ur = max(axis_ur, abs(float(gradient[0])))
                        axis_uz = max(axis_uz, abs(float(gradient[1])))
                    else:
                        tangent = linear+2*t*quadratic
                        normal_z = abs(tangent[0])/np.linalg.norm(tangent)
                        surface_nz = min(surface_nz, float(normal_z))
                        surface_speed = max(surface_speed, float(np.linalg.norm(gradient)))
        curve = points[self.surface_nodes]
        if np.any(np.diff(curve[:, 0]) <= 0) or apex_edge is None:
            raise ValueError("free surface is not a single radial graph")
        if np.min(curve[:, 1]) <= self.bottom:
            raise ValueError("free surface reached the bottom")
        fit = curve[:min(6, len(curve))]
        scale = float(fit[-1, 0])
        if scale <= 0 or len(fit) < 4:
            raise ValueError("insufficient apex geometry")
        rr = fit[1:, 0]/scale
        coefficient = np.linalg.lstsq(np.column_stack((rr**2, rr**4)),
                                      fit[1:, 1]-fit[0, 1], rcond=None)[0]
        curvature = float(2*coefficient[0]/scale**2)
        apex_radius = 1/abs(curvature) if abs(curvature) > 1e-12 else None
        return {"minimum_relative_jacobian": minimum_ratio,
                "minimum_surface_nz": surface_nz,
                "minimum_surface_spacing": minimum_spacing,
                "maximum_surface_speed": surface_speed,
                "axis_max_abs_ur": axis_ur, "axis_max_abs_uz": axis_uz,
                "axis_velocity_ratio": axis_ur/max(axis_uz, 1e-12),
                "apex_z": float(curve[0, 1]), "apex_second_derivative": curvature,
                "apex_radius": apex_radius, "apex_local_edge": apex_edge,
                "apex_radius_over_local_edge": apex_radius/apex_edge if apex_radius is not None else None}
