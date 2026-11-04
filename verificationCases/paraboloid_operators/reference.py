"""Independent analytic references for the finite two-fluid operator fixtures."""

from dataclasses import dataclass
import math


@dataclass(frozen=True)
class ShearReference:
    rho_l: float = 1.0
    rho_g: float = 0.001
    mu_l: float = 0.1
    mu_g: float = 0.0018
    h_l: float = 1.0
    h_g: float = 1.0

    def __post_init__(self):
        for value in (self.rho_l, self.rho_g, self.mu_l, self.mu_g, self.h_l, self.h_g):
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                raise ValueError("material coefficients and depths must be positive finite numbers")
            if not math.isfinite(value) or value <= 0:
                raise ValueError("material coefficients and depths must be positive finite numbers")

    def traction_residual(self, rate: float) -> float:
        total = 0.0
        for rho, mu, depth in ((self.rho_l, self.mu_l, self.h_l),
                                (self.rho_g, self.mu_g, self.h_g)):
            q = math.sqrt(rate * rho / mu)
            x = q * depth
            total += mu / depth * (1-x*x/3 if x < 1e-6 else x/math.tan(x))
        return total

    def decay_rate(self) -> float:
        """Bracket the first root below both first sine poles, then bisect."""
        lo = 0.0
        pole = min(self.mu_l / self.rho_l * (math.pi / self.h_l)**2,
                   self.mu_g / self.rho_g * (math.pi / self.h_g)**2)
        hi = pole * (1-1e-12)
        if not (self.traction_residual(lo) > 0 > self.traction_residual(hi)):
            raise ValueError("first shear eigenvalue is not independently bracketed")
        for _ in range(100):
            middle = (lo+hi)/2
            if self.traction_residual(middle) > 0:
                lo = middle
            else:
                hi = middle
        return (lo+hi)/2

    def velocity(self, z: float, time: float, *, phase: str, rate: float) -> float:
        if phase == "liquid" and -self.h_l <= z <= 0:
            q = math.sqrt(rate*self.rho_l/self.mu_l)
            profile = math.sin(q*(z+self.h_l))/math.sin(q*self.h_l)
        elif phase == "gas" and 0 <= z <= self.h_g:
            q = math.sqrt(rate*self.rho_g/self.mu_g)
            profile = math.sin(q*(self.h_g-z))/math.sin(q*self.h_g)
        else:
            raise ValueError("coordinate lies outside the named phase")
        return profile*math.exp(-rate*time)


def revolved_polyline_volume(points, *, reservoir_height=None) -> float:
    """Frustum integration of a bottom-axis-to-rim or axis-to-axis chain."""
    if len(points) < 2:
        raise ValueError("interface chain is empty")
    points = [(float(r), float(z)) for r, z in points]
    if any(not math.isfinite(v) for point in points for v in point):
        raise ValueError("nonfinite polyline")
    if any(r < 0 for r, _ in points):
        raise ValueError("negative radius")
    if points[0][1] > points[-1][1]:
        points.reverse()
    if abs(points[0][0]) > 1e-8:
        raise ValueError("chain must start on the axis")
    if points[-1][0] > 1e-8:
        if reservoir_height is None or reservoir_height <= points[-1][1]:
            raise ValueError("anchored chain needs its upper reservoir closure")
        points.extend([(points[-1][0], reservoir_height), (0.0, reservoir_height)])
    volume = math.pi/3*math.fsum((z1-z0)*(r0*r0+r0*r1+r1*r1)
        for (r0, z0), (r1, z1) in zip(points, points[1:]))
    if volume <= 0 or not math.isfinite(volume):
        raise ValueError("nonpositive revolved volume")
    return volume


def reservoir_neck_profile(neck=0.03):
    """A prescribed axis-to-fixed gas ligament, adapted from the pinned reservoir test.

    The original recipe is in pyoomph's GPL-3.0-or-later
    ``tests/test_axisymm_reservoir_closure.py::_ligament_with_neck``.
    """
    heights = [-4+2*i/140 for i in range(140)] + [-2+2*i/120 for i in range(121)]
    points = []
    for z in heights:
        sphere = math.sqrt(max(0.0, 0.64-(z+3.2)**2))
        r = sphere if z <= -2.7 else max(sphere, neck)
        if z > -2:
            r = neck+(1-neck)*math.sqrt(max(0.0, min(1.0, (z+2)/2)))
        points.append((r, z))
    points[0] = (0.0, -4.0)
    return points
