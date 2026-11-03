"""Finite axisymmetric cavity geometry and independently specified normal-flow controls."""

from __future__ import annotations

from bisect import bisect_right
from dataclasses import dataclass
import math


def smoothstep(value: float) -> float:
    if value <= 0:
        return 0.0
    if value >= 1:
        return 1.0
    return value**3 * (10 + value * (-15 + 6 * value))


def smoothstep_derivative(value: float) -> float:
    return 30 * value**2 * (1 - value)**2 if 0 < value < 1 else 0.0


def integrate(function, lower: float, upper: float, panels: int = 1024) -> float:
    """Composite Simpson integral, independently refinable from the finite-element mesh."""
    if panels < 2 or panels % 2:
        raise ValueError("quadrature panels must be positive and even")
    step = (upper - lower) / panels
    values = [function(lower + index * step) for index in range(panels + 1)]
    return step / 3 * (values[0] + values[-1] + 4 * sum(values[1:-1:2])
                       + 2 * sum(values[2:-1:2]))


def legendre_degree(degree: float, argument: float) -> float:
    """Evaluate P_degree on (-1, 1] using its convergent hypergeometric series."""
    if not -1 < argument <= 1:
        raise ValueError("Legendre argument must be in (-1, 1]")
    term = total = 1.0
    z = (1 - argument) / 2
    for index in range(1, 100000):
        term *= ((index - 1 - degree) * (index + degree) / index**2) * z
        total += term
        if abs(term) < 2e-15 * max(1.0, abs(total)):
            return total
    raise ValueError("reference cone degree series did not converge; angle is too small for this evaluator")


def cone_degree(beta0_deg: float) -> float:
    """Lowest cone degree in (0, 1) for an acute gas-cone semiangle."""
    if not math.isfinite(beta0_deg) or not 0 < beta0_deg < 90:
        raise ValueError("initial cone semiangle must lie in (0, 90) degrees")
    argument = -math.cos(math.radians(beta0_deg))
    lower, upper = 0.0, 1.0
    for _ in range(52):
        middle = (lower + upper) / 2
        if legendre_degree(middle, argument) > 0:
            lower = middle
        else:
            upper = middle
    return (lower + upper) / 2


@dataclass(frozen=True)
class Cavity:
    kind: str
    depth: float
    width: float
    closure_width: float
    rounding: float
    beta0_deg: float = 35.0
    domain_radius: float = 5.0
    bottom_z: float = -6.0

    def __post_init__(self) -> None:
        if self.kind not in {"cone", "paraboloid"}:
            raise ValueError("cavity kind must be cone or paraboloid")
        values = [self.depth, self.width, self.closure_width, self.rounding,
                  self.domain_radius, self.bottom_z, self.beta0_deg]
        if not all(math.isfinite(v) for v in values):
            raise ValueError("geometry values must be finite")
        if min(self.depth, self.width, self.closure_width, self.rounding) <= 0:
            raise ValueError("depth, width, closure width and rounding must be positive")
        if not 0 < self.beta0_deg < 90:
            raise ValueError("beta0_deg must lie in (0, 90)")
        if self.domain_radius <= self.width + self.closure_width:
            raise ValueError("outer radius must exceed the closure radius")
        if self.bottom_z >= -self.depth:
            raise ValueError("liquid bottom must lie strictly below the cavity bottom")
        if self.inner_height(self.width + self.closure_width) >= 0:
            raise ValueError("inner profile must remain below the flat level throughout the join")

    @property
    def cotangent(self) -> float:
        return 1 / math.tan(math.radians(self.beta0_deg))

    @property
    def apex_radius(self) -> float:
        return self.rounding / self.cotangent if self.kind == "cone" else self.rounding

    @property
    def virtual_apex_z(self) -> float | None:
        return -self.depth - self.rounding * self.cotangent if self.kind == "cone" else None

    def inner_height(self, radius: float) -> float:
        if self.kind == "paraboloid":
            return -self.depth + radius**2 / (2 * self.rounding)
        return -self.depth + self.cotangent * (math.hypot(radius, self.rounding) - self.rounding)

    def inner_slope(self, radius: float) -> float:
        if self.kind == "paraboloid":
            return radius / self.rounding
        return self.cotangent * radius / math.hypot(radius, self.rounding)

    def height(self, radius: float) -> float:
        if not 0 <= radius <= self.domain_radius:
            raise ValueError("radius outside the liquid meridian")
        if radius <= self.width:
            return self.inner_height(radius)
        blend = smoothstep((radius - self.width) / self.closure_width)
        return (1 - blend) * self.inner_height(radius)

    def slope(self, radius: float) -> float:
        if radius <= self.width:
            return self.inner_slope(radius)
        if radius >= self.width + self.closure_width:
            return 0.0
        xi = (radius - self.width) / self.closure_width
        return ((1 - smoothstep(xi)) * self.inner_slope(radius)
                - smoothstep_derivative(xi) * self.inner_height(radius) / self.closure_width)

    def surface_measure(self, radius: float) -> float:
        return 2 * math.pi * radius * math.hypot(1, self.slope(radius))


class SurfaceArclength:
    """Monotone radial/arclength map on a fixed geometry, independent of the FEM mesh."""

    def __init__(self, cavity: Cavity, panels: int = 8192):
        if panels < 2:
            raise ValueError("arclength map needs at least two panels")
        self.radius = [cavity.domain_radius * index / panels for index in range(panels + 1)]
        self.length = [0.0]
        for left, right in zip(self.radius, self.radius[1:]):
            dl = (right - left) / 2 * (math.hypot(1, cavity.slope(left))
                                     + math.hypot(1, cavity.slope(right)))
            self.length.append(self.length[-1] + dl)

    @staticmethod
    def interpolate(value: float, xs: list[float], ys: list[float]) -> float:
        if not xs[0] <= value <= xs[-1]:
            raise ValueError("value outside the arclength map")
        index = min(len(xs) - 2, max(0, bisect_right(xs, value) - 1))
        weight = (value - xs[index]) / (xs[index + 1] - xs[index])
        return ys[index] * (1 - weight) + ys[index + 1] * weight

    def __call__(self, radius: float) -> float:
        return self.interpolate(radius, self.radius, self.length)

    def inverse(self, length: float) -> float:
        return self.interpolate(length, self.length, self.radius)


class NormalFlow:
    """Compatible flux profiles, with the flow-core length independent of geometric rounding."""

    def __init__(self, cavity: Cavity, kind: str, *, flux: float = 1.0,
                 core_length: float = 0.02, reference_beta_deg: float = 35.0,
                 arclength_bounds: tuple[float, float] = (0.0, 1.0),
                 compensation_radii: tuple[float, float] = (2.0, 4.0),
                 quadrature_panels: int = 2048, map_panels: int = 8192):
        if kind not in {"cone_mode", "line_sink"}:
            raise ValueError("flow kind must be cone_mode or line_sink")
        values = [flux, core_length, reference_beta_deg, *arclength_bounds, *compensation_radii]
        if not all(math.isfinite(value) for value in values) or flux <= 0 or core_length <= 0:
            raise ValueError("flow controls must be finite with positive flux and core length")
        s0, s1 = arclength_bounds
        r0, r1 = compensation_radii
        if not s0 == 0 < s1 or not cavity.width + cavity.closure_width < r0 < r1 < cavity.domain_radius:
            raise ValueError("flow patches must be ordered, disjoint and inside the domain")
        self.cavity, self.kind, self.flux = cavity, kind, flux
        self.core_length, self.s_bounds, self.c_bounds = core_length, arclength_bounds, compensation_radii
        self.degree = cone_degree(reference_beta_deg)
        self.arclength = SurfaceArclength(cavity, map_panels)
        if s1 >= self.arclength(cavity.width):
            raise ValueError("cavity-flux patch must lie inside the unblended inner profile")
        self.patch_radii = (self.arclength.inverse(s0), self.arclength.inverse(s1))
        self.patch_integral = integrate(lambda r: self.cavity_profile(r) * cavity.surface_measure(r),
                                        *self.patch_radii, quadrature_panels)
        self.compensation_integral = integrate(lambda r: self.compensation_profile(r) * cavity.surface_measure(r),
                                               r0, r1, quadrature_panels)
        if min(self.patch_integral, self.compensation_integral) <= 0:
            raise ValueError("flow patches must have positive measure")

    def cavity_profile(self, radius: float) -> float:
        s = self.arclength(radius)
        fraction = (s - self.s_bounds[0]) / (self.s_bounds[1] - self.s_bounds[0])
        if not 0 <= fraction < 1:
            return 0.0
        exponent = (self.degree - 1) / 2 if self.kind == "cone_mode" else -0.5
        return (1 - smoothstep((fraction - 0.8) / 0.2)) * (s * s + self.core_length**2)**exponent

    def compensation_profile(self, radius: float) -> float:
        fraction = (radius - self.c_bounds[0]) / (self.c_bounds[1] - self.c_bounds[0])
        return ((radius - self.c_bounds[0]) * (self.c_bounds[1] - radius))**3 if 0 < fraction < 1 else 0.0

    def __call__(self, radius: float) -> float:
        return self.flux * (self.cavity_profile(radius) / self.patch_integral
                            - self.compensation_profile(radius) / self.compensation_integral)
