"""A fixed, smooth paraboloid release geometry in capillary units.

The unit radius is the cavity opening; ``aspect_ratio`` is depth/opening radius.
The parabola is retained to three quarters of the opening, then joined to the
flat surrounding surface with a C2 quintic. No incoming velocity is prescribed.
"""

from __future__ import annotations

from dataclasses import dataclass
import math


@dataclass(frozen=True)
class Paraboloid:
    """Dimensionless cavity with a specified rim smoothing and finite container."""

    aspect_ratio: float
    outer_radius: float = 4.0
    bottom_clearance: float = 4.0
    gas_height: float = 4.0

    def __post_init__(self):
        for name in ("aspect_ratio", "outer_radius", "bottom_clearance", "gas_height"):
            value = getattr(self, name)
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                raise ValueError(f"{name} must be finite and positive")
            if not math.isfinite(value) or value <= 0:
                raise ValueError(f"{name} must be finite and positive")
        if self.outer_radius <= 1:
            raise ValueError("outer_radius must exceed the unit cavity opening")

    @property
    def bottom_z(self) -> float:
        return -self.aspect_ratio - self.bottom_clearance

    def profile(self, radius: float) -> tuple[float, float, float]:
        """Return height, radial slope and second radial derivative.

        The factored blend stays nonpositive, including near the flat join.
        Its endpoint values and first two derivatives match the exact parabola.
        """
        if isinstance(radius, bool) or not isinstance(radius, (int, float)):
            raise ValueError("radius must lie in the container")
        if not math.isfinite(radius) or not 0 <= radius <= self.outer_radius:
            raise ValueError("radius must lie in the container")
        a = self.aspect_ratio
        if radius <= 0.75:
            return a * (radius * radius - 1), 2 * a * radius, 2 * a
        if radius >= 1:
            return 0.0, 0.0, 0.0
        s = 4 * (radius - 0.75)
        q = -7 / 16 - 15 / 16 * s - 23 / 16 * s * s
        dq = -15 / 16 - 23 / 8 * s
        ddq = -23 / 8
        t = 1 - s
        height = t**3 * q
        slope = -3 * t**2 * q + t**3 * dq
        curvature = 6 * t * q - 6 * t**2 * dq + t**3 * ddq
        return a * height, 4 * a * slope, 16 * a * curvature

    def height(self, radius: float) -> float:
        return self.profile(radius)[0]


def capillary_parameters(oh: float, bo: float, *, density_ratio: float = 0.001,
                         viscosity_ratio: float = 0.018) -> dict:
    """Map dimensionless controls to fixed-ratio, two-fluid material coefficients."""
    for name, value in (("Oh", oh), ("Bo", bo), ("density_ratio", density_ratio),
                        ("viscosity_ratio", viscosity_ratio)):
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            raise ValueError(f"{name} must be a finite number")
        if not math.isfinite(value) or value < 0 or (name != "Bo" and value == 0):
            raise ValueError(f"{name} must be {'nonnegative' if name == 'Bo' else 'positive'}")
    return {"liquid_density": 1.0, "liquid_viscosity": oh,
            "gas_density": density_ratio, "gas_viscosity": viscosity_ratio * oh,
            "surface_tension": 1.0, "gravity_rz": (0.0, -bo)}
