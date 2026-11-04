"""Conservative observations of an axisymmetric cavity before neck closure.

An interior neck is a precursor, never confirmation of an entrapped bubble.
Input polylines run from the original bottom axis contact to the fixed outer
contact. Edge lengths describe physical mesh elements, not plotting samples.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
import math
from collections.abc import Sequence


def _finite(value, name: str, *, positive: bool = False) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be a finite number")
    if not math.isfinite(value) or (positive and value <= 0):
        raise ValueError(f"{name} must be {'positive and ' if positive else ''}finite")
    return float(value)


@dataclass(frozen=True)
class NeckObservation:
    """A local radial waist with gas volume between it and the bottom contact."""

    index: int
    radius: float
    height: float
    local_element_length: float
    radius_over_element: float
    gas_volume_below: float
    resolved: bool


class AmbiguousNeckPartition(ValueError):
    """A radial waist cannot partition lower gas from an overhanging interface."""

    def __init__(self, points, element_lengths, candidate_index):
        super().__init__("neck plane does not isolate the lower gas region")
        self.interface_points = points
        self.element_lengths = element_lengths
        self.candidate_index = candidate_index


def cavity_necks(points: Sequence[Sequence[float]], element_lengths: Sequence[float],
                 *, axis_tolerance: float = 1e-9,
                 minimum_elements_per_radius: float = 8.0) -> list[NeckObservation]:
    """Find strict interior radial minima on a simple, bottom-to-rim polyline.

    Consecutive equal radii form one waist, represented at its middle sample.
    Every sample carries its enclosing element's full arclength; subdividing
    an element for observation must not increase the reported resolution.
    A nonmonotone lower gas region that crosses the neck plane is refused as
    an ambiguous volume partition. The caller must retain it as unresolved.
    """
    tol = _finite(axis_tolerance, "axis_tolerance", positive=True)
    resolution = _finite(minimum_elements_per_radius, "minimum_elements_per_radius",
                         positive=True)
    if len(points) < 3 or len(points) != len(element_lengths):
        raise ValueError("require at least three ordered points and one element length per point")
    coords = []
    for point in points:
        if len(point) != 2:
            raise ValueError("points must have coordinate order (r,z)")
        r, z = (_finite(point[0], "radius"), _finite(point[1], "height"))
        if r < 0:
            raise ValueError("negative radius")
        coords.append((r, z))
    lengths = [_finite(h, "element length", positive=True) for h in element_lengths]
    if coords[0][0] > tol or coords[-1][0] <= tol:
        raise ValueError("require a bottom axis endpoint followed by an off-axis outer endpoint")
    if any(r <= tol for r, _ in coords[1:]):
        raise ValueError("an additional axis contact requires topology analysis")
    for (r0, z0), (r1, z1) in zip(coords, coords[1:]):
        if r0 == r1 and z0 == z1:
            raise ValueError("duplicate consecutive interface point")

    observations = []
    i = 1
    while i < len(coords) - 1:
        end = i
        r = coords[i][0]
        while end + 1 < len(coords) and coords[end + 1][0] == r:
            end += 1
        if end < len(coords) - 1 and r < coords[i - 1][0] and r < coords[end + 1][0]:
            middle = (i + end) // 2
            z = coords[middle][1]
            prefix = coords[:middle + 1]
            if any(pz > z + tol for _, pz in prefix):
                raise AmbiguousNeckPartition(coords, lengths, middle)
            # Exact volume of the solid obtained by revolving each straight segment.
            volume = math.pi / 3 * math.fsum(
                (z1 - z0) * (r0*r0 + r0*r1 + r1*r1)
                for (r0, z0), (r1, z1) in zip(prefix, prefix[1:]))
            if not math.isfinite(volume) or volume <= 0:
                raise ValueError("nonpositive or nonfinite lower gas volume")
            h = max(lengths[max(0, i - 1):min(len(lengths), end + 2)])
            ratio = r / h
            observations.append(NeckObservation(middle, r, z, h, ratio, volume,
                                                ratio >= resolution))
        i = end + 1
    return observations


def observation_record(necks: Sequence[NeckObservation]) -> dict:
    """Serialisable precursor evidence that never asserts bubble entrapment."""
    return {"classification": "unresolved_neck_candidate" if necks else "no_neck_observed",
            "entrainment_confirmed": False,
            "necks": [asdict(neck) for neck in necks]}


def quadratic_detached_volume(points: Sequence[Sequence[float]], *, axis_tolerance=1e-9) -> float:
    """Integrate the current quadratic axis-to-axis interface, excluding reservoirs.

    Consecutive triples are endpoint, midpoint, endpoint. Three-point Gaussian
    quadrature integrates ``pi*r(t)^2*z'(t)`` exactly for a quadratic line.
    """
    axis_tolerance = _finite(axis_tolerance, "axis_tolerance", positive=True)
    if len(points) < 3 or len(points) % 2 != 1:
        raise ValueError("detached quadratic chain needs complete line elements")
    coords = [(_finite(p[0], "radius"), _finite(p[1], "height")) for p in points]
    if (any(r < -axis_tolerance for r, _ in coords)
            or abs(coords[0][0]) > axis_tolerance or abs(coords[-1][0]) > axis_tolerance):
        raise ValueError("detached chain must close on the axis at both ends")
    if coords[0][1] > coords[-1][1]:
        coords.reverse()
    terms = []
    for i in range(0, len(coords)-2, 2):
        first, middle, last = coords[i:i+3]
        ar, az = ((first[j]+last[j])/2-middle[j] for j in range(2))
        br, bz = ((last[j]-first[j])/2 for j in range(2))
        for t, weight in ((-math.sqrt(3/5), 5/9), (0.0, 8/9), (math.sqrt(3/5), 5/9)):
            r = middle[0]+br*t+ar*t*t
            if r <= 0:
                raise ValueError("detached quadratic interface crosses the axis")
            terms.append(weight*r*r*(bz+2*az*t))
    volume = math.pi*math.fsum(terms)
    if not math.isfinite(volume) or volume <= 0:
        raise ValueError("nonpositive detached gas volume")
    return volume


def classify_window(*, reached_declared_end: bool, safety_stop: bool,
                    topology_verified: bool, detached_gas_volume: float | None) -> str:
    """Classify only a completed window or an independently verified topology event.

    ``topology_verified`` must come from the native topology/transfer gate,
    including positive detached volume and conforming two-phase meshes. This
    function does not create that evidence from a neck or a total gas volume.
    """
    if any(type(v) is not bool for v in (reached_declared_end, safety_stop, topology_verified)):
        raise ValueError("window and topology flags must be booleans")
    if detached_gas_volume is not None:
        volume = _finite(detached_gas_volume, "detached_gas_volume", positive=True)
    else:
        volume = None
    if safety_stop:
        return "unresolved"
    if topology_verified:
        if volume is None:
            raise ValueError("verified entrainment requires a detached gas volume")
        return "entrainment"
    if volume is not None:
        return "unresolved"
    return "no_entrainment_in_observation_window" if reached_declared_end else "unresolved"
