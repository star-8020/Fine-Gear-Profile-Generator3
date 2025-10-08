"""DXF export helpers that only rely on LINE, SPLINE, CIRCLE, and ARC entities."""
from __future__ import annotations

import math
from pathlib import Path
from typing import Sequence

try:  # Optional dependency, only required when DXF export is used.
    import ezdxf  # type: ignore

    _HAS_EZDXF = True
except ImportError:  # pragma: no cover - optional dependency
    ezdxf = None  # type: ignore
    _HAS_EZDXF = False

from gear_core import GearCurves, GearParameters, OutputSettings, _IntermediateResults


def _transform_points(
    points: tuple[Sequence[float], Sequence[float]],
    rotation: float,
    dx: float,
    dy: float,
) -> list[tuple[float, float]]:
    cos_r = math.cos(rotation)
    sin_r = math.sin(rotation)
    xs, ys = points
    transformed: list[tuple[float, float]] = []
    for x_val, y_val in zip(xs, ys):
        x_rot = cos_r * x_val - sin_r * y_val
        y_rot = sin_r * x_val + cos_r * y_val
        transformed.append((x_rot + dx, y_rot + dy))
    return transformed


def _transform_point(
    point: tuple[float, float], rotation: float, dx: float, dy: float
) -> tuple[float, float]:
    cos_r = math.cos(rotation)
    sin_r = math.sin(rotation)
    x_val, y_val = point
    x_rot = cos_r * x_val - sin_r * y_val
    y_rot = sin_r * x_val + cos_r * y_val
    return x_rot + dx, y_rot + dy


def _dedupe(points: list[tuple[float, float]]) -> list[tuple[float, float]]:
    filtered: list[tuple[float, float]] = []
    prev: tuple[float, float] | None = None
    for x_val, y_val in points:
        current = (x_val, y_val)
        if prev is None or (
            abs(current[0] - prev[0]) > 1e-9 or abs(current[1] - prev[1]) > 1e-9
        ):
            filtered.append(current)
            prev = current
    return filtered


def _add_arc(
    msp,
    points: list[tuple[float, float]],
    center: tuple[float, float],
    radius: float,
) -> None:
    if len(points) < 2:
        return
    cx, cy = center
    angles: list[float] = []
    for px, py in points:
        angles.append(math.degrees(math.atan2(py - cy, px - cx)))
    if not angles:
        return
    unwrapped = [angles[0]]
    for angle in angles[1:]:
        candidate = angle
        while candidate - unwrapped[-1] <= -180:
            candidate += 360
        while candidate - unwrapped[-1] > 180:
            candidate -= 360
        unwrapped.append(candidate)
    start_angle = unwrapped[0]
    end_angle = unwrapped[-1]
    is_ccw = end_angle >= start_angle
    start_norm = start_angle % 360
    end_norm = end_angle % 360
    msp.add_arc(center, radius, start_norm, end_norm, is_counter_clockwise=is_ccw)


def export_to_dxf(
    curves: GearCurves,
    intermediate: _IntermediateResults,
    parameters: GearParameters,
    settings: OutputSettings,
    output_path: Path,
) -> Path:
    """Serialise the gear profile into a DXF file."""

    if not _HAS_EZDXF:
        raise RuntimeError("ezdxf is not installed. Install it to enable DXF export.")

    doc = ezdxf.new("R2000")
    msp = doc.modelspace()

    for tooth_index in range(len(curves.tooth_polygon_x)):
        rotation = tooth_index * curves.pitch_angle * curves.handedness
        for component in curves.base_tooth_components:
            transformed_points = _dedupe(
                _transform_points(
                    (component.x, component.y),
                    rotation,
                    settings.center_x,
                    settings.center_y,
                )
            )
            if component.kind == "arc" and component.center is not None and component.radius:
                center = _transform_point(
                    component.center, rotation, settings.center_x, settings.center_y
                )
                _add_arc(msp, transformed_points, center, component.radius)
            elif component.kind == "spline":
                if len(transformed_points) >= 2:
                    msp.add_spline(fit_points=transformed_points)
            else:
                for start, end in zip(transformed_points, transformed_points[1:]):
                    msp.add_line(start, end)

    module, teeth, pressure_angle, offset_factor, backlash_factor, addendum_factor, dedendum_factor, hob_edge_radius_factor, tooth_edge_radius_factor = parameters.as_tuple()
    alpha = math.radians(pressure_angle)
    base_dia = module * teeth * math.cos(alpha)
    pitch_dia = module * teeth
    offset_dia = 2 * module * (teeth / 2 + offset_factor)
    root_dia = 2 * module * (teeth / 2 + offset_factor - dedendum_factor)
    outer_dia = 2 * module * (teeth / 2 + offset_factor + addendum_factor)

    for diameter in (base_dia, pitch_dia, offset_dia, root_dia, outer_dia):
        msp.add_circle((settings.center_x, settings.center_y), radius=diameter / 2)

    doc.saveas(output_path)
    return output_path
