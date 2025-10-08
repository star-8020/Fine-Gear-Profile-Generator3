"""Datamodels used by the Fine Gear Profile Generator."""
from __future__ import annotations

import importlib
import json
import math
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

try:  # Optional dependency used for preview images.
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    _HAS_MATPLOTLIB = True
except ImportError:  # pragma: no cover - optional dependency
    matplotlib = None  # type: ignore
    plt = None  # type: ignore
    _HAS_MATPLOTLIB = False


@dataclass(frozen=True)
class GearToothComponent:
    """Description of a segment that forms a single gear tooth profile."""

    name: str
    kind: str
    x: Sequence[float]
    y: Sequence[float]
    center: Optional[tuple[float, float]] = None
    radius: Optional[float] = None


@dataclass(frozen=True)
class GearParameters:
    """Input parameters that describe a spur gear profile."""

    module: float
    teeth: int
    pressure_angle: float
    offset_factor: float
    backlash_factor: float
    addendum_factor: float
    dedendum_factor: float
    hob_edge_radius_factor: float
    tooth_edge_radius_factor: float

    def as_tuple(self) -> tuple[float, ...]:
        """Return a tuple representation used by the legacy numerical routines."""

        return (
            self.module,
            float(self.teeth),
            self.pressure_angle,
            self.offset_factor,
            self.backlash_factor,
            self.addendum_factor,
            self.dedendum_factor,
            self.hob_edge_radius_factor,
            self.tooth_edge_radius_factor,
        )


@dataclass(frozen=True)
class OutputSettings:
    """Settings that control the resolution and exported artefacts."""

    center_x: float = 0.0
    center_y: float = 0.0
    circle_segments: int = 360
    involute_segments: int = 15
    edge_round_segments: int = 15
    root_round_segments: int = 15
    outer_arc_segments: int = 5
    root_arc_segments: int = 5
    tooth_zoom_scale: float = 0.7
    working_directory: str = "./Result/"

    def as_tuple(self) -> tuple[float, ...]:
        """Return a tuple representation used by the numerical routines."""

        return (
            self.center_x,
            self.center_y,
            self.circle_segments,
            self.involute_segments,
            self.edge_round_segments,
            self.root_round_segments,
            self.outer_arc_segments,
            self.root_arc_segments,
            self.tooth_zoom_scale,
            self.working_directory,
        )


@dataclass(frozen=True)
class GearCurves:
    """Container for the generated XY coordinates of the gear profile."""

    tooth_polygon_x: Sequence[float]
    tooth_polygon_y: Sequence[float]
    base_circle: tuple[Sequence[float], Sequence[float]]
    pitch_circle: tuple[Sequence[float], Sequence[float]]
    offset_circle: tuple[Sequence[float], Sequence[float]]
    outer_circle: tuple[Sequence[float], Sequence[float]]
    root_circle: tuple[Sequence[float], Sequence[float]]
    base_tooth_components: Sequence[GearToothComponent]
    align_angle: float
    pitch_angle: float
    handedness: int


@dataclass(frozen=True)
class GearFigureHandles:
    """Paths to the exported visual artefacts."""

    full_profile_path: Optional[str]
    tooth_profile_path: Optional[str]
"""Numerical routines that compute the involute gear geometry without external deps."""

# The helper routines below are adapted from the original FGPG implementation.


ListFloat = List[float]


def _linspace(start: float, stop: float, num: int) -> ListFloat:
    if num <= 1:
        return [start]
    step = (stop - start) / (num - 1)
    return [start + step * i for i in range(num)]


def _symmetry_y(xx: Sequence[float], yy: Sequence[float]) -> tuple[ListFloat, ListFloat]:
    xx_list = list(xx)[::-1]
    yy_list = [-value for value in list(yy)[::-1]]
    return xx_list, yy_list


@dataclass
class _IntermediateResults:
    alpha0: float
    alpha_m: float
    alpha_is: float
    theta_is: float
    theta_ie: float
    alpha_e: float
    x_e: float
    y_e: float
    x_e0: float
    y_e0: float
    alpha_ts: float
    theta_te: float
    e_factor: float
    pitch_angle: float
    align_angle: float


def _ensure_external_or_internal(params: GearParameters) -> tuple[GearParameters, int]:
    if params.teeth >= 0:
        return params, 1

    mirrored = GearParameters(
        module=params.module,
        teeth=-params.teeth,
        pressure_angle=params.pressure_angle,
        offset_factor=-params.offset_factor,
        backlash_factor=-params.backlash_factor,
        addendum_factor=params.dedendum_factor,
        dedendum_factor=params.addendum_factor,
        hob_edge_radius_factor=params.tooth_edge_radius_factor,
        tooth_edge_radius_factor=params.hob_edge_radius_factor,
    )
    return mirrored, -1


def _parameters(
    module: float,
    teeth: int,
    pressure_angle: float,
    offset_factor: float,
    backlash_factor: float,
    addendum_factor: float,
    dedendum_factor: float,
    hob_edge_radius_factor: float,
    tooth_edge_radius_factor: float,
) -> _IntermediateResults:
    alpha0 = math.radians(pressure_angle)
    alpha_m = math.pi / teeth
    alpha_is = (
        alpha0
        + math.pi / (2 * teeth)
        + backlash_factor / (teeth * math.cos(alpha0))
        - (1 + 2 * offset_factor / teeth) * math.tan(alpha0)
    )
    theta_is = math.tan(alpha0) + (
        2
        * (
            hob_edge_radius_factor * (1 - math.sin(alpha0))
            + offset_factor
            - dedendum_factor
        )
        / (teeth * math.cos(alpha0) * math.sin(alpha0))
    )
    theta_ie = (
        2 * tooth_edge_radius_factor / (teeth * math.cos(alpha0))
        + math.sqrt(
            ((teeth + 2 * (offset_factor + addendum_factor - tooth_edge_radius_factor)) / (teeth * math.cos(alpha0))) ** 2
            - 1
        )
    )
    alpha_e = (
        alpha_is
        + theta_ie
        - math.atan(
            math.sqrt(
                ((teeth + 2 * (offset_factor + addendum_factor - tooth_edge_radius_factor)) / (teeth * math.cos(alpha0))) ** 2
                - 1
            )
        )
    )
    x_e = module * ((teeth / 2) + offset_factor + addendum_factor) * math.cos(alpha_e)
    y_e = module * ((teeth / 2) + offset_factor + addendum_factor) * math.sin(alpha_e)
    x_e0 = module * (teeth / 2 + offset_factor + addendum_factor - tooth_edge_radius_factor) * math.cos(alpha_e)
    y_e0 = module * (teeth / 2 + offset_factor + addendum_factor - tooth_edge_radius_factor) * math.sin(alpha_e)
    alpha_ts = (
        (
            2 * (hob_edge_radius_factor * (1 - math.sin(alpha0)) - dedendum_factor) * math.sin(alpha0)
            + backlash_factor
        )
        / (teeth * math.cos(alpha0))
        - 2 * hob_edge_radius_factor * math.cos(alpha0) / teeth
        + math.pi / (2 * teeth)
    )
    theta_te = (
        2 * hob_edge_radius_factor * math.cos(alpha0) / teeth
        - 2 * (dedendum_factor - offset_factor - hob_edge_radius_factor * (1 - math.sin(alpha0)))
        * math.cos(alpha0)
        / (teeth * math.sin(alpha0))
    )

    if (
        alpha_e > alpha_m
        and alpha_m > alpha_is + theta_ie - math.atan(theta_ie)
    ):
        tooth_edge_radius_factor = (
            (tooth_edge_radius_factor / 2)
            * math.cos(alpha0)
            * (theta_ie - math.sqrt((1 / math.cos(alpha_is + theta_ie - alpha_m)) ** 2 - 1))
        )

    pitch_angle = 2 * math.pi / teeth
    align_angle = math.pi / 2 - math.pi / teeth

    return _IntermediateResults(
        alpha0,
        alpha_m,
        alpha_is,
        theta_is,
        theta_ie,
        alpha_e,
        x_e,
        y_e,
        x_e0,
        y_e0,
        alpha_ts,
        theta_te,
        tooth_edge_radius_factor,
        pitch_angle,
        align_angle,
    )


def _involute_curve(
    module: float,
    teeth: int,
    segments: int,
    theta_is: float,
    theta_ie: float,
    alpha0: float,
    alpha_is: float,
) -> tuple[ListFloat, ListFloat, ListFloat]:
    theta1 = _linspace(theta_is, theta_ie, segments)
    base = 0.5 * module * teeth * math.cos(alpha0)
    x: ListFloat = []
    y: ListFloat = []
    for theta in theta1:
        root = math.sqrt(1 + theta * theta)
        angle = alpha_is + theta - math.atan(theta)
        x.append(base * root * math.cos(angle))
        y.append(base * root * math.sin(angle))
    return x, y, theta1


def _edge_round_curve(
    module: float,
    tooth_edge_radius_factor: float,
    x11: Sequence[float],
    y11: Sequence[float],
    x_e: float,
    y_e: float,
    x_e0: float,
    y_e0: float,
    segments: int,
) -> tuple[ListFloat, ListFloat, ListFloat, float, float]:
    theta3_min = math.atan2(y11[-1] - y_e0, x11[-1] - x_e0)
    theta3_max = math.atan2(y_e - y_e0, x_e - x_e0)
    theta3 = _linspace(theta3_min, theta3_max, segments)
    radius = module * tooth_edge_radius_factor
    x: ListFloat = []
    y: ListFloat = []
    for theta in theta3:
        x.append(radius * math.cos(theta) + x_e0)
        y.append(radius * math.sin(theta) + y_e0)
    return x, y, theta3, theta3_min, theta3_max


def _root_round_curve(
    module: float,
    teeth: int,
    offset_factor: float,
    dedendum_factor: float,
    hob_edge_radius_factor: float,
    backlash_factor: float,
    theta_te: float,
    alpha_ts: float,
    segments: int,
) -> tuple[ListFloat, ListFloat, ListFloat, ListFloat]:
    theta_t = _linspace(0, theta_te, segments)
    theta_s: ListFloat = []
    denominator = module * dedendum_factor - module * offset_factor - module * hob_edge_radius_factor
    for theta in theta_t:
        if (hob_edge_radius_factor != 0) and (dedendum_factor - offset_factor - hob_edge_radius_factor == 0):
            theta_s.append(math.pi / 2)
        elif dedendum_factor - offset_factor - hob_edge_radius_factor != 0:
            theta_s.append(math.atan((module * teeth * theta / 2) / denominator))
        else:
            theta_s.append(0.0)

    x: ListFloat = []
    y: ListFloat = []
    for idx, theta in enumerate(theta_t):
        x.append(
            module
            * (
                (teeth / 2 + offset_factor - dedendum_factor + hob_edge_radius_factor) * math.cos(theta + alpha_ts)
                + (teeth / 2) * theta * math.sin(theta + alpha_ts)
                - hob_edge_radius_factor * math.cos(theta_s[idx] + theta + alpha_ts)
            )
        )
        y.append(
            module
            * (
                (teeth / 2 + offset_factor - dedendum_factor + hob_edge_radius_factor) * math.sin(theta + alpha_ts)
                - (teeth / 2) * theta * math.cos(theta + alpha_ts)
                - hob_edge_radius_factor * math.sin(theta_s[idx] + theta + alpha_ts)
            )
        )
    return x, y, theta_t, theta_s


def _outer_arc(
    module: float,
    teeth: int,
    offset_factor: float,
    addendum_factor: float,
    alpha_e: float,
    alpha_m: float,
    segments: int,
) -> tuple[ListFloat, ListFloat, ListFloat]:
    theta6 = _linspace(alpha_e, alpha_m, segments)
    radius = module * (teeth / 2 + offset_factor + addendum_factor)
    x = [radius * math.cos(theta) for theta in theta6]
    y = [radius * math.sin(theta) for theta in theta6]
    return x, y, theta6


def _root_arc(
    module: float,
    teeth: int,
    offset_factor: float,
    dedendum_factor: float,
    alpha_ts: float,
    segments: int,
) -> tuple[ListFloat, ListFloat, ListFloat]:
    theta7 = _linspace(0, alpha_ts, segments)
    radius = module * (teeth / 2 - dedendum_factor + offset_factor)
    x = [radius * math.cos(theta) for theta in theta7]
    y = [radius * math.sin(theta) for theta in theta7]
    return x, y, theta7


def _combine_tooth(
    x11: Sequence[float],
    y11: Sequence[float],
    x21: Sequence[float],
    y21: Sequence[float],
    x31: Sequence[float],
    y31: Sequence[float],
    x41: Sequence[float],
    y41: Sequence[float],
    x51: Sequence[float],
    y51: Sequence[float],
    x12: Sequence[float],
    y12: Sequence[float],
    x22: Sequence[float],
    y22: Sequence[float],
    x32: Sequence[float],
    y32: Sequence[float],
    x42: Sequence[float],
    y42: Sequence[float],
    x52: Sequence[float],
    y52: Sequence[float],
) -> tuple[ListFloat, ListFloat]:
    x = list(x42) + list(x22)[1:] + list(x12)[1:] + list(x32)[1:] + list(x52) + list(x51)[1:] + list(x31)[1:] + list(x11)[1:] + list(x21)[1:] + list(x41)
    y = list(y42) + list(y22)[1:] + list(y12)[1:] + list(y32)[1:] + list(y52) + list(y51)[1:] + list(y31)[1:] + list(y11)[1:] + list(y21)[1:] + list(y41)
    return x, y


def _circle(diameter: float, segments: int) -> tuple[ListFloat, ListFloat]:
    theta0 = _linspace(0.0, 2 * math.pi, segments)
    x = [(diameter / 2) * math.sin(theta) for theta in theta0]
    y = [(diameter / 2) * math.cos(theta) for theta in theta0]
    return x, y


def _translate(points: tuple[Sequence[float], Sequence[float]], dx: float, dy: float) -> tuple[ListFloat, ListFloat]:
    xs, ys = points
    return [x + dx for x in xs], [y + dy for y in ys]


def _rotate_points(points: tuple[Sequence[float], Sequence[float]], angle: float) -> tuple[ListFloat, ListFloat]:
    cos_a = math.cos(angle)
    sin_a = math.sin(angle)
    xs, ys = points
    return [cos_a * x - sin_a * y for x, y in zip(xs, ys)], [sin_a * x + cos_a * y for x, y in zip(xs, ys)]


def _rotate_point(point: tuple[float, float], angle: float) -> tuple[float, float]:
    cos_a = math.cos(angle)
    sin_a = math.sin(angle)
    x, y = point
    return cos_a * x - sin_a * y, sin_a * x + cos_a * y


def generate_curves(
    params: GearParameters,
    settings: OutputSettings,
) -> tuple[GearCurves, _IntermediateResults]:
    normalised_params, handedness = _ensure_external_or_internal(params)
    module, teeth, pressure_angle, offset_factor, backlash_factor, addendum_factor, dedendum_factor, hob_edge_radius_factor, tooth_edge_radius_factor = normalised_params.as_tuple()

    intermediate = _parameters(
        module,
        int(teeth),
        pressure_angle,
        offset_factor,
        backlash_factor,
        addendum_factor,
        dedendum_factor,
        hob_edge_radius_factor,
        tooth_edge_radius_factor,
    )

    x11, y11, theta1 = _involute_curve(
        module,
        int(teeth),
        settings.involute_segments,
        intermediate.theta_is,
        intermediate.theta_ie,
        intermediate.alpha0,
        intermediate.alpha_is,
    )
    x12, y12 = _symmetry_y(x11, y11)
    x21, y21, theta3, _, _ = _edge_round_curve(
        module,
        intermediate.e_factor,
        x11,
        y11,
        intermediate.x_e,
        intermediate.y_e,
        intermediate.x_e0,
        intermediate.y_e0,
        settings.edge_round_segments,
    )
    x22, y22 = _symmetry_y(x21, y21)
    x31, y31, theta_t, theta_s = _root_round_curve(
        module,
        int(teeth),
        offset_factor,
        dedendum_factor,
        hob_edge_radius_factor,
        backlash_factor,
        intermediate.theta_te,
        intermediate.alpha_ts,
        settings.root_round_segments,
    )
    x32, y32 = _symmetry_y(x31, y31)
    x41, y41, theta6 = _outer_arc(
        module,
        int(teeth),
        offset_factor,
        addendum_factor,
        intermediate.alpha_e,
        intermediate.alpha_m,
        settings.outer_arc_segments,
    )
    x42, y42 = _symmetry_y(x41, y41)
    x51, y51, theta7 = _root_arc(
        module,
        int(teeth),
        offset_factor,
        dedendum_factor,
        intermediate.alpha_ts,
        settings.root_arc_segments,
    )
    x52, y52 = _symmetry_y(x51, y51)

    x1, y1 = _combine_tooth(
        x11,
        y11,
        x21,
        y21,
        x31,
        y31,
        x41,
        y41,
        x51,
        y51,
        x12,
        y12,
        x22,
        y22,
        x32,
        y32,
        x42,
        y42,
        x52,
        y52,
    )

    align_angle = intermediate.align_angle * handedness
    base_x = [math.cos(align_angle) * val_x - math.sin(align_angle) * val_y for val_x, val_y in zip(x1, y1)]
    base_y = [math.sin(align_angle) * val_x + math.cos(align_angle) * val_y for val_x, val_y in zip(x1, y1)]

    tooth_polygon_x: List[ListFloat] = []
    tooth_polygon_y: List[ListFloat] = []

    for i in range(int(teeth)):
        rotation = i * intermediate.pitch_angle * handedness
        cos_r = math.cos(rotation)
        sin_r = math.sin(rotation)
        rotated_x = [cos_r * val_x - sin_r * val_y for val_x, val_y in zip(base_x, base_y)]
        rotated_y = [sin_r * val_x + cos_r * val_y for val_x, val_y in zip(base_x, base_y)]
        translated_x = [val + settings.center_x for val in rotated_x]
        translated_y = [val + settings.center_y for val in rotated_y]
        tooth_polygon_x.append(translated_x)
        tooth_polygon_y.append(translated_y)

    base_dia = module * int(teeth) * math.cos(intermediate.alpha0)
    pitch_dia = module * int(teeth)
    offset_dia = 2 * module * (int(teeth) / 2 + offset_factor)
    outer_dia = 2 * module * (int(teeth) / 2 + offset_factor + addendum_factor)
    root_dia = 2 * module * (int(teeth) / 2 + offset_factor - dedendum_factor)

    base_circle = _translate(_circle(base_dia, settings.circle_segments), settings.center_x, settings.center_y)
    pitch_circle = _translate(_circle(pitch_dia, settings.circle_segments), settings.center_x, settings.center_y)
    offset_circle = _translate(_circle(offset_dia, settings.circle_segments), settings.center_x, settings.center_y)
    outer_circle = _translate(_circle(outer_dia, settings.circle_segments), settings.center_x, settings.center_y)
    root_circle = _translate(_circle(root_dia, settings.circle_segments), settings.center_x, settings.center_y)

    edge_radius = module * intermediate.e_factor
    outer_radius = outer_dia / 2
    root_radius = root_dia / 2

    def _component(
        name: str,
        kind: str,
        points: tuple[Sequence[float], Sequence[float]],
        center: tuple[float, float] | None,
        radius: float | None,
    ) -> GearToothComponent:
        rot_points = _rotate_points(points, align_angle)
        rot_center = _rotate_point(center, align_angle) if center is not None else None
        return GearToothComponent(
            name=name,
            kind=kind,
            x=rot_points[0],
            y=rot_points[1],
            center=rot_center,
            radius=radius,
        )

    base_components = [
        _component("outer_arc_ccw", "arc", (x42, y42), (0.0, 0.0), outer_radius),
        _component("edge_round_ccw", "arc", (x22, y22), (intermediate.x_e0, -intermediate.y_e0), edge_radius),
        _component("involute_ccw", "spline", (x12, y12), None, None),
        _component("root_round_ccw", "spline", (x32, y32), None, None),
        _component("root_arc_ccw", "arc", (x52, y52), (0.0, 0.0), root_radius),
        _component("root_arc_cw", "arc", (x51, y51), (0.0, 0.0), root_radius),
        _component("root_round_cw", "spline", (x31, y31), None, None),
        _component("involute_cw", "spline", (x11, y11), None, None),
        _component("edge_round_cw", "arc", (x21, y21), (intermediate.x_e0, intermediate.y_e0), edge_radius),
        _component("outer_arc_cw", "arc", (x41, y41), (0.0, 0.0), outer_radius),
    ]

    curves = GearCurves(
        tooth_polygon_x=tooth_polygon_x,
        tooth_polygon_y=tooth_polygon_y,
        base_circle=base_circle,
        pitch_circle=pitch_circle,
        offset_circle=offset_circle,
        outer_circle=outer_circle,
        root_circle=root_circle,
        base_tooth_components=tuple(base_components),
        align_angle=align_angle,
        pitch_angle=intermediate.pitch_angle,
        handedness=handedness,
    )

    return curves, intermediate


@dataclass
class GearProfileGenerator:
    """Generate involute gear artefacts without GUI dependencies."""

    parameters: GearParameters
    settings: OutputSettings

    def _ensure_working_directory(self) -> Path:
        path = Path(self.settings.working_directory)
        path.mkdir(parents=True, exist_ok=True)
        return path

    def compute(self) -> GearCurves:
        curves, _ = generate_curves(self.parameters, self.settings)
        return curves

    def export_plots(self) -> GearFigureHandles:
        """Export overview and zoomed-in tooth renders using matplotlib."""

        if not _HAS_MATPLOTLIB:
            raise RuntimeError(
                "matplotlib is not installed. Install it to enable plot export."
            )

        curves, _ = generate_curves(self.parameters, self.settings)
        workdir = self._ensure_working_directory()

        fig = plt.figure(figsize=(6, 6))
        ax = fig.add_subplot(111)
        ax.set_title("Fine Gear Profile Generator")
        ax.set_aspect("equal")
        ax.grid(True)

        for x, y in zip(curves.tooth_polygon_x, curves.tooth_polygon_y):
            ax.plot(x, y, "-", linewidth=1.5, color="black")

        def _plot_circle(circle: tuple[Sequence[float], Sequence[float]], label: str) -> None:
            ax.plot(circle[0], circle[1], ":", linewidth=1.0, label=label)

        _plot_circle(curves.base_circle, "Base Circle")
        _plot_circle(curves.pitch_circle, "Pitch Circle")
        _plot_circle(curves.offset_circle, "Offset Circle")
        _plot_circle(curves.outer_circle, "Outer Circle")
        _plot_circle(curves.root_circle, "Root Circle")

        ax.legend(loc="upper right", fontsize="small")

        full_path = workdir / "Result_full.png"
        fig.savefig(full_path, dpi=150)
        legacy_full = workdir / "Result1.png"
        fig.savefig(legacy_full, dpi=150)

        outer_y_max = max(curves.outer_circle[1])
        root_y_min = min(curves.root_circle[1])
        radius_span = (outer_y_max - root_y_min) / 2.0
        center_y = (outer_y_max + root_y_min) / 2.0
        center_x = self.settings.center_x

        zoom = max(self.settings.tooth_zoom_scale, 1e-6)
        x_min = center_x - radius_span / (2 * zoom)
        x_max = center_x + radius_span / (2 * zoom)
        y_min = center_y - radius_span / zoom
        y_max = center_y + radius_span / zoom

        ax.set_xlim(x_min, x_max)
        ax.set_ylim(y_min, y_max)

        tooth_path = workdir / "Result_tooth.png"
        fig.savefig(tooth_path, dpi=150)
        legacy_tooth = workdir / "Result2.png"
        fig.savefig(legacy_tooth, dpi=150)
        plt.close(fig)

        return GearFigureHandles(
            full_profile_path=str(full_path),
            tooth_profile_path=str(tooth_path),
        )

    def export_specification(self) -> Path:
        """Write a CSV file with the core gear specification."""

        workdir = self._ensure_working_directory()
        spec_file = workdir / "Result.csv"
        (
            module,
            teeth,
            pressure_angle,
            offset_factor,
            backlash_factor,
            addendum_factor,
            dedendum_factor,
            hob_edge_radius_factor,
            tooth_edge_radius_factor,
        ) = self.parameters.as_tuple()

        alpha = math.radians(pressure_angle)
        base_dia = module * teeth * math.cos(alpha)
        pitch_dia = module * teeth
        offset_dia = 2 * module * (teeth / 2 + offset_factor)
        root_dia = 2 * module * (teeth / 2 + offset_factor - dedendum_factor)
        outer_dia = 2 * module * (teeth / 2 + offset_factor + addendum_factor)

        rows = [
            ("Module", module, "mm"),
            ("Teeth", teeth, ""),
            ("Pressure angle", pressure_angle, "deg"),
            ("Offset factor", offset_factor, ""),
            ("Backlash factor", backlash_factor, ""),
            ("Addendum factor", addendum_factor, ""),
            ("Dedendum factor", dedendum_factor, ""),
            ("Hob edge radius factor", hob_edge_radius_factor, ""),
            ("Tooth edge radius factor", tooth_edge_radius_factor, ""),
            ("Base circle diameter", base_dia, "mm"),
            ("Pitch circle diameter", pitch_dia, "mm"),
            ("Offset circle diameter", offset_dia, "mm"),
            ("Root circle diameter", root_dia, "mm"),
            ("Outer circle diameter", outer_dia, "mm"),
        ]

        with spec_file.open("w", encoding="utf-8") as fh:
            fh.write("Property,Value,Unit\n")
            for name, value, unit in rows:
                fh.write(f"{name},{value},{unit}\n")

        return spec_file

    def export_dxf(self) -> Path:
        """Delegate DXF creation to :mod:`dxf_exporter`."""

        module_name = __name__
        if "." in module_name:
            target = f"{module_name.rsplit('.', 1)[0]}.dxf_exporter"
        else:
            target = "dxf_exporter"
        dxf_exporter = importlib.import_module(target)

        curves, intermediate = generate_curves(self.parameters, self.settings)
        workdir = self._ensure_working_directory()
        return dxf_exporter.export_to_dxf(
            curves=curves,
            intermediate=intermediate,
            parameters=self.parameters,
            settings=self.settings,
            output_path=workdir / "Result.dxf",
        )

    def export_all(self) -> dict[str, str]:
        """Generate every supported artefact and return their paths."""

        artefacts: dict[str, str] = {
            "full_profile": "",
            "tooth_profile": "",
            "specification": "",
            "dxf": "",
        }

        try:
            figures = self.export_plots()
        except RuntimeError:
            figures = None
        else:
            artefacts["full_profile"] = figures.full_profile_path or ""
            artefacts["tooth_profile"] = figures.tooth_profile_path or ""

        spec = self.export_specification()
        artefacts["specification"] = str(spec)

        try:
            dxf_path = self.export_dxf()
        except RuntimeError:
            dxf_path = None
        else:
            artefacts["dxf"] = str(dxf_path)

        return artefacts

    @staticmethod
    def from_json(path: str | os.PathLike[str]) -> "GearProfileGenerator":
        with open(path, "r", encoding="utf-8") as fh:
            payload = json.load(fh)

        params = GearParameters(
            module=payload["module"],
            teeth=payload["teeth"],
            pressure_angle=payload.get("pressure_angle", 20.0),
            offset_factor=payload.get("offset_factor", 0.0),
            backlash_factor=payload.get("backlash_factor", 0.0),
            addendum_factor=payload.get("addendum_factor", 1.0),
            dedendum_factor=payload.get("dedendum_factor", 1.25),
            hob_edge_radius_factor=payload.get("hob_edge_radius_factor", 0.2),
            tooth_edge_radius_factor=payload.get("tooth_edge_radius_factor", 0.1),
        )

        settings = OutputSettings(
            center_x=payload.get("center_x", 0.0),
            center_y=payload.get("center_y", 0.0),
            circle_segments=payload.get("circle_segments", 360),
            involute_segments=payload.get("involute_segments", 15),
            edge_round_segments=payload.get("edge_round_segments", 15),
            root_round_segments=payload.get("root_round_segments", 15),
            outer_arc_segments=payload.get("outer_arc_segments", 5),
            root_arc_segments=payload.get("root_arc_segments", 5),
            tooth_zoom_scale=payload.get("tooth_zoom_scale", 0.7),
            working_directory=payload.get("working_directory", "./Result/"),
        )

        return GearProfileGenerator(parameters=params, settings=settings)
