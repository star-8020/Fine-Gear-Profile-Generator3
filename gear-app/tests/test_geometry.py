from __future__ import annotations

import math
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
MODULE_DIR = ROOT
if str(MODULE_DIR) not in sys.path:
    sys.path.insert(0, str(MODULE_DIR))

import gear_core  # noqa: E402


def build_sample_generator(tmp_path: Path) -> gear_core.GearProfileGenerator:
    params = gear_core.GearParameters(
        module=2.0,
        teeth=16,
        pressure_angle=20.0,
        offset_factor=0.1,
        backlash_factor=0.05,
        addendum_factor=1.0,
        dedendum_factor=1.25,
        hob_edge_radius_factor=0.2,
        tooth_edge_radius_factor=0.15,
    )

    settings = gear_core.OutputSettings(
        working_directory=str(tmp_path),
        involute_segments=25,
        edge_round_segments=10,
        root_round_segments=12,
        outer_arc_segments=8,
        root_arc_segments=8,
        circle_segments=180,
    )

    return gear_core.GearProfileGenerator(parameters=params, settings=settings)


def test_generate_curves_returns_expected_tooth_count(tmp_path: Path) -> None:
    generator = build_sample_generator(tmp_path)
    curves = generator.compute()

    assert len(curves.tooth_polygon_x) == generator.parameters.teeth
    assert len(curves.tooth_polygon_y) == generator.parameters.teeth

    expected_base_radius = 0.5 * generator.parameters.module * generator.parameters.teeth * math.cos(
        math.radians(generator.parameters.pressure_angle)
    )
    xs, ys = curves.base_circle
    radii = [math.hypot(x - generator.settings.center_x, y - generator.settings.center_y) for x, y in zip(xs, ys)]
    assert max(radii) == pytest.approx(expected_base_radius, rel=1e-6)


def test_base_components_are_arcs_or_splines(tmp_path: Path) -> None:
    generator = build_sample_generator(tmp_path)
    curves = generator.compute()

    kinds = {component.kind for component in curves.base_tooth_components}
    assert kinds.issubset({"arc", "spline"})


if __name__ == "__main__":  # pragma: no cover
    import pytest

    raise SystemExit(pytest.main([__file__]))
