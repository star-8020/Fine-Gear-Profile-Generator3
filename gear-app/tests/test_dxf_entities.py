from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
MODULE_DIR = ROOT
if str(MODULE_DIR) not in sys.path:
    sys.path.insert(0, str(MODULE_DIR))

try:  # pragma: no cover - optional dependency
    import ezdxf  # type: ignore  # noqa: E402
except Exception:  # pragma: no cover - network-restricted environments
    ezdxf = None  # type: ignore
import gear_core  # noqa: E402


@pytest.mark.skipif(ezdxf is None, reason="ezdxf is required for DXF tests")
def test_exported_dxf_contains_only_allowed_entities(tmp_path: Path) -> None:
    generator = gear_core.GearProfileGenerator(
        parameters=gear_core.GearParameters(
            module=1.25,
            teeth=12,
            pressure_angle=20.0,
            offset_factor=0.0,
            backlash_factor=0.0,
            addendum_factor=1.0,
            dedendum_factor=1.25,
            hob_edge_radius_factor=0.15,
            tooth_edge_radius_factor=0.1,
        ),
        settings=gear_core.OutputSettings(working_directory=str(tmp_path)),
    )

    dxf_path = generator.export_dxf()
    doc = ezdxf.readfile(dxf_path)
    msp = doc.modelspace()

    allowed = {"LINE", "SPLINE", "CIRCLE", "ARC"}
    found = {entity.dxftype() for entity in msp}

    assert found.issubset(allowed)
    assert any(entity.dxftype() == "SPLINE" for entity in msp)
    assert any(entity.dxftype() == "ARC" for entity in msp)


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(pytest.main([__file__]))
