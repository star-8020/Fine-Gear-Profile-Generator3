# Fine Gear Profile Generator (Tkinter Edition)

This project bundles a pure-Python involute gear generator with a Tkinter desktop
client and DXF export pipeline.  The geometry routines are derived from the
original FGPG research code and were restructured to expose reusable Python
APIs as well as a simple GUI for interactive exploration.

## Project layout

```
gear-app/
├─ main.py             # Tkinter GUI for interactive runs
├─ gear_core.py        # Dataclasses and geometry routines
├─ dxf_exporter.py     # DXF serialiser (LINE/SPLINE/CIRCLE/ARC only)
├─ requirements.txt    # Runtime dependencies
├─ README.md           # You are here
├─ LICENSE             # MIT license
└─ tests/
   ├─ test_geometry.py
   └─ test_dxf_entities.py
```

## Usage

Install the dependencies into a virtual environment and launch the GUI:

```bash
cd gear-app
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python main.py
```

The default working directory is `gear-app/Result/`.  Choose **Generate** to
preview the current parameter set or use **Save Spec** and **Save DXF** to
produce artefacts.  The DXF exporter generates only `LINE`, `SPLINE`, `CIRCLE`,
and `ARC` entities so that downstream CAD packages can ingest the output even if
lightweight polyline support is restricted.

## Automated tests

The repository ships with a small pytest suite:

```bash
cd gear-app
pip install -r requirements.txt
pip install -r tests/requirements.txt  # optional: just pytest
pytest
```

`test_geometry.py` exercises the involute generator while
`test_dxf_entities.py` opens the exported DXF document to verify entity types.
