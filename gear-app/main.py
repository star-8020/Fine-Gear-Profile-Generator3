"""Tkinter desktop client for the Fine Gear Profile Generator."""
from __future__ import annotations

import json
import sys
from pathlib import Path
from tkinter import filedialog, messagebox, ttk
import tkinter as tk

from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from gear_core import (  # noqa: E402  - local import after sys.path tweak
    GearParameters,
    OutputSettings,
    GearProfileGenerator,
)


PARAM_FIELDS = {
    "module": ("Module", 1.0),
    "teeth": ("Teeth", 20),
    "pressure_angle": ("Pressure angle", 20.0),
    "offset_factor": ("Offset factor", 0.0),
    "backlash_factor": ("Backlash factor", 0.0),
    "addendum_factor": ("Addendum factor", 1.0),
    "dedendum_factor": ("Dedendum factor", 1.25),
    "hob_edge_radius_factor": ("Hob edge radius", 0.2),
    "tooth_edge_radius_factor": ("Tooth edge radius", 0.1),
}

SETTING_FIELDS = {
    "center_x": ("Center X", 0.0),
    "center_y": ("Center Y", 0.0),
    "circle_segments": ("Circle segments", 360),
    "involute_segments": ("Involute segments", 15),
    "edge_round_segments": ("Edge segments", 15),
    "root_round_segments": ("Root fillet segments", 15),
    "outer_arc_segments": ("Outer arc segments", 5),
    "root_arc_segments": ("Root arc segments", 5),
    "tooth_zoom_scale": ("Tooth zoom scale", 0.7),
}


class GearApp(tk.Tk):
    def __init__(self) -> None:
        super().__init__()
        self.title("Fine Gear Profile Generator")

        self.param_vars: dict[str, tk.StringVar] = {}
        self.setting_vars: dict[str, tk.StringVar] = {}
        self.working_dir = tk.StringVar(value=str(ROOT / "Result"))

        self._build_layout()
        self.generator: GearProfileGenerator | None = None
        self.figure = plt.Figure(figsize=(6, 6))
        self.axes = self.figure.add_subplot(111)
        self.axes.set_aspect("equal")
        self.axes.grid(True)
        self.canvas = FigureCanvasTkAgg(self.figure, master=self.plot_frame)
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        self._populate_defaults()

    def _build_layout(self) -> None:
        self.columnconfigure(0, weight=1)
        self.rowconfigure(0, weight=1)

        main = ttk.Frame(self, padding=10)
        main.grid(row=0, column=0, sticky="nsew")
        main.columnconfigure(1, weight=1)
        main.rowconfigure(0, weight=1)

        form_notebook = ttk.Notebook(main)
        form_notebook.grid(row=0, column=0, sticky="nsw")

        param_frame = ttk.Frame(form_notebook, padding=10)
        setting_frame = ttk.Frame(form_notebook, padding=10)
        form_notebook.add(param_frame, text="Parameters")
        form_notebook.add(setting_frame, text="Settings")

        self._create_entries(param_frame, PARAM_FIELDS, self.param_vars)
        self._create_entries(setting_frame, SETTING_FIELDS, self.setting_vars)

        action_frame = ttk.Frame(main, padding=(10, 0))
        action_frame.grid(row=1, column=0, sticky="ew")

        ttk.Button(action_frame, text="Load JSON", command=self.load_json).grid(
            row=0, column=0, padx=5
        )
        ttk.Button(action_frame, text="Save JSON", command=self.save_json).grid(
            row=0, column=1, padx=5
        )
        ttk.Button(action_frame, text="Generate", command=self.generate).grid(
            row=0, column=2, padx=5
        )
        ttk.Button(action_frame, text="Save Spec", command=self.save_spec).grid(
            row=0, column=3, padx=5
        )
        ttk.Button(action_frame, text="Save DXF", command=self.save_dxf).grid(
            row=0, column=4, padx=5
        )

        working_dir_frame = ttk.Frame(main, padding=(10, 5))
        working_dir_frame.grid(row=2, column=0, sticky="ew")
        working_dir_frame.columnconfigure(0, weight=1)
        ttk.Entry(working_dir_frame, textvariable=self.working_dir).grid(
            row=0, column=0, sticky="ew"
        )
        ttk.Button(working_dir_frame, text="Browse", command=self.select_directory).grid(
            row=0, column=1, padx=5
        )

        self.plot_frame = ttk.Frame(main)
        self.plot_frame.grid(row=0, column=1, rowspan=3, sticky="nsew", padx=(10, 0))
        self.plot_frame.rowconfigure(0, weight=1)
        self.plot_frame.columnconfigure(0, weight=1)

    def _create_entries(
        self,
        frame: ttk.Frame,
        fields: dict[str, tuple[str, float]],
        storage: dict[str, tk.StringVar],
    ) -> None:
        for row, (key, (label, _)) in enumerate(fields.items()):
            ttk.Label(frame, text=label).grid(row=row, column=0, sticky="w", pady=2)
            var = tk.StringVar()
            storage[key] = var
            entry = ttk.Entry(frame, textvariable=var)
            entry.grid(row=row, column=1, sticky="ew", pady=2)
            frame.columnconfigure(1, weight=1)

    def _populate_defaults(self) -> None:
        for key, (_, value) in PARAM_FIELDS.items():
            self.param_vars[key].set(str(value))
        for key, (_, value) in SETTING_FIELDS.items():
            self.setting_vars[key].set(str(value))

    def _build_generator(self) -> GearProfileGenerator:
        try:
            params = GearParameters(
                module=float(self.param_vars["module"].get()),
                teeth=int(self.param_vars["teeth"].get()),
                pressure_angle=float(self.param_vars["pressure_angle"].get()),
                offset_factor=float(self.param_vars["offset_factor"].get()),
                backlash_factor=float(self.param_vars["backlash_factor"].get()),
                addendum_factor=float(self.param_vars["addendum_factor"].get()),
                dedendum_factor=float(self.param_vars["dedendum_factor"].get()),
                hob_edge_radius_factor=float(
                    self.param_vars["hob_edge_radius_factor"].get()
                ),
                tooth_edge_radius_factor=float(
                    self.param_vars["tooth_edge_radius_factor"].get()
                ),
            )
            settings = OutputSettings(
                center_x=float(self.setting_vars["center_x"].get()),
                center_y=float(self.setting_vars["center_y"].get()),
                circle_segments=int(self.setting_vars["circle_segments"].get()),
                involute_segments=int(self.setting_vars["involute_segments"].get()),
                edge_round_segments=int(self.setting_vars["edge_round_segments"].get()),
                root_round_segments=int(self.setting_vars["root_round_segments"].get()),
                outer_arc_segments=int(self.setting_vars["outer_arc_segments"].get()),
                root_arc_segments=int(self.setting_vars["root_arc_segments"].get()),
                tooth_zoom_scale=float(self.setting_vars["tooth_zoom_scale"].get()),
                working_directory=self.working_dir.get(),
            )
        except ValueError as exc:
            raise ValueError("Invalid numeric value in form") from exc

        self.generator = GearProfileGenerator(parameters=params, settings=settings)
        return self.generator

    def generate(self) -> None:
        try:
            generator = self._build_generator()
            curves = generator.compute()
        except Exception as exc:  # pragma: no cover - user feedback
            messagebox.showerror("Generation failed", str(exc))
            return

        self.axes.clear()
        self.axes.set_title("Gear Profile")
        self.axes.set_aspect("equal")
        self.axes.grid(True)

        for x, y in zip(curves.tooth_polygon_x, curves.tooth_polygon_y):
            self.axes.plot(x, y, "k-")

        for label, circle in (
            ("Base", curves.base_circle),
            ("Pitch", curves.pitch_circle),
            ("Offset", curves.offset_circle),
            ("Outer", curves.outer_circle),
            ("Root", curves.root_circle),
        ):
            self.axes.plot(circle[0], circle[1], label=label)

        self.axes.legend(loc="upper right", fontsize="small")
        self.canvas.draw()

    def save_spec(self) -> None:
        if self.generator is None:
            self.generate()
            if self.generator is None:
                return
        try:
            spec = self.generator.export_specification()
        except Exception as exc:  # pragma: no cover - user feedback
            messagebox.showerror("Export failed", str(exc))
            return
        messagebox.showinfo("Specification saved", str(spec))

    def save_dxf(self) -> None:
        if self.generator is None:
            self.generate()
            if self.generator is None:
                return
        try:
            path = self.generator.export_dxf()
        except RuntimeError as exc:  # pragma: no cover - optional dependency missing
            messagebox.showerror("DXF unavailable", str(exc))
            return
        except Exception as exc:  # pragma: no cover - user feedback
            messagebox.showerror("Export failed", str(exc))
            return
        messagebox.showinfo("DXF saved", str(path))

    def select_directory(self) -> None:
        directory = filedialog.askdirectory(initialdir=self.working_dir.get())
        if directory:
            self.working_dir.set(directory)

    def load_json(self) -> None:
        path = filedialog.askopenfilename(
            title="Select configuration", filetypes=(("JSON", "*.json"),)
        )
        if not path:
            return
        try:
            with open(path, "r", encoding="utf-8") as fh:
                payload = json.load(fh)
        except Exception as exc:  # pragma: no cover - user feedback
            messagebox.showerror("Load failed", str(exc))
            return

        for key in PARAM_FIELDS:
            if key in payload:
                self.param_vars[key].set(str(payload[key]))
        for key in SETTING_FIELDS:
            if key in payload:
                self.setting_vars[key].set(str(payload[key]))
        if "working_directory" in payload:
            self.working_dir.set(str(payload["working_directory"]))

    def save_json(self) -> None:
        path = filedialog.asksaveasfilename(
            defaultextension=".json",
            filetypes=(("JSON", "*.json"),),
            initialfile="gear_config.json",
        )
        if not path:
            return
        try:
            generator = self._build_generator()
        except ValueError as exc:  # pragma: no cover - user feedback
            messagebox.showerror("Invalid input", str(exc))
            return

        payload = {
            **{key: float(var.get()) for key, var in self.param_vars.items()},
            **{
                key: float(var.get())
                if "segments" not in key and key != "circle_segments"
                else int(float(var.get()))
                for key, var in self.setting_vars.items()
            },
            "working_directory": self.working_dir.get(),
        }
        try:
            with open(path, "w", encoding="utf-8") as fh:
                json.dump(payload, fh, indent=2)
        except Exception as exc:  # pragma: no cover - user feedback
            messagebox.showerror("Save failed", str(exc))
            return
        messagebox.showinfo("Configuration saved", path)


if __name__ == "__main__":
    app = GearApp()
    app.mainloop()
