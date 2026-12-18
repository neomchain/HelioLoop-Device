"""Measurement notebook for editing, executing, plotting and archiving protocols."""

import json
from pathlib import Path
import tkinter as tk
from tkinter import ttk, filedialog, messagebox
from tkinter.scrolledtext import ScrolledText
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.figure import Figure
import numpy as np
from . import Project, Queue, save_table
from .experiment import experiment, templates, export_experiment


def _pretty(data):
    return json.dumps(
        data,
        ensure_ascii=False,
        indent=2,
        allow_nan=False,
        default=lambda a: a.tolist(),
    )


class Workbench(tk.Toplevel):
    def __init__(self, studio, selected=None):
        super().__init__(studio.root)
        self.studio = studio
        self.title("HelioLoop Device  /  Research workbench")
        self.geometry(
            f"{min(1120, self.winfo_screenwidth() - 30)}x{min(720, self.winfo_screenheight() - 72)}"
        )
        self.specs = templates()
        self.run_data = None
        self.db = None
        self.project = studio.project
        head = ttk.Frame(self, padding=(16, 12))
        head.pack(fill="x")
        self.heading = tk.StringVar(value=self.project.name)
        ttk.Label(head, textvariable=self.heading, style="Title.TLabel").pack(
            side="left"
        )
        for name, fn in [
            ("Save session", self.save),
            ("Open session", self.load),
            ("Export all", self.export),
        ]:
            ttk.Button(head, text=name, command=lambda f=fn: self.guard(f)).pack(
                side="right", padx=3
            )
        panels = ttk.Panedwindow(self, orient="horizontal")
        panels.pack(fill="both", expand=True, padx=12, pady=(0, 8))
        left = ttk.Frame(panels, padding=8)
        right = ttk.Frame(panels, padding=8)
        panels.add(left, weight=1)
        panels.add(right, weight=3)
        ttk.Label(left, text="Measurement protocol", style="Section.TLabel").pack(
            anchor="w"
        )
        self.mode = ttk.Combobox(left, state="readonly", values=list(self.specs))
        self.mode.pack(fill="x", pady=5)
        self.mode.set(selected or next(iter(self.specs)))
        self.mode.bind("<<ComboboxSelected>>", self.reset)
        self.editor = ScrolledText(
            left,
            height=14,
            width=39,
            wrap="word",
            font=("TkFixedFont", 10),
            padx=10,
            pady=8,
            bg="#f7fafb",
            fg="#143749",
            undo=True,
        )
        self.editor.pack(fill="both", expand=True)
        row = ttk.Frame(left)
        row.pack(fill="x", pady=5)
        for name, fn in [
            ("Open JSON", self.read),
            ("Load J–V", self.measurements),
            ("Select cells", self.cells),
        ]:
            ttk.Button(row, text=name, command=lambda f=fn: self.guard(f)).pack(
                side="left", expand=True, fill="x"
            )
        self.run = ttk.Button(
            left,
            text="Run protocol",
            command=lambda: self.guard(self.start),
            style="Run.TButton",
        )
        self.run.pack(fill="x", pady=(0, 10))
        ttk.Label(left, text="Saved queue", style="Section.TLabel").pack(anchor="w")
        queue = ttk.Frame(left)
        queue.pack(fill="x", pady=4)
        for name, fn in [
            ("Open / new", self.database),
            ("Add job", self.add),
            ("Run jobs", self.work),
        ]:
            ttk.Button(queue, text=name, command=lambda f=fn: self.guard(f)).pack(
                side="left", expand=True, fill="x"
            )
        self.jobs = tk.Listbox(left, height=4, exportselection=False, relief="flat")
        self.jobs.pack(fill="x")
        self.jobs.bind("<Double-1>", lambda e: self.guard(self.restore))
        filters = ttk.Frame(right)
        filters.pack(fill="x")
        self.table, self.x, self.y = [
            ttk.Combobox(filters, state="readonly", width=15) for _ in range(3)
        ]
        for title, field in [("Table", self.table), ("X", self.x), ("Y", self.y)]:
            ttk.Label(filters, text=title).pack(side="left", padx=4)
            field.pack(side="left", expand=True, fill="x")
            field.bind(
                "<<ComboboxSelected>>",
                self.columns if field is self.table else self.draw,
            )
        self.fig = Figure(figsize=(5, 3), layout="constrained", dpi=100)
        self.ax = self.fig.add_subplot()
        self.canvas = FigureCanvasTkAgg(self.fig, master=right)
        self.canvas.get_tk_widget().pack(fill="both", expand=True, pady=8)
        toolbar = ttk.Frame(right)
        toolbar.pack(fill="x")
        NavigationToolbar2Tk(self.canvas, toolbar, pack_toolbar=False).pack(side="left")
        ttk.Button(toolbar, text="CSV", command=lambda: self.guard(self.csv)).pack(
            side="right"
        )
        self.summary = ScrolledText(
            right,
            height=7,
            width=45,
            wrap="word",
            relief="flat",
            font=("TkFixedFont", 10),
            padx=8,
            pady=8,
        )
        self.summary.pack(fill="x", pady=5)
        self.note = tk.StringVar()
        ttk.Label(self, textvariable=self.note, wraplength=980).pack(
            anchor="w", padx=18, pady=(0, 8)
        )
        self.ax.axis("off")
        self.ax.text(
            0.5,
            0.52,
            "Run a protocol to inspect its data",
            ha="center",
            va="center",
            color="#385969",
            fontsize=13,
        )
        self.reset()

    def guard(self, fn):
        try:
            return fn()
        except Exception as exc:
            self.note.set(str(exc))
            messagebox.showerror("Research workbench", str(exc), parent=self)

    def reset(self, *_):
        spec = self.specs[self.mode.get()]
        self.write(spec)
        self.note.set(
            {
                "tandem": "Demo uses the built-in perovskite / silicon pair. Select cells to replace them in optical order.",
                "transient": "Demo uses its own absorber and waveform. Set demo to false for your own project and waveform.",
                "fit": "Load a CSV with two columns, terminal V and signed A/cm², with a header.",
                "mott": "Check the depletion approximation and enter your absorber’s relative permittivity.",
            }.get(
                spec["kind"],
                "Edit the JSON parameters, then run. Double-click a saved job to inspect its inputs and results.",
            )
        )

    def write(self, spec):
        self.editor.delete("1.0", "end")
        self.editor.insert("1.0", _pretty(spec))

    def request(self):
        return json.loads(self.editor.get("1.0", "end"))

    def read(self):
        path = filedialog.askopenfilename(
            parent=self, filetypes=[("Protocol", "*.json")]
        )
        if path:
            self.write(json.loads(Path(path).read_text("utf-8-sig")))

    def measurements(self):
        spec = self.request()
        if spec["kind"] != "fit":
            raise ValueError("Select Fit a J–V curve first")
        path = filedialog.askopenfilename(
            parent=self, filetypes=[("Voltage and current", "*.csv")]
        )
        if path:
            data = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
            if data.shape[1] != 2 or not np.isfinite(data).all():
                raise ValueError("Expected two finite columns")
            spec["measured"] = data.tolist()
            self.write(spec)

    def cells(self):
        spec = self.request()
        if spec["kind"] != "tandem":
            raise ValueError("Select a tandem protocol first")
        cells = []
        while True:
            p = filedialog.askopenfilename(
                parent=self,
                title=f"Cell {len(cells) + 1} from the illuminated side • Cancel to finish",
                filetypes=[("Project", "*.json")],
            )
            if not p:
                break
            cells.append(Project.load(p).to_dict())
        if len(cells) >= 2:
            spec["cells"] = cells
            if spec["terminals"] == 3 and len(cells) != 2:
                raise ValueError("Select exactly two cells for a shared contact")
            if spec["terminals"] not in (2, 3):
                spec["terminals"] = 2 * len(cells)
            self.write(spec)
        elif cells:
            raise ValueError("At least two cells are required")

    def dispatch(self, fn, callback):
        if getattr(self, "busy", False):
            raise ValueError("A measurement is still running")
        self.busy = True
        self.run.state(["disabled"])
        self.note.set("Solving…")
        future = self.studio.pool.submit(fn)

        def poll():
            if not future.done():
                self.after(120, poll)
                return
            self.busy = False
            self.run.state(["!disabled"])
            self.guard(lambda: callback(future.result()))

        self.after(120, poll)

    def start(self):
        spec = self.request()
        project = self.project
        self.dispatch(
            lambda: experiment(project, spec),
            lambda result: self.show(project, spec, result),
        )

    def show(self, project, spec, result):
        self.project = project
        if spec.get("demo"):
            self.heading.set("Perovskite ion scan")
        elif spec.get("cells") == "demo":
            self.heading.set("Perovskite / silicon tandem")
        elif spec.get("kind") == "tandem":
            self.heading.set(f"Tandem  /  {len(spec['cells'])} cells")
        else:
            self.heading.set(project.name)
        self.run_data = (project, spec, result)
        self.tables = result["tables"]
        self.table.configure(values=list(self.tables))
        self.table.current(0)
        self.summary.delete("1.0", "end")
        self.summary.insert(
            "1.0",
            _pretty(result["summary"])
            if result["summary"]
            else f"{len(self.tables)} data table(s) available for export",
        )
        self.columns()
        self.note.set(
            f"Completed {spec['kind']}  •  {len(self.tables)} tables. Saving a session preserves the inputs used for this result."
        )

    def columns(self, *_):
        name = self.table.get()
        cols = list(self.tables[name])
        self.x.configure(values=cols)
        self.y.configure(values=cols)
        selections = {
            "energy": ("elapsed_h", "cumulative_kWh_m2"),
            "radiative": ("gap_eV", "PCE_percent"),
            "samples": ("sample", "Pmp_W_cm2"),
            "admittance": (
                "frequency_Hz"
                if len(set(self.tables[name].get("frequency_Hz", ()))) > 1
                else "terminal_V",
                "C_F_cm2",
            ),
            "transient": ("terminal_V", "J_A_cm2"),
        }
        x, y = selections.get(name, cols[:2])
        self.x.set(x)
        self.y.set(y)
        self.draw()

    def draw(self, *_):
        self.ax.clear()
        self.ax.set_axis_on()
        name = self.table.get()
        data = self.tables[name]
        x, y = self.x.get(), self.y.get()
        self.ax.plot(
            data[x],
            data[y],
            color="#136b71",
            lw=2,
            marker="o" if len(data[x]) < 50 else None,
            label=y,
        )
        if name == "fit" and y in ("measured_A_cm2", "predicted_A_cm2"):
            other = "measured_A_cm2" if y == "predicted_A_cm2" else "predicted_A_cm2"
            self.ax.plot(data[x], data[other], "--", color="#aa5125", label=other)
            self.ax.legend()
        if x == "frequency_Hz":
            self.ax.set_xscale("log")
        self.ax.set(xlabel=x, ylabel=y, title=name.replace("_", " ").title())
        self.ax.grid(alpha=0.18)
        self.canvas.draw_idle()

    def save(self):
        if not self.run_data:
            raise ValueError("Run a measurement first")
        path = filedialog.asksaveasfilename(parent=self, defaultextension=".json")
        if path:
            p, s, r = self.run_data
            Path(path).write_text(
                _pretty(dict(project=p.to_dict(), request=s, result=r)),
                encoding="utf-8",
            )

    def load(self):
        path = filedialog.askopenfilename(
            parent=self, filetypes=[("Saved measurement", "*.json")]
        )
        if path:
            raw = json.loads(Path(path).read_text("utf-8-sig"))
            self.write(raw["request"])
            self.show(Project.from_dict(raw["project"]), raw["request"], raw["result"])

    def export(self):
        if self.run_data:
            path = filedialog.asksaveasfilename(
                parent=self, title="Name a new directory"
            )
            if path:
                export_experiment(path, *self.run_data)

    def csv(self):
        if self.run_data:
            path = filedialog.asksaveasfilename(parent=self, defaultextension=".csv")
            if path:
                save_table(
                    path,
                    {
                        k: np.asarray(v, float)
                        for k, v in self.tables[self.table.get()].items()
                    },
                )

    def database(self):
        path = filedialog.askopenfilename(
            parent=self,
            title="Select a queue or cancel to create one",
            filetypes=[("Measurement queue", "*.sqlite")],
        )
        if not path:
            path = filedialog.asksaveasfilename(parent=self, defaultextension=".sqlite")
        if path:
            self.db = Queue(path)
            self.refresh()

    def refresh(self):
        self.jobs.delete(0, "end")
        self.records = list(self.db.records())
        for item in self.records:
            self.jobs.insert(
                "end",
                f"{item['id']}    {item['status']}    {item['request']['study'].get('kind', 'invalid')}",
            )
        self.note.set(
            f"{self.db.path.name}  •  {len(self.records)} jobs. Double-click a record to inspect it."
        )

    def add(self):
        if self.db is None:
            self.database()
        if self.db:
            self.db.submit(self.project, self.request())
            self.refresh()

    def work(self):
        if self.db is None:
            raise ValueError("Open a queue first")
        db = self.db

        def drain():
            while db.run_next() is not None:
                pass

        self.dispatch(drain, lambda _: self.refresh())

    def restore(self):
        record = self.records[self.jobs.curselection()[0]]
        self.project = Project.from_dict(record["request"]["project"])
        self.heading.set(self.project.name)
        spec = record["request"]["study"]
        self.write(spec)
        if record["status"] == "done":
            self.show(self.project, spec, record["result"])
        else:
            self.note.set(str(record["result"] or "Pending"))
