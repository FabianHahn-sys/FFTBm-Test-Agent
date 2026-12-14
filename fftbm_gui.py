"""Tk GUI for the FFTBM AA-ratio analysis.

The GUI is a thin shell around :mod:`fftbm_core`: it validates widgets, runs
the analysis in a worker thread and reports progress.  All Tk calls happen on
the main thread — the worker only pushes messages onto a queue.
"""

from __future__ import annotations

import os
import queue
import threading
import traceback
from typing import Dict, List, Optional, Tuple

import tkinter as tk
from tkinter import filedialog, messagebox, ttk

import fftbm_core as core

try:  # optional dependency
    from tkinterdnd2 import DND_FILES, TkinterDnD

    HAS_DND = True
except ImportError:  # pragma: no cover - depends on environment
    HAS_DND = False

#: GUI defaults match the documented example configuration.
DEFAULT_T_MIN = "100.0"
DEFAULT_T_MAX = "299.95"
DEFAULT_F_CUT = "0.5"
DEFAULT_F_FIX = "1.0"
DEFAULT_AA_STEP = "40.0"


def parse_number(text: str) -> Optional[float]:
    """Parse a user-entered number, accepting a decimal comma.

    Returns ``None`` when the text is not a finite number, so callers can
    report an error instead of silently substituting a default.
    """
    if text is None:
        return None
    cleaned = str(text).strip()
    if not cleaned:
        return None
    if "," in cleaned and "." not in cleaned:
        cleaned = cleaned.replace(",", ".")
    try:
        value = float(cleaned)
    except ValueError:
        return None
    if value != value or value in (float("inf"), float("-inf")):
        return None
    return value


def parse_factor(text: str) -> Optional[float]:
    """Weighting factor: a finite, non-negative number (or ``None``)."""
    value = parse_number(text)
    if value is None or value < 0:
        return None
    return value


class PlaceholderEntry(ttk.Entry):
    """Entry with a grey placeholder that never leaks into ``get_value()``."""

    def __init__(self, master, placeholder: str = "", **kw):
        super().__init__(master, **kw)
        self.placeholder = placeholder
        self._is_ph = True
        self.insert(0, placeholder)
        self.configure(foreground="grey")
        self.bind("<FocusIn>", self._fi)
        self.bind("<FocusOut>", self._fo)

    def _fi(self, _=None):
        if self._is_ph:
            self.delete(0, "end")
            self.configure(foreground="black")
            self._is_ph = False

    def _fo(self, _=None):
        if not self.get().strip():
            self._is_ph = True
            self.insert(0, self.placeholder)
            self.configure(foreground="grey")

    def set_path(self, path: str):
        self._is_ph = False
        self.delete(0, "end")
        self.insert(0, path)
        self.configure(foreground="black")

    def get_value(self) -> str:
        return "" if self._is_ph else self.get().strip()


class ScrollableWeightFrame(ttk.LabelFrame):
    """Per-parameter three-factor weighting with live normalisation."""

    HEADERS = (
        "Param",
        "Exp Accuracy",
        "Safety Relevance",
        "Prim Press Norm",
        "Product",
        "Normalized",
    )

    def __init__(self, master, **kw):
        super().__init__(master, **kw)

        toolbar = ttk.Frame(self)
        toolbar.pack(fill="x", padx=5, pady=(5, 4))

        self.load_btn = ttk.Button(toolbar, text="Load Parameters")
        self.load_btn.pack(side="left", padx=(0, 10))

        ttk.Label(toolbar, text="Set All (EA, SR, PPN):").pack(
            side="left", padx=(10, 4)
        )
        self._all_ea = tk.StringVar(value="1.0")
        self._all_sr = tk.StringVar(value="1.0")
        self._all_pp = tk.StringVar(value="1.0")
        for var in (self._all_ea, self._all_sr, self._all_pp):
            ttk.Entry(toolbar, textvariable=var, width=6).pack(
                side="left", padx=(0, 2)
            )
        ttk.Button(toolbar, text="Apply", command=self._apply_all).pack(
            side="left", padx=(5, 0)
        )

        box = ttk.Frame(self)
        box.pack(fill="both", expand=True, padx=5, pady=(0, 5))
        self.canvas = tk.Canvas(box, highlightthickness=0, height=160)
        scrollbar = ttk.Scrollbar(box, orient="vertical",
                                  command=self.canvas.yview)
        self.inner = ttk.Frame(self.canvas)
        self.inner.columnconfigure(0, weight=1)
        self._window = self.canvas.create_window((0, 0), window=self.inner,
                                                 anchor="nw")
        self.canvas.configure(yscrollcommand=scrollbar.set)
        self.canvas.pack(side="left", fill="both", expand=True)
        scrollbar.pack(side="right", fill="y")

        self.inner.bind(
            "<Configure>",
            lambda _e: self.canvas.configure(scrollregion=self.canvas.bbox("all")),
        )
        self.canvas.bind("<Configure>",
                         lambda e: self.canvas.itemconfig(self._window,
                                                          width=e.width))
        self.canvas.bind("<Enter>", self._bind_wheel)
        self.canvas.bind("<Leave>", self._unbind_wheel)

        self.param_names: List[str] = []
        self.ea_vars: Dict[str, tk.StringVar] = {}
        self.sr_vars: Dict[str, tk.StringVar] = {}
        self.pp_vars: Dict[str, tk.StringVar] = {}
        self.prod_vars: Dict[str, tk.StringVar] = {}
        self.norm_vars: Dict[str, tk.StringVar] = {}
        self._tokens: Dict[str, List[Tuple[str, str]]] = {}

    # -- scrolling ---------------------------------------------------------
    def _bind_wheel(self, _event):
        self.canvas.bind_all("<MouseWheel>", self._wheel)
        self.canvas.bind_all("<Button-4>", self._wheel)
        self.canvas.bind_all("<Button-5>", self._wheel)

    def _unbind_wheel(self, _event):
        self.canvas.unbind_all("<MouseWheel>")
        self.canvas.unbind_all("<Button-4>")
        self.canvas.unbind_all("<Button-5>")

    def _wheel(self, event):
        if getattr(event, "num", None) == 4:
            self.canvas.yview_scroll(-1, "units")
        elif getattr(event, "num", None) == 5:
            self.canvas.yview_scroll(1, "units")
        else:
            steps = -1 * int(getattr(event, "delta", 0) // 120) or -1
            self.canvas.yview_scroll(steps, "units")

    # -- API ---------------------------------------------------------------
    def has_parameters(self) -> bool:
        return bool(self.param_names)

    def load_parameters(self, names: List[str]) -> None:
        for widget in self.inner.winfo_children():
            widget.destroy()
        for var_map in (self.ea_vars, self.sr_vars, self.pp_vars,
                        self.prod_vars, self.norm_vars):
            var_map.clear()
        self._tokens.clear()
        self.param_names = [str(name) for name in names]

        for column, header in enumerate(self.HEADERS):
            ttk.Label(self.inner, text=header, font=("", 9, "bold")).grid(
                row=0, column=column, sticky="w", padx=5, pady=(0, 2)
            )
        ttk.Separator(self.inner, orient="horizontal").grid(
            row=1, column=0, columnspan=len(self.HEADERS), sticky="ew", pady=(0, 3)
        )

        for row_index, name in enumerate(self.param_names):
            row = row_index + 2
            ttk.Label(self.inner, text=f"{row_index + 1} – {name}").grid(
                row=row, column=0, sticky="w", padx=5, pady=1
            )
            ea = tk.StringVar(value="1.0")
            sr = tk.StringVar(value="1.0")
            pp = tk.StringVar(value="1.0")
            product = tk.StringVar(value="")
            normalised = tk.StringVar(value="")
            for column, var in enumerate((ea, sr, pp), start=1):
                ttk.Entry(self.inner, textvariable=var, width=8).grid(
                    row=row, column=column, padx=3, pady=1
                )
            ttk.Entry(self.inner, textvariable=product, width=10,
                      state="readonly").grid(row=row, column=4, padx=3, pady=1)
            ttk.Entry(self.inner, textvariable=normalised, width=12,
                      state="readonly").grid(row=row, column=5, padx=3, pady=1)

            self.ea_vars[name], self.sr_vars[name] = ea, sr
            self.pp_vars[name], self.prod_vars[name] = pp, product
            self.norm_vars[name] = normalised

            # Traces must be removable again, otherwise reloading parameters
            # keeps the old callbacks alive.
            self._tokens[name] = []
            for var in (ea, sr, pp):
                token = var.trace_add(
                    "write", lambda *_args, n=name: self._recompute()
                )
                self._tokens[name].append((var, token))

        self.inner.update_idletasks()
        self.canvas.configure(scrollregion=self.canvas.bbox("all"))
        self._recompute()

    def _apply_all(self):
        factors = (parse_factor(self._all_ea.get()),
                   parse_factor(self._all_sr.get()),
                   parse_factor(self._all_pp.get()))
        if any(value is None for value in factors):
            messagebox.showerror(
                "Invalid factor",
                "Set All values must be non-negative numbers.",
                parent=self,
            )
            return
        for name in self.param_names:
            self.ea_vars[name].set(self._all_ea.get().strip())
            self.sr_vars[name].set(self._all_sr.get().strip())
            self.pp_vars[name].set(self._all_pp.get().strip())
        self._recompute()

    def invalid_parameters(self) -> List[str]:
        """Parameter names whose factors cannot be parsed."""
        bad = []
        for name in self.param_names:
            values = (parse_factor(self.ea_vars[name].get()),
                      parse_factor(self.sr_vars[name].get()),
                      parse_factor(self.pp_vars[name].get()))
            if any(value is None for value in values):
                bad.append(name)
        return bad

    def get_raw_factors(self) -> Dict[str, float]:
        """Raw (non-normalised) products, computed from the entered text."""
        factors: Dict[str, float] = {}
        for name in self.param_names:
            ea = parse_factor(self.ea_vars[name].get()) or 0.0
            sr = parse_factor(self.sr_vars[name].get()) or 0.0
            pp = parse_factor(self.pp_vars[name].get()) or 0.0
            factors[name] = ea * sr * pp
        return factors

    def _recompute(self):
        products = {name: self.get_raw_factors().get(name, 0.0)
                    for name in self.param_names}
        total = sum(products.values())
        for name in self.param_names:
            ea = parse_factor(self.ea_vars[name].get())
            sr = parse_factor(self.sr_vars[name].get())
            pp = parse_factor(self.pp_vars[name].get())
            if ea is None or sr is None or pp is None:
                self.prod_vars[name].set("invalid")
                self.norm_vars[name].set("invalid")
                continue
            product = products[name]
            self.prod_vars[name].set(f"{product:.6g}")
            normalised = product / total if total > 0 else 0.0
            self.norm_vars[name].set(f"{normalised:.6g}")

    def apply_factors(self, values: Dict[int, Tuple[float, float, float]]) -> int:
        """Apply ``{1-based index: (EA, SR, PPN)}``; returns rows applied."""
        applied = 0
        for index, (ea, sr, pp) in values.items():
            position = int(index) - 1
            if 0 <= position < len(self.param_names):
                name = self.param_names[position]
                self.ea_vars[name].set(f"{ea:g}")
                self.sr_vars[name].set(f"{sr:g}")
                self.pp_vars[name].set(f"{pp:g}")
                applied += 1
        self._recompute()
        return applied


class AnalysisApp:
    """Main window."""

    def __init__(self, run_mainloop: bool = True):
        self.root = TkinterDnD.Tk() if HAS_DND else tk.Tk()
        self.root.title("FFT AA-Ratio Analysis")
        self.root.geometry("900x900")
        self.root.minsize(780, 780)

        self._queue: "queue.Queue[dict]" = queue.Queue()
        self._cancel = threading.Event()
        self._worker: Optional[threading.Thread] = None
        self._running = False
        self._closing = False
        self._poll_stopped = False
        self._weight_file_applied = False

        self._build_ui()
        self._poll()
        self.root.protocol("WM_DELETE_WINDOW", self._on_close)
        if run_mainloop:
            self.root.mainloop()

    # -- construction ------------------------------------------------------
    def _file_row(self, parent, title: str, browse_command,
                 drop_handler=None, placeholder: str = "Datapath"):
        frame = ttk.LabelFrame(parent, text=title, padding=(10, 8))
        entry = PlaceholderEntry(frame, placeholder=placeholder)
        entry.pack(side="left", fill="x", expand=True, padx=(0, 8))
        ttk.Button(frame, text="Browse", command=browse_command).pack(side="right")
        if HAS_DND and drop_handler is not None:
            entry.drop_target_register(DND_FILES)
            entry.dnd_bind("<<Drop>>", lambda event: drop_handler(event, entry))
        return frame, entry

    def _build_ui(self):
        main = ttk.Frame(self.root, padding=18)
        main.pack(fill="both", expand=True)
        for row in (6, 7):
            main.rowconfigure(row, weight=1)
        main.columnconfigure(0, weight=1)

        exp_frame, self.exp_entry = self._file_row(
            main, "Experimental Data", lambda: self._browse_file(self.exp_entry),
            self._on_drop)
        exp_frame.grid(row=0, column=0, columnspan=3, sticky="ew", pady=(0, 8))

        cal_frame, self.cal_entry = self._file_row(
            main, "Calculation Data", lambda: self._browse_file(self.cal_entry),
            self._on_drop)
        cal_frame.grid(row=1, column=0, columnspan=3, sticky="ew", pady=(0, 8))

        out_frame, self.out_entry = self._file_row(
            main, "Output Data", self._browse_out, self._on_drop_dir)
        out_frame.grid(row=2, column=0, columnspan=3, sticky="ew", pady=(0, 10))

        weight_frame, self.weight_entry = self._file_row(
            main, "Weighting Factor Excel (optional)",
            self._browse_weight_file, self._on_drop,
            placeholder="Datapath (Number, ExpAcc, Safety, PrimPress)")
        weight_frame.grid(row=3, column=0, columnspan=3, sticky="ew", pady=(0, 10))

        settings = ttk.Frame(main)
        settings.grid(row=4, column=0, columnspan=3, sticky="w", pady=(0, 6))

        self._field_widgets = {}
        fields = (
            ("f_cut", "Cut-Off Frequency", DEFAULT_F_CUT, self._info_cutoff),
            ("f_fix", "Fixed Frequency", DEFAULT_F_FIX, self._info_fixed),
            ("t_min", "Start Time", DEFAULT_T_MIN, None),
            ("t_max", "End Time", DEFAULT_T_MAX, None),
        )
        for key, label, default, info in fields:
            box = ttk.LabelFrame(settings, text=label, padding=5)
            box.pack(side="left", padx=(0, 18))
            inner = ttk.Frame(box)
            inner.pack()
            var = tk.StringVar(value=default)
            ttk.Entry(inner, textvariable=var, width=14).pack(side="left")
            if info is not None:
                ttk.Button(inner, text="?", width=2,
                           command=info).pack(side="left", padx=(4, 0))
            self._field_widgets[key] = var

        extra = ttk.Frame(main)
        extra.grid(row=5, column=0, columnspan=3, sticky="w", pady=(0, 10))
        aa_box = ttk.LabelFrame(extra, text="AA Calc Interval (s)", padding=5)
        aa_box.pack(side="left", padx=(0, 18))
        self.aa_step_var = tk.StringVar(value=DEFAULT_AA_STEP)
        ttk.Entry(aa_box, textvariable=self.aa_step_var, width=14).pack()

        mirror_box = ttk.LabelFrame(extra, text="Signal Mirroring", padding=5)
        mirror_box.pack(side="left")
        self.mirror_var = tk.BooleanVar(value=True)
        ttk.Checkbutton(mirror_box, text="Apply mirroring",
                        variable=self.mirror_var).pack(anchor="w")

        self.weights = ScrollableWeightFrame(main, text="Parameter Weights",
                                             padding=5)
        self.weights.grid(row=6, column=0, columnspan=3, sticky="nsew",
                          pady=(0, 8))
        self.weights.load_btn.configure(command=self._load_parameters)

        log_frame = ttk.LabelFrame(main, text="Log", padding=5)
        log_frame.grid(row=7, column=0, columnspan=3, sticky="nsew",
                       pady=(0, 8))
        self.log_text = tk.Text(log_frame, height=7, state="disabled",
                                font=("Consolas", 9), bg="#fafafa", wrap="word")
        scrollbar = ttk.Scrollbar(log_frame, orient="vertical",
                                  command=self.log_text.yview)
        self.log_text.configure(yscrollcommand=scrollbar.set)
        scrollbar.pack(side="right", fill="y")
        self.log_text.pack(fill="both", expand=True)

        controls = ttk.Frame(main)
        controls.grid(row=8, column=0, columnspan=3, sticky="ew")
        self.start_btn = ttk.Button(controls, text="Start",
                                    command=self._on_start)
        self.start_btn.pack(side="left", ipadx=20, ipady=2)
        self.stop_btn = ttk.Button(controls, text="Stop", state="disabled",
                                   command=self._on_stop)
        self.stop_btn.pack(side="left", padx=(8, 0), ipadx=16, ipady=2)
        self.progress = ttk.Progressbar(controls, mode="determinate",
                                        length=260)
        self.progress.pack(side="left", padx=(16, 8))
        self.status_var = tk.StringVar(value="Idle")
        ttk.Label(controls, textvariable=self.status_var).pack(side="left")

        if not HAS_DND:
            self._log("Tip: pip install tkinterdnd2 for drag & drop.")
        self._log("Tip: the same analysis is available headless via "
                  "python fftbm_cli.py --help")

    def _info_cutoff(self):
        self._show_info(
            "Cut-Off Frequency (f_cut)",
            "Cut-Off Frequency (f_cut)\n"
            "────────────────────────\n\n"
            "Controls which FFT frequency bins are included in the\n"
            "AA ratio calculation.\n\n"
            "  AA = Σ amp(f) / Σ amp_exp(f)   for f ≤ f_cut\n\n"
            "Amplitudes are single-sided (DC and Nyquist are not doubled),\n"
            "as in DRHARM. Also used to split kept vs. rejected bins in the\n"
            "FFT detail exports.\n\n"
            "If the experimental signal has no energy below f_cut, AA is\n"
            "undefined and reported as NaN (never as 0).",
        )

    def _info_fixed(self):
        self._show_info(
            "Fixed Frequency (f_fix)",
            "Fixed Frequency (f_fix)\n"
            "───────────────────────\n\n"
            "Controls the FFT resolution by determining NVAL — the number\n"
            "of equally spaced interpolation points used for the FFT.\n\n"
            "  NVAL = 2^⌈log₂(max(2 · f_fix · Δt, 2))⌉,  minimum 512\n"
            "  Δt   = End Time − Start Time\n\n"
            "• Higher f_fix → larger NVAL → finer frequency resolution,\n"
            "  but more computation.\n"
            "• f_fix must be ≥ f_cut; f_fix sets the resolution while\n"
            "  f_cut selects which bins count towards AA.",
        )

    # -- file helpers ------------------------------------------------------
    def _browse_file(self, entry: PlaceholderEntry):
        path = filedialog.askopenfilename(
            title="Select Excel file",
            filetypes=[("Excel workbook", "*.xlsx"), ("All files", "*.*")],
        )
        if path:
            entry.set_path(path)

    def _browse_out(self):
        path = filedialog.askdirectory(title="Select Output Directory")
        if path:
            self.out_entry.set_path(path)

    def _browse_weight_file(self):
        path = filedialog.askopenfilename(
            title="Select Weighting Factor Excel",
            filetypes=[("Excel workbook", "*.xlsx"), ("All files", "*.*")],
        )
        if not path:
            return
        self.weight_entry.set_path(path)
        self._weight_file_applied = False
        self._apply_weight_file()  # apply immediately, order must not matter

    def _show_info(self, title: str, message: str):
        messagebox.showinfo(title, message, parent=self.root)

    def _on_drop(self, event, entry: PlaceholderEntry):
        path = self._drop_path(event)
        if path:
            entry.set_path(path)
            if entry is self.weight_entry:
                self._weight_file_applied = False
                self._apply_weight_file()

    def _on_drop_dir(self, event, entry: PlaceholderEntry):
        path = self._drop_path(event)
        if not path:
            return
        if os.path.isfile(path):
            path = os.path.dirname(path)
        entry.set_path(path)

    @staticmethod
    def _drop_path(event) -> str:
        data = str(getattr(event, "data", "")).strip()
        if data.startswith("{"):
            end = data.find("}")
            if end > 0:
                data = data[1:end]
        return data.strip().strip('"').strip("'")

    # -- parameters and weights -------------------------------------------
    def _load_parameters(self):
        exp_path = self.exp_entry.get_value()
        if not exp_path:
            messagebox.showerror("Error", "Select the Experimental file first.",
                                 parent=self.root)
            return
        try:
            labels = core.read_parameter_labels(exp_path)
        except Exception as exc:
            messagebox.showerror("Error", f"Cannot read parameters:\n{exc}",
                                 parent=self.root)
            return
        self.weights.load_parameters(labels)
        self._weight_file_applied = False
        self._log(f"Loaded {len(labels)} parameters from experimental header.")
        self._apply_weight_file()

    def _apply_weight_file(self):
        path = self.weight_entry.get_value()
        if not path or not os.path.isfile(path):
            return
        if not self.weights.has_parameters():
            self._log("Weighting file selected; click 'Load Parameters' (or "
                      "Start) to apply it.")
            return
        if self._weight_file_applied:
            return
        try:
            values = core.read_weight_file(path)
        except Exception as exc:
            messagebox.showerror("Error", f"Cannot read weight Excel:\n{exc}",
                                 parent=self.root)
            return
        applied = self.weights.apply_factors(values)
        self._weight_file_applied = True
        self._log(f"Applied weighting factors for {applied} parameter(s).")
        missing = len(self.weights.param_names) - applied
        if missing > 0:
            self._log(f"WARNING: {missing} parameter(s) had no row in the "
                      "weighting file; their factors are unchanged.")

    # -- logging / polling -------------------------------------------------
    def _log(self, message: str):
        self.log_text.configure(state="normal")
        self.log_text.insert("end", message + "\n")
        self.log_text.see("end")
        self.log_text.configure(state="disabled")

    def _send(self, **message):
        """Thread-safe: only puts onto the queue, never touches Tk."""
        self._queue.put(message)

    def _poll(self):
        try:
            while not self._poll_stopped:
                message = self._queue.get_nowait()
                self._handle(message)
        except queue.Empty:
            pass
        if self._poll_stopped:
            return
        try:
            self.root.after(100, self._poll)
        except tk.TclError:  # window already gone
            self._poll_stopped = True

    def _handle(self, message: dict):
        kind = message.get("kind")
        if kind == "log":
            self._log(message["text"])
        elif kind == "progress":
            self.progress.configure(maximum=max(message["total"], 1),
                                    value=message["done"])
            self.status_var.set(
                f"Processing {message['done']}/{message['total']}: "
                f"{message['label']}"
            )
        elif kind == "done":
            self._finish()
            result = message["result"]
            text = (f"Analysis complete.\nFinal NVAL: {result.final_nval}\n"
                    f"Simple Mean AA: {result.simple_mean_aa:.6f}\n"
                    f"Weighted Mean AA: {result.weighted_mean_aa:.6f}")
            if result.skipped:
                text += f"\n\nSkipped: {', '.join(result.skipped)}"
            if result.warnings:
                text += f"\n\n{len(result.warnings)} warning(s); see the log."
            if not self._closing:
                messagebox.showinfo("Done", text, parent=self.root)
        elif kind == "error":
            self._finish()
            self._log(message.get("trace", ""))
            if not self._closing:
                messagebox.showerror("Error", message["message"],
                                     parent=self.root)
        elif kind == "cancelled":
            self._finish()
            self._log("Analysis cancelled.")
            if not self._closing:
                messagebox.showinfo("Cancelled",
                                    "The analysis was cancelled. Partial "
                                    "output files may exist.", parent=self.root)
        if self._closing and not self._running:
            self._poll_stopped = True
            self.root.destroy()

    def _finish(self):
        self._running = False
        self.start_btn.configure(state="normal")
        self.stop_btn.configure(state="disabled")
        self.progress.configure(value=0)
        self.status_var.set("Idle")

    # -- lifecycle ---------------------------------------------------------
    def _on_stop(self):
        if not self._running:
            return
        self._cancel.set()
        self.stop_btn.configure(state="disabled")
        self.status_var.set("Cancelling …")
        self._log("Cancellation requested; stopping after the current step.")

    def _on_close(self):
        if self._running:
            if not messagebox.askokcancel(
                "Quit", "An analysis is still running. Stop it and quit?",
                parent=self.root
            ):
                return
            self._closing = True
            self._cancel.set()
            self.status_var.set("Stopping before exit …")
            return
        self.root.destroy()

    # -- start -------------------------------------------------------------
    def _read_config(self) -> Optional[core.AnalysisConfig]:
        values = {}
        labels = {"f_cut": "Cut-Off Frequency", "f_fix": "Fixed Frequency",
                  "t_min": "Start Time", "t_max": "End Time"}
        problems = []
        for key, var in self._field_widgets.items():
            parsed = parse_number(var.get())
            if parsed is None:
                problems.append(f"{labels[key]} ('{var.get()}')")
            values[key] = parsed
        aa_step = parse_number(self.aa_step_var.get())
        if aa_step is None:
            problems.append(f"AA Calc Interval ('{self.aa_step_var.get()}')")
        if problems:
            messagebox.showerror(
                "Invalid input",
                "These fields must be numbers:\n  " + "\n  ".join(problems),
                parent=self.root,
            )
            return None
        try:
            return core.AnalysisConfig(
                t_min=values["t_min"], t_max=values["t_max"],
                f_cut=values["f_cut"], f_fix=values["f_fix"],
                aa_step=aa_step, do_mirror=self.mirror_var.get(),
            ).validate()
        except core.InputValidationError as exc:
            messagebox.showerror("Invalid input", str(exc), parent=self.root)
            return None

    def _on_start(self):
        exp_path = self.exp_entry.get_value()
        cal_path = self.cal_entry.get_value()
        out_dir = self.out_entry.get_value()
        for label, value in (("Experimental file", exp_path),
                             ("Calculation file", cal_path),
                             ("Output directory", out_dir)):
            if not value:
                messagebox.showerror("Error", f"Please set: {label}",
                                     parent=self.root)
                return
        for label, path in (("Experimental file", exp_path),
                            ("Calculation file", cal_path)):
            if not os.path.isfile(path):
                messagebox.showerror("Error", f"Not found:\n{path}",
                                     parent=self.root)
                return
        if not os.path.isdir(out_dir):
            try:
                os.makedirs(out_dir, exist_ok=True)
                self._log(f"Created output directory: {out_dir}")
            except OSError as exc:
                messagebox.showerror("Error", str(exc), parent=self.root)
                return

        config = self._read_config()
        if config is None:
            return

        if not self.weights.has_parameters():
            self._load_parameters()
            if not self.weights.has_parameters():
                return
        else:
            self._apply_weight_file()

        invalid = self.weights.invalid_parameters()
        if invalid:
            preview = ", ".join(invalid[:5])
            more = "" if len(invalid) <= 5 else f" (+{len(invalid) - 5} more)"
            messagebox.showerror(
                "Invalid weighting factors",
                "These parameters have a non-numeric or negative factor:\n  "
                f"{preview}{more}\n\nEnter a number >= 0 (a decimal comma is "
                "accepted).",
                parent=self.root,
            )
            return

        factors = self.weights.get_raw_factors()
        if factors and sum(factors.values()) <= 0:
            self._log("WARNING: all weighting factors are zero; uniform "
                      "weights will be used.")

        self._cancel.clear()
        self._running = True
        self.start_btn.configure(state="disabled")
        self.stop_btn.configure(state="normal")
        self._log("━" * 50)
        self.status_var.set("Starting …")

        self._worker = threading.Thread(
            target=self._run,
            args=(exp_path, cal_path, out_dir, config, factors),
            daemon=True,
        )
        self._worker.start()

    def _run(self, exp_path, cal_path, out_dir, config, factors):
        try:
            result = core.run_analysis_core(
                exp_path,
                cal_path,
                out_dir,
                t_min=config.t_min,
                t_max=config.t_max,
                f_cut=config.f_cut,
                f_fix=config.f_fix,
                aa_step=config.aa_step,
                do_mirror=config.do_mirror,
                weights=factors,
                log=lambda text: self._send(kind="log", text=text),
                should_cancel=self._cancel.is_set,
                on_progress=lambda done, total, label: self._send(
                    kind="progress", done=done, total=total, label=label),
            )
        except core.AnalysisCancelled:
            self._send(kind="cancelled")
        except core.InputValidationError as exc:
            self._send(kind="error", message=str(exc), trace="")
        except Exception as exc:  # pragma: no cover - defensive
            self._send(kind="error", message=f"{type(exc).__name__}: {exc}",
                       trace=traceback.format_exc())
        else:
            self._send(kind="done", result=result)


def main() -> int:  # pragma: no cover - requires a display
    try:
        AnalysisApp()
    except tk.TclError as exc:
        print(f"Cannot start the GUI: {exc}\n"
              "No display available? Use fftbm_cli.py instead.")
        return 1
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
