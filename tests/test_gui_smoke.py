"""GUI smoke test driven by a mock Tk toolkit.

This runs on machines without a display (and without Tk installed at all), so
the GUI's layout and validation logic stay covered in CI.  Only the widget
layer is mocked — the logic under test is the real :mod:`fftbm_gui` code.
"""

from __future__ import annotations

import importlib
import sys
import types

import pytest


class _Var:
    def __init__(self, master=None, value=None, **kwargs):
        self._value = value
        self._traces = []

    def get(self):
        return self._value

    def set(self, value):
        self._value = value
        for callback in list(self._traces):
            callback("", "", "write")

    def trace_add(self, _mode, callback):
        self._traces.append(callback)
        return f"trace{len(self._traces)}"

    def trace_remove(self, *_args):  # pragma: no cover - not used
        pass


class _Widget:
    def __init__(self, master=None, **kwargs):
        self.master = master
        self.options = dict(kwargs)
        self._children = []
        self._text = ""
        if master is not None and hasattr(master, "_children"):
            master._children.append(self)

    # geometry -------------------------------------------------------
    def pack(self, *args, **kwargs):
        return self

    def grid(self, *args, **kwargs):
        return self

    def grid_columnconfigure(self, *args, **kwargs):
        return self

    def columnconfigure(self, *args, **kwargs):
        return self

    def rowconfigure(self, *args, **kwargs):
        return self

    # state ----------------------------------------------------------
    def configure(self, *args, **kwargs):
        self.options.update(kwargs)
        return self

    config = configure

    def cget(self, key):
        return self.options.get(key)

    def bind(self, *_args, **_kwargs):
        return "binding"

    def bind_all(self, *_args, **_kwargs):
        return "binding"

    def unbind_all(self, *_args, **_kwargs):
        return None

    def destroy(self):
        self._children.clear()

    def winfo_children(self):
        return list(self._children)

    def winfo_exists(self):
        return 1

    def update_idletasks(self):
        return None

    def after(self, _delay, callback=None, *args):
        return "after-id"

    def bbox(self, *_args):
        return (0, 0, 100, 100)

    def itemconfig(self, *_args, **_kwargs):
        return None

    def create_window(self, *_args, **_kwargs):
        return 1

    def yview(self, *_args):
        return None

    def yview_scroll(self, *_args):
        return None

    def see(self, *_args):
        return None

    def focus_set(self):
        return None

    # text widget ----------------------------------------------------
    def insert(self, _index, text, *_args):
        self._text += str(text)

    def delete(self, *_args):
        self._text = ""

    def get(self, *_args):
        return self._text

    # entry ----------------------------------------------------------
    def set(self, value):
        self.options["textvariable"] = value

    def drop_target_register(self, *_args):
        return None

    def dnd_bind(self, *_args, **_kwargs):
        return None


class _Root(_Widget):
    def __init__(self, *args, **kwargs):
        super().__init__(None)
        self._protocols = {}
        self._title = ""
        self._geometry = ""
        self.destroyed = False

    def title(self, text):
        self._title = text

    def geometry(self, value):
        self._geometry = value

    def minsize(self, *_args):
        return None

    def protocol(self, name, handler):
        self._protocols[name] = handler

    def mainloop(self, *_args):
        return None

    def destroy(self):
        self.destroyed = True


class _Messagebox:
    def __init__(self):
        self.calls = []

    def _record(self, kind):
        def handler(title, message, **_kwargs):
            self.calls.append((kind, title, message))
            return True
        return handler

    def __getattr__(self, name):
        return self._record(name)


def _install_mock_tk(monkeypatch):
    """Install a mock tkinter package if the real one cannot be used here."""
    tk = types.ModuleType("tkinter")
    for attr in ("Tk", "Canvas", "Text", "Entry", "TclError", "StringVar",
                 "BooleanVar", "Frame"):
        setattr(tk, attr, _Widget)
    tk.Tk = _Root
    tk.StringVar = _Var
    tk.BooleanVar = _Var
    tk.TclError = type("TclError", (Exception,), {})
    ttk = types.ModuleType("tkinter.ttk")
    for attr in ("Frame", "LabelFrame", "Entry", "Button", "Label",
                 "Checkbutton", "Scrollbar", "Progressbar", "Separator"):
        setattr(ttk, attr, _Widget)
    filedialog = types.ModuleType("tkinter.filedialog")
    filedialog.askopenfilename = lambda **_kw: ""
    filedialog.askdirectory = lambda **_kw: ""
    messagebox = _Messagebox()
    mb = types.ModuleType("tkinter.messagebox")
    for name in ("showerror", "showinfo", "showwarning", "askokcancel"):
        setattr(mb, name, getattr(messagebox, name))
    tk.ttk, tk.filedialog, tk.messagebox = ttk, filedialog, mb

    for name, module in (("tkinter", tk), ("tkinter.ttk", ttk),
                         ("tkinter.filedialog", filedialog),
                         ("tkinter.messagebox", mb)):
        monkeypatch.setitem(sys.modules, name, module)
    monkeypatch.setitem(sys.modules, "tkinterdnd2", None)
    monkeypatch.delitem(sys.modules, "fftbm_gui", raising=False)
    module = importlib.import_module("fftbm_gui")
    return module, messagebox


@pytest.fixture
def gui(monkeypatch):
    module, messagebox = _install_mock_tk(monkeypatch)
    app = module.AnalysisApp(run_mainloop=False)
    return app, module, messagebox


def test_app_builds_with_documented_defaults(gui):
    app, module, _ = gui
    assert app.root._title == "FFT AA-Ratio Analysis"
    assert app._field_widgets["f_cut"].get() == module.DEFAULT_F_CUT
    assert app._field_widgets["t_max"].get() == "299.95"
    assert app.aa_step_var.get() == "40.0"
    assert app.mirror_var.get() is True
    assert app._running is False


def test_start_requires_paths(gui):
    app, _module, messagebox = gui
    app._on_start()
    assert messagebox.calls and "Please set" in messagebox.calls[-1][2]
    assert app._running is False


def test_invalid_numbers_block_the_run(gui, tmp_path):
    app, _module, messagebox = gui
    exp = tmp_path / "e.xlsx"
    exp.write_bytes(b"x")
    app.exp_entry.set_path(str(exp))
    app.cal_entry.set_path(str(exp))
    app.out_entry.set_path(str(tmp_path / "out"))
    app._field_widgets["t_min"].set("abc")
    app._on_start()
    assert any("must be numbers" in call[2] for call in messagebox.calls)
    assert app._running is False


def test_read_config_accepts_decimal_comma(gui):
    app, module, _ = gui
    app._field_widgets["f_cut"].set("0,5")
    app._field_widgets["t_max"].set("299,95")
    config = app._read_config()
    assert isinstance(config, module.core.AnalysisConfig)
    assert config.f_cut == pytest.approx(0.5)
    assert config.t_max == pytest.approx(299.95)


def test_read_config_enforces_fix_ge_cut(gui):
    app, _module, messagebox = gui
    app._field_widgets["f_cut"].set("2.0")
    app._field_widgets["f_fix"].set("1.0")
    assert app._read_config() is None
    assert any("Fixed Frequency" in call[2] for call in messagebox.calls)


def test_weight_table_flags_invalid_entries(gui):
    app, _module, _ = gui
    app.weights.load_parameters(["alpha", "beta"])
    app.weights.sr_vars["alpha"].set("oops")
    assert app.weights.invalid_parameters() == ["alpha"]
    assert app.weights.prod_vars["alpha"].get() == "invalid"


def test_weight_table_normalises_products(gui):
    app, _module, _ = gui
    app.weights.load_parameters(["alpha", "beta"])
    app.weights.ea_vars["alpha"].set("3")
    factors = app.weights.get_raw_factors()
    assert factors["alpha"] == pytest.approx(3.0)
    assert factors["beta"] == pytest.approx(1.0)
    assert app.weights.norm_vars["alpha"].get() == "0.75"


def test_weight_file_is_applied_after_selection(gui, tmp_path):
    """Regression: weights were only applied if loaded before the parameters."""
    app, module, _ = gui
    import pandas as pd

    time = [1.0, 2.0, 3.0, 4.0]
    exp = tmp_path / "e.xlsx"
    pd.DataFrame([[None, "alpha", "beta"]] +
                 [[t, 0.0, 0.0] for t in time]).to_excel(
        exp, header=None, index=False
    )
    weights = tmp_path / "w.xlsx"
    pd.DataFrame([[1, 2.0, 1.0, 1.0], [2, 1.0, 1.0, 1.0]]).to_excel(
        weights, header=None, index=False
    )
    app.exp_entry.set_path(str(exp))
    app._load_parameters()          # parameters first ...
    app.weight_entry.set_path(str(weights))
    app._apply_weight_file()        # ... weights afterwards
    assert app.weights.ea_vars["alpha"].get() == "2"
    assert app.weights.get_raw_factors()["alpha"] == pytest.approx(2.0)


def test_cancel_button_sets_event(gui):
    app, _module, _ = gui
    app._running = True
    app._on_stop()
    assert app._cancel.is_set()
    assert "Cancelling" in app.status_var.get()


def test_close_while_running_keeps_window_alive(gui):
    app, _module, messagebox = gui
    app._running = True
    app._on_close()
    assert app._closing is True and app._cancel.is_set()
    assert app.root.destroyed is False
    # once the worker reports finished, the window is destroyed
    app._running = False
    app._handle({"kind": "cancelled"})
    assert app.root.destroyed is True


def test_progress_and_done_messages_update_ui(gui):
    app, module, _ = gui
    app._handle({"kind": "progress", "done": 1, "total": 2, "label": "alpha"})
    assert "alpha" in app.status_var.get()
    result = module.core.AnalysisResult(final_nval=1024)
    app._running = True
    app._handle({"kind": "done", "result": result})
    assert app._running is False
    assert app.status_var.get() == "Idle"
