# FFTBM — FFT-Based Method (FFTBM) AA-Ratio Analysis Tool

Quantifies the agreement between experimental and calculated (simulated)
time series by comparing frequency-domain amplitudes below a cut-off
frequency, and reports the **Average Amplitude (AA) ratio** per parameter.

```
AA = Σ amp_diff(f) / Σ amp_exp(f)      for f ≤ f_cut,   diff = cal − exp
```

A lower AA means better agreement. The tool provides a Tk GUI, a headless CLI
and an importable Python API, and writes Excel/CSV/PNG results.

---

## Table of contents

1. [Quick start](#1-quick-start)
2. [Dependencies](#2-dependencies)
3. [Repository layout](#3-repository-layout)
4. [Input requirements](#4-input-requirements)
5. [GUI](#5-gui)
6. [Command line](#6-command-line)
7. [Python API](#7-python-api)
8. [How it works](#8-how-it-works)
9. [Weighting system](#9-weighting-system)
10. [Output files](#10-output-files)
11. [Reading the results](#11-reading-the-results)
12. [What changed in this version](#12-what-changed-in-this-version)
13. [Testing and CI](#13-testing-and-ci)
14. [Troubleshooting](#14-troubleshooting)
15. [License](#15-license)

---

## 1. Quick start

```bash
python -m venv .venv && source .venv/bin/activate    # Windows: .venv\Scripts\activate
pip install -r requirements.txt

# GUI
python FFTBM_GUI.py

# or headless, using the bundled example data
python fftbm_cli.py \
    --exp tests/data/Experimental_data.xlsx \
    --cal tests/data/Calculation_data.xlsx \
    --out results/example \
    --weights tests/data/Weighting_Testcase.xlsx
```

The example run (28 parameters, 100–299.95 s, 40 s step) prints:

```
Simple Mean AA   : 0.206139
Weighted Mean AA : 0.109871
```

and writes `results/example/final_aa_summary.xlsx`. One parameter
(`Mass flow PORV integral`) is reported as `NaN` because its spectrum has no
energy below 0.5 Hz — see [§8.5](#85-when-aa-is-undefined).

---

## 2. Dependencies

| Package | Purpose |
|---|---|
| `numpy` | FFT, interpolation, numerics |
| `pandas` | reading/writing Excel and CSV |
| `openpyxl` | **required** for every `.xlsx` read/write |
| `matplotlib` | plots (Agg backend, no display needed) |
| `tkinter` | GUI only (part of standard Python; Debian/Ubuntu: `sudo apt install python3-tk`) |
| `tkinterdnd2` | *optional* — drag & drop in the GUI |
| `pytest` | *optional* — running the test-suite |

**Python ≥ 3.9.** `scipy` is no longer required (interpolation now uses
`numpy.interp`).

```bash
pip install -r requirements.txt          # runtime
pip install -r requirements-dev.txt      # runtime + tests
pip install tkinterdnd2                  # optional drag & drop
```

---

## 3. Repository layout

| Path | Content |
|---|---|
| `fftbm_core.py` | numerics, validation, analysis and exports — imports **no** GUI toolkit, safe on headless servers |
| `fftbm_gui.py` | Tk GUI (widgets, worker thread, message queue) |
| `fftbm_cli.py` | command-line interface |
| `FFTBM_GUI.py` | backwards-compatible launcher for the GUI |
| `tests/` | pytest suite; `tests/data/` holds the example workbooks |
| `.github/workflows/ci.yml` | CI: tests on Python 3.9–3.12 plus a CLI smoke run |

The bundled example files are `tests/data/Experimental_data.xlsx`
(28 parameters, 10,144 rows, 1–10,144 s), `tests/data/Calculation_data.xlsx`
(8,961 rows, 1–13,187 s) and `tests/data/Weighting_Testcase.xlsx`. They are
about 4.8 MB together; if the repository grows further, move large fixtures to
Git LFS rather than committing more binaries.

---

## 4. Input requirements

### 4.1 Experimental data (`*.xlsx`)

- **Row 1:** column 0 is ignored, columns 1…N hold the parameter names.
- **Row 2 onward:** column 0 = time [s], columns 1…N = measured values.

### 4.2 Calculation data (`*.xlsx`)

Same layout, and the header row **must match the experimental file exactly**
(same names in the same order). The names are compared before the analysis
starts; a reordered or differently-sized calculation file is rejected with an
explicit error instead of silently producing mis-attributed results.

### 4.3 Weighting factors (optional `*.xlsx`)

No header row, at least 4 columns; extra columns are ignored:

| Column | Content |
|---|---|
| 0 | Parameter number (1-based, matches the experimental column order) |
| 1 | Experimental Accuracy (EA) |
| 2 | Safety Relevance (SR) |
| 3 | Primary Pressure Normalization (PPN) |

Factors must be finite and ≥ 0; a decimal comma (`0,8`) is accepted.
Invalid rows are reported instead of being replaced by a default of 1.0.

### 4.4 Any time column

Times may be numbers or Excel datetimes (converted to seconds from the first
sample). They are sorted, duplicate timestamps dropped, and unusable samples
(`""`, text, `NaN`, `inf`) removed per parameter — each removal is logged.

Only `.xlsx` is supported; `.xls` needs `xlrd`, and CSV should be converted
first.

---

## 5. GUI

`python FFTBM_GUI.py` opens "FFT AA-Ratio Analysis":

1. **Experimental Data** → `.xlsx` (Browse or drag & drop).
2. **Calculation Data** → `.xlsx` with a matching header.
3. **Output Data** → output folder (created if missing).
4. **Weighting Factor Excel** *(optional)* — applied as soon as it is selected,
   in any order relative to loading parameters.
5. **Parameter Weights** — per-parameter EA/SR/PPN with live product and
   normalized weight; "Set All" applies values to every row. Non-numeric or
   negative entries are marked `invalid` and block the start.
6. **Start** / **Stop** — the analysis runs in a worker thread with a progress
   bar; Stop cancels after the current step. Closing the window while a run is
   active asks whether to stop.

Defaults: Cut-Off Frequency `0.5` Hz, Fixed Frequency `1.0` Hz, Start Time
`100.0` s, End Time `299.95` s, AA Calc Interval `40.0` s, mirroring on.

Validation before the run: Start < End, AA interval > 0, `f_fix ≥ f_cut`,
all numeric fields parse, no invalid weighting factors, input files exist.

---

## 6. Command line

```
python fftbm_cli.py --exp EXP.xlsx --cal CAL.xlsx --out DIR
                    [--t-min 100] [--t-max 299.95]
                    [--f-cut 0.5] [--f-fix 1.0] [--aa-step 40]
                    [--no-mirror] [--weights W.xlsx]
                    [--no-plots] [--no-fft-details] [--quiet]
```

`python fftbm_cli.py --help` lists every option with its default.

Exit codes: `0` success, `2` invalid input, `3` cancelled, `1` unexpected
error. The final table is printed to stdout and also written to
`<out>/final_aa_summary.xlsx`.

---

## 7. Python API

```python
import fftbm_core as core

result = core.run_analysis_core(
    "exp.xlsx", "cal.xlsx", "results/",
    t_min=100.0, t_max=299.95, f_cut=0.5, f_fix=1.0, aa_step=40.0,
    do_mirror=True,
    weights={"Temperature cold leg loop 1": 3.0},   # raw factors, not normalised
    should_cancel=lambda: False,                    # cooperative cancellation
    on_progress=lambda done, total, label: None,
    log=print,
)
print(result.simple_mean_aa, result.weighted_mean_aa)
print(result.skipped, result.skip_reasons, result.warnings)
```

`weights=None` means uniform weights, so the weighted mean equals the simple
mean (it does not become `NaN`). Keys may be labels, 1-based numbers or the
original header names. Unknown keys produce a warning; negative or
non-numeric factors raise `InputValidationError`.

The numerics are usable on their own — `clean_series`, `interpolate_signal`,
`fft_spectrum`, `aa_ratio`, `calculate_nval` — and are covered by tests.

---

## 8. How it works

### 8.1 Time points

End times are `t_min + aa_step`, `t_min + 2·aa_step`, … and finally `t_max`
exactly (computed without accumulated floating-point drift).

### 8.2 NVAL

```
NVAL = 2^⌈log₂(max(2 · f_fix · Δt, 2))⌉,   minimum 512,   Δt = end − start
```

`f_fix` sets the frequency resolution (how many points are transformed);
`f_cut` selects which bins count towards AA. NVAL is recomputed for every
time point, so the bin spacing changes along the AA-vs-time curve.

### 8.3 Preparation

Each parameter is cleaned (non-finite/text samples dropped, time sorted and
deduplicated), then both signals are resampled to `NVAL` equally spaced points
between `t_min` and the current end time using linear interpolation. Points
outside the measured range are held at the nearest value, and the fraction of
such points is reported as a warning — the window should normally stay inside
the data.

### 8.4 FFT

With mirroring enabled the signal is extended by its mirror image, which halves
the bin spacing (and removes the discontinuity at the wrap point). The
transform is `numpy.fft.rfft`; amplitudes are **single-sided**:

```
amp[0] = |X_0|/N        amp[k] = 2|X_k|/N (0 < k < N/2)      amp[N/2] = |X_N/2|/N
```

This is the DRHARM convention: DC and Nyquist are not doubled. (An independent
pure-Python radix-2 FFT, `fft_cooley_tukey`, is kept as the reference the
test-suite checks NumPy against.) Amplitudes are therefore twice the raw
`|rfft|/N` magnitude — relevant when comparing against other tools.

### 8.5 When AA is undefined

If the experimental signal has (almost) no energy in the band the ratio is
mathematically undefined. It is then reported as **`NaN`**, never as `0`
— a `0` would read as perfect agreement — and the parameter is excluded from
that row's mean (see `AA_N_Params`).

### 8.6 Means

- `AA_Mean` — arithmetic mean over parameters with a defined AA in that row.
- `AA_Weighted_Mean` — `Σ wᵢ·AAᵢ / Σ wᵢ` over the same parameters, using the
  normalized product weights below.

---

## 9. Weighting system

Three factors per parameter:

| Factor | Abbreviation | Description |
|---|---|---|
| Experimental Accuracy | EA | confidence in the measurement |
| Safety Relevance | SR | importance from a safety perspective |
| Primary Pressure Normalization | PPN | pressure-related normalization |

```
Product_i          = EA_i · SR_i · PPN_i
NormalizedWeight_i = Product_i / Σ_j Product_j
```

All factors default to `1.0`. A factor of `0` removes that parameter from the
weighted mean (it still appears in the unweighted mean); if every product is
zero, uniform weights are used with a warning. Factors can be entered by hand
in the GUI, applied to all rows at once, or loaded from an Excel file.

---

## 10. Output files

All files are written to the selected output directory. Per-parameter files are
prefixed with the 1-based parameter index (`01_…`, `02_…`), which keeps names
unique even when headers contain duplicates or reserved words.

| File | Content |
|---|---|
| `<NN_label>_fft_details.xlsx` | `Full_Spectrum`, `Kept_Below_Cutoff`, `Rejected_Above_Cutoff`; columns `Frequency_Hz`, `Exp_Amplitude`, `Diff_Amplitude`. **Dominates run time** — disable with `--no-fft-details` |
| `<NN_label>_processed_input_data.csv` | processed (interpolated/mirrored) signals: `Relative_Time`, `Exp_Processed`, `Cal_Processed` |
| `<NN_label>_mirrored.png` | experimental vs calculated in the time domain |
| `<NN_label>_aa_growth.png` | AA ratio vs window length |
| `aa_ratio_wide_summary.csv` | one row per time point: `Time_End`, `NVAL`, `FFT_Sampling_Freq_Hz`, one column per parameter, `AA_Mean`, `AA_N_Params`, `AA_Weighted_Mean` |
| `final_aa_summary.xlsx` | primary results: `Parameter`, `Final_AA`, `Normalized_Weight`, `Weighted_AA_Contribution`, `Status`, followed by Simple and Weighted Mean AA |
| `fft_filtering_efficiency_summary.xlsx` | `Total_Amplitude_Sum`, `Kept_Amplitude_Sum`, `Signal_Retained_Pct`, `Status` per parameter (`NaN`, not the string `"SKIPPED"`, for skipped parameters) |
| `aa_mean_comparison.png` | simple vs weighted mean AA over time |
| `run_summary.json` | machine-readable run record: configuration, weights, warnings, skipped parameters, final means |

---

## 11. Reading the results

- **`final_aa_summary.xlsx`** is the primary result; the last two rows are the
  overall simple and weighted mean AA.
- AA ≈ 0 → excellent agreement; AA < 0.5 → good; AA > 1 → the difference signal
  dominates.
- `Status` explains every row: `ok`, `AA undefined`, or the reason a parameter
  was skipped (for example "not enough valid samples after cleaning").
- `Signal_Retained_Pct` shows how much of the spectral amplitude lies below the
  cut-off; if it is low, `f_cut` is probably too small.
- `AA_N_Params` tells you how many parameters actually contributed to a row —
  compare it with the parameter count when AA values are `NaN`.

---

## 12. What changed in this version

Behaviour changes worth knowing when comparing against older results:

1. **Undefined AA is `NaN`, not `0`.** Previously a parameter with no
   experimental energy in the band scored a "perfect" `0` and was averaged in;
   it now yields `NaN` and is excluded from that row's mean. On the bundled
   fixture this moves the simple mean from `0.198777` to `0.206139`.
2. **Uniform weights by default.** `weights=None` no longer produces a `NaN`
   weighted mean or zero contributions.
3. **Validation instead of silent skips.** Mismatched headers, differing column
   counts, non-numeric factors, negative weights and out-of-range settings now
   raise errors naming the problem.
4. **`NaN`/`inf`/text/blank cells are removed** (they used to reach the FFT and
   silently poison a whole parameter).
5. **Parameter columns can no longer collide** with each other or with reserved
   result columns (`NVAL`, `AA_Mean`, …); duplicates are renamed and reported.
6. **Output names carry an index prefix**, and skipped parameters are `NaN`
   with a `Status` column instead of `"SKIPPED"` strings.
7. **Faster and leaner:** `numpy.fft` replaces the pure-Python FFT (93× faster
   at 8,192 points, 551× at 65,536; per-parameter AA values are identical to
   ~1e-15),
   inputs are read once, the filtering summary is computed in memory instead of
   re-reading workbooks, and `scipy` is no longer needed.
8. **Cancellable, thread-safe GUI** and a new CLI/API path.

---

## 13. Testing and CI

```bash
pip install -r requirements-dev.txt
python -m pytest -q
```

72 tests cover the FFT reference implementation, single-sided amplitudes,
NVAL/time-grid boundaries, cleaning and interpolation, weight handling,
cancellation, every regression listed above, the CLI exit codes, the GUI's
validation and message handling (driven by a mock toolkit, so no display is
needed), and a golden run on the bundled fixtures.

CI (`.github/workflows/ci.yml`) runs it on Python 3.9–3.12 and smoke-tests the
CLI against `tests/data/`.

---

## 14. Troubleshooting

| Issue | Solution |
|---|---|
| `ModuleNotFoundError: openpyxl` | `pip install openpyxl` — required for all `.xlsx` files |
| `Excel file format cannot be determined` | `.xls` is not supported; save as `.xlsx` |
| `Experimental and calculation files have different parameter names/order` | reorder the calculation sheet to match the experimental header |
| "No display available" | use `fftbm_cli.py`; the GUI needs a desktop session |
| Drag & drop not working | `pip install tkinterdnd2` |
| "These parameters have a non-numeric or negative factor" | fix the highlighted rows; decimal comma is accepted |
| AA is `NaN` for one parameter | no experimental energy below `f_cut`; check `Signal_Retained_Pct` or lower the cut-off |
| Analysis is slow | disable `--no-fft-details`/plots, raise AA Calc Interval, lower Fixed Frequency |
| "…of the interpolation grid lies outside the measured range" | the window extends past the data; shorten `t_max` |

---

## 15. License

GNU General Public License v3.0 — see [`LICENSE`](LICENSE).

The FFTBM method and the DRHARM-style spectral output follow the formulation
used in thermal-hydraulic code validation (AA ratio with EA/SR/PPN weighting).
