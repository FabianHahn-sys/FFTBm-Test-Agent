# README — FFT-Based Method (FFTBM) AA-Ratio Analysis Tool

---

## Table of Contents

1. [Overview](#overview)
2. [Dependencies](#dependencies)
3. [How to Run](#how-to-run)
4. [Input Requirements](#input-requirements)
5. [GUI Parameters](#gui-parameters)
6. [How It Works](#how-it-works)
7. [Weighting System](#weighting-system)
8. [Output Files](#output-files)
9. [Troubleshooting & Notes](#troubleshooting--notes)

---

## 1. Overview

This application performs **FFT-Based Method (FFTBM) analysis** to quantify the agreement between experimental and calculated (simulated) time-series data. It computes the **Average Amplitude (AA)** for each measured parameter by comparing frequency-domain amplitudes of the difference signal against the experimental signal .

The AA ratio is defined as:

$$AA = \frac{\sum \text{amp}_{\text{diff}}(f)}{\sum \text{amp}_{\text{exp}}(f)} \quad \text{for } f \leq f_{\text{cut}}$$

where `diff = calculated − experimental`. A lower AA indicates better agreement between the calculation and the experiment .

The tool provides a **tkinter-based GUI** with optional drag-and-drop support and produces per-parameter and summary results as Excel/CSV files and PNG plots .

---

## 2. Dependencies

| Package | Purpose |
|---|---|
| `numpy` | Numerical operations, FFT data handling |
| `pandas` | Reading/writing Excel and CSV files |
| `scipy` | `interp1d` for linear interpolation |
| `matplotlib` | Plot generation (runs in `Agg` backend) |
| `tkinter` | GUI framework (standard library) |
| `tkinterdnd2` | *Optional* — enables drag-and-drop file selection |

Install required packages:

```bash
pip install numpy pandas scipy matplotlib
pip install tkinterdnd2   # optional, for drag & drop
```



---

## 3. How to Run

```bash
python "FFTBM GUI_210726.py"
```

The main GUI window ("FFT AA-Ratio Analysis") will open .

---

## 4. Input Requirements

### 4.1 Experimental Data File (`.xlsx`)

- **Row 1 (header):** Column 0 is ignored; columns 1..N contain **parameter names** .
- **Row 2 onward (data):** Column 0 = time values; columns 1..N = measured values for each parameter.

### 4.2 Calculation Data File (`.xlsx`)

- Must follow the **exact same layout** as the experimental file (same number of columns, same parameter order).
- **Row 1** is skipped; **Row 2 onward:** Column 0 = time; columns 1..N = calculated values .

### 4.3 Weighting Factor Excel (optional)

An Excel file with **4 columns** (no header row):

| Column | Content |
|---|---|
| 0 | Parameter number (1-based index) |
| 1 | Experimental Accuracy factor |
| 2 | Safety Relevance factor |
| 3 | Primary Pressure Normalization factor |

Additional columns are ignored. Values are applied to matching parameters by index .

### 4.4 Output Directory

A folder where all results will be saved. If it does not exist, the tool will attempt to create it .

---

## 5. GUI Parameters

| Field | Default | Description |
|---|---|---|
| **Cut-Off Frequency** (`f_cut`) | `0.5` Hz | Only FFT bins at frequencies ≤ this value are included in the AA ratio calculation . |
| **Fixed Frequency** (`f_fix`) | `1.0` Hz | Controls NVAL (FFT resolution). Must be ≥ Cut-Off Frequency . |
| **Start Time** (`t_min`) | `100.0` s | Beginning of the analysis window. |
| **End Time** (`t_max`) | `299.95` s | End of the analysis window. |
| **AA Calc Interval** | `40.0` s | Step size for the progressive AA calculation . |
| **Signal Mirroring** | `ON` | Mirrors the signal to reduce spectral leakage (doubles signal length for FFT) . |



### NVAL Calculation

The number of equally spaced interpolation points is determined by:

$$\text{NVAL} = 2^{\lceil \log_2(\max(2 \cdot f_{\text{fix}} \cdot \Delta t,\; 2)) \rceil}$$

with a minimum of **512** (2⁹), where Δt = End Time − Start Time .

> **Key distinction:** `f_fix` controls the FFT *resolution* (how many points); `f_cut` controls which frequency bins *count* toward the AA ratio.

### Validation Rules

- Start Time must be **<** End Time .
- AA interval must be **> 0** .
- Fixed Frequency must be **≥** Cut-Off Frequency .

---

## 6. How It Works

### 6.1 Data Reading & Cleaning

1. Parameter names are extracted from row 1 of the experimental file .
2. Non-numeric values are filtered out via `clean_data()` — a mask is built and only valid (parseable as float) entries are kept .

### 6.2 Time-Point Grid

A series of end-times is generated from `t_min + aa_step` to `t_max` in steps of `aa_step`. For each time point, NVAL is computed using `calculate_nval()` .

### 6.3 Per-Parameter Processing Loop

For each parameter and each time point :

1. **Interpolation** — Experimental and calculated signals are interpolated to exactly NVAL equally spaced points between `t_min` and the current end time using `robust_interpolation()` (linear, with edge-value extrapolation) .

2. **Mirroring** (if enabled) — The interpolated signal is concatenated with its reverse, doubling the length. This reduces spectral leakage artifacts .

3. **FFT** — A custom **Cooley-Tukey radix-2** FFT is applied (`fft_cooley_tukey()`), followed by `mimic_drharm_output()` which repackages the raw FFT output into a DRHARM-style amplitude/phase format .

4. **Amplitude Calculation** — For each frequency bin up to `f_cut`, the amplitude $\sqrt{r^2 + im^2}$ is computed and averaged :

   $$\text{avg\_amp} = \frac{1}{N_{\text{bins}}} \sum_{f \leq f_{\text{cut}}} \sqrt{r^2 + im^2}$$

5. **AA Ratio** — The ratio of average amplitude of the *difference signal* (`cal − exp`) to the average amplitude of the *experimental signal* :

   $$AA = \frac{\text{avg\_amp}(\text{diff})}{\text{avg\_amp}(\text{exp})}$$

   If the experimental amplitude is near zero (< 1e-12), AA is set to 0.

### 6.4 Post-Processing

After all parameters are processed :

- **Simple Mean AA** = arithmetic mean of AA across all valid parameters.
- **Weighted Mean AA** = weighted average using normalized weights:

$$AA_{\text{weighted}} = \frac{\sum_i w_i \cdot AA_i}{\sum_i w_i}$$

---

## 7. Weighting System

The tool uses a **three-factor weighting** scheme per parameter :

| Factor | Abbreviation | Description |
|---|---|---|
| Experimental Accuracy | EA | Confidence in the measurement |
| Safety Relevance | SR | Importance from a safety perspective |
| Primary Pressure Normalization | PPN | Pressure-related normalization factor |

### Calculation

For each parameter *i* :

$$\text{Product}_i = EA_i \times SR_i \times PPN_i$$

$$\text{Normalized Weight}_i = \frac{\text{Product}_i}{\sum_j \text{Product}_j}$$

All factors default to **1.0**. The "Set All" toolbar allows batch-setting all parameters at once . Weights can also be loaded from the optional Excel file .

---

## 8. Output Files

All outputs are saved to the selected output directory.

### 8.1 Per-Parameter Files

| File | Content |
|---|---|
| `<param>_fft_details.xlsx` | Three sheets: `Full_Spectrum` (all bins), `Kept_Below_Cutoff` (f ≤ f_cut), `Rejected_Above_Cutoff` (f > f_cut). Columns: `Frequency_Hz`, `Exp_Amplitude`, `Diff_Amplitude` . |
| `<param>_processed_input_data.csv` | Processed (interpolated/mirrored) time-domain signals: `Relative_Time`, `Exp_Processed`, `Cal_Processed` . |
| `<param>_mirrored.png` | Time-domain plot of experimental vs. calculated signals (with mirror point if enabled) . |
| `<param>_aa_growth.png` | AA ratio vs. time — shows how the AA ratio evolves as the analysis window grows . |

### 8.2 Summary Files

| File | Content |
|---|---|
| `aa_ratio_wide_summary.csv` | Wide-format table: rows = time points, columns = `Time_End`, `NVAL`, `FFT_Sampling_Freq_Hz`, per-parameter AA values, `AA_Mean`, `AA_Weighted_Mean` . |
| `final_aa_summary.xlsx` | One row per parameter with `Final_AA`, `Normalized_Weight`, `Weighted_AA_Contribution`, plus summary rows for Simple Mean AA and Weighted Mean AA . |
| `fft_filtering_efficiency_summary.xlsx` | Per parameter: `Total_Amplitude_Sum`, `Kept_Amplitude_Sum`, `Signal_Retained_Pct` — shows how much of the signal energy falls below the cut-off . |
| `aa_mean_comparison.png` | Overlay plot of Simple Mean AA and Weighted Mean AA over time . |

### 8.3 How to Read the Key Results

- **`final_aa_summary.xlsx`** is the primary results file. Look at the bottom rows for the overall Simple Mean AA and Weighted Mean AA .
- **AA Ratio interpretation:**
  - **AA ≈ 0** → excellent agreement (difference signal has negligible amplitude).
  - **AA < 0.5** → generally good agreement.
  - **AA > 1.0** → the difference signal dominates; poor agreement.
- **`Signal_Retained_Pct`** in the filtering summary tells you whether your cut-off frequency is capturing the relevant signal content .

---

## 9. Troubleshooting & Notes

| Issue | Solution |
|---|---|
| Drag & drop not working | Install `tkinterdnd2`: `pip install tkinterdnd2` . |
| "Fixed Frequency must be ≥ Cut-Off Frequency" | Increase `f_fix` or decrease `f_cut` . |
| Parameter skipped | Check the log — parameters are skipped if fewer than 2 valid data points exist after cleaning . |
| All weights are zero | Ensure parameters are loaded (click **Load Parameters** or select the experimental file first) . |
| Analysis seems slow | Reduce `f_fix` (lowers NVAL) or increase `AA Calc Interval`. Higher NVAL means more FFT computation . |
| Application closes during analysis | A confirmation dialog will appear if analysis is still running . |

### Threading

The analysis runs in a **background thread** so the GUI remains responsive. Log messages are passed via a queue and polled every 100 ms .

---

*Script file: `FFTBM GUI_210726.py`*
