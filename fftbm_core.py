"""FFTBM core — FFT-Based Method (FFTBM) AA-ratio analysis.

This module contains *all* numerics, validation and file I/O of the tool and
imports no GUI toolkit.  It can therefore be used from a headless server, a
CI job, a notebook or the command line (see :mod:`fftbm_cli`).

Scientific convention
---------------------
Amplitudes are **single-sided**::

    amp[0]      = |X_0| / N            (DC)
    amp[k]      = 2 |X_k| / N          (1 <= k < N/2)
    amp[N/2]    = |X_{N/2}| / N        (Nyquist)

which is the DRHARM-style convention produced by :func:`mimic_drharm_output`.
:func:`fft_spectrum` reproduces it exactly with ``numpy.fft`` (verified to
~1e-16 relative in the test-suite).

AA ratio
--------
``AA = mean(amp_diff[f <= f_cut]) / mean(amp_exp[f <= f_cut])`` with
``diff = cal - exp``.  If the experimental signal has no energy in the band
the ratio is mathematically undefined; in that case ``NaN`` is reported
(never ``0``, which would read as a perfect score).
"""

from __future__ import annotations

import json
import math
import os
import re
import traceback
from dataclasses import dataclass, field
from typing import Callable, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

__all__ = [
    "FFTBMError",
    "InputValidationError",
    "AnalysisCancelled",
    "AnalysisConfig",
    "CleanSeries",
    "AnalysisResult",
    "clean_series",
    "clean_data",
    "calculate_nval",
    "build_time_points",
    "interpolate_signal",
    "robust_interpolation",
    "fft_cooley_tukey",
    "mimic_drharm_output",
    "fft_spectrum",
    "perform_fft_analysis",
    "aa_ratio",
    "read_parameter_labels",
    "run_analysis_core",
]

# Sentinel used for "experimental signal has (almost) no energy in the band".
AMPLITUDE_EPS = 1e-12

#: Column names the tool reserves in its own result tables.  Parameter names
#: that clash with these are renamed instead of silently overwriting data.
RESERVED_COLUMNS = frozenset(
    {
        "Time_End",
        "NVAL",
        "FFT_Sampling_Freq_Hz",
        "AA_Mean",
        "AA_Weighted_Mean",
        "AA_N_Params",
        "Parameter",
        "Final_AA",
        "Normalized_Weight",
        "Weighted_AA_Contribution",
        "Status",
    }
)

#: Minimum number of valid samples a parameter needs to be analysed.
MIN_SAMPLES = 2

# Characters that may not appear in generated file names (Windows/POSIX).
_ILLEGAL_FILENAME = re.compile(r'[\\/*?:"<>|\x00-\x1f]')


class FFTBMError(Exception):
    """Base class for all errors raised by this tool."""


class InputValidationError(FFTBMError):
    """Raised when user input or input files are unusable.

    The GUI shows the message verbatim, so it must be actionable.
    """


class AnalysisCancelled(FFTBMError):
    """Raised when a cancel callback asks the analysis to stop."""


# ----------------------------------------------------------------------------
#  Configuration
# ----------------------------------------------------------------------------


@dataclass(frozen=True)
class AnalysisConfig:
    """Validated analysis settings."""

    t_min: float
    t_max: float
    f_cut: float
    f_fix: float
    aa_step: float
    do_mirror: bool = True

    def validate(self) -> "AnalysisConfig":
        """Return *self* after checking every field, raising on invalid input."""
        for name, value in (
            ("Start Time", self.t_min),
            ("End Time", self.t_max),
            ("Cut-Off Frequency", self.f_cut),
            ("Fixed Frequency", self.f_fix),
            ("AA Calc Interval", self.aa_step),
        ):
            if not math.isfinite(float(value)):
                raise InputValidationError(f"{name} must be a finite number.")
        if self.t_min >= self.t_max:
            raise InputValidationError("Start Time must be < End Time.")
        if self.aa_step <= 0:
            raise InputValidationError("AA interval must be > 0.")
        if self.f_cut <= 0:
            raise InputValidationError("Cut-Off Frequency must be > 0.")
        if self.f_fix < self.f_cut:
            raise InputValidationError(
                "Fixed Frequency must be >= Cut-Off Frequency "
                f"(got f_fix={self.f_fix:g} Hz < f_cut={self.f_cut:g} Hz)."
            )
        return self


# ----------------------------------------------------------------------------
#  Reference FFT (kept for regression tests, not used by the pipeline)
# ----------------------------------------------------------------------------


def fft_cooley_tukey(real, imag, n, inv=1):
    """Iterative radix-2 Cooley-Tukey FFT, in place.

    This is the original pure-Python implementation.  It is **not** used by
    the analysis pipeline any more (:func:`fft_spectrum` uses
    ``numpy.fft``, which is ~500x faster and numerically identical), but it is
    kept as the independent reference the test-suite checks NumPy against.
    """
    if n & (n - 1):
        raise InputValidationError(
            f"transform length must be a power of two, got {n}"
        )
    j = 0
    for i in range(1, n):
        bit = n >> 1
        while j >= bit:
            j -= bit
            bit >>= 1
        j += bit
        if i < j:
            real[i], real[j] = real[j], real[i]
            imag[i], imag[j] = imag[j], imag[i]
    len_step = 2
    while len_step <= n:
        half_step = len_step // 2
        theta = inv * 2.0 * np.pi / len_step
        w_real, w_imag = np.cos(theta), np.sin(theta)
        wp_real, wp_imag = 1.0, 0.0
        for _m in range(half_step):
            for i in range(_m, n, len_step):
                j = i + half_step
                t_real = real[j] * wp_real - imag[j] * wp_imag
                t_imag = real[j] * wp_imag + wp_real * imag[j]
                u_real, u_imag = real[i], imag[i]
                real[i], imag[i] = u_real + t_real, u_imag + t_imag
                real[j], imag[j] = u_real - t_real, u_imag - t_imag
            wp_real, wp_imag = (
                wp_real * w_real - wp_imag * w_imag,
                wp_real * w_imag + wp_imag * w_real,
            )
        len_step *= 2
    return real, imag


def mimic_drharm_output(raw_real, raw_imag, nval):
    """Repackage a raw FFT into DRHARM's interleaved amplitude/phase layout.

    ``vect_real[2k]`` holds the real part of bin *k*, ``vect_imag[2k+1]`` the
    imaginary part, both scaled by ``1/N`` and folded to single-sided form.
    Kept as the reference implementation used by the test-suite.
    """
    n = nval
    npsu2 = n // 2
    vect_real = np.zeros(n + 2, dtype=np.float64)
    vect_imag = np.zeros(n + 2, dtype=np.float64)
    un_sunp = 1.0 / n
    vect_real[0] = raw_real[0] * un_sunp
    vect_imag[1] = raw_imag[0] * un_sunp
    vect_real[n] = raw_real[npsu2] * un_sunp
    vect_imag[n + 1] = raw_imag[npsu2] * un_sunp
    for k in range(1, npsu2):
        ifr, ifrs_im = k, n - k
        vect_real[2 * k] = (raw_real[ifr] + raw_real[ifrs_im]) * un_sunp
        vect_imag[2 * k + 1] = (raw_imag[ifr] - raw_imag[ifrs_im]) * un_sunp
    return vect_real, vect_imag


# ----------------------------------------------------------------------------
#  Numerics
# ----------------------------------------------------------------------------


def calculate_nval(t_min: float, t_max: float, f_fix: float) -> int:
    """Number of interpolation points: ``2^ceil(log2(2*f_fix*dt))``, min 512."""
    delta_t = float(t_max) - float(t_min)
    if not math.isfinite(delta_t) or delta_t <= 0:
        raise InputValidationError(
            f"analysis window must be positive, got t_min={t_min}, t_max={t_max}"
        )
    n_min_float = max(2.0 * float(f_fix) * delta_t, 2.0)
    nval = 1 << math.ceil(math.log2(n_min_float))
    return max(nval, 512)


def build_time_points(t_min: float, t_max: float, aa_step: float) -> np.ndarray:
    """End-times of the progressive analysis window.

    ``t_min + aa_step``, ``t_min + 2*aa_step``, … and finally ``t_max`` exactly
    (computed without accumulated floating point drift).  Always at least one
    point and strictly increasing.
    """
    if aa_step <= 0:
        raise InputValidationError("AA interval must be > 0.")
    if not t_min < t_max:
        raise InputValidationError("Start Time must be < End Time.")
    n_full = int(math.floor((t_max - t_min) / aa_step + 1e-9))
    points = t_min + aa_step * np.arange(1, max(n_full, 0) + 1, dtype=float)
    points = points[points < t_max - 1e-12]
    points = np.append(points, float(t_max))
    return points


@dataclass
class CleanSeries:
    """Result of :func:`clean_series`."""

    time: np.ndarray
    values: np.ndarray
    n_raw: int = 0
    n_non_numeric: int = 0
    n_non_finite: int = 0
    n_duplicate_time: int = 0

    @property
    def n_valid(self) -> int:
        return int(self.values.size)

    @property
    def n_dropped(self) -> int:
        return int(self.n_raw - self.values.size)

    def describe(self) -> str:
        parts = [f"{self.n_valid}/{self.n_raw} valid"]
        if self.n_non_numeric:
            parts.append(f"{self.n_non_numeric} non-numeric")
        if self.n_non_finite:
            parts.append(f"{self.n_non_finite} blank/NaN/inf")
        if self.n_duplicate_time:
            parts.append(f"{self.n_duplicate_time} duplicate timestamps")
        return ", ".join(parts)


def parse_number_or_none(text):
    """Parse a number, tolerating a decimal comma; ``None`` if not numeric."""
    cleaned = str(text).strip()
    if not cleaned:
        return None
    if "," in cleaned and "." not in cleaned:
        cleaned = cleaned.replace(",", ".")
    try:
        return float(cleaned)
    except ValueError:
        return None


def _to_numeric_series(values) -> np.ndarray:
    """Convert an arbitrary column to float64, using NaN for non-numeric."""
    arr = np.asarray(values, dtype=object)
    # Datetime handling: Excel time axes are sometimes stored as dates.
    if arr.size and isinstance(arr[0], (pd.Timestamp, np.datetime64)):
        try:
            ts = pd.to_datetime(pd.Series(arr))
            return (ts - ts.iloc[0]).dt.total_seconds().to_numpy(dtype=float)
        except (TypeError, ValueError):
            return np.full(arr.size, np.nan)
    return pd.to_numeric(pd.Series(arr), errors="coerce").to_numpy(dtype=float)


def clean_series(time_arr, val_arr, *, label: str = "") -> CleanSeries:
    """Drop unusable samples from a (time, value) pair.

    Unlike the original implementation this removes ``NaN`` and ``inf`` as
    well as strings — a blank Excel cell must not reach the FFT, where it
    would turn every amplitude into NaN.  Timestamps are sorted and made
    strictly increasing (needed by :func:`numpy.interp`).
    """
    t = _to_numeric_series(time_arr)
    v = _to_numeric_series(val_arr)
    if t.size != v.size:
        raise InputValidationError(
            f"time and value columns have different lengths in '{label}' "
            f"({t.size} vs {v.size})"
        )
    n_raw = int(v.size)
    # A value is unusable if *either* column is not finite; `_to_numeric_series`
    # already turned text such as "n/a" into NaN, so this also removes it.
    finite = np.isfinite(t) & np.isfinite(v)
    n_non_finite = int(np.sum(~np.isfinite(v) & np.isfinite(t)))
    raw_values = np.asarray(val_arr, dtype=object)
    n_non_numeric = int(
        sum(1 for item in raw_values if isinstance(item, str) and
            item.strip() and parse_number_or_none(item) is None)
    )
    t, v = t[finite], v[finite]

    order = np.argsort(t, kind="stable")
    t, v = t[order], v[order]
    if t.size:
        keep = np.ones(t.size, dtype=bool)
        keep[1:] = np.diff(t) > 0
        n_dup = int((~keep).sum())
        t, v = t[keep], v[keep]
    else:
        n_dup = 0
    return CleanSeries(
        time=t,
        values=v,
        n_raw=n_raw,
        n_non_numeric=n_non_numeric,
        n_non_finite=n_non_finite,
        n_duplicate_time=n_dup,
    )


def clean_data(time_arr, val_arr):
    """Backwards-compatible wrapper returning ``(time, values)``."""
    cleaned = clean_series(time_arr, val_arr)
    return cleaned.time, cleaned.values


def interpolate_signal(
    time: np.ndarray,
    values: np.ndarray,
    start_time: float,
    end_time: float,
    nval: int,
) -> Tuple[np.ndarray, np.ndarray, float]:
    """Linearly resample onto ``nval`` equally spaced points.

    Returns ``(grid, signal, out_of_range_fraction)``.  Points outside the
    measured range are held at the nearest measured value (the previous
    ``fill_value=(param[0], param[-1])`` behaviour), but the fraction is
    reported so callers can warn instead of silently extrapolating.
    """
    time = np.asarray(time, dtype=float)
    values = np.asarray(values, dtype=float)
    if time.size < 2:
        raise InputValidationError(
            "at least two valid samples are required for interpolation"
        )
    if not np.all(np.isfinite(time)) or not np.all(np.isfinite(values)):
        raise InputValidationError("non-finite values reached the interpolator")
    if np.any(np.diff(time) <= 0):
        raise InputValidationError("time axis must be strictly increasing")
    grid = np.linspace(float(start_time), float(end_time), int(nval), dtype=float)
    signal = np.interp(grid, time, values)
    outside = (grid < time[0]) | (grid > time[-1])
    return grid, signal, float(np.mean(outside)) if grid.size else 0.0


def robust_interpolation(time_col, param_col, start_time, end_time, nval):
    """Deprecated alias of :func:`interpolate_signal` returning ``(grid, sig)``."""
    grid, signal, _ = interpolate_signal(
        np.asarray(time_col, dtype=float).copy(),
        np.asarray(param_col, dtype=float).copy(),
        start_time,
        end_time,
        nval,
    )
    return grid, signal


def fft_spectrum(signal, delta_t: float) -> Tuple[np.ndarray, np.ndarray]:
    """Single-sided amplitude spectrum via ``numpy.fft``.

    ``delta_t`` is the *time span* of the signal (after mirroring, if enabled),
    so bin ``k`` sits at ``k / delta_t``.
    """
    sig = np.asarray(signal, dtype=np.float64)
    n = sig.size
    if n < 2:
        raise InputValidationError("signal must contain at least two samples")
    if not np.all(np.isfinite(sig)):
        raise InputValidationError("signal contains NaN or inf")
    if n & (n - 1):
        raise InputValidationError(
            f"transform length must be a power of two, got {n}"
        )
    if not math.isfinite(delta_t) or delta_t <= 0:
        raise InputValidationError(f"signal duration must be > 0, got {delta_t}")
    amps = np.abs(np.fft.rfft(sig)) / n
    if n % 2 == 0:
        amps[1:-1] *= 2.0
    else:  # pragma: no cover - nval is always a power of two >= 512
        amps[1:] *= 2.0
    freqs = np.arange(amps.size, dtype=float) / float(delta_t)
    return freqs, amps


def perform_fft_analysis(interp_param, nval, cutoff_freq, delta_t):
    """Return ``(mean amplitude below f_cut, [(freq, amp), ...])``."""
    signal = np.asarray(interp_param, dtype=np.float64)
    if signal.size != int(nval):
        raise InputValidationError(
            f"signal length {signal.size} does not match NVAL {nval}"
        )
    freqs, amps = fft_spectrum(signal, delta_t)
    mask = freqs <= float(cutoff_freq) + 1e-12
    avg = float(amps[mask].mean()) if mask.any() else 0.0
    return avg, list(zip(freqs, amps))


def aa_ratio(amps_exp: np.ndarray, amps_diff: np.ndarray, cutoff_freq: float,
             freqs: np.ndarray) -> float:
    """AA ratio ``mean(amp_diff)/mean(amp_exp)`` below the cut-off.

    Returns ``NaN`` when the experimental spectrum has no energy in the band
    (undefined ratio) or when the band contains no bins.
    """
    mask = freqs <= float(cutoff_freq) + 1e-12
    if not mask.any():
        return float("nan")
    aex = float(amps_exp[mask].mean())
    adi = float(amps_diff[mask].mean())
    if not math.isfinite(aex) or not math.isfinite(adi) or aex <= AMPLITUDE_EPS:
        return float("nan")
    return adi / aex


# ----------------------------------------------------------------------------
#  Input reading
# ----------------------------------------------------------------------------


def _unique_labels(names: Sequence, warnings: List[str]) -> List[str]:
    """Make parameter names unique, non-blank and non-colliding with outputs."""
    labels: List[str] = []
    used: Dict[str, int] = {}
    for idx, raw in enumerate(names, start=1):
        if raw is None or (isinstance(raw, float) and math.isnan(raw)):
            base = ""
        else:
            base = str(raw).strip()
        if not base:
            base = f"Param_{idx:02d}"
            warnings.append(f"Column {idx} has an empty header; named '{base}'.")
        if base in RESERVED_COLUMNS:
            renamed = f"{base} (param {idx})"
            warnings.append(
                f"Parameter '{base}' clashes with a reserved result column; "
                f"renamed to '{renamed}'."
            )
            base = renamed
        if base in used:
            used[base] += 1
            renamed = f"{base} ({used[base]})"
            warnings.append(
                f"Duplicate parameter name '{base}'; renamed column {idx} to "
                f"'{renamed}'."
            )
            base = renamed
            used[base] = 1
        else:
            used[base] = 1
        labels.append(base)
    return labels


def safe_filename(label: str, index: int) -> str:
    """Collision-free, filesystem-safe prefix for per-parameter outputs."""
    cleaned = _ILLEGAL_FILENAME.sub("_", str(label)).strip().strip(".")
    cleaned = re.sub(r"\s+", " ", cleaned)[:80]
    return f"{index:02d}_{cleaned}" if cleaned else f"{index:02d}_param"


def read_weight_file(path: str) -> Dict[int, Tuple[float, float, float]]:
    """Read a weighting-factor Excel file.

    Expected layout (no header row): column 0 = 1-based parameter number,
    columns 1–3 = experimental accuracy, safety relevance and primary-pressure
    normalisation.  Extra columns are ignored.

    Returns ``{1-based parameter number: (EA, SR, PPN)}`` and raises
    :class:`InputValidationError` with an actionable message on bad content.
    """
    if not os.path.isfile(path):
        raise InputValidationError(f"weighting file not found: {path}")
    frame = pd.read_excel(path, header=None)
    if frame.shape[1] < 4:
        raise InputValidationError(
            f"'{os.path.basename(path)}' must have at least 4 columns "
            "(number, exp. accuracy, safety relevance, prim. pressure); "
            f"found {frame.shape[1]}."
        )
    values: Dict[int, Tuple[float, float, float]] = {}
    for row in range(frame.shape[0]):
        try:
            index = int(float(frame.iat[row, 0]))
        except (TypeError, ValueError):
            continue
        factors = []
        for column in (1, 2, 3):
            raw = frame.iat[row, column]
            factor = pd.to_numeric(pd.Series([raw]), errors="coerce").iloc[0]
            if not math.isfinite(float(factor)) or float(factor) < 0:
                raise InputValidationError(
                    f"row {row + 1} of '{os.path.basename(path)}' has an "
                    f"invalid factor {raw!r} for parameter {index}; factors "
                    "must be finite and non-negative."
                )
            factors.append(float(factor))
        values[index] = (factors[0], factors[1], factors[2])
    if not values:
        raise InputValidationError(
            f"'{os.path.basename(path)}' contains no usable weighting rows "
            "(column 0 must hold the 1-based parameter number)."
        )
    return values


def read_parameter_labels(path: str) -> List[str]:
    """Read the (uniquified) parameter labels from an experimental file."""
    if not os.path.isfile(path):
        raise InputValidationError(f"file not found: {path}")
    header = pd.read_excel(path, nrows=1, header=None)
    if header.shape[1] < 2:
        raise InputValidationError(
            f"'{os.path.basename(path)}' has no parameter columns; "
            "column 0 must be time."
        )
    return _unique_labels(header.iloc[0, 1:].tolist(), [])


def _read_frames(exp_path: str, cal_path: str, warnings: List[str]):
    """Read both workbooks once and validate their layout against each other."""
    for label, path in (("experimental", exp_path), ("calculation", cal_path)):
        if not os.path.isfile(path):
            raise InputValidationError(f"{label} file not found: {path}")
    # One pass per file: row 0 is the header, the rest is data.
    try:
        exp_full = pd.read_excel(exp_path, header=None)
        cal_full = pd.read_excel(cal_path, header=None)
    except ImportError as exc:  # openpyxl missing
        raise InputValidationError(
            "Reading .xlsx files requires openpyxl (pip install openpyxl). "
            f"Original error: {exc}"
        ) from exc
    except ValueError as exc:
        raise InputValidationError(
            f"Could not read the input workbooks: {exc}. Only .xlsx is "
            "supported (convert .xls/.csv first)."
        ) from exc
    exp_names = [str(v).strip() if not pd.isna(v) else "" for v in exp_full.iloc[0, 1:]]
    cal_names = [str(v).strip() if not pd.isna(v) else "" for v in cal_full.iloc[0, 1:]]
    if not exp_names:
        raise InputValidationError(
            f"'{os.path.basename(exp_path)}' has no parameter columns; "
            "column 0 must be time."
        )
    if len(exp_names) != len(cal_names):
        raise InputValidationError(
            "Experimental and calculation files have a different number of "
            f"parameter columns ({len(exp_names)} vs {len(cal_names)}). "
            "Both files must use the same layout."
        )
    if exp_names != cal_names:
        mismatches = [
            f"column {i + 1}: exp='{e}' cal='{c}'"
            for i, (e, c) in enumerate(zip(exp_names, cal_names))
            if e != c
        ]
        shown = "; ".join(mismatches[:3])
        raise InputValidationError(
            "Experimental and calculation files have different parameter "
            f"names/order ({len(mismatches)} mismatch(es): {shown}). "
            "Reorder the calculation file to match the experimental header."
        )
    exp_df = exp_full.iloc[1:, :].reset_index(drop=True)
    cal_df = cal_full.iloc[1:, :].reset_index(drop=True)
    if exp_df.shape[0] < MIN_SAMPLES or cal_df.shape[0] < MIN_SAMPLES:
        raise InputValidationError(
            "Input files must contain at least two data rows below the header."
        )
    labels = _unique_labels(exp_names, warnings)
    return exp_df, cal_df, labels


def normalise_weights(
    weights: Optional[Mapping],
    labels: Sequence[str],
    *,
    included: Optional[Iterable[str]] = None,
    warnings: Optional[List[str]] = None,
) -> Dict[str, float]:
    """Turn raw factor products into normalised weights.

    ``weights`` may be ``None`` (uniform weights over ``included``), or map
    labels / 1-based indices / original names to non-negative factors.
    Unknown keys produce a warning; negative or non-finite factors raise.
    """
    if warnings is None:
        warnings = []
    active = list(included) if included is not None else list(labels)
    factors: Dict[str, float] = {}
    if weights is None:
        if not active:
            return {}
        uniform = 1.0 / len(active)
        return {label: uniform for label in active}

    lowered = {label.casefold(): label for label in labels}
    for key, value in weights.items():
        label = None
        if isinstance(key, (int, np.integer)):
            idx = int(key) - 1
            if 0 <= idx < len(labels):
                label = labels[idx]
        else:
            token = str(key).strip()
            if token in labels:
                label = token
            elif token.casefold() in lowered:
                label = lowered[token.casefold()]
            elif token.isdigit() and 1 <= int(token) <= len(labels):
                label = labels[int(token) - 1]
        if label is None:
            warnings.append(f"Ignoring unknown weight key '{key}'.")
            continue
        try:
            factor = float(value)
        except (TypeError, ValueError):
            raise InputValidationError(
                f"Weight for '{label}' is not a number: {value!r}"
            )
        if not math.isfinite(factor) or factor < 0:
            raise InputValidationError(
                f"Weight for '{label}' must be a finite, non-negative number "
                f"(got {factor!r})."
            )
        factors[label] = factor

    for label in active:
        factors.setdefault(label, 1.0)
    total = sum(factors.get(label, 0.0) for label in active)
    if total <= 0:
        warnings.append(
            "All weights are zero; falling back to uniform weights."
        )
        uniform = 1.0 / len(active) if active else 0.0
        return {label: uniform for label in active}
    return {label: factors.get(label, 0.0) / total for label in active}


# ----------------------------------------------------------------------------
#  Analysis
# ----------------------------------------------------------------------------


@dataclass
class AnalysisResult:
    """Outcome of :func:`run_analysis_core`."""

    skipped: List[str] = field(default_factory=list)
    skip_reasons: Dict[str, str] = field(default_factory=dict)
    final_nval: int = 0
    time_points: np.ndarray = field(default_factory=lambda: np.array([]))
    summary: Optional[pd.DataFrame] = None
    final_summary: Optional[pd.DataFrame] = None
    weights: Dict[str, float] = field(default_factory=dict)
    warnings: List[str] = field(default_factory=list)
    config: Optional[AnalysisConfig] = None
    output_dir: str = ""

    @property
    def simple_mean_aa(self) -> float:
        if self.summary is None or "AA_Mean" not in self.summary:
            return float("nan")
        return float(self.summary["AA_Mean"].iloc[-1])

    @property
    def weighted_mean_aa(self) -> float:
        if self.summary is None or "AA_Weighted_Mean" not in self.summary:
            return float("nan")
        return float(self.summary["AA_Weighted_Mean"].iloc[-1])

    def as_dict(self) -> dict:
        return {
            "output_dir": self.output_dir,
            "config": None if self.config is None else self.config.__dict__,
            "time_points": [float(t) for t in np.asarray(self.time_points)],
            "final_nval": int(self.final_nval),
            "simple_mean_aa": self.simple_mean_aa,
            "weighted_mean_aa": self.weighted_mean_aa,
            "skipped": list(self.skipped),
            "skip_reasons": dict(self.skip_reasons),
            "weights": dict(self.weights),
            "warnings": list(self.warnings),
        }


def _plot_time_domain(path, label, t_min, t_max, exp_sig, cal_sig,
                      nval, do_mirror):
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    fig = Figure(figsize=(10, 5))
    FigureCanvasAgg(fig)
    ax = fig.add_subplot(1, 1, 1)
    if do_mirror:
        ep = np.concatenate([exp_sig, exp_sig[::-1]])
        cp = np.concatenate([cal_sig, cal_sig[::-1]])
        tp = np.linspace(0.0, (t_max - t_min) * 2.0, ep.size)
        ax.axvline(x=t_max - t_min, color="r", linestyle=":",
                   label="Mirror point")
        ax.set_xlabel("Relative time (s, mirrored)")
    else:
        ep, cp = exp_sig, cal_sig
        tp = np.linspace(t_min, t_max, ep.size)
        ax.set_xlabel("Time (s)")
    ax.plot(tp, ep, label="Experimental")
    ax.plot(tp, cp, "--", label="Calculation")
    ax.set_title(f"Time domain (NVAL={nval}): {label}")
    ax.set_ylabel("Value")
    ax.legend()
    ax.grid(True)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    return fig


def _plot_aa_growth(path, label, time_points, aa_hist):
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    fig = Figure(figsize=(10, 5))
    FigureCanvasAgg(fig)
    ax = fig.add_subplot(1, 1, 1)
    ax.plot(time_points, aa_hist, marker="o", color="tab:red")
    ax.set_title(f"AA ratio growth: {label}")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("AA ratio")
    ax.grid(True)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    return fig


def _plot_mean_comparison(path, time_points, mean_vals, wmean_vals):
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    fig = Figure(figsize=(10, 5))
    FigureCanvasAgg(fig)
    ax = fig.add_subplot(1, 1, 1)
    ax.plot(time_points, mean_vals, marker="o", label="Simple Mean AA",
            color="tab:blue")
    ax.plot(time_points, wmean_vals, marker="s", label="Weighted Mean AA",
            color="tab:orange")
    ax.set_title("Average AA ratio over time")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("AA ratio")
    ax.legend()
    ax.grid(True)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    return fig


def run_analysis_core(
    exp_path: str,
    cal_path: str,
    out_dir: str,
    t_min: float,
    t_max: float,
    f_cut: float,
    f_fix: float = 1.0,
    aa_step: float = 40.0,
    do_mirror: bool = True,
    weights: Optional[Mapping] = None,
    log: Callable[[str], None] = print,
    should_cancel: Optional[Callable[[], bool]] = None,
    on_progress: Optional[Callable[[int, int, str], None]] = None,
    make_plots: bool = True,
    write_fft_details: bool = True,
) -> AnalysisResult:
    """Run the complete FFTBM AA-ratio analysis and write all output files.

    Parameters
    ----------
    weights:
        Raw (non-normalised) factors per parameter, keyed by label, 1-based
        index or original header name.  ``None`` means uniform weights, i.e.
        the weighted mean equals the simple mean.
    should_cancel:
        Polled once per parameter and per time point; raising
        :class:`AnalysisCancelled` if it returns ``True``.
    on_progress:
        Called as ``(done, total, label)`` for GUI progress display.
    write_fft_details:
        Write the per-parameter ``*_fft_details.xlsx`` workbooks.  These
        dominate run time (openpyxl writes three sheets per parameter), so
        they can be disabled for exploratory runs.
    """
    warnings: List[str] = []
    config = AnalysisConfig(
        t_min=float(t_min), t_max=float(t_max), f_cut=float(f_cut),
        f_fix=float(f_fix), aa_step=float(aa_step), do_mirror=bool(do_mirror),
    ).validate()

    os.makedirs(out_dir, exist_ok=True)

    log("Reading input files …")
    exp_df, cal_df, labels = _read_frames(exp_path, cal_path, warnings)
    for message in warnings:
        log(f"WARNING: {message}")

    exp_time = exp_df.iloc[:, 0].to_numpy()
    cal_time = cal_df.iloc[:, 0].to_numpy()

    time_points = build_time_points(config.t_min, config.t_max, config.aa_step)
    nval_list = [calculate_nval(config.t_min, t, config.f_fix) for t in time_points]
    fs_list = [n / (t - config.t_min) for n, t in zip(nval_list, time_points)]
    log(
        f"Time points: {len(time_points)}  |  NVAL range: "
        f"{min(nval_list)} – {max(nval_list)}"
    )
    log(
        f"Mirror: {'ON' if config.do_mirror else 'OFF'}  |  AA step: "
        f"{config.aa_step} s  |  Cutoff: {config.f_cut} Hz  |  Fixed freq: "
        f"{config.f_fix} Hz"
    )

    summary = pd.DataFrame(
        {
            "Time_End": time_points,
            "NVAL": nval_list,
            "FFT_Sampling_Freq_Hz": fs_list,
        }
    )

    skipped: List[str] = []
    skip_reasons: Dict[str, str] = {}
    filter_stats: List[dict] = []
    total = len(labels)

    def tick(done: int, label: str) -> None:
        if on_progress is not None:
            try:
                on_progress(done, total, label)
            except Exception:  # never let UI callbacks break the analysis
                pass

    for pos, label in enumerate(labels, start=1):
        if should_cancel is not None and should_cancel():
            raise AnalysisCancelled("Analysis cancelled by user.")
        tick(pos - 1, label)
        name = safe_filename(label, pos)
        log(f"Processing {pos}/{total}: {label}")

        def skip(reason: str) -> None:
            log(f"  SKIPPED {label}: {reason}")
            skipped.append(label)
            skip_reasons[label] = reason
            summary[label] = np.full(len(time_points), np.nan)
            filter_stats.append(
                {
                    "Parameter": label,
                    "Total_Amplitude_Sum": float("nan"),
                    "Kept_Amplitude_Sum": float("nan"),
                    "Signal_Retained_Pct": float("nan"),
                    "Status": f"skipped: {reason}",
                }
            )

        try:
            exp_clean = clean_series(exp_time, exp_df.iloc[:, pos], label=label)
            cal_clean = clean_series(cal_time, cal_df.iloc[:, pos], label=label)
            log(f"  exp {exp_clean.describe()}  |  cal {cal_clean.describe()}")

            if exp_clean.n_valid < MIN_SAMPLES or cal_clean.n_valid < MIN_SAMPLES:
                skip(
                    "not enough valid samples after cleaning "
                    f"(exp {exp_clean.n_valid}, cal {cal_clean.n_valid})"
                )
                continue

            aa_hist: List[float] = []
            final = None
            outside_warned = False
            undefined_warned = False

            for idx, cur_t in enumerate(time_points):
                if should_cancel is not None and should_cancel():
                    raise AnalysisCancelled("Analysis cancelled by user.")
                nval = int(nval_list[idx])
                _, ei, out_e = interpolate_signal(
                    exp_clean.time, exp_clean.values, config.t_min, cur_t, nval
                )
                _, ci, out_c = interpolate_signal(
                    cal_clean.time, cal_clean.values, config.t_min, cur_t, nval
                )
                if not outside_warned and max(out_e, out_c) > 0:
                    warnings.append(
                        f"{label}: {max(out_e, out_c) * 100:.1f}% of the "
                        f"interpolation grid lies outside the measured range "
                        f"and is held constant (window extends beyond data)."
                    )
                    log(f"  WARNING: {warnings[-1]}")
                    outside_warned = True

                if config.do_mirror:
                    es = np.concatenate([ei, ei[::-1]])
                    cs = np.concatenate([ci, ci[::-1]])
                else:
                    es, cs = ei, ci
                duration = (cur_t - config.t_min) * (2 if config.do_mirror else 1)

                freqs, amps_exp = fft_spectrum(es, duration)
                _, amps_diff = fft_spectrum(cs - es, duration)
                band = freqs <= config.f_cut + 1e-12
                band_energy = float(amps_exp[band].mean()) if band.any() else 0.0
                aa = aa_ratio(amps_exp, amps_diff, config.f_cut, freqs)
                if math.isnan(aa) and not undefined_warned:
                    warnings.append(
                        f"{label}: no experimental energy below "
                        f"{config.f_cut:g} Hz at t={cur_t:g} s "
                        f"(mean amplitude {band_energy:.3g}); AA is undefined "
                        "and reported as NaN."
                    )
                    log(f"  WARNING: {warnings[-1]}")
                    undefined_warned = True
                aa_hist.append(aa)

                if idx == len(time_points) - 1:
                    final = (es, cs, freqs, amps_exp, amps_diff, duration, nval)

            summary[label] = aa_hist

            if final is not None:
                es, cs, freqs, amps_exp, amps_diff, duration, nval = final

                total_amp = float(amps_exp.sum())
                kept_amp = float(amps_exp[freqs <= config.f_cut + 1e-12].sum())
                filter_stats.append(
                    {
                        "Parameter": label,
                        "Total_Amplitude_Sum": total_amp,
                        "Kept_Amplitude_Sum": kept_amp,
                        "Signal_Retained_Pct":
                            (kept_amp / total_amp * 100.0) if total_amp > 0
                            else float("nan"),
                        "Status": "ok",
                    }
                )

                detail_path = os.path.join(out_dir, f"{name}_fft_details.xlsx")
                if write_fft_details:
                    detail = pd.DataFrame(
                        {
                            "Frequency_Hz": freqs,
                            "Exp_Amplitude": amps_exp,
                            "Diff_Amplitude": amps_diff,
                        }
                    )
                    below = detail[freqs <= config.f_cut + 1e-12]
                    above = detail[freqs > config.f_cut + 1e-12]
                    with pd.ExcelWriter(detail_path) as writer:
                        detail.to_excel(writer, sheet_name="Full_Spectrum",
                                        index=False)
                        below.to_excel(writer, sheet_name="Kept_Below_Cutoff",
                                       index=False)
                        above.to_excel(
                            writer, sheet_name="Rejected_Above_Cutoff",
                            index=False)

                pd.DataFrame(
                    {
                        "Relative_Time": np.linspace(0.0, duration, es.size),
                        "Exp_Processed": es,
                        "Cal_Processed": cs,
                    }
                ).to_csv(
                    os.path.join(out_dir, f"{name}_processed_input_data.csv"),
                    index=False,
                )

                if make_plots:
                    grid = np.linspace(config.t_min, config.t_max,
                                       max(int(nval), 2048))
                    fig = _plot_time_domain(
                        os.path.join(out_dir, f"{name}_mirrored.png"),
                        label, config.t_min, config.t_max,
                        np.interp(grid, exp_clean.time, exp_clean.values),
                        np.interp(grid, cal_clean.time, cal_clean.values),
                        nval, config.do_mirror,
                    )
                    fig.clf()
                    fig2 = _plot_aa_growth(
                        os.path.join(out_dir, f"{name}_aa_growth.png"),
                        label, time_points, aa_hist,
                    )
                    fig2.clf()
        except AnalysisCancelled:
            raise
        except FFTBMError as exc:
            skip(str(exc))
        except Exception as exc:  # pragma: no cover - defensive
            log(traceback.format_exc())
            skip(f"{type(exc).__name__}: {exc}")

    tick(total, "post-processing")

    # ---------------------------------------------------------------- means
    valid = [label for label in labels if label not in skip_reasons]
    normalised = normalise_weights(
        weights, labels, included=valid, warnings=warnings
    )
    if weights is not None:
        for message in warnings:
            if message.startswith("Ignoring") or "uniform" in message:
                log(f"WARNING: {message}")

    if valid:
        log("── Post-processing ──")
        summary["AA_Mean"] = summary[valid].mean(axis=1, skipna=True)
        summary["AA_N_Params"] = summary[valid].notna().sum(axis=1)

        wmean: List[float] = []
        for row in range(len(time_points)):
            num = 0.0
            den = 0.0
            for label in valid:
                value = summary.at[row, label]
                weight = normalised.get(label, 0.0)
                if pd.notna(value) and weight > 0:
                    num += float(value) * weight
                    den += weight
            wmean.append(num / den if den > 0 else float("nan"))
        summary["AA_Weighted_Mean"] = wmean

        log(f"Final Simple Mean AA:   {summary['AA_Mean'].iloc[-1]:.6f}")
        log(f"Final Weighted Mean AA: {summary['AA_Weighted_Mean'].iloc[-1]:.6f}")

        if make_plots:
            fig = _plot_mean_comparison(
                os.path.join(out_dir, "aa_mean_comparison.png"),
                time_points,
                summary["AA_Mean"].to_numpy(dtype=float),
                summary["AA_Weighted_Mean"].to_numpy(dtype=float),
            )
            fig.clf()
    else:
        summary["AA_Mean"] = np.nan
        summary["AA_N_Params"] = 0
        summary["AA_Weighted_Mean"] = np.nan
        normalised = {label: float("nan") for label in labels}
        log("No valid parameters for post-processing.")

    # ------------------------------------------------------ final summary file
    rows = []
    for label in labels:
        if label in skip_reasons:
            rows.append(
                {
                    "Parameter": label,
                    "Final_AA": float("nan"),
                    "Normalized_Weight": 0.0,
                    "Weighted_AA_Contribution": 0.0,
                    "Status": f"skipped: {skip_reasons[label]}",
                }
            )
        else:
            final_aa = float(summary[label].iloc[-1])
            weight = float(normalised.get(label, 0.0))
            rows.append(
                {
                    "Parameter": label,
                    "Final_AA": final_aa,
                    "Normalized_Weight": weight,
                    "Weighted_AA_Contribution": final_aa * weight,
                    "Status": "ok" if math.isfinite(final_aa) else "AA undefined",
                }
            )
    final_summary = pd.DataFrame(rows)
    separator = pd.DataFrame(
        [{"Parameter": "---", "Final_AA": np.nan, "Normalized_Weight": np.nan,
          "Weighted_AA_Contribution": np.nan, "Status": ""}]
    )
    tail = pd.DataFrame(
        [
            {"Parameter": "Simple Mean AA (unweighted)",
             "Final_AA": summary["AA_Mean"].iloc[-1],
             "Normalized_Weight": np.nan,
             "Weighted_AA_Contribution": np.nan, "Status": ""},
            {"Parameter": "Weighted Mean AA",
             "Final_AA": summary["AA_Weighted_Mean"].iloc[-1],
             "Normalized_Weight": np.nan,
             "Weighted_AA_Contribution": np.nan, "Status": ""},
        ]
    )
    final_summary = pd.concat([final_summary, separator, tail],
                              ignore_index=True)
    final_summary.to_excel(
        os.path.join(out_dir, "final_aa_summary.xlsx"), index=False
    )

    filter_df = pd.DataFrame(filter_stats)
    filter_df.to_excel(
        os.path.join(out_dir, "fft_filtering_efficiency_summary.xlsx"),
        index=False,
    )
    summary.to_csv(os.path.join(out_dir, "aa_ratio_wide_summary.csv"),
                   index=False)

    result = AnalysisResult(
        skipped=skipped,
        skip_reasons=skip_reasons,
        final_nval=int(nval_list[-1]),
        time_points=time_points,
        summary=summary,
        final_summary=final_summary,
        weights=normalised,
        warnings=warnings,
        config=config,
        output_dir=out_dir,
    )
    _write_run_summary(result, os.path.join(out_dir, "run_summary.json"))

    log(f"Saved results to {out_dir}")
    if skipped:
        log(f"Skipped: {skipped}")
    log(f"Analysis complete.  Final NVAL: {nval_list[-1]}")
    return result


def _write_run_summary(result: AnalysisResult, path: str) -> None:
    """Machine-readable record of the run (config, weights, warnings)."""
    payload = result.as_dict()
    payload["warnings"] = list(dict.fromkeys(result.warnings))
    with open(path, "w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, ensure_ascii=False, default=str)


# ---------------------------------------------------------------------------
#  Backwards-compatible alias for the very old stub signature
# ---------------------------------------------------------------------------


def analyse(*args, **kwargs) -> AnalysisResult:  # pragma: no cover - alias
    """Alias for :func:`run_analysis_core`."""
    return run_analysis_core(*args, **kwargs)
