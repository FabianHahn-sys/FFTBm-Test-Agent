"""End-to-end analysis: regressions for every silent-corruption case."""

from __future__ import annotations

import json
import os

import numpy as np
import pandas as pd
import pytest

import fftbm_core as core
from conftest import CAL_FILE, EXP_FILE, write_layout

FAST = dict(t_min=20.0, t_max=100.0, f_cut=0.5, f_fix=1.0, aa_step=40.0,
            do_mirror=False)


def run(exp, cal, out, weights=None, **overrides):
    config = dict(FAST)
    config.update(overrides)
    return core.run_analysis_core(exp, cal, out, weights=weights,
                                  log=lambda _m: None, make_plots=False,
                                  write_fft_details=False, **config)


# --------------------------------------------------------------------------
#  Core behaviour
# --------------------------------------------------------------------------

def test_run_produces_expected_files(two_column_case, tmp_path):
    case = two_column_case
    result = core.run_analysis_core(
        case["exp"], case["cal"], case["out"], log=lambda _m: None, **FAST
    )
    expected = {
        "aa_ratio_wide_summary.csv",
        "final_aa_summary.xlsx",
        "fft_filtering_efficiency_summary.xlsx",
        "aa_mean_comparison.png",
        "run_summary.json",
        "01_alpha_fft_details.xlsx",
        "01_alpha_processed_input_data.csv",
        "01_alpha_mirrored.png",
        "01_alpha_aa_growth.png",
    }
    missing = expected - set(os.listdir(case["out"]))
    assert not missing, f"missing outputs: {sorted(missing)}"
    assert result.skipped == []
    assert result.final_nval >= 512


def test_summary_columns_and_values(two_column_case):
    case = two_column_case
    result = run(case["exp"], case["cal"], case["out"])
    summary = result.summary
    for column in ("Time_End", "NVAL", "FFT_Sampling_Freq_Hz", "alpha",
                   "beta", "AA_Mean", "AA_N_Params", "AA_Weighted_Mean"):
        assert column in summary.columns
    assert summary["AA_Weighted_Mean"].notna().all()
    # beta is identical in both files -> AA exactly 0
    assert summary["beta"].iloc[-1] == pytest.approx(0.0, abs=1e-9)


def test_uniform_weights_make_weighted_equal_simple(two_column_case):
    """Regression: weights=None used to yield a NaN weighted mean."""
    case = two_column_case
    result = run(case["exp"], case["cal"], case["out"])
    assert np.isfinite(result.weighted_mean_aa)
    assert result.weighted_mean_aa == pytest.approx(result.simple_mean_aa)
    assert sum(result.weights.values()) == pytest.approx(1.0)


def test_explicit_weights_are_respected(two_column_case):
    case = two_column_case
    result = run(case["exp"], case["cal"], case["out"],
                 weights={"alpha": 3.0, "beta": 1.0})
    assert result.weights["alpha"] == pytest.approx(0.75)
    alpha = result.summary["alpha"].iloc[-1]
    beta = result.summary["beta"].iloc[-1]
    assert result.weighted_mean_aa == pytest.approx(0.75 * alpha + 0.25 * beta)


def test_reserved_parameter_name_does_not_overwrite_metadata(tmp_path):
    """Regression: a parameter called 'NVAL' destroyed the NVAL column."""
    time = np.linspace(1, 200, 400)
    signal = np.sin(2 * np.pi * 0.02 * time)
    exp = write_layout(str(tmp_path / "e.xlsx"), ["NVAL", "AA_Mean"], time,
                       [signal, signal])
    cal = write_layout(str(tmp_path / "c.xlsx"), ["NVAL", "AA_Mean"], time,
                       [signal * 1.2, signal])
    result = run(exp, cal, str(tmp_path / "out"))
    summary = result.summary
    # metadata intact: NVAL must still be the transform length
    assert (summary["NVAL"] >= 512).all()
    # both parameters kept, with distinct (renamed) labels
    assert len(result.final_summary) == 5  # 2 params + separator + 2 means
    labels = [l for l in summary.columns if l not in core.RESERVED_COLUMNS]
    assert len(labels) == 2
    assert result.warnings and any("reserved" in w for w in result.warnings)


def test_duplicate_headers_are_kept_apart(tmp_path):
    """Regression: duplicate headers collapsed two parameters into one."""
    time = np.linspace(1, 200, 400)
    first = np.sin(2 * np.pi * 0.02 * time)
    second = np.sin(2 * np.pi * 0.05 * time)
    exp = write_layout(str(tmp_path / "e.xlsx"), ["dup", "dup"], time,
                       [first, second])
    cal = write_layout(str(tmp_path / "c.xlsx"), ["dup", "dup"], time,
                       [first * 1.5, second])
    result = run(exp, cal, str(tmp_path / "out"))
    params = [c for c in result.summary.columns
              if c not in core.RESERVED_COLUMNS]
    assert len(params) == 2
    assert "dup" in params[0] and "dup" in params[1]
    assert any("Duplicate parameter name" in w for w in result.warnings)


def test_reordered_calculation_columns_are_rejected(tmp_path):
    """Regression: cal headers were ignored, so order was trusted blindly."""
    time = np.linspace(1, 200, 400)
    signal = np.sin(2 * np.pi * 0.02 * time)
    exp = write_layout(str(tmp_path / "e.xlsx"), ["a", "b"], time,
                       [signal, signal])
    cal = write_layout(str(tmp_path / "c.xlsx"), ["b", "a"], time,
                       [signal, signal])
    with pytest.raises(core.InputValidationError, match="different parameter"):
        run(exp, cal, str(tmp_path / "out"))


def test_mismatched_column_counts_are_rejected(tmp_path):
    time = np.linspace(1, 200, 400)
    signal = np.sin(2 * np.pi * 0.02 * time)
    exp = write_layout(str(tmp_path / "e.xlsx"), ["a", "b"], time,
                       [signal, signal])
    cal = write_layout(str(tmp_path / "c.xlsx"), ["a"], time, [signal])
    with pytest.raises(core.InputValidationError, match="different number"):
        run(exp, cal, str(tmp_path / "out"))


def test_empty_denominator_is_nan_not_zero(tmp_path):
    """Regression: a flat experimental signal used to score a perfect AA=0."""
    time = np.linspace(1, 200, 400)
    flat = np.zeros_like(time)
    exp = write_layout(str(tmp_path / "e.xlsx"), ["flat"], time, [flat])
    cal = write_layout(str(tmp_path / "c.xlsx"), ["flat"], time, [flat + 1.0])
    result = run(exp, cal, str(tmp_path / "out"))
    assert np.isnan(result.summary["flat"].iloc[-1])
    assert np.isnan(result.simple_mean_aa)
    assert result.warnings and any("undefined" in w for w in result.warnings)
    assert result.final_summary["Status"].iloc[0] == "AA undefined"


def test_blank_cells_do_not_poison_the_result(tmp_path):
    """Regression: blank cells (NaN) used to reach the FFT."""
    time = np.linspace(1, 200, 400)
    signal = np.sin(2 * np.pi * 0.02 * time)
    values = signal.astype(object).copy()
    values[10] = None
    values[20] = ""
    values[30] = "n/a"
    exp = write_layout(str(tmp_path / "e.xlsx"), ["p"], time, [values])
    cal = write_layout(str(tmp_path / "c.xlsx"), ["p"], time, [signal])
    result = run(exp, cal, str(tmp_path / "out"))
    assert np.isfinite(result.summary["p"].iloc[-1])
    assert result.summary["p"].iloc[-1] == pytest.approx(0.0, abs=1e-9)


def test_parameter_with_too_few_samples_is_skipped(tmp_path):
    """A parameter with a single usable sample is reported, not guessed at."""
    time = np.linspace(1, 200, 400)
    values = np.array(["n/a"] * 399 + [1.0], dtype=object)
    exp = write_layout(str(tmp_path / "e.xlsx"), ["sparse"], time, [values])
    cal = write_layout(str(tmp_path / "c.xlsx"), ["sparse"], time,
                       [np.zeros_like(time)])
    result = run(exp, cal, str(tmp_path / "out"))
    assert result.skipped == ["sparse"]
    assert "not enough valid samples" in result.skip_reasons["sparse"]
    assert np.isnan(result.summary["sparse"]).all()


def test_window_beyond_data_range_warns(tmp_path):
    time = np.linspace(1, 100, 200)
    signal = np.sin(2 * np.pi * 0.02 * time)
    exp = write_layout(str(tmp_path / "e.xlsx"), ["p"], time, [signal])
    cal = write_layout(str(tmp_path / "c.xlsx"), ["p"], time, [signal * 1.1])
    result = run(exp, cal, str(tmp_path / "out"), t_max=500.0)
    assert any("outside the measured range" in w for w in result.warnings)


def test_cancellation_stops_the_run(two_column_case):
    case = two_column_case
    with pytest.raises(core.AnalysisCancelled):
        core.run_analysis_core(
            case["exp"], case["cal"], case["out"], log=lambda _m: None,
            make_plots=False, write_fft_details=False,
            should_cancel=lambda: True, **FAST
        )


def test_progress_callback_reports_every_parameter(two_column_case):
    case = two_column_case
    seen = []
    core.run_analysis_core(
        case["exp"], case["cal"], case["out"], log=lambda _m: None,
        make_plots=False, write_fft_details=False,
        on_progress=lambda done, total, label: seen.append((done, total)),
        **FAST
    )
    assert seen[-1] == (2, 2)


def test_invalid_config_is_rejected(two_column_case):
    case = two_column_case
    with pytest.raises(core.InputValidationError):
        run(case["exp"], case["cal"], case["out"], t_min=100, t_max=10)
    with pytest.raises(core.InputValidationError):
        run(case["exp"], case["cal"], case["out"], f_cut=2.0, f_fix=1.0)
    with pytest.raises(core.InputValidationError):
        run(case["exp"], case["cal"], case["out"], aa_step=0)


def test_missing_input_file_is_reported(tmp_path, two_column_case):
    case = two_column_case
    with pytest.raises(core.InputValidationError, match="not found"):
        run(str(tmp_path / "nope.xlsx"), case["cal"], str(tmp_path / "out"))


def test_output_files_use_nan_instead_of_skipped_strings(tmp_path):
    """Regression: 'SKIPPED' strings turned numeric Excel columns into text."""
    time = np.linspace(1, 200, 400)
    bad = np.array(["n/a"] * 400, dtype=object)
    good = np.sin(2 * np.pi * 0.02 * time)
    exp = write_layout(str(tmp_path / "e.xlsx"), ["bad", "good"], time,
                       [bad, good])
    cal = write_layout(str(tmp_path / "c.xlsx"), ["bad", "good"], time,
                       [bad, good])
    result = run(exp, cal, str(tmp_path / "out"))
    stats = pd.read_excel(
        os.path.join(result.output_dir,
                     "fft_filtering_efficiency_summary.xlsx")
    )
    assert "Status" in stats.columns
    assert pd.api.types.is_numeric_dtype(stats["Total_Amplitude_Sum"])
    skipped_row = stats[stats["Parameter"] == "bad"].iloc[0]
    assert np.isnan(skipped_row["Total_Amplitude_Sum"])
    assert skipped_row["Status"].startswith("skipped")


def test_run_summary_json_is_written(two_column_case):
    case = two_column_case
    result = run(case["exp"], case["cal"], case["out"])
    with open(os.path.join(result.output_dir, "run_summary.json"),
              encoding="utf-8") as handle:
        payload = json.load(handle)
    assert payload["final_nval"] == result.final_nval
    assert payload["config"]["t_max"] == pytest.approx(100.0)
    assert payload["simple_mean_aa"] == pytest.approx(result.simple_mean_aa)


# --------------------------------------------------------------------------
#  Golden run on the bundled fixtures (behaviour preservation vs. the
#  original implementation, whose per-parameter AA values were recorded
#  before the refactor: max abs difference 1.9e-15).
# --------------------------------------------------------------------------

@pytest.mark.skipif(not (os.path.isfile(EXP_FILE) and os.path.isfile(CAL_FILE)),
                    reason="bundled fixtures not available")
def test_golden_run_on_bundled_data(tmp_path):
    result = core.run_analysis_core(
        EXP_FILE, CAL_FILE, str(tmp_path / "out"), t_min=100.0,
        t_max=299.95, f_cut=0.5, f_fix=1.0, aa_step=40.0, do_mirror=True,
        weights=None, log=lambda _m: None, make_plots=False,
        write_fft_details=False,
    )
    summary = result.summary
    assert result.skipped == []
    assert summary["NVAL"].iloc[-1] == 512
    # Recorded from the original (pure-Python FFT) implementation; the NumPy
    # pipeline reproduces it to ~1e-16 relative.
    assert summary["Temperature cold leg loop 1"].iloc[-1] == pytest.approx(
        0.043828079488, rel=1e-9
    )
    assert summary["AA_N_Params"].iloc[-1] == 27  # PORV integral is undefined
    assert any("no experimental energy" in w for w in result.warnings)
