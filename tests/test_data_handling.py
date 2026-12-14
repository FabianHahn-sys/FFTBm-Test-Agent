"""Data cleaning, interpolation and label handling."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import fftbm_core as core


def test_clean_series_drops_nan_and_inf():
    """Regression: NaN/inf used to pass the float() check and poison the FFT."""
    time = np.arange(5, dtype=float)
    values = np.array([1.0, np.nan, np.inf, 2.0, 3.0])
    cleaned = core.clean_series(time, values)
    assert cleaned.n_valid == 3
    assert np.all(np.isfinite(cleaned.values))
    assert cleaned.n_non_finite == 2


def test_clean_series_drops_text_and_blank_cells():
    time = np.arange(5, dtype=float)
    values = np.array([1.0, "n/a", "", None, 4.0], dtype=object)
    cleaned = core.clean_series(time, values)
    assert cleaned.n_valid == 2
    assert cleaned.n_non_numeric == 1   # "n/a" (blank cells count as NaN)
    assert cleaned.n_non_finite == 3    # "", None and the coerced "n/a"
    assert "valid" in cleaned.describe()


def test_clean_series_keeps_time_alignment():
    time = np.arange(6, dtype=float)
    values = np.array([10.0, np.nan, 12.0, 13.0, np.inf, 15.0])
    cleaned = core.clean_series(time, values)
    assert np.allclose(cleaned.time, [0.0, 2.0, 3.0, 5.0])
    assert np.allclose(cleaned.values, [10.0, 12.0, 13.0, 15.0])


def test_clean_series_sorts_and_deduplicates_time():
    time = np.array([3.0, 1.0, 2.0, 2.0, 4.0])
    values = np.array([30.0, 10.0, 20.0, 21.0, 40.0])
    cleaned = core.clean_series(time, values)
    assert np.all(np.diff(cleaned.time) > 0)
    assert cleaned.n_duplicate_time == 1
    assert np.allclose(cleaned.time, [1.0, 2.0, 3.0, 4.0])


def test_clean_series_rejects_length_mismatch():
    with pytest.raises(core.InputValidationError):
        core.clean_series(np.arange(3), np.arange(4))


def test_clean_series_handles_empty_input():
    cleaned = core.clean_series(np.array([]), np.array([]))
    assert cleaned.n_valid == 0


def test_clean_data_wrapper_is_backwards_compatible():
    time, values = core.clean_data(np.arange(3, dtype=float),
                                   np.array([1.0, np.nan, 3.0]))
    assert np.allclose(time, [0.0, 2.0])
    assert np.allclose(values, [1.0, 3.0])


def test_clean_series_datetime_axis():
    stamps = pd.to_datetime(["2024-01-01 00:00", "2024-01-01 00:01",
                             "2024-01-01 00:02"])
    cleaned = core.clean_series(stamps, np.array([1.0, 2.0, 3.0]))
    assert np.allclose(cleaned.time, [0.0, 60.0, 120.0])


def test_interpolate_signal_matches_linear_expectation():
    time = np.linspace(0, 10, 11)
    values = time * 2.0
    grid, signal, outside = core.interpolate_signal(time, values, 0, 10, 512)
    assert np.allclose(signal, grid * 2.0)
    assert outside == 0.0


def test_interpolate_signal_reports_extrapolation():
    """A window beyond the data must be reported, not silently held flat."""
    time = np.linspace(0, 10, 11)
    values = time * 2.0
    grid, signal, outside = core.interpolate_signal(time, values, 5, 20, 512)
    assert outside > 0.4
    assert signal[-1] == pytest.approx(20.0)  # held at last measured value


def test_interpolate_signal_rejects_unsorted_time():
    with pytest.raises(core.InputValidationError):
        core.interpolate_signal(np.array([2.0, 1.0, 3.0]),
                                np.array([1.0, 2.0, 3.0]), 0, 3, 512)


def test_robust_interpolation_alias():
    grid, signal = core.robust_interpolation(np.linspace(0, 1, 11),
                                             np.linspace(0, 1, 11), 0, 1, 32)
    assert grid.size == signal.size == 32


def test_unique_labels_handles_blanks_duplicates_and_reserved_names():
    warnings: list = []
    labels = core._unique_labels(
        ["T", "T", None, "NVAL", "AA_Mean"], warnings
    )
    assert len(set(labels)) == len(labels)
    assert labels[0] == "T" and labels[1].startswith("T (")
    assert labels[2] == "Param_03"
    assert labels[3].startswith("NVAL (")
    assert labels[4].startswith("AA_Mean (")
    assert len(warnings) == 4


def test_safe_filename_strips_illegal_characters():
    name = core.safe_filename('a/b\\c:d*e?f"g<h>i|j', 3)
    assert name.startswith("03_")
    assert not any(ch in name for ch in '\\/*?:"<>|')


def test_safe_filename_is_unique_for_blank_label():
    assert core.safe_filename("", 7) == "07_param"


def test_read_weight_file(tmp_path):
    path = tmp_path / "w.xlsx"
    pd.DataFrame([[1, 0.8, 0.8, 2.4], [2, 1.0, 0.5, 1.0]]).to_excel(
        path, header=None, index=False
    )
    values = core.read_weight_file(str(path))
    assert values[1] == pytest.approx((0.8, 0.8, 2.4))
    assert values[2] == pytest.approx((1.0, 0.5, 1.0))


def test_read_weight_file_rejects_negative_factors(tmp_path):
    path = tmp_path / "bad.xlsx"
    pd.DataFrame([[1, -0.8, 0.8, 2.4]]).to_excel(path, header=None, index=False)
    with pytest.raises(core.InputValidationError, match="non-negative"):
        core.read_weight_file(str(path))


def test_read_weight_file_rejects_too_few_columns(tmp_path):
    path = tmp_path / "bad.xlsx"
    pd.DataFrame([[1, 0.8]]).to_excel(path, header=None, index=False)
    with pytest.raises(core.InputValidationError, match="4 columns"):
        core.read_weight_file(str(path))


def test_normalise_weights_defaults_to_uniform():
    weights = core.normalise_weights(None, ["a", "b", "c"])
    assert weights == pytest.approx({"a": 1 / 3, "b": 1 / 3, "c": 1 / 3})


def test_normalise_weights_accepts_indices_and_names():
    by_index = core.normalise_weights({1: 3, 2: 1}, ["a", "b"])
    by_name = core.normalise_weights({"a": 3, "b": 1}, ["a", "b"])
    by_string_index = core.normalise_weights({"1": 3, "2": 1}, ["a", "b"])
    assert by_index == by_name == by_string_index
    assert by_index["a"] == pytest.approx(0.75)


def test_normalise_weights_rejects_negative_and_non_numeric():
    with pytest.raises(core.InputValidationError):
        core.normalise_weights({"a": -1}, ["a"])
    with pytest.raises(core.InputValidationError):
        core.normalise_weights({"a": "high"}, ["a"])


def test_normalise_weights_warns_on_unknown_key():
    warnings: list = []
    core.normalise_weights({"nope": 1}, ["a"], warnings=warnings)
    assert any("unknown weight key" in w for w in warnings)


def test_normalise_weights_falls_back_when_all_zero():
    warnings: list = []
    weights = core.normalise_weights({"a": 0, "b": 0}, ["a", "b"],
                                     warnings=warnings)
    assert weights == pytest.approx({"a": 0.5, "b": 0.5})
    assert any("uniform" in w for w in warnings)
