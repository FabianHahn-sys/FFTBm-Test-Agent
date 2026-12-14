"""Numerics: FFT reference, single-sided amplitudes, NVAL and AA ratio."""

from __future__ import annotations

import numpy as np
import pytest

import fftbm_core as core


def test_reference_fft_matches_numpy():
    """The hand-rolled FFT is a conjugate transform; magnitudes must agree."""
    rng = np.random.default_rng(1234)
    for n in (64, 512, 2048):
        signal = rng.standard_normal(n)
        real, imag = core.fft_cooley_tukey(
            signal.copy(), np.zeros(n, dtype=np.float64), n
        )
        expected = np.conj(np.fft.fft(signal))
        assert np.allclose(real + 1j * imag, expected, rtol=1e-12, atol=1e-12)


def test_reference_fft_rejects_non_power_of_two():
    with pytest.raises(core.InputValidationError):
        core.fft_cooley_tukey([0.0] * 6, [0.0] * 6, 6)


def test_mimic_drharm_output_matches_fft_spectrum():
    """The pipeline's NumPy spectrum equals the legacy DRHARM repackaging."""
    rng = np.random.default_rng(7)
    n = 1024
    signal = rng.standard_normal(n)
    real, imag = core.fft_cooley_tukey(
        signal.copy(), np.zeros(n), n
    )
    v_real, v_imag = core.mimic_drharm_output(real, imag, n)

    legacy = []
    for index in range(n // 2 + 1):
        if index == 0:
            r, i = v_real[0], v_imag[1]
        elif index == n // 2:
            r, i = v_real[n], v_imag[n + 1]
        else:
            r, i = v_real[2 * index], v_imag[2 * index + 1]
        legacy.append(np.hypot(r, i))
    legacy = np.array(legacy)

    _, amps = core.fft_spectrum(signal, delta_t=10.0)
    assert np.allclose(amps, legacy, rtol=1e-12, atol=1e-15)


def test_fft_spectrum_is_single_sided():
    """|X_k|/N everywhere, doubled in the interior (DRHARM convention)."""
    n = 1024
    signal = np.zeros(n)
    signal[0] = n  # impulse -> |X_k|/N == 1.0 for every bin
    _, amps = core.fft_spectrum(signal, delta_t=1.0)
    assert amps[0] == pytest.approx(1.0)          # DC not doubled
    assert amps[-1] == pytest.approx(1.0)         # Nyquist not doubled
    assert np.allclose(amps[1:-1], 2.0)           # interior doubled


def test_fft_spectrum_frequencies():
    _, amps = core.fft_spectrum(np.ones(512), delta_t=100.0)
    assert len(amps) == 512 // 2 + 1
    freqs = np.arange(len(amps)) / 100.0
    assert freqs[-1] == pytest.approx(2.56)  # Nyquist = (512/100)/2


def test_fft_spectrum_rejects_bad_input():
    with pytest.raises(core.InputValidationError):
        core.fft_spectrum(np.zeros(1000), delta_t=1.0)  # not a power of two
    with pytest.raises(core.InputValidationError):
        core.fft_spectrum(np.array([1.0, np.nan]), delta_t=1.0)
    with pytest.raises(core.InputValidationError):
        core.fft_spectrum(np.ones(512), delta_t=0.0)


def test_aa_ratio_of_scaled_signal():
    """Cal = 1.1 * exp on a 0.1 Hz tone (inside the band) must give AA = 0.1."""
    n, duration, frequency = 4096, 100.0, 0.1
    time = np.arange(n) * duration / n
    signal = np.sin(2 * np.pi * frequency * time)
    calculated = signal * 1.1
    freqs, amps_exp = core.fft_spectrum(signal, delta_t=duration)
    _, amps_diff = core.fft_spectrum(calculated - signal, delta_t=duration)
    aa = core.aa_ratio(amps_exp, amps_diff, cutoff_freq=0.5, freqs=freqs)
    assert aa == pytest.approx(0.1, rel=1e-6)


def test_aa_ratio_identical_signals_is_zero():
    rng = np.random.default_rng(3)
    signal = rng.standard_normal(2048)
    freqs, amps = core.fft_spectrum(signal, delta_t=10.0)
    aa = core.aa_ratio(amps, np.zeros_like(amps), cutoff_freq=100.0, freqs=freqs)
    assert aa == pytest.approx(0.0)


def test_aa_ratio_undefined_returns_nan_not_zero():
    """Regression: an empty experimental band must not score a perfect 0."""
    freqs = np.array([0.0, 0.1, 0.2])
    amps_exp = np.zeros(3)
    amps_diff = np.ones(3)
    assert np.isnan(core.aa_ratio(amps_exp, amps_diff, 0.5, freqs))


def test_aa_ratio_no_bins_below_cutoff():
    freqs = np.array([1.0, 2.0])
    assert np.isnan(core.aa_ratio(np.ones(2), np.ones(2), 0.1, freqs))


def test_calculate_nval_boundaries():
    assert core.calculate_nval(0, 1, 1.0) == 512          # minimum
    assert core.calculate_nval(0, 256, 1.0) == 512        # exactly 2*512
    assert core.calculate_nval(0, 300, 1.0) == 1024       # rounds up
    assert core.calculate_nval(0, 1000, 1.0) == 2048
    assert core.calculate_nval(0, 1000, 2.0) == 4096


def test_calculate_nval_rejects_empty_window():
    with pytest.raises(core.InputValidationError):
        core.calculate_nval(10, 10, 1.0)


def test_build_time_points_includes_exact_end():
    points = core.build_time_points(100.0, 299.95, 40.0)
    assert points[-1] == pytest.approx(299.95, abs=0.0)
    assert np.all(np.diff(points) > 0)
    assert points[0] == pytest.approx(140.0)


def test_build_time_points_step_larger_than_window():
    points = core.build_time_points(0.0, 10.0, 500.0)
    assert np.allclose(points, [10.0])


def test_config_validation():
    with pytest.raises(core.InputValidationError):
        core.AnalysisConfig(10, 5, 0.5, 1.0, 40.0).validate()
    with pytest.raises(core.InputValidationError):
        core.AnalysisConfig(0, 5, 1.0, 0.5, 40.0).validate()  # f_fix < f_cut
    with pytest.raises(core.InputValidationError):
        core.AnalysisConfig(0, 5, 0.5, 1.0, 0.0).validate()   # aa_step <= 0
    with pytest.raises(core.InputValidationError):
        core.AnalysisConfig(0, 5, 0.0, 1.0, 40.0).validate()  # f_cut <= 0
    assert core.AnalysisConfig(0, 5, 0.5, 1.0, 40.0).validate()
