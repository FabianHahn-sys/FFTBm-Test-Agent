"""Command-line interface: happy path, weight file, error exit codes."""

from __future__ import annotations

import os
import subprocess
import sys

import pandas as pd
import pytest

from conftest import REPO_ROOT, WEIGHT_FILE, write_layout

CLI = os.path.join(REPO_ROOT, "fftbm_cli.py")


def invoke(*args):
    return subprocess.run(
        [sys.executable, CLI, *args],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        timeout=300,
    )


def test_cli_happy_path(tmp_path):
    import numpy as np

    time = np.linspace(1, 200, 400)
    signal = np.sin(2 * np.pi * 0.02 * time)
    exp = write_layout(str(tmp_path / "e.xlsx"), ["p"], time, [signal])
    cal = write_layout(str(tmp_path / "c.xlsx"), ["p"], time, [signal * 1.2])
    out = str(tmp_path / "out")
    proc = invoke("--exp", exp, "--cal", cal, "--out", out,
                  "--t-min", "20", "--t-max", "100", "--aa-step", "40",
                  "--no-plots", "--no-fft-details")
    assert proc.returncode == 0, proc.stderr
    assert os.path.isfile(os.path.join(out, "final_aa_summary.xlsx"))
    assert "Simple Mean AA" in proc.stdout


def test_cli_rejects_invalid_configuration(tmp_path):
    time = [1.0, 2.0, 3.0, 4.0]
    exp = write_layout(str(tmp_path / "e.xlsx"), ["p"], time, [[0, 0, 0, 0]])
    cal = write_layout(str(tmp_path / "c.xlsx"), ["p"], time, [[0, 0, 0, 0]])
    proc = invoke("--exp", exp, "--cal", cal, "--out", str(tmp_path / "out"),
                  "--t-min", "10", "--t-max", "5")
    assert proc.returncode == 2
    assert "Start Time must be < End Time" in proc.stderr


def test_cli_reports_missing_file(tmp_path):
    proc = invoke("--exp", str(tmp_path / "nope.xlsx"),
                  "--cal", str(tmp_path / "nope.xlsx"),
                  "--out", str(tmp_path / "out"))
    assert proc.returncode == 2
    assert "not found" in proc.stderr


@pytest.mark.skipif(not os.path.isfile(WEIGHT_FILE),
                    reason="weighting fixture not available")
def test_cli_applies_weight_file(tmp_path):
    import numpy as np

    time = np.linspace(1, 200, 400)
    signal = np.sin(2 * np.pi * 0.02 * time)
    names = [f"p{index}" for index in range(1, 4)]
    exp = write_layout(str(tmp_path / "e.xlsx"), names, time,
                       [signal, signal, signal])
    cal = write_layout(str(tmp_path / "c.xlsx"), names, time,
                       [signal * 1.2, signal, signal])
    weights = tmp_path / "w.xlsx"
    pd.DataFrame([[1, 1.0, 1.0, 1.0], [2, 1.0, 1.0, 1.0],
                  [3, 1.0, 1.0, 1.0]]).to_excel(weights, header=None,
                                                index=False)
    out = str(tmp_path / "out")
    proc = invoke("--exp", exp, "--cal", cal, "--out", out,
                  "--t-min", "20", "--t-max", "100", "--aa-step", "40",
                  "--no-plots", "--no-fft-details", "--weights", str(weights))
    assert proc.returncode == 0, proc.stderr
    table = pd.read_excel(os.path.join(out, "final_aa_summary.xlsx"))
    assert table["Normalized_Weight"].dropna().iloc[:3].tolist() == pytest.approx(
        [1 / 3, 1 / 3, 1 / 3]
    )
