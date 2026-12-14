"""Shared fixtures for the FFTBM test-suite.

The suite is deliberately headless: it imports :mod:`fftbm_core` only, never
the Tk GUI, so it runs on a CI machine without a display or Tk installed.
"""

from __future__ import annotations

import os
import sys

import numpy as np
import pandas as pd
import pytest

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if REPO_ROOT not in sys.path:
    sys.path.insert(0, REPO_ROOT)

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
EXP_FILE = os.path.join(DATA_DIR, "Experimental_data.xlsx")
CAL_FILE = os.path.join(DATA_DIR, "Calculation_data.xlsx")
WEIGHT_FILE = os.path.join(DATA_DIR, "Weighting_Testcase.xlsx")


def write_layout(path: str, names, time, columns) -> str:
    """Write an FFTBM-layout workbook (header row + time column + data)."""
    rows = [[None] + list(names)]
    for index, stamp in enumerate(time):
        rows.append([stamp] + [column[index] for column in columns])
    pd.DataFrame(rows).to_excel(path, header=None, index=False)
    return path


@pytest.fixture
def two_column_case(tmp_path):
    """Two clean parameters; calculated = experimental * scale."""
    time = np.linspace(1.0, 200.0, 400)
    exp_a = np.sin(2 * np.pi * 0.02 * time)
    exp_b = np.cos(2 * np.pi * 0.01 * time) + 1.0
    exp = write_layout(
        str(tmp_path / "exp.xlsx"), ["alpha", "beta"], time, [exp_a, exp_b]
    )
    cal = write_layout(
        str(tmp_path / "cal.xlsx"), ["alpha", "beta"], time,
        [exp_a * 1.1, exp_b],
    )
    return {"exp": exp, "cal": cal, "out": str(tmp_path / "out"),
            "time": time, "exp_a": exp_a, "exp_b": exp_b}
