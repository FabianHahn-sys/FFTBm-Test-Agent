"""GUI input parsing (no display required)."""

from __future__ import annotations

import pytest

tkinter = pytest.importorskip("tkinter", reason="Tk not installed")

from fftbm_gui import parse_factor, parse_number  # noqa: E402


@pytest.mark.parametrize(
    "text,expected",
    [("1.0", 1.0), ("0,5", 0.5), (" 2 ", 2.0), ("1e3", 1000.0),
     ("-3", -3.0), ("0", 0.0)],
)
def test_parse_number_accepts_decimal_comma(text, expected):
    assert parse_number(text) == pytest.approx(expected)


@pytest.mark.parametrize("text", ["", "   ", "abc", "1,2,3", "nan", "inf"])
def test_parse_number_rejects_garbage(text):
    assert parse_number(text) is None


def test_parse_number_rejects_none():
    assert parse_number(None) is None


def test_parse_factor_rejects_negative():
    """Regression: a negative factor used to produce negative weights."""
    assert parse_factor("-1") is None
    assert parse_factor("0.5") == pytest.approx(0.5)
