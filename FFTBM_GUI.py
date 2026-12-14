"""Entry point for the FFT AA-Ratio Analysis GUI.

Kept so that ``python FFTBM_GUI.py`` keeps working; the implementation now
lives in :mod:`fftbm_gui` (GUI) and :mod:`fftbm_core` (numerics).
"""

from __future__ import annotations

import sys


def main() -> int:
    try:
        from fftbm_gui import main as gui_main
    except ImportError as exc:  # pragma: no cover - environment dependent
        print(f"Cannot start the GUI: {exc}\n"
              "Tkinter is required (on Debian/Ubuntu: sudo apt install "
              "python3-tk). For headless use, run fftbm_cli.py instead.")
        return 1
    return gui_main()


if __name__ == "__main__":
    sys.exit(main())
