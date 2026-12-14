"""Command-line interface for the FFTBM AA-ratio analysis.

Examples
--------
    python fftbm_cli.py --exp tests/data/Experimental_data.xlsx \
                        --cal tests/data/Calculation_data.xlsx \
                        --out results/ --t-min 100 --t-max 299.95 \
                        --aa-step 40 --weights tests/data/Weighting_Testcase.xlsx

Exit codes: 0 success, 2 invalid input, 3 cancelled, 1 unexpected error.
"""

from __future__ import annotations

import argparse
import sys
from typing import List, Optional


import fftbm_core as core


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="fftbm_cli",
        description="FFT-Based Method (FFTBM) AA-ratio analysis.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--exp", required=True, help="experimental .xlsx file")
    parser.add_argument("--cal", required=True, help="calculation .xlsx file")
    parser.add_argument("--out", required=True, help="output directory")
    parser.add_argument("--t-min", type=float, default=100.0,
                        help="start time [s]")
    parser.add_argument("--t-max", type=float, default=299.95,
                        help="end time [s]")
    parser.add_argument("--f-cut", type=float, default=0.5,
                        help="cut-off frequency [Hz]")
    parser.add_argument("--f-fix", type=float, default=1.0,
                        help="fixed frequency controlling NVAL [Hz]")
    parser.add_argument("--aa-step", type=float, default=40.0,
                        help="AA calculation interval [s]")
    parser.add_argument("--no-mirror", action="store_true",
                        help="disable signal mirroring")
    parser.add_argument("--weights", metavar="XLSX",
                        help="optional weighting-factor Excel file "
                             "(columns: number, exp. accuracy, safety "
                             "relevance, primary pressure normalisation)")
    parser.add_argument("--no-plots", action="store_true",
                        help="skip PNG generation")
    parser.add_argument("--no-fft-details", action="store_true",
                        help="skip the per-parameter *_fft_details.xlsx "
                             "workbooks (they dominate run time)")
    parser.add_argument("--quiet", action="store_true", help="log only errors")
    return parser


def load_weight_file(path: str) -> dict:
    """Read a weighting-factor Excel file into ``{1-based index: product}``."""
    return {
        index: ea * sr * pp
        for index, (ea, sr, pp) in core.read_weight_file(path).items()
    }


def main(argv: Optional[List[str]] = None) -> int:
    args = _build_parser().parse_args(argv)

    def log(message: str) -> None:
        if not args.quiet:
            print(message, flush=True)

    try:
        weights = load_weight_file(args.weights) if args.weights else None
        result = core.run_analysis_core(
            args.exp,
            args.cal,
            args.out,
            t_min=args.t_min,
            t_max=args.t_max,
            f_cut=args.f_cut,
            f_fix=args.f_fix,
            aa_step=args.aa_step,
            do_mirror=not args.no_mirror,
            weights=weights,
            log=log,
            make_plots=not args.no_plots,
            write_fft_details=not args.no_fft_details,
        )
    except core.InputValidationError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    except core.AnalysisCancelled:
        print("cancelled", file=sys.stderr)
        return 3
    except Exception as exc:  # pragma: no cover - unexpected
        print(f"unexpected error: {type(exc).__name__}: {exc}", file=sys.stderr)
        return 1

    print()
    print(result.final_summary.to_string(index=False))
    print()
    print(f"Simple Mean AA   : {result.simple_mean_aa:.6f}")
    print(f"Weighted Mean AA : {result.weighted_mean_aa:.6f}")
    if result.skipped:
        print(f"Skipped          : {', '.join(result.skipped)}")
    if result.warnings:
        print(f"Warnings         : {len(result.warnings)} (see log / "
              "run_summary.json)")
    return 0


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
