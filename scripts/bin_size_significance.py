#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Bin-Size Significance Tests
===========================

Answers whether the reported quantities differ between particle-size bins,
the question raised in the 2026-12-23 review. The same experiments supply
every bin, so each pair of bins is compared with a paired t-test on the
per-event differences rather than an unpaired test.

Two sets of comparisons are written:

    adjacent    each bin against the next larger bin, which shows where the
                size dependence is resolvable
    vs_report   every bin against the report bin (1.0 um to 1.3 um,
                --report-bin), which shows which bins the reported example
                can stand for

Metrics: the penetration factor p, the aerosol loss rate beta_loss, the
emitted particle count E_total (outside and entry air-change-rate sources),
and the cumulative inhaled count (Bed 1 and zone concentration sources).

Inputs:
    output/particle_analysis_summary.xlsx (all_results sheet)
    output/inhaled_dose_summary.xlsx

Outputs:
    output/stats/stats_tests_bin_size.csv
    output/stats/stats_tests_bin_size.md

Author: Nathan Lima
Institution: National Institute of Standards and Technology (NIST)
Created: 2026-12-23
Update log:
    2026-12-23  Created for the significance question in the 2026-12-23
        review (Dustin Poppendieck).
"""

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent.parent))

from src.data_paths import get_data_root
from src.particle_calculations import PARTICLE_BINS
from src.stats_tests import paired_ttest, record, start_recording, write_recording

#: metric key -> (column template, label, workbook)
METRIC_COLUMNS = {
    "p_outside": ("bin{n}_outside_p (-)", "Penetration factor p (outside)", "particle"),
    "p_entry": ("bin{n}_entry_p (-)", "Penetration factor p (entry)", "particle"),
    "beta_outside": (
        "bin{n}_outside_beta_other (h-1)",
        "Aerosol loss rate (h-1, outside)",
        "particle",
    ),
    "beta_entry": (
        "bin{n}_entry_beta_other (h-1)",
        "Aerosol loss rate (h-1, entry)",
        "particle",
    ),
    "E_total_outside": (
        "bin{n}_outside_E_total (#)",
        "Emitted particle count (#, outside)",
        "particle",
    ),
    "E_total_entry": (
        "bin{n}_entry_E_total (#)",
        "Emitted particle count (#, entry)",
        "particle",
    ),
    "inhaled_bed1": (
        "bin{n}_quantaq_inhaled_dose (#)",
        "Cumulative inhaled count (#, Bed 1)",
        "dose",
    ),
    "inhaled_zone": (
        "bin{n}_croom_inhaled_dose (#)",
        "Cumulative inhaled count (#, zone)",
        "dose",
    ),
}

DEFAULT_REPORT_BIN = 3


def load_frames(output_dir: Path):
    """Read the particle and dose workbooks, keyed by event number."""
    particle_path = output_dir / "particle_analysis_summary.xlsx"
    dose_path = output_dir / "inhaled_dose_summary.xlsx"
    if not particle_path.exists():
        raise FileNotFoundError(f"Not found: {particle_path}")
    particle = pd.read_excel(particle_path, sheet_name="all_results", engine="openpyxl")
    dose = (
        pd.read_excel(dose_path, engine="openpyxl") if dose_path.exists() else pd.DataFrame()
    )
    if dose.empty:
        print(f"  [WARN] {dose_path.name} not found; inhaled-count tests are skipped.")
    return {"particle": particle, "dose": dose}


def run_tests(frames, bins, report_bin: int) -> None:
    """Record every adjacent-bin and bin-against-report-bin paired test."""
    bin_numbers = sorted(bins)
    for metric_key, (template, label, source_key) in METRIC_COLUMNS.items():
        frame = frames[source_key]
        if frame.empty:
            continue
        pairs = [(a, b) for a, b in zip(bin_numbers, bin_numbers[1:])]
        families = [("adjacent bins", pair) for pair in pairs]
        families += [
            ("against the report bin", (report_bin, other))
            for other in bin_numbers
            if other != report_bin
        ]
        for family, (first, second) in families:
            result = paired_ttest(frame, template.format(n=first), template.format(n=second))
            if result is None:
                continue
            record_context = {
                "family": f"Bin size, {family}",
                "figure": metric_key,
                "metric": label,
                "source": "",
                "bin": second,
                "bin_range_um": f"{bins[first]['name']} vs {bins[second]['name']}",
                "group_1": f"Bin {first} ({bins[first]['name']} um)",
                "group_2": f"Bin {second} ({bins[second]['name']} um)",
            }
            record(result, **record_context)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Paired t-tests between particle-size bins for the reported metrics."
    )
    parser.add_argument(
        "--output-dir",
        default=None,
        help="Directory holding the summary workbooks (default: data_root/output)",
    )
    parser.add_argument(
        "--report-bin",
        type=int,
        default=DEFAULT_REPORT_BIN,
        help=f"Bin the others are compared against (default {DEFAULT_REPORT_BIN})",
    )
    args = parser.parse_args()
    output_dir = Path(args.output_dir) if args.output_dir else get_data_root() / "output"

    print("\n" + "=" * 70)
    print("Bin-Size Significance Tests")
    print("=" * 70)
    frames = load_frames(output_dir)
    print(f"  {len(frames['particle'])} experiment row(s)")

    start_recording(output_dir / "stats")
    run_tests(frames, PARTICLE_BINS, args.report_bin)
    write_recording("stats_tests_bin_size")

    print("\n" + "=" * 70)
    print("Done")
    print("=" * 70)


if __name__ == "__main__":
    main()
