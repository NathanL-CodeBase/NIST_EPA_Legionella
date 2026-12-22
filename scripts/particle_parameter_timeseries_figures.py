#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Penetration Factor and Aerosol Loss Rate Time Series Figures
============================================================

Plots the per-event penetration factor (p) and aerosol loss rate (beta_loss)
against shower start date, one figure per parameter and size bin, for the
events in particle_analysis_summary.xlsx (2026-06-03 on in the default
two-step run). Each figure shows the fit with lambda_out (orange circles) and
with lambda_entry (blue squares), matching the source colors of the air
change rate figure (report Fig. 13).

Error bars are the fit standard errors (bin{n}_{source}_p_se and
bin{n}_{source}_beta_other_se). A fit that ends on a bound (p at 0 or 1, beta
at -beta_lit or 10*beta_lit) is drawn with a hollow marker and no error bar,
because the standard error of a bounded parameter is not meaningful
(src/particle_calculations.py, fit_beta_then_p). Fits rejected by the decay
R^2 check are NaN and are not drawn.

The 0.66 um to 1.0 um bin (bin 2) goes in the report body; the other bins are
for the supporting information.

Output Files:
    output/plots/parameter_timeseries/<date>_beta_loss_timeseries_bin{n}_{lo}-{hi}um.png
    output/plots/parameter_timeseries/<date>_penetration_timeseries_bin{n}_{lo}-{hi}um.png
    Saved at 600 dpi. Existing files are not overwritten; the date prefix
    comes from --date (default: today).

Usage:
    python scripts/particle_parameter_timeseries_figures.py
    python scripts/particle_parameter_timeseries_figures.py --bins 0 1 2

Author: Nathan Lima
Institution: National Institute of Standards and Technology (NIST)
Created: 2026-12-22
Update log:
    2026-12-22  Created. Bins 0 to 7 (the Table 6 bins) by default.
    2026-12-22  Legend moved below the axes, bin range as the axes title,
        legend counts split into within-bounds and at-bound fits, --suffix.
"""

import argparse
import sys
from datetime import date
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.dates as mdates  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent.parent))

from src.data_paths import get_common_file  # noqa: E402
from src.particle_calculations import BETA_LIT_H, PARTICLE_BINS  # noqa: E402
from src.plot_style import apply_style  # noqa: E402

# Wong (2011) palette, matching the source colors of the air change rate figure
SOURCES = {
    "outside": {"label": "λ$_{out}$", "color": "#E69F00", "marker": "o"},
    "entry": {"label": "λ$_{entry}$", "color": "#0072B2", "marker": "s"},
}
# Offset the two sources so their error bars do not overlap (hours)
SOURCE_OFFSET_H = {"outside": -2.0, "entry": 2.0}
DEFAULT_BINS = list(range(8))  # the eight Table 6 bins, 0.35 um to 4.0 um
FIGSIZE_IN = (12, 6)
SAVE_DPI = 600

PARAMS = {
    "beta": {
        "value": "bin{n}_{s}_beta_other (h-1)",
        "se": "bin{n}_{s}_beta_other_se (h-1)",
        "bound": "bin{n}_{s}_beta_at_bound",
        "ylabel": "Aerosol loss rate β$_{loss}$ (h$^{-1}$)",
        "stem": "beta_loss_timeseries",
    },
    "p": {
        "value": "bin{n}_{s}_p (-)",
        "se": "bin{n}_{s}_p_se (-)",
        "bound": "bin{n}_{s}_p_at_bound",
        "ylabel": "Penetration factor p (-)",
        "stem": "penetration_timeseries",
    },
}


def load_results(path: Path) -> pd.DataFrame:
    """
    Load the all_results sheet of particle_analysis_summary.xlsx.

    Parameters
    ----------
    path : Path
        Path to particle_analysis_summary.xlsx.

    Returns
    -------
    pd.DataFrame
        One row per event, with shower_on parsed as datetime.
    """
    df = pd.read_excel(path, sheet_name="all_results")
    df["shower_on"] = pd.to_datetime(df["shower_on"])
    return df.sort_values("shower_on").reset_index(drop=True)


def plot_parameter(df: pd.DataFrame, param: str, bin_num: int) -> plt.Figure:
    """
    Plot one parameter for one size bin against shower start date.

    Parameters
    ----------
    df : pd.DataFrame
        all_results table from load_results.
    param : str
        "beta" or "p".
    bin_num : int
        Particle bin number (0 to 11).

    Returns
    -------
    matplotlib.figure.Figure
        The figure; the caller saves and closes it.
    """
    spec = PARAMS[param]
    info = PARTICLE_BINS[bin_num]
    fig, ax = plt.subplots(figsize=FIGSIZE_IN)

    for source, style in SOURCES.items():
        val = df[spec["value"].format(n=bin_num, s=source)].astype(float)
        se = df[spec["se"].format(n=bin_num, s=source)].astype(float)
        at_bound = df[spec["bound"].format(n=bin_num, s=source)].fillna(False).astype(bool)
        x = df["shower_on"] + pd.Timedelta(hours=SOURCE_OFFSET_H[source])
        valid = val.notna()
        free = valid & ~at_bound
        bounded = valid & at_bound

        if free.any():
            ax.errorbar(
                x[free], val[free], yerr=se[free], fmt=style["marker"], color=style["color"],
                markersize=7, capsize=3, elinewidth=1,
                label=f"{style['label']}, within bounds (n = {int(free.sum())})",
            )
        if bounded.any():
            ax.plot(
                x[bounded], val[bounded], linestyle="none", marker=style["marker"], markersize=7,
                markerfacecolor="white", markeredgecolor=style["color"], markeredgewidth=1.5,
                label=f"{style['label']}, at fit bound (n = {int(bounded.sum())})",
            )

    if param == "beta":
        ax.axhline(0.0, color="0.4", linewidth=0.8, linestyle="--")
    else:
        ax.set_ylim(-0.05, 1.1)

    ax.set_xlabel("Shower start date (2026)")
    ax.set_ylabel(spec["ylabel"])
    ax.set_title(f"{info['min']} µm to {info['max']} µm", loc="left", fontsize=14)
    ax.xaxis.set_major_locator(mdates.WeekdayLocator(byweekday=mdates.MO))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%m/%d"))
    # Legend below the axes so it never covers data points
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2, fontsize=12,
              frameon=False)
    fig.tight_layout()
    return fig


def bin_tag(bin_num: int) -> str:
    """Filename tag for a bin, e.g. 'bin2_0.66-1.0um'."""
    info = PARTICLE_BINS[bin_num]
    return f"bin{bin_num}_{info['min']}-{info['max']}um"


def main() -> None:
    """Build the figures for the requested bins."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[3])
    parser.add_argument("--bins", type=int, nargs="+", default=DEFAULT_BINS)
    parser.add_argument("--date", default=date.today().isoformat(),
                        help="ISO date prefix for the output filenames")
    parser.add_argument("--suffix", default="",
                        help="Filename suffix, e.g. v2, so a rerun does not reuse a name")
    args = parser.parse_args()

    output_dir = get_common_file("output_folder")
    summary = output_dir / "particle_analysis_summary.xlsx"
    out_dir = output_dir / "plots" / "parameter_timeseries"
    out_dir.mkdir(parents=True, exist_ok=True)

    df = load_results(summary)
    print(f"Loaded {len(df)} events, {df['shower_on'].min():%Y-%m-%d} to "
          f"{df['shower_on'].max():%Y-%m-%d}")
    apply_style()

    for bin_num in args.bins:
        for param, spec in PARAMS.items():
            suffix = f"_{args.suffix}" if args.suffix else ""
            path = out_dir / f"{args.date}_{spec['stem']}_{bin_tag(bin_num)}{suffix}.png"
            if path.exists():
                print(f"  Skipped (exists): {path.name}")
                continue
            fig = plot_parameter(df, param, bin_num)
            fig.savefig(path, dpi=SAVE_DPI)
            plt.close(fig)
            col = PARAMS[param]["value"]
            vals = pd.concat([df[col.format(n=bin_num, s=s)] for s in SOURCES])
            print(f"  {path.name}: {param} range {vals.min():.3g} to {vals.max():.3g}, "
                  f"beta_lit {BETA_LIT_H[bin_num]:.3g} h-1")


if __name__ == "__main__":
    main()
