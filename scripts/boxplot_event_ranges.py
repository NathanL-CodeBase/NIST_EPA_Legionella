#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Event-Range Boxplot Figures
============================

Generate emission_etotal boxplot figures for specific event number ranges.

Every comparison here is Shower Head 4 at 38 C, bath door open, fan off, so
the groups differ only in the stated condition. Event numbers pick out the
contiguous runs; the figures are labelled by condition.

Mannequin presence:
  - single narrow: events 329-348 (no mannequin, n=20) versus 317-327 (n=11)
  - rainfall: events 295-307 (no mannequin, n=13) versus 309-315 (n=7)

Spray setting, no mannequin:
  - single narrow (277-281, n=5), single wide (283-286, n=4),
    rainfall (295-307, n=13)

Figures use the emission_etotal metric, a 36-42 C temperature filter, and the
outside and entry air-change-rate sources. Output goes to output/plots/.

Author: Nathan Lima
Institution: National Institute of Standards and Technology (NIST)
Created: 2026-09-24
Update log:
  2026-09-24  Initial version.
  2026-12-23  Groups labelled by condition instead of event number, the
      no-mannequin arm drawn first in each pair, and the output stems renamed
      to say what is compared (Dustin Poppendieck review, 2026-12-23).
"""

import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent.parent))

from src.data_paths import get_data_root
from src.stats_tests import start_recording, write_recording  # noqa: E402
from src.particle_calculations import PARTICLE_BINS
from src.plot_comparison import _draw_categorical_comparison_boxplot
from src.plot_particle_boxplots import _TEMP_BOXPLOT_CONFIG, _extract_config_temp
from src.plot_style import apply_style
from src.shower_heads import config_label

_UNIT_SUFFIX_RE = re.compile(r" \([^)]*\)$")


def _strip_unit_suffixes(df: pd.DataFrame) -> pd.DataFrame:
    return df.rename(columns={c: _UNIT_SUFFIX_RE.sub("", c) for c in df.columns})


def _load_results(output_dir: Path) -> pd.DataFrame:
    path = output_dir / "particle_analysis_summary.xlsx"
    if not path.exists():
        raise FileNotFoundError(f"Particle analysis summary not found: {path}")
    df = pd.read_excel(path, sheet_name="all_results", engine="openpyxl")
    df = _strip_unit_suffixes(df)
    return df


def _temp_in_range(row, lo=36.0, hi=42.0) -> bool:
    t = _extract_config_temp(row.get("config_key", ""))
    return t is not None and lo <= t <= hi


def _make_group_defs(df, ranges):
    """
    Build group definitions for _draw_categorical_comparison_boxplot.

    Parameters
    ----------
    df : pd.DataFrame
        Temperature-filtered results dataframe.
    ranges : list of tuple
        Each entry is (label, start_event, end_event).

    Returns
    -------
    list
        List of (group_key, tick_label, filter_fn) tuples.
    """
    group_defs = []
    for label, start_ev, end_ev in ranges:
        sub = df[df["event_number"].between(start_ev, end_ev)]
        config_set = set(sub["config_key"].astype(str).unique())
        # filter_fn receives config_key string
        def _fn(ck, s=config_set):
            return str(ck) in s
        key = label.replace("\n", " ").replace(" ", "_")
        group_defs.append((key, label, _fn))
    return group_defs


def _plot_event_range_comparison(
    df_temp: pd.DataFrame,
    ranges,
    title_base: str,
    x_label: str,
    stem_prefix: str,
    plot_dir: Path,
):
    """
    Plot emission_etotal boxplots for a set of event ranges.

    Parameters
    ----------
    df_temp : pd.DataFrame
        Temperature-filtered results.
    ranges : list
        List of (label, start, end) tuples.
    title_base : str
        Figure title prefix.
    x_label : str
        X-axis label.
    stem_prefix : str
        Output filename stem.
    plot_dir : Path
        Directory for output figures.
    """
    group_defs = _make_group_defs(df_temp, ranges)
    cfg = _TEMP_BOXPLOT_CONFIG["emission_etotal"]
    base_path = plot_dir / f"{stem_prefix}_emission_etotal_boxplot.png"
    _draw_categorical_comparison_boxplot(
        results_df=df_temp,
        particle_bins=PARTICLE_BINS,
        output_path=base_path,
        cfg=cfg,
        group_defs=group_defs,
        title_base=title_base,
        x_label=x_label,
        rh_data=None,
        temp_filter=None,
    )


def main():
    apply_style()
    data_root = get_data_root()
    output_dir = data_root / "output"
    plot_dir = output_dir / "plots"
    plot_dir.mkdir(parents=True, exist_ok=True)

    print("Loading particle analysis summary...")
    df = _load_results(output_dir)
    print(f"  Loaded {len(df)} rows")

    print("Applying temperature filter 36-42 C...")
    df_temp = df[df.apply(lambda r: _temp_in_range(r, 36.0, 42.0), axis=1)].copy()
    print(f"  {len(df_temp)} rows after temperature filter")

    start_recording(output_dir / "stats")

    # Mannequin presence, single narrow: no mannequin first
    print("\nMannequin presence, single narrow (329-348 vs 317-327)")
    _plot_event_range_comparison(
        df_temp,
        [
            (f"No Mannequin\n{config_label('Used', 'SingleNarrow', separator=' ')}", 329, 348),
            (f"With Mannequin\n{config_label('Used', 'SingleNarrow', separator=' ')}", 317, 327),
        ],
        title_base="Mannequin Presence, Single Narrow — Emission",
        x_label="Mannequin presence",
        stem_prefix="mannequin_single_narrow",
        plot_dir=plot_dir,
    )

    # Mannequin presence, rainfall: no mannequin first
    print("\nMannequin presence, rainfall (295-307 vs 309-315)")
    _plot_event_range_comparison(
        df_temp,
        [
            (f"No Mannequin\n{config_label('Used', 'rainfall', separator=' ')}", 295, 307),
            (f"With Mannequin\n{config_label('Used', 'rainfall', separator=' ')}", 309, 315),
        ],
        title_base="Mannequin Presence, Rainfall — Emission",
        x_label="Mannequin presence",
        stem_prefix="mannequin_rainfall",
        plot_dir=plot_dir,
    )

    # Spray setting, no mannequin
    print("\nSpray setting, no mannequin (277-281 vs 283-286 vs 295-307)")
    _plot_event_range_comparison(
        df_temp,
        [
            (config_label("Used", "SingleNarrow"), 277, 281),
            (config_label("Used", "SingleWide"), 283, 286),
            (config_label("Used", "rainfall"), 295, 307),
        ],
        title_base="Spray Setting, Shower Head 4 — Emission",
        x_label="Spray setting",
        stem_prefix="head4_spray_setting",
        plot_dir=plot_dir,
    )

    write_recording("stats_tests_event_ranges")

    print("\nDone. Figures saved to:", plot_dir)


if __name__ == "__main__":
    main()
