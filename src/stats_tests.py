#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Significance Tests for the Comparison Figures
=============================================

Two-sample tests behind the comparison boxplots, so a figure can say whether
the difference it shows is distinguishable from scatter.

Between experimental conditions (mannequin present or absent, spray setting,
door position, shower head) the groups hold different experiments, so the
test is Welch's t-test, which does not assume equal variances. Between
particle-size bins the same experiments contribute to both columns, so that
comparison is paired and uses a paired t-test on the per-event differences.

Both report the exact p value. Markers follow the usual convention and are
drawn on the figures; every test, significant or not, is written to
output/stats/ as CSV and markdown.

No multiple-comparison correction is applied. The tables carry the test
count per family so a Bonferroni or Benjamini-Hochberg threshold can be
applied by the reader; with the group sizes here (7 to 22 experiments) the
tests are exploratory.

Key Functions:
    - welch_ttest: unpaired Welch test between two conditions
    - paired_ttest: paired test between two bins of the same experiments
    - marker_for: "ns", "*", "**", "***" for a p value
    - annotate_pairs: significance brackets on a matplotlib axes
    - TestRecorder: collect test rows and write the CSV and markdown tables

Author: Nathan Lima
Institution: National Institute of Standards and Technology (NIST)
Created: 2026-12-23
Update log:
    2026-12-23  Created for the significance question raised in the
        2026-12-23 review (Dustin Poppendieck).
"""

from pathlib import Path
from typing import Dict, List, Optional, Sequence

import numpy as np
import pandas as pd
from scipy import stats

#: p-value thresholds, highest first; the first match supplies the marker.
MARKERS = ((0.001, "***"), (0.01, "**"), (0.05, "*"))

#: A test needs at least this many values in each group.
MIN_N = 3

#: Brackets are drawn only for p at or below this; above it the marker is "ns".
ALPHA = 0.05


def marker_for(p_value: float) -> str:
    """Significance marker for a p value ("ns" when not significant)."""
    if p_value is None or not np.isfinite(p_value):
        return "n/a"
    for threshold, marker in MARKERS:
        if p_value < threshold:
            return marker
    return "ns"


def format_p(p_value: float) -> str:
    """p value for a figure annotation: "p < 0.001" or "p = 0.023"."""
    if p_value is None or not np.isfinite(p_value):
        return "p n/a"
    if p_value < 0.001:
        return "p < 0.001"
    return f"p = {p_value:.3f}" if p_value < 0.1 else f"p = {p_value:.2f}"


def welch_ttest(a: Sequence[float], b: Sequence[float]) -> Optional[Dict]:
    """Welch's unpaired t-test between two groups.

    Parameters
    ----------
    a, b : sequence of float
        Values for the two groups; NaN entries are dropped.

    Returns
    -------
    dict or None
        n, mean, sd for each group plus difference, t, df, p and marker.
        None when either group has fewer than MIN_N finite values or both
        are constant, where the test is not defined.
    """
    x = np.asarray([v for v in np.asarray(a, dtype=float) if np.isfinite(v)])
    y = np.asarray([v for v in np.asarray(b, dtype=float) if np.isfinite(v)])
    if len(x) < MIN_N or len(y) < MIN_N:
        return None
    if np.var(x, ddof=1) == 0 and np.var(y, ddof=1) == 0:
        return None
    result = stats.ttest_ind(x, y, equal_var=False)
    p = float(result.pvalue)
    return {
        "test": "Welch t",
        "n_1": len(x),
        "n_2": len(y),
        "mean_1": float(np.mean(x)),
        "mean_2": float(np.mean(y)),
        "sd_1": float(np.std(x, ddof=1)),
        "sd_2": float(np.std(y, ddof=1)),
        "difference": float(np.mean(y) - np.mean(x)),
        "percent_difference": (
            float(100.0 * (np.mean(y) - np.mean(x)) / np.mean(x))
            if np.mean(x) != 0
            else np.nan
        ),
        "t": float(result.statistic),
        "df": float(getattr(result, "df", np.nan)),
        "p": p,
        "marker": marker_for(p),
    }


def paired_ttest(frame: pd.DataFrame, col_1: str, col_2: str) -> Optional[Dict]:
    """Paired t-test between two columns of the same experiments.

    Parameters
    ----------
    frame : pd.DataFrame
        One row per experiment.
    col_1, col_2 : str
        Columns to compare; rows missing either value are dropped.

    Returns
    -------
    dict or None
        n pairs, each mean, the mean difference, t, df, p and marker, or None
        when fewer than MIN_N complete pairs remain.
    """
    if col_1 not in frame.columns or col_2 not in frame.columns:
        return None
    pair = frame[[col_1, col_2]].apply(pd.to_numeric, errors="coerce").dropna()
    if len(pair) < MIN_N:
        return None
    first = pair[col_1].to_numpy(dtype=float)
    second = pair[col_2].to_numpy(dtype=float)
    if np.all(first == second):
        return None
    result = stats.ttest_rel(first, second)
    p = float(result.pvalue)
    return {
        "test": "paired t",
        "n_1": len(pair),
        "n_2": len(pair),
        "mean_1": float(np.mean(first)),
        "mean_2": float(np.mean(second)),
        "sd_1": float(np.std(first, ddof=1)),
        "sd_2": float(np.std(second, ddof=1)),
        "difference": float(np.mean(second - first)),
        "percent_difference": (
            float(100.0 * np.mean(second - first) / np.mean(first))
            if np.mean(first) != 0
            else np.nan
        ),
        "t": float(result.statistic),
        "df": float(len(pair) - 1),
        "p": p,
        "marker": marker_for(p),
    }


def annotate_pairs(
    ax,
    pairs: List[Dict],
    y_start: Optional[float] = None,
    step_fraction: float = 0.07,
    fontsize: int = 9,
) -> None:
    """Draw significance brackets above the boxes.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Axes holding the boxplot.
    pairs : list of dict
        One entry per bracket: x_1, x_2 (categorical positions), p (float),
        and optional color and label. Entries with a non-finite p are skipped.
    y_start : float, optional
        Height of the first bracket in data units. When omitted each pair is
        stacked above its own boxes, using the pair's "base" value when it
        carries one.
    step_fraction : float
        Vertical spacing between stacked brackets, as a fraction of the axes
        height.
    fontsize : int
        Annotation text size.
    """
    drawn = [p for p in pairs if p.get("p") is not None and np.isfinite(p.get("p"))]
    if not drawn:
        return
    bottom, top = ax.get_ylim()
    span = top - bottom
    data_top = float(ax.dataLim.ymax) if np.isfinite(ax.dataLim.ymax) else top
    step = step_fraction * span
    tick = 0.012 * span

    # Stack within each compared pair, above that pair's own boxes, so a
    # figure with several pairs does not push every bracket to the top and
    # squash the data into the lower half (2026-12-23).
    stacks: Dict[tuple, int] = {}
    highest = bottom
    for pair in drawn:
        x_1, x_2 = pair["x_1"], pair["x_2"]
        key = (min(x_1, x_2), max(x_1, x_2))
        index = stacks.get(key, 0)
        stacks[key] = index + 1
        if y_start is not None:
            base = y_start
        else:
            base = pair.get("base")
            if base is None or not np.isfinite(base):
                base = data_top
            base += 0.06 * span
        y = base + index * step
        color = pair.get("color", "black")
        ax.plot(
            [x_1, x_1, x_2, x_2],
            [y, y + tick, y + tick, y],
            linewidth=0.9,
            color=color,
            clip_on=False,
        )
        text = pair.get("label") or (
            f"{marker_for(pair['p'])} {format_p(pair['p'])}"
            if pair["p"] < ALPHA
            else marker_for(pair["p"])
        )
        ax.text(
            0.5 * (x_1 + x_2),
            y + 1.4 * tick,
            text,
            ha="center",
            va="bottom",
            fontsize=fontsize,
            color=color,
            clip_on=False,
        )
        highest = max(highest, y + 2.6 * tick)
    ax.set_ylim(bottom, max(top, highest + 0.04 * span))


_RECORDER: Optional["TestRecorder"] = None


def start_recording(output_dir) -> "TestRecorder":
    """Begin a fresh collection of test results for this script run."""
    global _RECORDER
    _RECORDER = TestRecorder(output_dir)
    return _RECORDER


def record(result: Optional[Dict], **context) -> None:
    """Add one result to the active collection, if a script started one."""
    if _RECORDER is not None:
        _RECORDER.add(result, **context)


def write_recording(stem: str = "stats_tests"):
    """Write the active collection; returns the CSV path or None."""
    if _RECORDER is None:
        return None
    return _RECORDER.write(stem)


def annotate_against_reference(
    ax,
    groups: List[Dict],
    reference_label: str = "",
    fontsize: int = 9,
) -> None:
    """Mark each group's significance against a reference, above its boxes.

    Brackets become unreadable once a figure compares many groups with one
    reference, so each group carries a short stack of markers instead, one
    line per bin, in that bin's colour.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Axes holding the boxplot.
    groups : list of dict
        One entry per group: x (categorical position), top (highest drawn
        value for that group) and tests, a list of {p, color} in bin order.
    reference_label : str
        Name of the reference group, added as a note under the axes title.
    fontsize : int
        Annotation text size.
    """
    usable = [g for g in groups if g.get("tests")]
    if not usable:
        return
    bottom, top = ax.get_ylim()
    span = top - bottom
    step = 0.045 * span
    highest = bottom
    for group in usable:
        base = group.get("top", bottom)
        if not np.isfinite(base):
            base = bottom
        for index, test in enumerate(group["tests"]):
            p_value = test.get("p")
            if p_value is None or not np.isfinite(p_value):
                continue
            y = base + (index + 1) * step
            ax.text(
                group["x"],
                y,
                marker_for(p_value),
                ha="center",
                va="bottom",
                fontsize=fontsize,
                color=test.get("color", "black"),
                clip_on=False,
            )
            highest = max(highest, y + step)
    if reference_label:
        ax.text(
            0.01,
            0.99,
            f"Markers: Welch t-test against {reference_label}\n"
            "*** p < 0.001, ** p < 0.01, * p < 0.05, ns not significant",
            transform=ax.transAxes,
            ha="left",
            va="top",
            fontsize=fontsize,
        )
    ax.set_ylim(bottom, max(top, highest + 0.10 * span))


class TestRecorder:
    """Collect test results and write them as one CSV and one markdown table.

    Parameters
    ----------
    output_dir : Path
        Directory for stats_tests.csv and stats_tests.md; created if absent.
    """

    COLUMNS = [
        "family",
        "figure",
        "metric",
        "source",
        "bin",
        "bin_range_um",
        "group_1",
        "group_2",
        "test",
        "n_1",
        "n_2",
        "mean_1",
        "mean_2",
        "sd_1",
        "sd_2",
        "difference",
        "percent_difference",
        "t",
        "df",
        "p",
        "marker",
    ]

    def __init__(self, output_dir: Path) -> None:
        self.output_dir = Path(output_dir)
        self.rows: List[Dict] = []

    def add(self, result: Optional[Dict], **context) -> None:
        """Record one test result with its figure context; None is ignored."""
        if result is None:
            return
        row = {key: context.get(key) for key in self.COLUMNS}
        row.update({key: value for key, value in result.items() if key in self.COLUMNS})
        self.rows.append(row)

    def write(self, stem: str = "stats_tests") -> Optional[Path]:
        """Write the CSV and markdown tables; returns the CSV path."""
        if not self.rows:
            print("  No significance tests to write (no group had enough events).")
            return None
        self.output_dir.mkdir(parents=True, exist_ok=True)
        frame = pd.DataFrame(self.rows, columns=self.COLUMNS)
        frame = frame.sort_values(["family", "figure", "bin", "group_1", "group_2"])
        csv_path = self.output_dir / f"{stem}.csv"
        frame.to_csv(csv_path, index=False, encoding="utf-8-sig")

        rounded = frame.copy()
        for col in ("mean_1", "mean_2", "sd_1", "sd_2", "difference", "t"):
            rounded[col] = rounded[col].map(lambda v: f"{v:.3g}" if pd.notna(v) else "")
        rounded["percent_difference"] = rounded["percent_difference"].map(
            lambda v: f"{v:+.0f} %" if pd.notna(v) else ""
        )
        rounded["p"] = rounded["p"].map(lambda v: f"{v:.4f}" if pd.notna(v) else "")
        lines = [
            "# Significance tests",
            "",
            "Welch's t-test between experimental conditions, paired t-test between",
            "particle-size bins of the same experiments. No multiple-comparison",
            "correction is applied; `n` is the number of experiments in each group.",
            "",
            f"Tests: {len(frame)}. Significant at p < 0.05: "
            f"{int((frame['p'] < ALPHA).sum())}.",
            "",
        ]
        for family, block in frame.groupby("family", sort=True):
            lines.append(f"## {family}")
            lines.append("")
            show = rounded.loc[block.index]
            header = [
                "figure",
                "metric",
                "source",
                "bin_range_um",
                "group_1",
                "group_2",
                "n_1",
                "n_2",
                "mean_1",
                "mean_2",
                "percent_difference",
                "p",
                "marker",
            ]
            lines.append("| " + " | ".join(header) + " |")
            lines.append("|" + "---|" * len(header))
            for _, row in show.iterrows():
                lines.append(
                    "| " + " | ".join(str(row[col]) if pd.notna(row[col]) else "" for col in header) + " |"
                )
            lines.append("")
        (self.output_dir / f"{stem}.md").write_text("\n".join(lines), encoding="utf-8")
        print(f"  Significance tests: {csv_path} ({len(frame)} tests)")
        return csv_path
