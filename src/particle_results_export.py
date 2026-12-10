#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Particle Analysis Excel Export
==============================

Writes particle_analysis_summary.xlsx for scripts/particle_decay_analysis.py
and builds its table6 sheet (the per-bin summary for the report's Table 6).
Not run directly.

Key Functions:
    - build_table6: Per-bin summary of the p / beta fit (beta_lit and
      bounds, mean and SD of beta and p, pre-shower ratio statistics,
      valid-event and at-bound counts)
    - save_results: Write every sheet of particle_analysis_summary.xlsx

Output Files:
    - <output_dir>/particle_analysis_summary.xlsx (see save_results)

Author: Nathan Lima
Institution: National Institute of Standards and Technology (NIST)
Created: 2026-12-10
Update log:
    2026-12-10  Moved _build_table6 and _save_results here from
        scripts/particle_decay_analysis.py to keep that script under 1000
        lines. Added p_n_points to the p_penetration sheet.
"""

from pathlib import Path

import numpy as np
import pandas as pd

import src.sig_figs as sf
from src.particle_calculations import (
    BETA_LIT_H,
    BETA_LOWER_FACTOR,
    BETA_UPPER_FACTOR,
    PARTICLE_BINS,
)

# Per-metric sheets carry the outside/entry (E1/E2) variants only, matching
# the downstream boxplot and comparison figures.
LAMBDA_SOURCES = ("outside", "entry")

_P_BOUND_TOL = 1e-6  # p within this of 0 or 1 counts as on the bound


def build_table6(results_df: pd.DataFrame) -> pd.DataFrame:
    """Per-bin summary of the p / beta fit for the report's Table 6.

    Statistics are over events whose fit was accepted (beta not NaN) for that
    bin and source. At-bound counts show how often the bounds, rather than
    the data, set the value; p is counted at 0 and at 1 separately. The
    pre-shower ratio is reported as mean and SD and as median and
    interquartile range, because fits with p near 0 give very large ratios.

    Parameters
    ----------
    results_df : pd.DataFrame
        Unrenamed, unrounded results (one row per event).

    Returns
    -------
    pd.DataFrame
        One row per bin.
    """
    rows = []
    for bin_num, info in PARTICLE_BINS.items():
        beta_lit = BETA_LIT_H[bin_num]
        row = {
            "bin (um)": info["name"],
            "beta_lit (h-1)": beta_lit,
            "beta_lower_bound (h-1)": BETA_LOWER_FACTOR * beta_lit,
            "beta_upper_bound (h-1)": BETA_UPPER_FACTOR * beta_lit,
        }
        for source in LAMBDA_SOURCES:
            prefix = f"bin{bin_num}_{source}"
            beta_col = f"{prefix}_beta_other"
            if beta_col not in results_df.columns:
                continue
            valid = results_df[results_df[beta_col].notna()]
            beta = valid[beta_col]
            p = valid[f"{prefix}_p"]
            ss = valid[f"{prefix}_ss_ratio"]
            row[f"{source}_n_valid"] = len(valid)
            row[f"{source}_beta_mean (h-1)"] = beta.mean()
            row[f"{source}_beta_sd (h-1)"] = beta.std()
            row[f"{source}_n_beta_at_bound"] = int(valid[f"{prefix}_beta_at_bound"].astype(bool).sum())
            row[f"{source}_p_mean (-)"] = p.mean()
            row[f"{source}_p_sd (-)"] = p.std()
            row[f"{source}_n_p_at_bound"] = int(valid[f"{prefix}_p_at_bound"].astype(bool).sum())
            # p piles up on both bounds, so count each end separately
            row[f"{source}_n_p_at_0"] = int((p <= _P_BOUND_TOL).sum())
            row[f"{source}_n_p_at_1"] = int((p >= 1.0 - _P_BOUND_TOL).sum())
            # A fit with p near 0 sends the predicted side toward zero and the
            # ratio toward infinity, so the median and IQR sit beside the mean
            row[f"{source}_ss_ratio_mean (-)"] = ss.mean()
            row[f"{source}_ss_ratio_sd (-)"] = ss.std()
            row[f"{source}_ss_ratio_median (-)"] = ss.median()
            row[f"{source}_ss_ratio_q25 (-)"] = ss.quantile(0.25)
            row[f"{source}_ss_ratio_q75 (-)"] = ss.quantile(0.75)
        rows.append(row)
    return pd.DataFrame(rows)


def save_results(results_df: pd.DataFrame, output_dir: Path, run_info: dict) -> None:
    """Save analysis results to Excel workbook with one sheet per metric.

    run_info (start date, fit mode, bounds) is written to a run_info sheet so
    workbooks from different fit modes can be told apart.

    Every lambda-dependent metric is written twice per bin, once per source
    (bin{n}_outside_..., bin{n}_entry_...), bounding the result instead of
    blending outside/entry into one average. p is fitted per source too;
    bin{n}_p_mean repeats the outside value for the downstream figures.
    peak_time is lambda-independent.

    all_results additionally carries the adjusted (E3, bin{n}_adjusted_...,
    including its own bin{n}_adjusted_p_mean/peak_time) and
    bathroom (E4, bin{n}_bathroom_...) emission-rate variants from
    src.particle_emission_variants; see scripts/particle_emission_variant_figures.py
    for their comparison figures. The per-metric sheets below (p_penetration
    through peak_comparison) stay outside/entry-only to match the ~45
    downstream water-temp/spray-pattern/etc. boxplots, which are unaffected.

    Sheets written:
        all_results       - Full results table (all metrics, all four
                            variants, per event and bin)
        run_info          - Start date, fit mode, windows, and bounds
        p_penetration     - Fitted p, standard error, at-bound flag, and
                            number of steps in the p fit, per source
        beta_deposition   - Aerosol loss rates (h⁻¹) per source: beta_other
                            (NaN if invalid), beta_other_raw (fit value
                            before the R² check), standard error, and
                            at-bound flag
        steady_state_ratio - Pre-shower ratio, measured and predicted sides,
                            per source
        table6            - Per-bin summary for the report's Table 6
        beta_r_squared    - R² of forward Euler decay simulation, per source
        E_emission        - Mean emission rates (#/min), per source
        E_total_particles - Total emitted particle counts per bin (E_total, #),
                            per source
        E_r_squared       - R² of forward Euler emission-phase simulation, per
                            source
        peak_comparison   - Measured vs. predicted at peak_time and
                            deposition_end, per source
    """
    output_file = output_dir / "particle_analysis_summary.xlsx"

    if results_df.empty:
        print(f"\nNo results to save - skipping {output_file}")
        return

    # Create column rename mapping for units
    column_rename = {
        "shower_duration_min": "shower_duration (min)",
        "lambda_outside": "lambda_outside (h-1)",
        "lambda_entry": "lambda_entry (h-1)",
    }
    for bin_num in PARTICLE_BINS.keys():
        # bin{n}_p_mean is the outside (E1) fitted p; adjusted (E3) has its own.
        column_rename[f"bin{bin_num}_p_mean"] = f"bin{bin_num}_p_mean (-)"
        column_rename[f"bin{bin_num}_adjusted_p_mean"] = f"bin{bin_num}_adjusted_p_mean (-)"
        for source in LAMBDA_SOURCES + ("adjusted", "bathroom"):
            prefix = f"bin{bin_num}_{source}"
            for key in ("p", "p_raw", "p_se", "ss_ratio", "ss_measured", "ss_predicted"):
                column_rename[f"{prefix}_{key}"] = f"{prefix}_{key} (-)"
            for key in ("beta_other", "beta_other_raw", "beta_other_se"):
                column_rename[f"{prefix}_{key}"] = f"{prefix}_{key} (h-1)"
            column_rename[f"{prefix}_E_mean"] = f"{prefix}_E_mean (#/min)"
            column_rename[f"{prefix}_E_std"] = f"{prefix}_E_std (#/min)"
            column_rename[f"{prefix}_E_total"] = f"{prefix}_E_total (#)"

    results_df_export = results_df.rename(columns=column_rename)
    results_df_export = sf.apply_sig_figs_to_df(results_df_export)

    with pd.ExcelWriter(output_file, engine="openpyxl") as writer:
        # Main results
        results_df_export.to_excel(writer, sheet_name="all_results", index=False)
        pd.DataFrame(list(run_info.items()), columns=["setting", "value"]).to_excel(
            writer, sheet_name="run_info", index=False
        )

        # Shared ID columns present on every sheet
        id_cols = ["event_number", "test_name", "shower_on"]

        # p is fitted per source, so every metric is doubled: one column group
        # per bin per source.
        p_cols = id_cols + [
            col
            for i in PARTICLE_BINS.keys()
            for source in LAMBDA_SOURCES
            for col in (
                f"bin{i}_{source}_p (-)",
                f"bin{i}_{source}_p_se (-)",
                f"bin{i}_{source}_p_at_bound",
                f"bin{i}_{source}_p_n_points",
            )
        ]
        p_cols = [c for c in p_cols if c in results_df_export.columns]
        beta_cols = id_cols + [
            col
            for i in PARTICLE_BINS.keys()
            for source in LAMBDA_SOURCES
            for col in (
                f"bin{i}_{source}_beta_other (h-1)",
                f"bin{i}_{source}_beta_other_raw (h-1)",
                f"bin{i}_{source}_beta_other_se (h-1)",
                f"bin{i}_{source}_beta_at_bound",
            )
        ]
        ss_cols = id_cols + [
            col
            for i in PARTICLE_BINS.keys()
            for source in LAMBDA_SOURCES
            for col in (
                f"bin{i}_{source}_ss_ratio (-)",
                f"bin{i}_{source}_ss_measured (-)",
                f"bin{i}_{source}_ss_predicted (-)",
            )
        ]
        beta_r2_cols = id_cols + [
            f"bin{i}_{source}_beta_other_r_squared"
            for i in PARTICLE_BINS.keys()
            for source in LAMBDA_SOURCES
        ]
        E_cols = id_cols + [
            f"bin{i}_{source}_E_mean (#/min)"
            for i in PARTICLE_BINS.keys()
            for source in LAMBDA_SOURCES
        ]
        E_total_cols = id_cols + [
            f"bin{i}_{source}_E_total (#)"
            for i in PARTICLE_BINS.keys()
            for source in LAMBDA_SOURCES
        ]
        E_total_cols = [c for c in E_total_cols if c in results_df_export.columns]

        E_r2_cols = id_cols + [
            f"bin{i}_{source}_E_r_squared"
            for i in PARTICLE_BINS.keys()
            for source in LAMBDA_SOURCES
        ]
        E_r2_cols = [c for c in E_r2_cols if c in results_df_export.columns]

        results_df_export[p_cols].to_excel(writer, sheet_name="p_penetration", index=False)
        results_df_export[beta_cols].to_excel(writer, sheet_name="beta_deposition", index=False)
        results_df_export[ss_cols].to_excel(writer, sheet_name="steady_state_ratio", index=False)
        sf.apply_sig_figs_to_df(build_table6(results_df)).to_excel(
            writer, sheet_name="table6", index=False
        )
        results_df_export[beta_r2_cols].to_excel(writer, sheet_name="beta_r_squared", index=False)
        results_df_export[E_cols].to_excel(writer, sheet_name="E_emission", index=False)
        results_df_export[E_total_cols].to_excel(
            writer, sheet_name="E_total_particles", index=False
        )
        if E_r2_cols:
            results_df_export[E_r2_cols].to_excel(writer, sheet_name="E_r_squared", index=False)

        # Peak comparison sheet: measured vs. predicted at peak_time and deposition_end.
        # Wide format: one row per event, bins x source as column groups.
        peak_df = results_df[["event_number", "test_name"]].copy()
        for bin_num in PARTICLE_BINS.keys():
            for source in LAMBDA_SOURCES:
                prefix = f"bin{bin_num}_{source}"
                meas_pk = f"{prefix}_peak_measured"
                pred_pk = f"{prefix}_peak_predicted"
                meas_de = f"{prefix}_deposition_end_measured"
                pred_de = f"{prefix}_deposition_end_predicted"

                if meas_pk not in results_df.columns:
                    continue

                peak_df[f"{prefix}_peak_measured (#/cm3)"] = results_df[meas_pk].values
                peak_df[f"{prefix}_peak_predicted (#/cm3)"] = results_df[pred_pk].values
                with np.errstate(invalid="ignore", divide="ignore"):
                    pct_pk = (
                        (results_df[pred_pk] - results_df[meas_pk]) / results_df[meas_pk] * 100.0
                    )
                peak_df[f"{prefix}_peak_pct_diff (%)"] = pct_pk.values

                peak_df[f"{prefix}_deposition_end_measured (#/cm3)"] = results_df[meas_de].values
                peak_df[f"{prefix}_deposition_end_predicted (#/cm3)"] = results_df[pred_de].values
                with np.errstate(invalid="ignore", divide="ignore"):
                    pct_de = (
                        (results_df[pred_de] - results_df[meas_de]) / results_df[meas_de] * 100.0
                    )
                peak_df[f"{prefix}_deposition_end_pct_diff (%)"] = pct_de.values

        peak_df = sf.apply_sig_figs_to_df(peak_df)
        peak_df.to_excel(writer, sheet_name="peak_comparison", index=False)

    print(f"\nResults saved to: {output_file}")
