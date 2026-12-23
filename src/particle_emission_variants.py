#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Particle Emission Rate Variants (E(t)1-E(t)4)
================================================

Per-event, per-bin analysis producing four emission-rate variants from the
combinations below (the report's Table 7 / Equation 10), rather than
committing to one set of inputs. Used by scripts/particle_decay_analysis.py;
not run directly.

    Variant   Lambda / beta source   Concentration series         Volume (bed_bath / bedroom)
    -------   ---------------------  ----------------------------  ---------------------------
    E(t)1     lambda_outside          primary (C_zone(t), or        52.9903 / 36.1086 m3
              (bin{n}_outside_*)      C_room(t) when flagged
                                      bedroom_only)
    E(t)2     lambda_entry            primary (same series as E1)   52.9903 / 36.1086 m3
              (bin{n}_entry_*)
    E(t)3     lambda_outside          adjusted (ratio-corrected      36.1086 m3
              (bin{n}_adjusted_*)     C_adjusted_room(t))
    E(t)4     lambda_outside          primary (same series as E1)   36.1086 / 52.9903 m3
              (bin{n}_bathroom_*)                                   (the other volume)

With aerosol_zone="bed_bath" (default, from 2026-12-23) the primary volume is
the bedroom plus bathroom zone, matching C_zone (report Eq. 1) and the
bedroom plus bathroom CO2 lambda; bin{n}_bathroom_* then holds the
bedroom-volume sensitivity case. The prefix is kept for the downstream
readers. Events flagged aerosol_monitors = "bedroom_only" (before
2026-06-26 01:00) use C_room as the zone concentration with the same
volumes, as the CO2 zone uses one monitor when the other is missing.

The "primary" and "adjusted" concentration series are built by
src.particle_room_correction.build_raw_inside_data and
build_corrected_inside_data respectively, and merged into two parallel
particle_data DataFrames by src.particle_data_loader.load_and_merge_quantaq_data
(inside_builder parameter) before this module is called.

E(t)1, E(t)2, and E(t)3 each fit their own penetration factor p and aerosol
loss rate beta (report Section 3.4.5.2; by default
src.particle_calculations.fit_beta_then_p, see _make_fitter for the other
modes), so p differs between variants. bin{n}_p_mean carries the E(t)1
(lambda_outside) p, the value the report uses for all further emission
calculations; bin{n}_adjusted_p_mean carries the E(t)3 p.

E(t)3 is computed only for pre-cutover (single-monitor) events -- before
src.particle_room_correction.ROOM_CUTOVER (2026-06-03) -- since
C_adjusted_room(t) is a correction for single-monitor position bias that
doesn't apply once the fleet is in place. Post-cutover bins are NaN with
skip_reason noting the restriction.

E(t)4 does not refit p or beta: the fit has no volume term, so E(t)4 reuses
E(t)1's p, beta_other, and peak_time, and only reruns
calculate_emission_rate/calculate_ct_prediction with the other volume.

Key Functions:
    - analyze_event_all_bins: Compute all four variants, all twelve bins, for
      one shower event.

Output Files:
    None -- returns a dict consumed by scripts/particle_decay_analysis.py.

Author: Nathan Lima
Institution: National Institute of Standards and Technology (NIST)
Created: 2026-09-22
Update log:
    2026-09-22  Split out of scripts/particle_decay_analysis.py's
        analyze_event_all_bins (outside/entry only) and extended with the
        adjusted (E3) and bathroom (E4) variants.
    2026-12-09  p and beta now come from the joint fit fit_p_beta, once per
        variant, instead of a shared 6 h window p and a per-step beta.
        Added the pre-shower steady-state ratio. Peak time no longer depends
        on p. Corrected the E(t)4 volume in this docstring to 52.9903 m3.
    2026-12-10  analyze_event_all_bins takes fit_window_mode: "pre_shower"
        (default) fits p and beta on the 6 h before shower on; "decay" keeps
        the 1 h to 2 h fit. Both check with the decay R² over 1 h to 2 h.
        The mode is stored in results["fit_window_mode"].
    2026-12-10  Added the "two_step" mode (default): beta from the decay with
        p = 1, then p from the pre-shower period with beta held
        (fit_beta_then_p). The fit is passed to _compute_variant as a
        callable from _make_fitter. Added the p_n_points result key.
    2026-12-23  aerosol_zone argument: "bed_bath" (default) uses 52.9903 m3
        for E(t)1 and E(t)2 and 36.1086 m3 for E(t)4; "bedroom" keeps the
        earlier volumes. Results carry aerosol_zone and aerosol_monitors.
"""

from datetime import timedelta
from typing import Callable, Dict, Tuple

import numpy as np
import pandas as pd

from src.particle_calculations import (
    BEDROOM_BATHROOM_VOLUME_M3,
    BEDROOM_VOLUME_M3,
    DEFAULT_FIT_WINDOW,
    FIT_WINDOW_MODES,
    PARTICLE_BINS,
    PRE_SHOWER_FIT_HOURS,
    calculate_ct_prediction,
    calculate_emission_rate,
    calculate_steady_state_ratio,
    find_peak_time,
    fit_beta_then_p,
    fit_p_beta,
)
from src.particle_room_correction import (
    DEFAULT_AEROSOL_ZONE,
    ROOM_CUTOVER,
    aerosol_monitors_for,
)


def zone_volumes(aerosol_zone: str) -> Tuple[float, float]:
    """(primary volume for E1/E2, alternate volume for E4) in m3 for a zone mode."""
    if aerosol_zone == "bed_bath":
        return BEDROOM_BATHROOM_VOLUME_M3, BEDROOM_VOLUME_M3
    return BEDROOM_VOLUME_M3, BEDROOM_BATHROOM_VOLUME_M3

# =============================================================================
# Variant Bookkeeping
# =============================================================================

# The two CO2-bounded, primary-series variants (E1, E2). "adjusted" (E3) and
# "bathroom" (E4) are handled separately below -- they aren't independent
# lambda choices in the same sense (E4 reuses E1's lambda/beta/p; E3 uses a
# different concentration series, not a different lambda).
_LAMBDA_SOURCES = ("outside", "entry")

# Fit outputs copied from fit_p_beta into bin{n}_{variant}_{key}.
_FIT_KEY_MAP = {
    "p": "p",
    "p_raw": "p_raw",
    "p_se": "p_se",
    "p_at_bound": "p_at_bound",
    "p_n_points": "p_n_points",
    "beta": "beta_other",
    "beta_raw": "beta_other_raw",
    "beta_se": "beta_other_se",
    "beta_at_bound": "beta_at_bound",
    "beta_r_squared": "beta_other_r_squared",
    "fit_rss": "fit_rss",
    "c_steady_state": "c_steady_state",
}
_SS_KEYS = ("ss_ratio", "ss_measured", "ss_predicted")

# Per-source/variant result keys reset to NaN/empty placeholders whenever a
# bin can't be analyzed for that variant (missing lambda, invalid fit, etc.).
# Listed once here so every early-exit branch below fills the same set.
_SOURCE_SCALAR_NAN_KEYS = (
    *_FIT_KEY_MAP.values(),
    *_SS_KEYS,
    "E_mean",
    "E_std",
    "E_total",
    "E_r_squared",
    "peak_measured",
    "peak_predicted",
    "deposition_end_measured",
    "deposition_end_predicted",
)
_SOURCE_LIST_KEYS = (
    "ct_datetimes",
    "ct_predicted",
    "emission_datetimes",
    "emission_predicted",
    "decay_datetimes",
    "decay_predicted",
    "E_times",
    "E_per_step",
)
# Keys filled after a successful fit; reset when the fit is rejected.
_POST_FIT_NAN_KEYS = (
    *_SS_KEYS,
    "E_mean",
    "E_std",
    "E_total",
    "E_r_squared",
    "peak_measured",
    "peak_predicted",
    "deposition_end_measured",
    "deposition_end_predicted",
)


def _fill_source_nan(results: Dict, bin_num: int, source: str, skip_reason: str) -> None:
    """Fill NaN/empty placeholders for one bin/variant pair on early exit."""
    prefix = f"bin{bin_num}_{source}"
    for key in _SOURCE_SCALAR_NAN_KEYS:
        results[f"{prefix}_{key}"] = np.nan
    for key in _SOURCE_LIST_KEYS:
        results[f"{prefix}_{key}"] = []
    results[f"{prefix}_skip_reason"] = skip_reason


def _fill_adjusted_nan(results: Dict, bin_num: int, reason: str) -> None:
    """Fill NaN placeholders for the adjusted (E3) variant, including its own
    p and peak_time summary fields (adjusted uses a different concentration
    series, so it can't share the primary p/peak_time)."""
    results[f"bin{bin_num}_adjusted_p_mean"] = np.nan
    results[f"bin{bin_num}_adjusted_peak_time"] = None
    _fill_source_nan(results, bin_num, "adjusted", reason)


# =============================================================================
# Per-Variant Computation
# =============================================================================


def _store_peak_deposition_comparison(
    results: Dict,
    particle_data: pd.DataFrame,
    event: Dict,
    bin_num: int,
    prefix: str,
    peak_time,
    ct_result: Dict,
) -> None:
    """Store measured-vs-predicted concentration at peak_time and
    deposition_end for one bin/variant, given its Ct prediction result."""
    col_inside = f"{PARTICLE_BINS[bin_num]['column']}_inside"
    emission_pred = ct_result.get("emission_predicted", [])
    decay_pred = ct_result.get("decay_predicted", [])

    # Use argmin() + to_numpy() to avoid pandas Scalar typing ambiguity.
    col_values = particle_data[col_inside].to_numpy(dtype=float, na_value=np.nan)

    if peak_time is not None and col_inside in particle_data.columns:
        time_diffs = (particle_data["datetime"] - pd.Timestamp(peak_time)).abs()
        peak_row = int(time_diffs.argmin())
        results[f"{prefix}_peak_measured"] = float(col_values[peak_row])
    else:
        results[f"{prefix}_peak_measured"] = np.nan
    results[f"{prefix}_peak_predicted"] = (
        float(emission_pred[-1]) if len(emission_pred) > 0 else np.nan
    )

    depo_end = event["deposition_end"]
    if col_inside in particle_data.columns:
        time_diffs_end = (particle_data["datetime"] - pd.Timestamp(depo_end)).abs()
        end_row = int(time_diffs_end.argmin())
        results[f"{prefix}_deposition_end_measured"] = float(col_values[end_row])
    else:
        results[f"{prefix}_deposition_end_measured"] = np.nan
    results[f"{prefix}_deposition_end_predicted"] = (
        float(decay_pred[-1]) if len(decay_pred) > 0 else np.nan
    )


def _emission_and_ct(
    results: Dict,
    particle_data: pd.DataFrame,
    event: Dict,
    bin_num: int,
    prefix: str,
    p: float,
    peak_time,
    lambda_val: float,
    beta_val: float,
    volume_m3: float,
) -> None:
    """Emission rate and Ct prediction for one bin/variant with known p and
    beta; stores every E/Ct/peak result key under `prefix`."""
    E_result = calculate_emission_rate(
        particle_data,
        event["shower_on"],
        peak_time,
        bin_num,
        p,
        lambda_val,
        beta_val,
        volume_m3=volume_m3,
    )
    results[f"{prefix}_E_mean"] = E_result.get("E_mean", np.nan)
    results[f"{prefix}_E_std"] = E_result.get("E_std", np.nan)
    results[f"{prefix}_E_total"] = E_result.get("E_total", np.nan)
    results[f"{prefix}_skip_reason"] = E_result.get("skip_reason", None)
    results[f"{prefix}_E_times"] = E_result.get("E_times", [])
    results[f"{prefix}_E_per_step"] = E_result.get("E_per_step", [])

    E_mean_val = E_result.get("E_mean", np.nan)
    effective_E = E_mean_val if not np.isnan(E_mean_val) else 0.0
    ct_result = calculate_ct_prediction(
        particle_data,
        event["shower_on"],
        event["shower_off"],
        event["deposition_end"],
        bin_num,
        p,
        lambda_val,
        beta_val,
        effective_E,
        peak_time,
        volume_m3=volume_m3,
    )
    results[f"{prefix}_ct_datetimes"] = ct_result.get("datetimes", [])
    results[f"{prefix}_ct_predicted"] = ct_result.get("predicted_ct", [])
    results[f"{prefix}_emission_datetimes"] = ct_result.get("emission_datetimes", [])
    results[f"{prefix}_emission_predicted"] = ct_result.get("emission_predicted", [])
    results[f"{prefix}_decay_datetimes"] = ct_result.get("decay_datetimes", [])
    results[f"{prefix}_decay_predicted"] = ct_result.get("decay_predicted", [])
    results[f"{prefix}_E_r_squared"] = ct_result.get("E_r_squared", np.nan)

    _store_peak_deposition_comparison(
        results, particle_data, event, bin_num, prefix, peak_time, ct_result
    )


def _make_fitter(event: Dict, fit_window_mode: str) -> Callable[[pd.DataFrame, int, float], Dict]:
    """Bind one event's fit windows to the fit function for fit_window_mode.

    Windows: decay = 1 h after shower off to deposition_end (shower off +
    2 h); pre-shower = shower_on - PRE_SHOWER_FIT_HOURS to shower_on.

        "two_step":   fit_beta_then_p (beta on decay with p = 1, p on pre-shower)
        "pre_shower": fit_p_beta on pre-shower, R² check on decay
        "decay":      fit_p_beta on decay, R² check on decay
    """
    if fit_window_mode not in FIT_WINDOW_MODES:
        raise ValueError(
            f"fit_window_mode must be one of {FIT_WINDOW_MODES}, got {fit_window_mode!r}"
        )
    decay = (event["shower_off"] + timedelta(hours=1), event["deposition_end"])
    pre = (event["shower_on"] - timedelta(hours=PRE_SHOWER_FIT_HOURS), event["shower_on"])

    if fit_window_mode == "two_step":
        return lambda data, bin_num, lam: fit_beta_then_p(
            data, decay[0], decay[1], pre[0], pre[1], bin_num, lam
        )
    fit_window = pre if fit_window_mode == "pre_shower" else decay
    return lambda data, bin_num, lam: fit_p_beta(
        data, fit_window[0], fit_window[1], bin_num, lam,
        check_start=decay[0], check_end=decay[1],
    )


def _compute_variant(
    results: Dict,
    particle_data: pd.DataFrame,
    event: Dict,
    bin_num: int,
    prefix: str,
    peak_time,
    lambda_val: float,
    fitter: Callable[[pd.DataFrame, int, float], Dict],
    volume_m3: float,
) -> Tuple[float, float]:
    """
    Fit p and beta, then the emission rate and Ct prediction, for one
    independent bin/variant combination (its own concentration series,
    lambda, and peak_time), and store every result key under `prefix`.
    Shared by the outside, entry, and adjusted variants. The bathroom
    variant does not call this -- it reuses the outside variant's p and beta
    (see _compute_bathroom_variant).

    fitter(particle_data, bin_num, lambda_val) returns the fit dict; it
    carries the event's windows for the chosen fit mode (see _make_fitter).

    Returns
    -------
    tuple of float
        The accepted (p, beta); both np.nan if the fit was rejected.
    """
    fit = fitter(particle_data, bin_num, lambda_val)
    for fit_key, result_key in _FIT_KEY_MAP.items():
        results[f"{prefix}_{result_key}"] = fit[fit_key]

    p_val, beta_val = fit["p"], fit["beta"]
    if np.isnan(beta_val) or np.isnan(p_val):
        for key in _POST_FIT_NAN_KEYS:
            results[f"{prefix}_{key}"] = np.nan
        for key in _SOURCE_LIST_KEYS:
            results[f"{prefix}_{key}"] = []
        results[f"{prefix}_skip_reason"] = fit.get("skip_reason", "Unknown")
        return np.nan, np.nan

    ss = calculate_steady_state_ratio(
        particle_data, event["shower_on"], bin_num, p_val, lambda_val, beta_val
    )
    for key in _SS_KEYS:
        results[f"{prefix}_{key}"] = ss[key]

    _emission_and_ct(
        results, particle_data, event, bin_num, prefix, p_val, peak_time,
        lambda_val, beta_val, volume_m3,
    )
    return p_val, beta_val


def _compute_bathroom_variant(
    results: Dict,
    particle_data: pd.DataFrame,
    event: Dict,
    bin_num: int,
    peak_time,
    lambda_outside: float,
    p_outside: float,
    beta_outside: float,
    volume_m3: float = BEDROOM_BATHROOM_VOLUME_M3,
) -> None:
    """
    Compute E(t)4 (the alternate control volume, volume_m3) for one bin, reusing the outside
    variant's already-fitted p, beta_other, and peak_time -- the fit has no
    volume term (src/particle_calculations.fit_p_beta), so refitting would
    reproduce the outside values.
    """
    prefix = f"bin{bin_num}_bathroom"
    outside_prefix = f"bin{bin_num}_outside"

    if np.isnan(beta_outside):
        _fill_source_nan(
            results,
            bin_num,
            "bathroom",
            results.get(f"{outside_prefix}_skip_reason", "Outside variant unavailable"),
        )
        return

    for key in (*_FIT_KEY_MAP.values(), *_SS_KEYS):
        results[f"{prefix}_{key}"] = results[f"{outside_prefix}_{key}"]

    _emission_and_ct(
        results, particle_data, event, bin_num, prefix, p_outside, peak_time,
        lambda_outside, beta_outside, volume_m3,
    )


# =============================================================================
# Per-Event Orchestration
# =============================================================================


def analyze_event_all_bins(
    particle_data: pd.DataFrame,
    particle_data_adjusted: pd.DataFrame,
    event: Dict,
    lambda_outside: float,
    lambda_entry: float,
    fit_window_mode: str = DEFAULT_FIT_WINDOW,
    aerosol_zone: str = DEFAULT_AEROSOL_ZONE,
) -> Dict:
    """
    Analyze all particle bins for a single shower event, producing all four
    emission-rate variants (E1-E4; see module docstring for the parameter
    table).

    p and beta are fitted as set by fit_window_mode (see _make_fitter) and
    always checked with the decay R² over 1 h to 2 h after shower off.

    For each bin:
        1. Primary series: peak time, shared by the outside, entry, and
           bathroom variants.
        2. Outside and entry variants (E1, E2): independent p/beta/E/Ct fits
           on the primary series, using lambda_outside and lambda_entry.
        3. Bathroom variant (E4): reuses the outside variant's p, beta, and
           peak_time; refits only E and Ct with the larger volume.
        4. Adjusted variant (E3): independent p/beta/E/Ct fit on the adjusted
           (ratio-corrected) concentration series, using lambda_outside; only
           for events before ROOM_CUTOVER (single-monitor events).

    Per-bin result keys:
        bin{n}_p_mean (outside-variant p), bin{n}_peak_time  (primary series)
        bin{n}_adjusted_p_mean, bin{n}_adjusted_peak_time  (adjusted series,
            E3 only)
        bin{n}_{variant}_p, ..._p_raw, ..._p_se, ..._p_at_bound
        bin{n}_{variant}_beta_other, ..._beta_other_raw, ..._beta_other_se,
            ..._beta_at_bound, ..._beta_other_r_squared, ..._fit_rss,
            ..._c_steady_state
        bin{n}_{variant}_ss_ratio, ..._ss_measured, ..._ss_predicted
        bin{n}_{variant}_E_mean, ..._E_std, ..._E_total, ..._E_r_squared
        bin{n}_{variant}_emission_datetimes, ..._emission_predicted  (shower->peak)
        bin{n}_{variant}_decay_datetimes, ..._decay_predicted  (peak->deposition_end)
        bin{n}_{variant}_ct_datetimes, ..._ct_predicted  (full window)
        bin{n}_{variant}_skip_reason
        where {variant} is "outside", "entry", "adjusted", or "bathroom"

    Parameters:
        particle_data (pd.DataFrame): Primary concentration series (raw
            C_bed1(t) pre-cutover, fleet C_room(t)); feeds outside/entry/bathroom.
        particle_data_adjusted (pd.DataFrame): Ratio-corrected concentration
            series (C_adjusted_room(t) pre-cutover, fleet C_room(t)); feeds
            the adjusted (E3) variant only.
        event (Dict): Event timing information
        lambda_outside (float): Air change rate from the outside CO2 source (h-1)
        lambda_entry (float): Air change rate from the entry-zone CO2 source (h-1)
        fit_window_mode (str): "two_step", "pre_shower", or "decay"
            (FIT_WINDOW_MODES)

    Returns:
        Dict: Results for all bins, all four variants
    """
    results = {
        "event_number": event.get("event_number", 0),
        "test_name": event.get("test_name", ""),
        "config_key": event.get("config_key", ""),
        "water_temp": event.get("water_temp", ""),
        "shower_head": event.get("shower_head", "Standard"),
        "spray_pattern": event.get("spray_pattern"),
        "mannequin": event.get("mannequin", False),
        "door_position": event.get("door_position", ""),
        "planned_fan": event.get("planned_fan", ""),
        "time_of_day": event.get("time_of_day", ""),
        "fan_during_test": event.get("fan_during_test", False),
        "replicate_num": event.get("replicate_num", 0),
        "shower_on": event["shower_on"],
        "shower_off": event["shower_off"],
        "shower_duration_min": event.get("shower_duration_min", event.get("duration_min", 0)),
        "lambda_outside": lambda_outside,
        "lambda_entry": lambda_entry,
        "co2_event_idx": event.get("co2_event_idx", None),
        "flow_rate": event.get("flow_rate"),
    }

    lambda_values = {"outside": lambda_outside, "entry": lambda_entry}
    shower_on = event["shower_on"]
    fitter = _make_fitter(event, fit_window_mode)
    results["fit_window_mode"] = fit_window_mode
    # Carried through so single-monitor lambda events stay flagged in the output
    monitors = event.get("co2_monitors", "")
    results["co2_monitors"] = "" if pd.isna(monitors) else monitors
    results["aerosol_zone"] = aerosol_zone
    results["aerosol_monitors"] = aerosol_monitors_for(shower_on, aerosol_zone)
    primary_volume, alt_volume = zone_volumes(aerosol_zone)

    pre_cutover = pd.notna(shower_on) and shower_on < ROOM_CUTOVER

    for bin_num in PARTICLE_BINS.keys():
        # ---- Primary series: peak_time, shared by outside/entry/bathroom ----
        peak_result = find_peak_time(
            particle_data, event["deposition_start"], event["deposition_end"], bin_num
        )
        peak_time = peak_result.get("peak_time")
        results[f"bin{bin_num}_peak_time"] = peak_time
        if peak_time is None:
            peak_time = event["shower_off"]

        fitted = {}
        for source in _LAMBDA_SOURCES:
            lambda_val = lambda_values[source]
            if lambda_val is None or np.isnan(lambda_val):
                _fill_source_nan(results, bin_num, source, f"No lambda_{source} for this event")
                fitted[source] = (np.nan, np.nan)
                continue

            fitted[source] = _compute_variant(
                results,
                particle_data,
                event,
                bin_num,
                f"bin{bin_num}_{source}",
                peak_time,
                lambda_val,
                fitter,
                primary_volume,
            )

        p_outside, beta_outside = fitted["outside"]
        results[f"bin{bin_num}_p_mean"] = p_outside
        _compute_bathroom_variant(
            results, particle_data, event, bin_num, peak_time,
            lambda_outside, p_outside, beta_outside, alt_volume,
        )

        # ---- Adjusted series (E3): independent fit, pre-cutover events only ----
        if not pre_cutover:
            _fill_adjusted_nan(
                results, bin_num,
                "Post-cutover: C_adjusted_room not computed (single-monitor variant only)",
            )
        elif lambda_outside is None or np.isnan(lambda_outside):
            _fill_adjusted_nan(results, bin_num, "No lambda_outside for this event")
        else:
            peak_result_adj = find_peak_time(
                particle_data_adjusted,
                event["deposition_start"],
                event["deposition_end"],
                bin_num,
            )
            peak_time_adj = peak_result_adj.get("peak_time")
            results[f"bin{bin_num}_adjusted_peak_time"] = peak_time_adj
            if peak_time_adj is None:
                peak_time_adj = event["shower_off"]

            p_adj, _ = _compute_variant(
                results,
                particle_data_adjusted,
                event,
                bin_num,
                f"bin{bin_num}_adjusted",
                peak_time_adj,
                lambda_outside,
                fitter,
                BEDROOM_VOLUME_M3,
            )
            results[f"bin{bin_num}_adjusted_p_mean"] = p_adj

    return results
