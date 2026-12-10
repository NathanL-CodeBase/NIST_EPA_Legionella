#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Particle Calculation Functions
==============================

Pure computation functions for particle penetration, deposition, emission,
and concentration prediction used in the EPA Legionella particle decay study.
These functions implement the numerical mass-balance analysis for individual
particle size bins without any I/O or event management logic.

Key Functions:
    - find_peak_time: Locate the indoor concentration peak within the 0-2 h
      post-shower-off window; lambda-independent, shared by every source
    - fit_beta_then_p: Default two-step fit. beta from the 1-2 h decay with
      p fixed at 1, accepted if the forward-Euler decay R² >= 0.75; then p
      from the 6 h before shower on with that beta held. Called once per
      lambda source (outside, entry).
    - fit_p_beta: Fit p and beta together by bounded linear least squares on
      the Eq. 10 residuals over one window, with an optional separate R²
      check window ("decay" and "pre_shower" modes)
    - calculate_steady_state_ratio: Pre-shower check of the fitted p and
      beta (6 h to 1 h before shower on); reported only
    - calculate_emission_rate: Estimate E (#/min) from the shower-on-to-peak
      mass balance; reports mean, std, median, and trapezoidal E_total. Called
      once per lambda source, sharing the one find_peak_time result.
    - calculate_ct_prediction: Forward Euler simulation of indoor concentration
      from shower_on to deposition_end; split into emission and decay phases.
      Called once per lambda source.

Processing Features:
    - Twelve Alphasense OPC-N3 particle size bins (0.35–10.0 µm) processed
      independently via PARTICLE_BINS configuration
    - All rate parameters (lambda, beta) use consistent h⁻¹ units; conversions
      to min⁻¹ applied internally where needed
    - Fit bounds 0 <= p <= 1 and -beta_lit <= beta <= 10*beta_lit, where
      beta_lit (BETA_LIT_H) is the Lai and Nazaroff (2000) deposition rate
      for Bedroom #1 (src/deposition_model.py)
    - Fits with decay R² < 0.75 return p = beta = NaN (bin invalid — no Ct
      prediction plotted)
    - Emission R² computed separately for the forward Euler emission-phase fit

Methodology:
    Step 1 - Air change rate (lambda):
        Loaded from CO2 decay analysis results (h⁻¹).

    Step 2 - Penetration factor and aerosol loss rate (p, beta; report
    Section 3.4.5.2):
        Over a fit window with no shower source (E = 0), each pair of
        consecutive valid steps gives one residual of the discrete balance
            r_t = p*lambda*C_out,t + C_t*(1/dt - lambda - beta) - C_{t+1}/dt
        p and beta minimize sum(r_t^2) within the bounds above (BVLS). The
        fit is accepted if a forward-Euler decay with the fitted values gives
        R² >= 0.75 over 1 h to 2 h after shower off. Three modes are
        available (FIT_WINDOW_MODES):
            "two_step" (default): p fixed at 1, beta fitted on 1 h to 2 h
                after shower off and checked there; then beta held and p
                fitted on shower_on - 6 h to shower_on
            "pre_shower": p and beta fitted together on shower_on - 6 h to
                shower_on, where outdoor particles are the only source
            "decay": p and beta fitted together on 1 h to 2 h after shower
                off (fit and check on the same data)
        The pre-shower ratio (C_avg / C_out,avg) / (p*lambda / (lambda +
        beta)) is reported as a check; in the "two_step" and "pre_shower"
        modes it overlaps the window where p is fitted, so it is no longer
        independent.

    Step 3 - Peak time:
        Global argmax of indoor concentration from shower off to 2 h after.

    Step 4 - Emission rate (E):
        Using the shower-on-to-peak window:
            E_t = V*(C_{t+1} - C_t)/dt - p*lambda*V*C_out,t
                  + lambda*V*C_t + beta*V*C_t
        Mean and std reported from positive E_t values.

    Step 5 - Predicted concentration (Ct, forward Euler):
        Window: shower_on to 2 hours after shower_off.
        Single continuous simulation:
            C_{t+1} = C_t + dt*[p*lambda*C_out,t - C_t*(lambda + beta) + E_t/V]
        E_t = E_mean for t <= peak_time, E_t = 0 for t > peak_time.
        Emission phase (shower_on to peak_time) and decay phase (peak_time
        to deposition_end) are returned as separate arrays that form a
        continuous prediction curve.

    Step 6 - Total emission (E_total):
        Area under the E_t vs. time curve (trapezoidal rule):
            E_total = dt * sum[(E_t + E_{t+1}) / 2]
        Summed over all time steps from shower_on to peak_time.

Output Files:
    None — all functions return Python dicts to the caller.
    Results are collected and written to Excel by particle_decay_analysis.py.

Author: Nathan Lima
Institution: National Institute of Standards and Technology (NIST)
Date: 2026
Update log:
    2026-09-22  calculate_emission_rate and calculate_ct_prediction accept an
        optional volume_m3 parameter (default BEDROOM_VOLUME_M3) so the same
        functions can be called with BEDROOM_BATHROOM_VOLUME_M3 for the
        bathroom-included emission-rate variant (see
        src/particle_emission_variants.py). BEDROOM_VOLUME_M3 precision
        updated to the CAD value 36.1086 m³ (was 36.1); BEDROOM_BATHROOM_VOLUME_M3
        (52.9903 m³) added.
    2026-09-22  calculate_other_process_rate: simplified beta selection from
        the R²-based four-step procedure (unclamped -> clamped >=0 -> 0 ->
        invalid; threshold 0.80) to a single step: unclamped trimmed mean,
        kept if R² >= 0.75, else beta = NaN. Removed the clamp-to->=0 and
        forced-beta=0 fallback steps.
    2026-12-09  Replaced the 6 h window penetration factor
        (calculate_penetration_factor, get_penetration_windows) and the
        per-step trimmed-mean beta (calculate_other_process_rate) with the
        joint bounded least-squares fit fit_p_beta (V2 report Section
        3.4.5.2). Added calculate_steady_state_ratio and BETA_LIT_H. Removed
        MAX_OTHER_PROCESS_RATE and MIN_POINTS_PENETRATION.
    2026-12-10  fit_p_beta takes an optional check window, so p and beta can
        be fitted on the 6 h before shower on and checked on the 1 h to 2 h
        decay (FIT_WINDOW_MODES, DEFAULT_FIT_WINDOW = "pre_shower",
        PRE_SHOWER_FIT_HOURS). The 2026-12-09 decay-window fit stays
        available as "decay".
    2026-12-10  Added fit_beta_then_p and the "two_step" mode, now the
        default: beta from the decay with p = 1, then p from the pre-shower
        period with beta held (Dustin's review of the pre-shower trial).
        Shared window and Eq. 10 setup moved into _window_arrays and
        _eq10_system; fit results now include p_n_points.
"""

from datetime import datetime, timedelta
from typing import Dict, Optional, Tuple

import numpy as np
import pandas as pd
from scipy.integrate import trapezoid
from scipy.optimize import lsq_linear

from src.deposition_model import bin_beta_lit_h

# =============================================================================
# Configuration Constants
# =============================================================================

# Particle size bin definitions (µm) - Alphasense OPC-N3
PARTICLE_BINS = {
    0: {"name": "0.35-0.46", "min": 0.35, "max": 0.46, "column": "opc_bin0"},
    1: {"name": "0.46-0.66", "min": 0.46, "max": 0.66, "column": "opc_bin1"},
    2: {"name": "0.66-1.0", "min": 0.66, "max": 1.0, "column": "opc_bin2"},
    3: {"name": "1.0-1.3", "min": 1.0, "max": 1.3, "column": "opc_bin3"},
    4: {"name": "1.3-1.7", "min": 1.3, "max": 1.7, "column": "opc_bin4"},
    5: {"name": "1.7-2.3", "min": 1.7, "max": 2.3, "column": "opc_bin5"},
    6: {"name": "2.3-3.0", "min": 2.3, "max": 3.0, "column": "opc_bin6"},
    7: {"name": "3.0-4.0", "min": 3.0, "max": 4.0, "column": "opc_bin7"},
    8: {"name": "4.0-5.2", "min": 4.0, "max": 5.2, "column": "opc_bin8"},
    9: {"name": "5.2-6.5", "min": 5.2, "max": 6.5, "column": "opc_bin9"},
    10: {"name": "6.5-8.0", "min": 6.5, "max": 8.0, "column": "opc_bin10"},
    11: {"name": "8.0-10.0", "min": 8.0, "max": 10.0, "column": "opc_bin11"},
}

# Physical parameters
BEDROOM_VOLUME_M3 = 36.1086  # Bedroom volume in cubic meters (CAD); default control
# volume for the emission rate (E) and Ct prediction, and the only volume used for
# the penetration factor and other-process-rate calculations (volume-independent).
BEDROOM_BATHROOM_VOLUME_M3 = 52.9903  # Bedroom + bathroom combined control volume
# (CAD); alternate volume for the bathroom-included emission-rate sensitivity
# variant (E(t)4) only, passed explicitly to calculate_emission_rate/
# calculate_ct_prediction as volume_m3.
CM3_PER_M3 = 1e6  # Conversion factor: cubic centimeters per cubic meter

# Analysis timing parameters
DEPOSITION_WINDOW_HOURS = 2.0  # Hours after shower for β calculation
TIME_STEP_MINUTES = 1.0  # Time resolution for numerical calculations

# Smoothing parameters (set to 0 to disable)
ROLLING_WINDOW_MIN = 0  # Rolling average window in minutes (0 = no smoothing)

# Joint p / beta_loss fit (V2 report Section 3.4.5.2)
# beta_lit: Lai and Nazaroff (2000) deposition rate for Bedroom #1 at each bin's
# geometric-mean diameter and u* = 1 cm/s (src/deposition_model.py).
BETA_LIT_H = {
    bin_num: float(bin_beta_lit_h(info["min"], info["max"], BEDROOM_VOLUME_M3))
    for bin_num, info in PARTICLE_BINS.items()
}
# Fit bounds: p in [0, 1]; beta in [-beta_lit, 10*beta_lit]. The negative lower
# bound admits net growth of smaller particles into the bin (Dustin, 2026-12-09).
P_BOUNDS = (0.0, 1.0)
BETA_LOWER_FACTOR = -1.0
BETA_UPPER_FACTOR = 10.0
# Fits whose forward-Euler decay R² falls below this are marked invalid (report
# Section 3.4.5.2 exclusion criterion).
DECAY_R2_THRESHOLD = 0.75
# Pre-shower steady-state check window, in hours before shower_on.
STEADY_STATE_WINDOW_HOURS = (6.0, 1.0)
# How p and beta are fitted. Every mode is checked with the decay R² over 1 h
# to 2 h after shower off.
#   "two_step" (Dustin, 2026-12-10, default): fix p = 1 and fit beta on 1 h to
#       2 h after shower off; then hold that beta and fit p on shower_on -
#       PRE_SHOWER_FIT_HOURS to shower_on.
#   "pre_shower" (2026-12-10 trial): fit p and beta together on the pre-shower
#       window.
#   "decay" (2026-12-09): fit p and beta together on 1 h to 2 h after shower off.
FIT_WINDOW_MODES = ("two_step", "pre_shower", "decay")
DEFAULT_FIT_WINDOW = "two_step"
PRE_SHOWER_FIT_HOURS = 6.0
# p is held at this value while beta is fitted in the "two_step" mode.
TWO_STEP_FIXED_P = 1.0

# Minimum data point requirements
# MIN_POINTS_OTHER_PROCESS: the 1-hr fit window contains ~60 points; 10 ensures
# at least a few minutes of continuous decay data for a meaningful fit.
MIN_POINTS_OTHER_PROCESS = 10  # Minimum points for the p / beta fit
# MIN_POINTS_STEADY_STATE: the 5-hr check window contains ~300 points; 10 only
# rejects windows with severe data dropouts.
MIN_POINTS_STEADY_STATE = 10
# MIN_POINTS_EMISSION: the shower-on-to-peak window can be as short as 2-3 min;
# requiring at least 3 consecutive valid steps avoids single-point estimates.
MIN_POINTS_EMISSION = 3  # Minimum points for emission calculation


# =============================================================================
# Peak Time
# =============================================================================


def find_peak_time(
    particle_data: pd.DataFrame,
    window_start: datetime,
    window_end: datetime,
    bin_num: int,
) -> Dict:
    """
    Find the time of peak indoor concentration for a bin within a window.

    Simple global argmax of indoor concentration over ``[window_start,
    window_end]`` — no smoothing. Used to bound the shower-on-to-peak emission
    window (Section 3.4.7) and to split the Ct prediction into emission and
    decay phases. Independent of air change rate, so it is computed once per
    bin and shared by every lambda source's downstream calculation.

    Parameters:
        particle_data (pd.DataFrame): DataFrame with particle concentrations
        window_start (datetime): Start of the search window (deposition_start,
            i.e. shower_off)
        window_end (datetime): End of the search window (deposition_end,
            i.e. shower_off + DEPOSITION_WINDOW_HOURS)
        bin_num (int): Particle bin number (0-11)

    Returns:
        Dict: {"peak_time": Timestamp or None, "n_points": int} plus
              "skip_reason" on failure
    """
    bin_info = PARTICLE_BINS[bin_num]
    col_inside = f"{bin_info['column']}_inside"

    mask = (particle_data["datetime"] >= window_start) & (particle_data["datetime"] <= window_end)
    window_data = particle_data[mask]

    if len(window_data) < MIN_POINTS_OTHER_PROCESS:
        return {
            "peak_time": None,
            "n_points": len(window_data),
            "skip_reason": (
                f"Insufficient data: {len(window_data)} points "
                f"(minimum {MIN_POINTS_OTHER_PROCESS} required)"
            ),
        }

    c_inside_full = np.asarray(window_data[col_inside].values, dtype=np.float64)
    if not np.any(~np.isnan(c_inside_full)):
        return {
            "peak_time": None,
            "n_points": len(window_data),
            "skip_reason": "No valid concentration data in window",
        }

    peak_idx = np.nanargmax(c_inside_full)
    peak_time = pd.Timestamp(window_data["datetime"].iloc[peak_idx])

    return {"peak_time": peak_time, "n_points": len(window_data)}


# =============================================================================
# Penetration Factor and Aerosol Loss Rate (Joint Fit)
# =============================================================================


def _decay_r_squared(
    c_inside: np.ndarray,
    c_outside: np.ndarray,
    p: float,
    lambda_ach: float,
    beta: float,
    dt_h: float,
) -> float:
    """Forward-Euler R² of the decay (E = 0) against measured concentration.

    Only rows where both concentrations are finite are used, and they are
    treated as consecutive steps, matching the acceptance check in report
    Section 3.4.5.2. The simulation is floored at zero.

    Parameters
    ----------
    c_inside, c_outside : np.ndarray
        Indoor and outdoor concentrations over the fit window (#/cm³).
    p : float
        Penetration factor (-).
    lambda_ach : float
        Air change rate (h⁻¹).
    beta : float
        Aerosol loss rate (h⁻¹).
    dt_h : float
        Time step (h).

    Returns
    -------
    float
        R² of predicted versus measured, or NaN if undefined.
    """
    valid = np.isfinite(c_inside) & np.isfinite(c_outside)
    c_in = c_inside[valid]
    c_out = c_outside[valid]
    if len(c_in) < 2:
        return np.nan
    sim = np.empty(len(c_in))
    sim[0] = c_in[0]
    for j in range(len(sim) - 1):
        dCdt = p * lambda_ach * c_out[j] - sim[j] * (lambda_ach + beta)
        sim[j + 1] = max(sim[j] + dt_h * dCdt, 0.0)
    ss_res = float(np.sum((c_in - sim) ** 2))
    ss_tot = float(np.sum((c_in - np.mean(c_in)) ** 2))
    return 1.0 - ss_res / ss_tot if ss_tot > 0 else np.nan


def _window_arrays(
    particle_data: pd.DataFrame, start: datetime, end: datetime, bin_num: int
) -> Tuple[np.ndarray, np.ndarray]:
    """Indoor and outdoor concentrations (#/cm³) for one bin over [start, end]."""
    bin_info = PARTICLE_BINS[bin_num]
    mask = (particle_data["datetime"] >= start) & (particle_data["datetime"] <= end)
    window_data = particle_data[mask]
    c_inside = np.asarray(window_data[f"{bin_info['column']}_inside"].values, dtype=np.float64)
    c_outside = np.asarray(window_data[f"{bin_info['column']}_outside"].values, dtype=np.float64)
    return c_inside, c_outside


def _eq10_system(
    c_inside: np.ndarray, c_outside: np.ndarray, lambda_ach: float
) -> Tuple[np.ndarray, np.ndarray]:
    """Linear form of the report Eq. 10 residual, r = A @ [p, beta] - b.

    Rows are consecutive steps where C_t, C_{t+1}, and C_out,t are all finite:
        A = [lambda*C_out,t, -C_t],  b = C_{t+1}/dt - C_t*(1/dt - lambda)

    Returns
    -------
    tuple of np.ndarray
        A with shape (n, 2) and b with shape (n,).
    """
    dt_h = TIME_STEP_MINUTES / 60.0
    c_t, c_next, c_out_t = c_inside[:-1], c_inside[1:], c_outside[:-1]
    valid = np.isfinite(c_t) & np.isfinite(c_next) & np.isfinite(c_out_t)
    c_t, c_next, c_out_t = c_t[valid], c_next[valid], c_out_t[valid]
    A = np.column_stack([lambda_ach * c_out_t, -c_t])
    b = c_next / dt_h - c_t * (1.0 / dt_h - lambda_ach)
    return A, b


def _fit_one_parameter(
    a: np.ndarray, target: np.ndarray, lower: float, upper: float
) -> Tuple[float, float, float, bool]:
    """Bounded least squares for one parameter x minimizing sum((a*x - target)^2).

    Returns
    -------
    tuple
        (x, standard error, residual sum of squares, at_bound).
    """
    fit = lsq_linear(a[:, None], target, bounds=([lower], [upper]), method="bvls")
    x = float(fit.x[0])
    rss = float(np.sum((a * x - target) ** 2))
    n = len(a)
    denom = float(np.sum(a**2))
    se = float(np.sqrt(rss / (n - 1) / denom)) if n > 1 and denom > 0 else np.nan
    return x, se, rss, bool(fit.active_mask[0] != 0)


def fit_p_beta(
    particle_data: pd.DataFrame,
    window_start: datetime,
    window_end: datetime,
    bin_num: int,
    lambda_ach: float,
    beta_lit: Optional[float] = None,
    check_start: Optional[datetime] = None,
    check_end: Optional[datetime] = None,
) -> Dict:
    """
    Fit the penetration factor p and aerosol loss rate beta together.

    Implements report Section 3.4.5.2. With no shower source (E = 0), each
    pair of consecutive valid steps in the fit window gives one residual of
    the discrete mass balance (report Eq. 10):

        r_t = p*lambda*C_out,t + C_t*(1/dt - lambda - beta) - C_{t+1}/dt

    The residual is linear in p and beta, so the bounded least-squares
    problem

        min sum(r_t^2)  subject to  0 <= p <= 1,
                                    -beta_lit <= beta <= 10*beta_lit

    is solved exactly with scipy.optimize.lsq_linear (BVLS). beta_lit is the
    Lai and Nazaroff (2000) deposition rate for the bin (BETA_LIT_H); the
    negative lower bound admits net growth of smaller particles into the bin.

    The fit is accepted if the forward-Euler decay simulated with the fitted
    p and beta reproduces the measured concentration over the check window
    with R² >= 0.75 (DECAY_R2_THRESHOLD). The check window defaults to the
    fit window (the "decay" mode); the "pre_shower" mode fits on the 6 h
    before shower on and passes the 1 h to 2 h decay as the check window.
    A rejected fit returns p and beta as NaN (bin invalid; downstream code
    skips the emission rate and Ct prediction) and keeps the raw fit values
    in p_raw and beta_raw for diagnostics.

    Standard errors come from the unconstrained least-squares covariance,
    s² (AᵀA)⁻¹ with s² = RSS / (n - 2). They are not meaningful for a
    parameter that ends on a bound; see p_at_bound and beta_at_bound.

    Parameters:
        particle_data (pd.DataFrame): DataFrame with particle concentrations
        window_start (datetime): Start of the fit window
        window_end (datetime): End of the fit window
        bin_num (int): Particle bin number (0-11)
        lambda_ach (float): Air change rate (h⁻¹) for one CO2 source
        beta_lit (float, optional): Literature loss rate (h⁻¹) that sets the
            beta bounds; defaults to BETA_LIT_H[bin_num]
        check_start, check_end (datetime, optional): Window for the decay R²
            check; both default to the fit window

    Returns:
        Dict with p, beta (NaN if rejected), p_raw, beta_raw, p_se, beta_se,
        p_at_bound, beta_at_bound, fit_rss, beta_r_squared (check window),
        beta_lit, n_points (fit window), c_steady_state; plus skip_reason on
        failure or rejection
    """
    if beta_lit is None:
        beta_lit = BETA_LIT_H[bin_num]

    result = {
        "p": np.nan,
        "beta": np.nan,
        "p_raw": np.nan,
        "beta_raw": np.nan,
        "p_se": np.nan,
        "beta_se": np.nan,
        "p_at_bound": False,
        "beta_at_bound": False,
        "fit_rss": np.nan,
        "beta_r_squared": np.nan,
        "beta_lit": beta_lit,
        "n_points": 0,
        "p_n_points": 0,
        "c_steady_state": np.nan,
    }

    dt_h = TIME_STEP_MINUTES / 60.0
    c_inside, c_outside = _window_arrays(particle_data, window_start, window_end, bin_num)
    A, b = _eq10_system(c_inside, c_outside, lambda_ach)
    n = len(b)
    result["n_points"] = n
    result["p_n_points"] = n

    if n < MIN_POINTS_OTHER_PROCESS:
        result["skip_reason"] = (
            f"Insufficient valid steps: {n} (minimum {MIN_POINTS_OTHER_PROCESS} required)"
        )
        return result

    lower = [P_BOUNDS[0], BETA_LOWER_FACTOR * beta_lit]
    upper = [P_BOUNDS[1], BETA_UPPER_FACTOR * beta_lit]
    fit = lsq_linear(A, b, bounds=(lower, upper), method="bvls")
    p_fit, beta_fit = (float(x) for x in fit.x)
    rss = float(np.sum((A @ fit.x - b) ** 2))

    result["p_raw"] = p_fit
    result["beta_raw"] = beta_fit
    result["p_at_bound"] = bool(fit.active_mask[0] != 0)
    result["beta_at_bound"] = bool(fit.active_mask[1] != 0)
    result["fit_rss"] = rss

    if n > 2:
        cov = rss / (n - 2) * np.linalg.pinv(A.T @ A)
        result["p_se"] = float(np.sqrt(max(cov[0, 0], 0.0)))
        result["beta_se"] = float(np.sqrt(max(cov[1, 1], 0.0)))

    if check_start is not None and check_end is not None:
        c_inside, c_outside = _window_arrays(particle_data, check_start, check_end, bin_num)

    r2 = _decay_r_squared(c_inside, c_outside, p_fit, lambda_ach, beta_fit, dt_h)
    result["beta_r_squared"] = r2

    if np.isnan(r2) or r2 < DECAY_R2_THRESHOLD:
        result["skip_reason"] = (
            f"Decay R² {r2:.2f} below {DECAY_R2_THRESHOLD} (p = {p_fit:.2f}, "
            f"beta = {beta_fit:.3g} h⁻¹)"
        )
        return result

    result["p"] = p_fit
    result["beta"] = beta_fit
    total_loss = lambda_ach + beta_fit
    if total_loss > 0:
        result["c_steady_state"] = float(
            p_fit * lambda_ach * np.nanmean(c_outside) / total_loss
        )
    return result


def fit_beta_then_p(
    particle_data: pd.DataFrame,
    decay_start: datetime,
    decay_end: datetime,
    pre_start: datetime,
    pre_end: datetime,
    bin_num: int,
    lambda_ach: float,
    beta_lit: Optional[float] = None,
) -> Dict:
    """
    Two-step fit: beta from the decay with p fixed, then p from the pre-shower
    period with beta fixed (Dustin, 2026-12-10).

    Both steps minimize the sum of squared report Eq. 10 residuals
    (_eq10_system), each over one parameter:

        1. Decay window (1 h to 2 h after shower off): p = TWO_STEP_FIXED_P
           (1.0); fit beta within [-beta_lit, 10*beta_lit].
        2. The fit is accepted if the forward-Euler decay with p = 1 and the
           fitted beta gives R² >= DECAY_R2_THRESHOLD over the decay window.
           Otherwise p and beta are NaN and step 3 is skipped.
        3. Pre-shower window (shower_on - 6 h to shower_on): hold beta; fit
           p within [0, 1]. Too few valid steps leaves p = NaN, which marks
           the bin invalid.

    The returned p and beta feed the emission rate and Ct prediction.

    Parameters:
        particle_data (pd.DataFrame): DataFrame with particle concentrations
        decay_start, decay_end (datetime): beta fit and R² check window
        pre_start, pre_end (datetime): p fit window
        bin_num (int): Particle bin number (0-11)
        lambda_ach (float): Air change rate (h⁻¹) for one CO2 source
        beta_lit (float, optional): Literature loss rate (h⁻¹) that sets the
            beta bounds; defaults to BETA_LIT_H[bin_num]

    Returns:
        Dict with the fit_p_beta keys: p, beta (NaN if invalid), p_raw,
        beta_raw, p_se, beta_se, p_at_bound, beta_at_bound, fit_rss (beta
        step), beta_r_squared, beta_lit, n_points (decay steps), p_n_points
        (pre-shower steps), c_steady_state; plus skip_reason when invalid
    """
    if beta_lit is None:
        beta_lit = BETA_LIT_H[bin_num]

    result = {
        "p": np.nan,
        "beta": np.nan,
        "p_raw": np.nan,
        "beta_raw": np.nan,
        "p_se": np.nan,
        "beta_se": np.nan,
        "p_at_bound": False,
        "beta_at_bound": False,
        "fit_rss": np.nan,
        "beta_r_squared": np.nan,
        "beta_lit": beta_lit,
        "n_points": 0,
        "p_n_points": 0,
        "c_steady_state": np.nan,
    }
    dt_h = TIME_STEP_MINUTES / 60.0
    p_fixed = TWO_STEP_FIXED_P

    # Step 1: beta from the decay with p fixed
    c_in_decay, c_out_decay = _window_arrays(particle_data, decay_start, decay_end, bin_num)
    A, b = _eq10_system(c_in_decay, c_out_decay, lambda_ach)
    n = len(b)
    result["n_points"] = n
    if n < MIN_POINTS_OTHER_PROCESS:
        result["skip_reason"] = (
            f"Insufficient valid decay steps: {n} (minimum {MIN_POINTS_OTHER_PROCESS} required)"
        )
        return result

    beta_fit, beta_se, rss, beta_at_bound = _fit_one_parameter(
        A[:, 1], b - p_fixed * A[:, 0],
        BETA_LOWER_FACTOR * beta_lit, BETA_UPPER_FACTOR * beta_lit,
    )
    result.update(
        beta_raw=beta_fit, beta_se=beta_se, fit_rss=rss, beta_at_bound=beta_at_bound
    )

    # Step 2: accept or reject on the decay
    r2 = _decay_r_squared(c_in_decay, c_out_decay, p_fixed, lambda_ach, beta_fit, dt_h)
    result["beta_r_squared"] = r2
    if np.isnan(r2) or r2 < DECAY_R2_THRESHOLD:
        result["skip_reason"] = (
            f"Decay R² {r2:.2f} below {DECAY_R2_THRESHOLD} (p fixed at {p_fixed:g}, "
            f"beta = {beta_fit:.3g} h⁻¹)"
        )
        return result

    # Step 3: p from the pre-shower period with beta fixed
    c_in_pre, c_out_pre = _window_arrays(particle_data, pre_start, pre_end, bin_num)
    A_pre, b_pre = _eq10_system(c_in_pre, c_out_pre, lambda_ach)
    n_pre = len(b_pre)
    result["p_n_points"] = n_pre
    if n_pre < MIN_POINTS_OTHER_PROCESS:
        result["skip_reason"] = (
            f"Insufficient valid pre-shower steps for p: {n_pre} "
            f"(minimum {MIN_POINTS_OTHER_PROCESS} required)"
        )
        return result

    p_fit, p_se, _, p_at_bound = _fit_one_parameter(
        A_pre[:, 0], b_pre - beta_fit * A_pre[:, 1], P_BOUNDS[0], P_BOUNDS[1]
    )
    result.update(p_raw=p_fit, p_se=p_se, p_at_bound=p_at_bound, p=p_fit, beta=beta_fit)

    total_loss = lambda_ach + beta_fit
    if total_loss > 0:
        result["c_steady_state"] = float(
            p_fit * lambda_ach * np.nanmean(c_out_decay) / total_loss
        )
    return result


def calculate_steady_state_ratio(
    particle_data: pd.DataFrame,
    shower_on: datetime,
    bin_num: int,
    p: float,
    lambda_ach: float,
    beta: float,
) -> Dict:
    """
    Pre-shower steady-state check of a fitted p and beta.

    With no indoor source and steady concentrations, the mass balance gives
    (report Section 3.4.5.2):

        C_avg / C_out,avg = p*lambda / (lambda + beta)

    The ratio of the measured left side to the predicted right side is
    computed over STEADY_STATE_WINDOW_HOURS before shower_on (6 h to 1 h
    before), using the post-shower lambda. A value near 1 means the fitted
    p and beta also describe the quiet pre-shower period. The ratio is
    reported only; it does not exclude events.

    Parameters:
        particle_data (pd.DataFrame): DataFrame with particle concentrations
        shower_on (datetime): Shower start time
        bin_num (int): Particle bin number (0-11)
        p (float): Fitted penetration factor (-)
        lambda_ach (float): Air change rate (h⁻¹)
        beta (float): Fitted aerosol loss rate (h⁻¹)

    Returns:
        Dict with ss_ratio, ss_measured (C_avg / C_out,avg), ss_predicted
        (p*lambda / (lambda + beta)), and n_points; NaN values and
        skip_reason on failure
    """
    result = {"ss_ratio": np.nan, "ss_measured": np.nan, "ss_predicted": np.nan, "n_points": 0}

    if any(np.isnan(v) for v in (p, lambda_ach, beta)) or lambda_ach + beta <= 0:
        result["skip_reason"] = "No valid p, lambda, and beta for the steady-state check"
        return result

    bin_info = PARTICLE_BINS[bin_num]
    col_inside = f"{bin_info['column']}_inside"
    col_outside = f"{bin_info['column']}_outside"

    hours_before_start, hours_before_end = STEADY_STATE_WINDOW_HOURS
    start = shower_on - timedelta(hours=hours_before_start)
    end = shower_on - timedelta(hours=hours_before_end)
    mask = (particle_data["datetime"] >= start) & (particle_data["datetime"] <= end)
    window_data = particle_data[mask]
    c_in = np.asarray(window_data[col_inside].values, dtype=np.float64)
    c_out = np.asarray(window_data[col_outside].values, dtype=np.float64)
    valid = np.isfinite(c_in) & np.isfinite(c_out)
    n = int(np.sum(valid))
    result["n_points"] = n

    if n < MIN_POINTS_STEADY_STATE:
        result["skip_reason"] = (
            f"Insufficient pre-shower data: {n} points (minimum {MIN_POINTS_STEADY_STATE})"
        )
        return result

    c_out_mean = float(np.mean(c_out[valid]))
    if c_out_mean <= 0:
        result["skip_reason"] = "Mean outdoor concentration is zero"
        return result

    measured = float(np.mean(c_in[valid])) / c_out_mean
    predicted = p * lambda_ach / (lambda_ach + beta)
    result["ss_measured"] = measured
    result["ss_predicted"] = predicted
    result["ss_ratio"] = measured / predicted if predicted > 0 else np.nan
    return result


# =============================================================================
# Emission Rate Functions
# =============================================================================


def calculate_emission_rate(
    particle_data: pd.DataFrame,
    shower_on: datetime,
    peak_time: datetime,
    bin_num: int,
    p: float,
    lambda_ach: float,
    beta: float,
    volume_m3: float = BEDROOM_VOLUME_M3,
) -> Dict:
    """
    Calculate emission rate (E) from shower start to peak concentration.

    Solves for E_t at each time step by rearranging the mass balance equation:
        (C_{t+1} - C_t)/Δt = pλC_out,t - λC_t - β_deposition C_t + E_t/V
        E_t = V(C_{t+1} - C_t)/Δt - pλVC_out,t + λVC_t + β_deposition VC_t

    During the shower phase the concentration is rising (C_{t+1} > C_t), so
    the first term V(C_{t+1} - C_t)/Δt is large and positive, correctly
    yielding a positive emission rate.

    E_total is the area under the E_t vs. time curve (trapezoidal rule),
    integrating only non-negative contributions:
        E_total = Δt × Σ max(E_t, 0) dt  (trapezoidal, clipped at 0)

    QA filters applied:
        - MIN_POINTS_EMISSION (3): minimum valid steps in the emission window;
          the shower-on-to-peak window can be as short as 2–3 min, so requiring
          3 consecutive steps avoids single-point emission estimates.
        - NaN/invalid concentration steps are skipped; the window must contain
          at least MIN_POINTS_EMISSION non-NaN consecutive pairs.
        - E_total clips negative per-step contributions to 0 before trapezoid
          integration; brief noisy dips should not subtract from the total count.
        - E_mean and E_std are computed from positive E_t values only; zero or
          negative steps (concentration briefly flat or dipping) are excluded
          from the mean but included in E_total (as 0).

    Parameters:
        particle_data (pd.DataFrame): DataFrame with particle concentrations
        shower_on (datetime): Shower start time
        peak_time (datetime): Time of peak inside concentration
        bin_num (int): Particle bin number (0-11)
        p (float): Penetration factor
        lambda_ach (float): Air change rate (h⁻¹)
        beta (float): Other process rate (h⁻¹)
        volume_m3 (float): Control volume in m³ (default BEDROOM_VOLUME_M3);
            pass BEDROOM_BATHROOM_VOLUME_M3 for the bathroom-included variant

    Returns:
        Dict: Dictionary with E_mean, E_std, E_total statistics (#/min, #);
              also E_times (list of timestamps) and E_per_step (list of all
              per-step E_t values aligned with E_times) for visualization
    """
    bin_info = PARTICLE_BINS[bin_num]
    col_inside = f"{bin_info['column']}_inside"
    col_outside = f"{bin_info['column']}_outside"

    # Filter to emission window: shower_on to peak_time
    mask = (particle_data["datetime"] >= shower_on) & (particle_data["datetime"] <= peak_time)
    shower_data = particle_data[mask].copy()

    if len(shower_data) < MIN_POINTS_EMISSION:
        return {
            "E_mean": np.nan,
            "E_std": np.nan,
            "E_median": np.nan,
            "E_total": np.nan,
            "n_points": len(shower_data),
            "skip_reason": (
                f"Insufficient data: {len(shower_data)} points "
                f"(minimum {MIN_POINTS_EMISSION} required)"
            ),
        }

    c_inside = np.asarray(shower_data[col_inside].values, dtype=np.float64)
    c_outside = np.asarray(shower_data[col_outside].values, dtype=np.float64)
    datetimes_arr = shower_data["datetime"].values  # timestamps for per-step output

    V = volume_m3 * CM3_PER_M3  # Convert m³ to cm³ for concentration units (#/cm³)
    dt_minutes = TIME_STEP_MINUTES  # minutes

    # Calculate E for each time step
    E_values_all = []  # All valid E values (for trapezoidal E_total)
    E_times_list = []  # Timestamps corresponding to each entry in E_values_all
    E_values = []  # Positive E values only (for mean/std/median)

    # Convert λ and β from h⁻¹ to min⁻¹ once
    lambda_per_min = lambda_ach / 60.0
    beta_per_min = beta / 60.0

    for i in range(len(c_inside) - 1):
        c_t = c_inside[i]
        c_t_next = c_inside[i + 1]
        c_out_t = c_outside[i]

        # Skip invalid points
        if np.isnan(c_t) or np.isnan(c_t_next) or np.isnan(c_out_t):
            continue

        # Solve for E_t from the mass balance equation:
        # (C_{t+1} - C_t)/Δt = pλC_out,t - λC_t - β C_t + E_t/V
        # Rearranging for E_t:
        # E_t = V(C_{t+1} - C_t)/Δt - pλVC_out,t + λVC_t + βVC_t
        # During the shower C_{t+1} > C_t, so term1 is large positive → E > 0
        term1 = V * (c_t_next - c_t) / dt_minutes
        term2 = -p * lambda_per_min * V * c_out_t
        term3 = lambda_per_min * V * c_t
        term4 = beta_per_min * V * c_t

        E = term1 + term2 + term3 + term4

        E_values_all.append(E)
        E_times_list.append(datetimes_arr[i])

        # Only accumulate positive emission rates for statistics
        if E > 0:
            E_values.append(E)

    if len(E_values) == 0:
        return {
            "E_mean": np.nan,
            "E_std": np.nan,
            "E_median": np.nan,
            "E_total": np.nan,
            "n_points": 0,
            "skip_reason": "No positive emission values calculated",
        }

    # Calculate total emission using trapezoidal rule, clipping negatives to
    # zero so that brief noisy dips do not subtract from the total count.
    # E_total = Δt × trapezoid(max(E_t, 0))
    if len(E_values_all) >= 2:
        E_arr = np.maximum(np.array(E_values_all, dtype=np.float64), 0.0)
        E_total = float(trapezoid(E_arr) * dt_minutes)
    else:
        E_total = float(max(0.0, E_values_all[0]) * dt_minutes) if E_values_all else 0.0

    return {
        "E_mean": float(np.mean(E_values)),
        "E_std": float(np.std(E_values)),
        "E_median": float(np.median(E_values)),
        "E_total": float(E_total),
        "n_points": len(E_values),
        "E_times": E_times_list,
        "E_per_step": E_values_all,
    }


# =============================================================================
# Ct Prediction (Forward Euler)
# =============================================================================


def calculate_ct_prediction(
    particle_data: pd.DataFrame,
    shower_on: datetime,
    shower_off: datetime,
    deposition_end: datetime,
    bin_num: int,
    p: float,
    lambda_ach: float,
    beta: float,
    E_mean: float,
    peak_time: datetime,
    volume_m3: float = BEDROOM_VOLUME_M3,
) -> Dict:
    """
    Simulate indoor particle concentration using forward Euler method.

    A single continuous simulation runs from shower_on to deposition_end:

        C_{t+1} = C_t + dt * [p*lambda*C_out,t - C_t*(lambda + beta) + E_t/V]

    where E_t = E_mean (converted to h⁻¹ units) for t <= peak_time and
    E_t = 0 for t > peak_time.  Pass E_mean = 0 to compute a decay-only
    prediction (useful when no emission estimate is available).

    The result is split at peak_time into two continuous segments that
    together form the full prediction curve:

        Emission phase: shower_on to peak_time  (E = E_mean)
        Decay phase:    peak_time to deposition_end  (E = 0)

    The decay phase starts from the *predicted* concentration at peak_time
    (i.e., the end of the emission phase), not from the measured peak.

    Parameters:
        particle_data (pd.DataFrame): DataFrame with particle concentrations
        shower_on (datetime): Shower start time (simulation start)
        shower_off (datetime): Shower end time
        deposition_end (datetime): End of deposition window (simulation end)
        bin_num (int): Particle bin number (0-11)
        p (float): Penetration factor
        lambda_ach (float): Air change rate (h⁻¹)
        beta (float): Other process rate (h⁻¹)
        E_mean (float): Mean emission rate during shower (#/min); use 0.0
                        to compute a decay-only prediction
        peak_time (datetime): Time of peak concentration (E=0 after this)
        volume_m3 (float): Control volume in m³ (default BEDROOM_VOLUME_M3);
            pass BEDROOM_BATHROOM_VOLUME_M3 for the bathroom-included variant

    Returns:
        Dict with keys 'datetimes', 'predicted_ct', 'emission_datetimes',
        'emission_predicted', 'decay_datetimes', 'decay_predicted',
        'E_r_squared'; or 'skip_reason' on failure.
        E_r_squared is the R² of the emission-phase forward Euler prediction
        vs. measured indoor concentration from shower_on to peak_time.
    """
    bin_info = PARTICLE_BINS[bin_num]
    col_inside = f"{bin_info['column']}_inside"
    col_outside = f"{bin_info['column']}_outside"

    # Simulation window: shower_on to deposition_end (shower_off + 2h)
    mask = (particle_data["datetime"] >= shower_on) & (particle_data["datetime"] <= deposition_end)
    sim_data = particle_data[mask].copy()

    if len(sim_data) < 2:
        return {"skip_reason": "Insufficient data for Ct prediction"}

    c_outside = np.asarray(sim_data[col_outside].values, dtype=np.float64)
    c_inside = np.asarray(sim_data[col_inside].values, dtype=np.float64)
    datetimes = sim_data["datetime"].values

    # Volume in cm³ (concentration units are #/cm³)
    V = volume_m3 * CM3_PER_M3

    # Time step in hours (data is at 1-minute intervals after resampling)
    dt_hours = TIME_STEP_MINUTES / 60.0

    # Convert E from #/min to #/hour for consistent units with lambda and beta
    E_per_hour = E_mean * 60.0

    # Initial condition: observed concentration at shower_on
    c_0 = c_inside[0]
    if np.isnan(c_0):
        return {"skip_reason": "Initial concentration is NaN"}

    # Forward Euler simulation (single continuous run)
    predicted = np.zeros(len(sim_data))
    predicted[0] = c_0

    peak_ts = pd.Timestamp(peak_time)
    datetimes_pd = pd.to_datetime(datetimes)

    for i in range(len(predicted) - 1):
        c_t = predicted[i]
        c_out_t = c_outside[i] if not np.isnan(c_outside[i]) else 0.0

        # E is active from shower_on to peak_time, then zero
        E_active = E_per_hour if datetimes_pd[i] <= peak_ts else 0.0

        # C_{t+1} = C_t + dt * [p*lambda*C_out - C_t*(lambda + beta) + E/V]
        dCdt = p * lambda_ach * c_out_t - c_t * (lambda_ach + beta) + E_active / V
        next_ct = c_t + dt_hours * dCdt
        predicted[i + 1] = max(next_ct, 0.0)

    # Split the continuous simulation at peak_time into emission and decay phases.
    # Both arrays overlap by one point at peak_time so they form a seamless curve.
    emission_mask = datetimes_pd <= peak_ts
    decay_mask = datetimes_pd >= peak_ts

    # Emission R²: how well does the emission-phase forward Euler prediction
    # match the measured indoor concentration from shower_on to peak_time?
    c_inside_emission = c_inside[emission_mask]
    predicted_emission = predicted[emission_mask]
    valid_em = ~np.isnan(c_inside_emission)
    if np.sum(valid_em) >= 2:
        c_em_valid = c_inside_emission[valid_em]
        pred_em_valid = predicted_emission[valid_em]
        ss_res_em = float(np.sum((c_em_valid - pred_em_valid) ** 2))
        ss_tot_em = float(np.sum((c_em_valid - np.mean(c_em_valid)) ** 2))
        E_r_squared = 1.0 - ss_res_em / ss_tot_em if ss_tot_em > 0 else np.nan
    else:
        E_r_squared = np.nan

    return {
        "datetimes": datetimes,
        "predicted_ct": predicted,
        "emission_datetimes": datetimes[emission_mask],
        "emission_predicted": predicted[emission_mask],
        "decay_datetimes": datetimes[decay_mask],
        "decay_predicted": predicted[decay_mask],
        "E_r_squared": E_r_squared,
    }
