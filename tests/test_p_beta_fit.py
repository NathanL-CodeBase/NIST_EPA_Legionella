"""
Tests for the joint p / beta_loss fit in src/particle_calculations.py.

Purpose: confirm fit_p_beta recovers known p and beta from synthetic decays
built with the same discrete mass balance (report Eq. 8), honors the bounds,
handles gaps, and that calculate_steady_state_ratio returns 1 at a true
steady state.

Author: Nathan Lima
Created: 2026-12-09
Update log:
    2026-12-09  Created.
"""

from datetime import datetime, timedelta

import numpy as np
import pandas as pd
import pytest

from src.particle_calculations import (
    BETA_LIT_H,
    TIME_STEP_MINUTES,
    calculate_steady_state_ratio,
    fit_p_beta,
)

SEED = 42
BIN = 2  # 0.66-1.0 um; beta_lit about 0.036 h^-1
LAMBDA = 0.3  # h^-1
T0 = datetime(2026, 6, 10, 4, 0)
DT_H = TIME_STEP_MINUTES / 60.0


def _synthetic_decay(p, beta, n=61, c0=50.0, noise=0.0):
    """Indoor decay from report Eq. 8 with a time-varying outdoor series."""
    t = np.arange(n)
    c_out = 10.0 + 2.0 * np.sin(2 * np.pi * t / 40.0)
    c_in = np.empty(n)
    c_in[0] = c0
    for i in range(n - 1):
        c_in[i + 1] = c_in[i] + DT_H * (p * LAMBDA * c_out[i] - (LAMBDA + beta) * c_in[i])
    if noise:
        c_in = c_in * (1.0 + noise * np.random.default_rng(SEED).standard_normal(n))
    return pd.DataFrame(
        {
            "datetime": [T0 + timedelta(minutes=int(i)) for i in t],
            "opc_bin2_inside": c_in,
            "opc_bin2_outside": c_out,
        }
    )


def _fit(df):
    return fit_p_beta(df, df["datetime"].iloc[0], df["datetime"].iloc[-1], BIN, LAMBDA)


def test_recovers_known_p_and_beta():
    fit = _fit(_synthetic_decay(p=0.8, beta=0.1))
    assert fit["p"] == pytest.approx(0.8, rel=1e-6)
    assert fit["beta"] == pytest.approx(0.1, rel=1e-6)
    assert not fit["p_at_bound"] and not fit["beta_at_bound"]
    assert fit["beta_r_squared"] > 0.99
    assert fit["n_points"] == 60


def test_recovers_negative_beta_inside_bounds():
    beta_true = -0.5 * BETA_LIT_H[BIN]
    fit = _fit(_synthetic_decay(p=0.9, beta=beta_true))
    assert fit["beta"] == pytest.approx(beta_true, rel=1e-6)


def test_beta_below_lower_bound_stops_at_bound():
    fit = _fit(_synthetic_decay(p=0.8, beta=-5.0 * BETA_LIT_H[BIN]))
    assert fit["beta_raw"] == pytest.approx(-BETA_LIT_H[BIN], rel=1e-9)
    assert fit["beta_at_bound"]


def test_p_above_one_stops_at_bound():
    fit = _fit(_synthetic_decay(p=1.3, beta=0.1))
    assert fit["p_raw"] == pytest.approx(1.0)
    assert fit["p_at_bound"]


def test_noisy_decay_within_five_percent():
    fit = _fit(_synthetic_decay(p=0.8, beta=0.2, noise=0.002))
    assert fit["beta"] == pytest.approx(0.2, rel=0.05)
    assert fit["p"] == pytest.approx(0.8, rel=0.05)


def test_gaps_are_skipped():
    df = _synthetic_decay(p=0.8, beta=0.1)
    df.loc[[10, 11, 30], "opc_bin2_inside"] = np.nan
    fit = _fit(df)
    assert fit["beta"] == pytest.approx(0.1, rel=1e-6)
    assert fit["n_points"] == 60 - 5  # each NaN breaks the pairs on both sides


def test_too_few_points_returns_nan():
    df = _synthetic_decay(p=0.8, beta=0.1, n=5)
    fit = _fit(df)
    assert np.isnan(fit["p"]) and np.isnan(fit["beta"])
    assert "Insufficient" in fit["skip_reason"]


def test_steady_state_ratio_is_one_at_steady_state():
    p, beta = 0.8, 0.1
    shower_on = T0 + timedelta(hours=7)
    times = [T0 + timedelta(minutes=i) for i in range(7 * 60)]
    c_out = np.full(len(times), 12.0)
    df = pd.DataFrame(
        {
            "datetime": times,
            "opc_bin2_inside": p * LAMBDA * c_out / (LAMBDA + beta),
            "opc_bin2_outside": c_out,
        }
    )
    ss = calculate_steady_state_ratio(df, shower_on, BIN, p, LAMBDA, beta)
    assert ss["ss_ratio"] == pytest.approx(1.0)
    assert ss["n_points"] == 5 * 60 + 1
