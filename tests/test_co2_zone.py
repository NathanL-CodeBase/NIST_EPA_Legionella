"""Tests for the bedroom + bathroom CO2 zone (src/co2_zone.py)."""

from datetime import datetime, timedelta

import numpy as np
import pandas as pd
import pytest

from src.co2_zone import (
    BATHROOM_VOLUME_M3,
    MONITORS_BATHROOM,
    MONITORS_BEDROOM,
    MONITORS_BOTH,
    MONITORS_NONE,
    bathroom_offset,
    build_zone_co2,
    zone_decay_window,
)
from src.particle_calculations import BEDROOM_BATHROOM_VOLUME_M3, BEDROOM_VOLUME_M3

SHOWER_ON = datetime(2026, 6, 5, 3, 0)
SHOWER_OFF = SHOWER_ON + timedelta(minutes=10)


def _frame(bed=800.0, bath=910.0):
    times = pd.date_range(SHOWER_ON - timedelta(hours=2), SHOWER_ON + timedelta(hours=4), freq="1min")
    return pd.DataFrame(
        {
            "datetime": times,
            "C_bedroom": bed,
            "C_bathroom": bath,
            "C_entry": 500.0,
            "C_outside": 420.0,
        }
    )


def test_zone_decay_window_is_1_to_2_h_after_shower_off():
    start, end = zone_decay_window(SHOWER_OFF)
    assert start == SHOWER_OFF + timedelta(hours=1)
    assert end == SHOWER_OFF + timedelta(hours=2)


def test_bathroom_offset_is_bedroom_minus_bathroom():
    assert bathroom_offset(_frame(), SHOWER_ON) == pytest.approx(-110.0)


def test_bathroom_offset_nan_without_baseline_data():
    df = _frame()
    df.loc[df["datetime"] < SHOWER_ON, "C_bathroom"] = np.nan
    assert np.isnan(bathroom_offset(df, SHOWER_ON))


def test_both_monitors_volume_weighted_after_offset():
    df = _frame()
    # A 200 ppm bathroom excess during the decay, on top of the constant 110 ppm bias
    decay = df["datetime"] >= SHOWER_ON
    df.loc[decay, "C_bathroom"] += 200.0
    start, end = zone_decay_window(SHOWER_OFF)
    zone, monitors, offset = build_zone_co2(df, SHOWER_ON, start, end)
    assert monitors == MONITORS_BOTH
    assert offset == pytest.approx(-110.0)
    expected = (BEDROOM_VOLUME_M3 * 800.0 + BATHROOM_VOLUME_M3 * 1000.0) / BEDROOM_BATHROOM_VOLUME_M3
    assert zone.loc[decay, "C_bedroom"].iloc[0] == pytest.approx(expected)
    # The input frame is not modified
    assert df["C_bedroom"].iloc[0] == 800.0


def test_bathroom_gap_in_decay_window_falls_back_to_bedroom():
    df = _frame()
    df.loc[df["datetime"] >= SHOWER_ON, "C_bathroom"] = np.nan
    start, end = zone_decay_window(SHOWER_OFF)
    zone, monitors, _ = build_zone_co2(df, SHOWER_ON, start, end)
    assert monitors == MONITORS_BEDROOM
    assert (zone["C_bedroom"] == 800.0).all()


def test_bathroom_without_baseline_counts_as_missing():
    df = _frame()
    df.loc[df["datetime"] < SHOWER_ON, "C_bathroom"] = np.nan
    start, end = zone_decay_window(SHOWER_OFF)
    _, monitors, offset = build_zone_co2(df, SHOWER_ON, start, end)
    assert monitors == MONITORS_BEDROOM
    assert np.isnan(offset)


def test_bedroom_gap_uses_bathroom_alone():
    df = _frame()
    df.loc[df["datetime"] >= SHOWER_ON, "C_bedroom"] = np.nan
    start, end = zone_decay_window(SHOWER_OFF)
    zone, monitors, _ = build_zone_co2(df, SHOWER_ON, start, end)
    assert monitors == MONITORS_BATHROOM
    assert zone.loc[df["datetime"] >= start, "C_bedroom"].iloc[0] == 910.0


def test_no_monitors():
    df = _frame()
    df.loc[df["datetime"] >= SHOWER_ON, ["C_bedroom", "C_bathroom"]] = np.nan
    start, end = zone_decay_window(SHOWER_OFF)
    _, monitors, _ = build_zone_co2(df, SHOWER_ON, start, end)
    assert monitors == MONITORS_NONE
