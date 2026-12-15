#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Bedroom + Bathroom CO2 Zone
===========================

Builds the CO2 concentration used for the air-change rate (lambda) fit when
the bedroom and bathroom are treated as one zone.

After a shower, bathroom CO2 rises above the bedroom and stays 300 to 500 ppm
higher through the decay. With the bathroom door open, that CO2 feeds back
into the bedroom, so a bedroom-only exponential fails (R^2 < 0.75 for 35 of
69 events from 2026-06-03 on). The bathroom Aranet4 also reads about 110 ppm
above the bedroom before every injection from 2026-06-03 on (median, SD 19 ppm
over the 39 events with both monitors in the baseline window), which points
to a fixed sensor offset.

Method (D. Poppendieck, 2026-12-14):
    1. Average C_bedroom and C_bathroom over shower_on - 60 min to
       shower_on - 45 min (02:00 to 02:15 for 03:00 showers, 14:00 to 14:15
       for 15:00 showers), before the CO2 injection at :38.
    2. Shift the bathroom series: C_bath,new = C_bath + (C_bed,avg - C_bath,avg).
    3. With both monitors, use the volume-weighted zone concentration
       C_zone = (V_bed * C_bed + V_bath * C_bath,new) / (V_bed + V_bath).
       With one monitor, use that monitor alone and flag the event.
    4. Fit lambda from 1 h to 2 h after shower off (the particle beta window).

Key Functions:
    - bathroom_offset: Bedroom minus bathroom baseline (ppm) for one event
    - build_zone_co2: CO2 frame whose C_bedroom column holds the zone
      concentration, plus the monitors flag and offset

Author: Nathan Lima
Institution: National Institute of Standards and Technology (NIST)
Created: 2026-12-14
Update log:
    2026-12-14  Created.
    2026-12-15  Corrected the baseline offset event count (39, not 48).
"""

from datetime import datetime, timedelta
from typing import Tuple

import numpy as np
import pandas as pd

from src.particle_calculations import BEDROOM_BATHROOM_VOLUME_M3, BEDROOM_VOLUME_M3

BATHROOM_VOLUME_M3 = BEDROOM_BATHROOM_VOLUME_M3 - BEDROOM_VOLUME_M3

# Baseline window before shower on (minutes), ends before the :38 injection
BASELINE_START_BEFORE_SHOWER_MIN = 60
BASELINE_END_BEFORE_SHOWER_MIN = 45

# Decay fit window after shower off (hours), same as the particle beta fit
DECAY_START_AFTER_SHOWER_OFF_H = 1.0
DECAY_END_AFTER_SHOWER_OFF_H = 2.0

# A monitor counts as present if it covers this fraction of the decay window
MIN_MONITOR_COVERAGE = 0.8

MONITORS_BOTH = "both"
MONITORS_BEDROOM = "bedroom_only"
MONITORS_BATHROOM = "bathroom_only"
MONITORS_NONE = "none"


def zone_decay_window(shower_off: datetime) -> Tuple[datetime, datetime]:
    """Return the lambda fit window, 1 h to 2 h after shower off."""
    return (
        shower_off + timedelta(hours=DECAY_START_AFTER_SHOWER_OFF_H),
        shower_off + timedelta(hours=DECAY_END_AFTER_SHOWER_OFF_H),
    )


def bathroom_offset(co2_data: pd.DataFrame, shower_on: datetime) -> float:
    """
    Bedroom minus bathroom CO2 averaged over the pre-injection baseline.

    Parameters:
        co2_data: Frame with datetime, C_bedroom, and C_bathroom columns.
        shower_on: Shower start time for the event.

    Returns:
        Offset in ppm to add to C_bathroom, or NaN if either monitor has no
        data in the baseline window.
    """
    start = shower_on - timedelta(minutes=BASELINE_START_BEFORE_SHOWER_MIN)
    end = shower_on - timedelta(minutes=BASELINE_END_BEFORE_SHOWER_MIN)
    mask = (co2_data["datetime"] >= start) & (co2_data["datetime"] <= end)
    base = co2_data.loc[mask, ["C_bedroom", "C_bathroom"]].mean()
    if base.isna().any():
        return np.nan
    return float(base["C_bedroom"] - base["C_bathroom"])


def _coverage(co2_data: pd.DataFrame, column: str, start: datetime, end: datetime) -> float:
    mask = (co2_data["datetime"] >= start) & (co2_data["datetime"] <= end)
    window = co2_data.loc[mask, column]
    return float(window.notna().mean()) if len(window) else 0.0


def build_zone_co2(
    co2_data: pd.DataFrame,
    shower_on: datetime,
    decay_start: datetime,
    decay_end: datetime,
) -> Tuple[pd.DataFrame, str, float]:
    """
    Build the CO2 frame for one event's zone lambda fit.

    The returned frame is a copy of co2_data whose C_bedroom column holds the
    zone concentration, so calculate_lambda_analytical can use it unchanged.
    C_bathroom holds the offset-corrected bathroom series when the offset is
    known.

    Parameters:
        co2_data: Frame with datetime, C_bedroom, C_bathroom, C_entry, C_outside.
        shower_on: Shower start time (sets the baseline window).
        decay_start: Start of the lambda fit window.
        decay_end: End of the lambda fit window.

    Returns:
        Tuple of (zone frame, monitors flag, bathroom offset in ppm). The flag
        is "both", "bedroom_only", "bathroom_only", or "none". A bathroom
        series with no baseline data counts as missing, since it cannot be
        offset.
    """
    offset = bathroom_offset(co2_data, shower_on)
    bed_ok = _coverage(co2_data, "C_bedroom", decay_start, decay_end) >= MIN_MONITOR_COVERAGE
    bath_ok = _coverage(co2_data, "C_bathroom", decay_start, decay_end) >= MIN_MONITOR_COVERAGE

    zone = co2_data.copy()
    if bed_ok and bath_ok and np.isfinite(offset):
        zone["C_bathroom"] = co2_data["C_bathroom"] + offset
        zone["C_bedroom"] = (
            BEDROOM_VOLUME_M3 * co2_data["C_bedroom"] + BATHROOM_VOLUME_M3 * zone["C_bathroom"]
        ) / BEDROOM_BATHROOM_VOLUME_M3
        return zone, MONITORS_BOTH, offset
    if bed_ok:
        return zone, MONITORS_BEDROOM, offset
    if bath_ok:
        # No bedroom data, so there is no reference for the offset either
        zone["C_bedroom"] = co2_data["C_bathroom"]
        return zone, MONITORS_BATHROOM, offset
    return zone, MONITORS_NONE, offset
