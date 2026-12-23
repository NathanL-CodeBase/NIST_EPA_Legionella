#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Particle Room-Concentration Correction
=======================================

Builds two alternative indoor ("inside") particle concentration series
consumed by scripts/particle_decay_analysis.py, both replacing the
single-sensor MOD-PM-00195 reading with a position-weighted MODULAIR-PM fleet
average during the fleet co-location period, but differing in whether the
pre-fleet-period segment is left raw or ratio-corrected.

Background
----------
From 2026-06-03 through 2026-07-16, more than eight additional MODULAIR-PM
sensors were co-located with MOD-PM-00195 (see scripts/moduair_cave_ratio.py).
Before that period, MOD-PM-00195 was the only indoor sensor, so its reading
carries a position-specific bias relative to well-mixed room air that the
fleet comparison can correct for.

Two series, both sharing the same fleet-period replacement:
    - 2026-06-03 to 2026-07-16 (fleet period, both series): the "inside"
      concentration is replaced with C_room(t), the position-weighted fleet
      average defined in moduair_cave_ratio.py, at every timestamp where more
      than 8 fleet sensors report (moduair_cave_ratio.MIN_QUANTS). Timestamps
      with 8 or fewer reporting sensors are left as NaN; there is no fallback
      to the raw sensor for those gaps.
    - Before 2026-06-03, build_raw_inside_data: MOD-PM-00195 is left as the
      raw, uncorrected reading -- C_bed1(t). Feeds the E(t)1/E(t)2/E(t)4
      emission-rate variants (src/particle_emission_variants.py), which are
      the primary series used everywhere else in the pipeline.
    - Before 2026-06-03, build_corrected_inside_data: MOD-PM-00195 is
      corrected only inside each shower event's analysis window (shower_on -
      15 min through deposition_end, the same window moduair_cave_ratio.py
      aligns events on -- the window that covers the penetration-factor
      calculation's beta_other, E, and peak-time windows), using:
          C_adjusted_room(t) = C_bed1(t) * C_room,average(minute) / C_bed1,average(minute)
      where the averaged curves come from moduair_cave_ratio.py's
      group_average_curve, computed once over the fleet period for whichever
      water-temperature bucket the event belongs to:
          water_temp < 38 C        -> "W24" bucket (n=2 events)
          38 <= water_temp <= 41 C -> "W38-W41" bucket
          water_temp > 41 C        -> "W49" bucket (n=2 events)
      These are the only three buckets moduair_cave_ratio.py computes a ratio
      curve for. Outside any event's window (e.g. the wider before/after
      windows the penetration-factor calculation uses), MOD-PM-00195 is left
      uncorrected. Feeds the E(t)3 emission-rate variant only, and only for
      pre-cutover (single-monitor) events.

Aerosol zone (Equation 1 of the report, from 2026-12-23)
--------------------------------------------------------
With aerosol_zone="bed_bath" (default) the fleet-period series is the
bedroom plus bathroom zone concentration

    C_zone = (V_bed * C_room + V_bath * C_bath) / (V_bed + V_bath)

with V_bed = 36.1086 m3, V_bath = 16.8817 m3, C_room the position-weighted
bedroom average and C_bath the Middle Bathroom monitor (MOD-PM-00555). The
bathroom monitor counts only from BATH_LIVE_FROM (2026-06-26 01:00), so:
    - events with shower_on >= BATH_LIVE_FROM use C_zone for every minute of
      their analysis window; minutes where MOD-PM-00555 is missing, or that
      fall before BATH_LIVE_FROM (the start of event 316's 6 h pre-shower p
      window), are NaN, with no fallback to C_room;
    - earlier events use the bedroom-only C_room and are flagged
      aerosol_monitors = "bedroom_only" (aerosol_monitors_for), the same way
      the CO2 zone flags single-monitor events in co2_monitors.
aerosol_zone="bedroom" keeps the earlier bedroom-only C_room everywhere.

Key Functions:
    - aerosol_monitors_for: "both" or "bedroom_only" for one event.
    - get_water_temp_bucket: Map a water-temp code to one of the three ratio
      buckets.
    - build_raw_inside_data: Build the raw "inside" DataFrame (C_bed1(t)
      pre-cutover, C_room(t) fleet period) for E(t)1/E(t)2/E(t)4.
    - build_corrected_inside_data: Build the ratio-corrected "inside"
      DataFrame (C_adjusted_room(t) pre-cutover, C_room(t) fleet period) for
      E(t)3. Both consumed by
      src.particle_data_loader.load_and_merge_quantaq_data via its
      inside_builder parameter.
    - build_croom_data: Build the standalone C_room(t) fleet-average series
      (fleet window only, not blended with the raw sensor), used by
      scripts/particle_inhalation_dose_analysis.py.

Input Files:
    - QuantAQ MOD-PM-00195 processed CSVs (via
      src.particle_data_loader.load_quantaq_data)
    - MODULAIR-PM fleet chunk files (via src.moduair_loader.load_fleet_bins)
    - event_log.csv (via scripts.moduair_cave_ratio.load_group_events)

Output Files:
    - None; returns a DataFrame consumed by src.particle_data_loader.

Author: Nathan Lima
Institution: National Institute of Standards and Technology (NIST)
Created: 2026-09-18
Update log:
    2026-09-18  Initial version.
    2026-09-22  Split build_corrected_inside_data's body into a shared
        _build_inside_data helper and added build_raw_inside_data (skips the
        pre-cutover ratio correction) so E(t)1/E(t)2/E(t)4 can use the raw
        C_bed1(t)/C_room(t) series instead of the ratio-corrected one, per
        the four-variant emission-rate table (src/particle_emission_variants.py).
    2026-09-23  Added build_croom_data (standalone fleet-only C_room(t),
        not blended with the raw sensor) for
        scripts/particle_inhalation_dose_analysis.py.
    2026-12-23  Added the bedroom plus bathroom aerosol zone (report Eq. 1):
        aerosol_zone argument on every builder (default "bed_bath"),
        BATH_SN, BATH_LIVE_FROM, AEROSOL_ZONE_MODES, aerosol_monitors_for.
"""

from typing import Dict, List, Optional

import numpy as np
import pandas as pd

from src.event_manager import get_water_temp_sort_key
from src.particle_calculations import DEPOSITION_WINDOW_HOURS, PARTICLE_BINS

# =============================================================================
# Configuration
# =============================================================================

# Fleet co-location window, matching scripts.moduair_cave_ratio DEFAULT_START/END.
ROOM_CUTOVER = pd.Timestamp("2026-06-03 00:00:00")
FLEET_END = pd.Timestamp("2026-07-16 23:59:59")

# Aerosol zone for the indoor concentration (report Eq. 1). "bed_bath" uses
# C_zone where the bathroom monitor counts; "bedroom" is the earlier C_room.
AEROSOL_ZONE_MODES = ("bed_bath", "bedroom")
DEFAULT_AEROSOL_ZONE = "bed_bath"
# Middle Bathroom monitor and the time it counts from. It logged earlier, but
# its readings before this time do not track the showers the way they do
# after it (peaks of 0.7 to 1.1 #/cm3 in bin 2 from 2026-06-22 15:00 against
# 2.1 to 3.6 #/cm3 from 2026-06-26); its location then is unconfirmed.
BATH_SN = "00555"
BATH_LIVE_FROM = pd.Timestamp("2026-06-26 01:00:00")
# Window before shower_on that an event's p fit reads (PRE_SHOWER_FIT_HOURS)
EVENT_PRE_WINDOW = pd.Timedelta(hours=6)


def aerosol_monitors_for(shower_on, aerosol_zone: str = DEFAULT_AEROSOL_ZONE) -> str:
    """
    Flag whether an event's indoor concentration includes the bathroom.

    Parameters
    ----------
    shower_on : datetime
        Event shower start.
    aerosol_zone : str
        "bed_bath" or "bedroom".

    Returns
    -------
    str
        "both" when the event uses C_zone (bed_bath mode, shower_on at or
        after BATH_LIVE_FROM), otherwise "bedroom_only".
    """
    if aerosol_zone == "bed_bath" and pd.notna(shower_on) and shower_on >= BATH_LIVE_FROM:
        return "both"
    return "bedroom_only"


def _zone_series(cave: pd.DataFrame, aerosol_zone: str, min_quants: int) -> pd.Series:
    """
    Indoor reference concentration for one bin from a compute_room_frame table.

    bed_bath: C_zone from BATH_LIVE_FROM on and C_room before it; bedroom:
    C_room throughout. Both are NaN where min_quants or fewer bedroom fleet
    monitors report.
    """
    if aerosol_zone not in AEROSOL_ZONE_MODES:
        raise ValueError(f"aerosol_zone must be one of {AEROSOL_ZONE_MODES}, got {aerosol_zone!r}")
    ref = cave["C_room"] if aerosol_zone == "bedroom" else cave["C_zone"]
    return ref.where(cave["n_sensors"] > min_quants)


def _blank_pre_live_minutes(frame: pd.DataFrame, events: List[Dict], aerosol_zone: str) -> None:
    """
    For events that use C_zone, set analysis-window minutes before
    BATH_LIVE_FROM to NaN so one event never mixes C_room and C_zone.
    """
    if aerosol_zone != "bed_bath":
        return
    for event in events:
        shower_on = event.get("shower_on")
        if aerosol_monitors_for(shower_on, aerosol_zone) != "both":
            continue
        start = shower_on - EVENT_PRE_WINDOW
        if start < BATH_LIVE_FROM:
            mask = (frame.index >= start) & (frame.index < BATH_LIVE_FROM)
            frame.loc[mask, :] = np.nan


def get_water_temp_bucket(water_temp_code: str) -> Optional[str]:
    """
    Map a water-temperature code to the fleet ratio-curve bucket it should use.

    Only three buckets have a computed ratio curve (the water-temp groups in
    scripts.moduair_cave_ratio.WATER_TEMP_GROUPS): "W38-W41", "W24", "W49".
    Every pre-2026-06-03 event is assigned to whichever bucket is closest in
    water temperature.

    Parameters
    ----------
    water_temp_code : str
        Registry water_temp code, e.g. "W48", "W38", "W52pw".

    Returns
    -------
    str or None
        "W24" (< 38 C), "W38-W41" (38-41 C inclusive), "W49" (> 41 C), or None
        if no numeric temperature could be extracted from the code.
    """
    temp = get_water_temp_sort_key(str(water_temp_code) if water_temp_code else "")
    if not np.isfinite(temp):
        return None
    if temp < 38:
        return "W24"
    if temp <= 41:
        return "W38-W41"
    return "W49"


# =============================================================================
# Ratio-Curve Application
# =============================================================================


def _ratio_at_minutes(curve: pd.Series, minutes: np.ndarray) -> np.ndarray:
    """
    Look up a per-minute ratio curve at arbitrary integer minute offsets.

    moduair_cave_ratio.py's group_average_curve only has entries at minutes
    where at least one event contributed a valid (>8-sensor) reading, so
    interior gaps are interpolated. Minutes requested outside the curve's own
    range (a small tail past a slightly longer deposition window) reuse the
    nearest available ratio rather than propagating NaN into the corrected
    concentration.

    Parameters
    ----------
    curve : pd.Series
        Ratio indexed by integer minute offset from shower_on.
    minutes : np.ndarray
        Integer minute offsets to evaluate the curve at.

    Returns
    -------
    np.ndarray
        Ratio value at each requested minute.
    """
    full_range = range(int(curve.index.min()), int(curve.index.max()) + 1)
    dense = curve.reindex(full_range).interpolate(limit_direction="both")
    return dense.reindex(minutes).ffill().bfill().to_numpy()


# =============================================================================
# Main Correction
# =============================================================================


def _build_inside_data(
    events: List[Dict], apply_pre_cutover_ratio: bool, aerosol_zone: str = DEFAULT_AEROSOL_ZONE
) -> pd.DataFrame:
    """
    Build an "inside" particle concentration series, with the fleet-period
    replacement always applied and the pre-cutover per-event ratio correction
    applied only when requested.

    Both public builders below share this body: the fleet period (2026-06-03
    to 2026-07-16) is always replaced with C_room, the position-weighted fleet
    average, at every timestamp where more than MIN_QUANTS sensors report.
    They differ only in the pre-cutover segment:
        apply_pre_cutover_ratio=True  -> C_adjusted_room(t) (ratio-corrected
            MOD-PM-00195, per event water-temp bucket) -- build_corrected_inside_data
        apply_pre_cutover_ratio=False -> raw C_bed1(t) (uncorrected MOD-PM-00195)
            -- build_raw_inside_data

    Parameters
    ----------
    events : list of dict
        Event dicts as produced by
        particle_data_loader.get_events_from_registry (or the
        process_events_with_management fallback), each with at least
        shower_on, shower_off, deposition_end, and water_temp.
    apply_pre_cutover_ratio : bool
        If True, apply the per-event, water-temp-bucketed ratio correction to
        MOD-PM-00195 before 2026-06-03. If False, leave that segment as the
        raw MOD-PM-00195 reading.
    aerosol_zone : str
        "bed_bath" (C_zone, report Eq. 1) or "bedroom" (C_room); see the
        module docstring.

    Returns
    -------
    pd.DataFrame
        Columns datetime, opc_bin0..opc_bin11, same shape as
        particle_data_loader.load_quantaq_data("inside").
    """
    # Local imports: particle_data_loader imports this module, so importing it
    # back at module scope would create a cycle.
    from scripts.moduair_cave_ratio import (
        FLEET_SNS,
        MIN_QUANTS,
        PRE_SHOWER_LEAD,
        TARGET_SN,
        build_position_totals,
        compute_room_frame,
        group_average_curve,
        load_group_events,
    )
    from src.moduair_loader import list_available_sensors, load_fleet_bins
    from src.particle_data_loader import load_quantaq_data

    bin_cols = [f"opc_bin{n}" for n in PARTICLE_BINS]

    raw_inside = load_quantaq_data("inside").set_index("datetime").sort_index()
    corrected = raw_inside.copy()

    label = "ratio-corrected (C_adjusted_room)" if apply_pre_cutover_ratio else "raw (C_bed1)"
    print(f"\nBuilding inside concentration [{label} pre-cutover + C_room fleet period]...")
    print("  Loading MODULAIR-PM fleet data for room-concentration correction...")
    available = set(list_available_sensors("raw"))
    wanted = [sn for sn in (FLEET_SNS + [TARGET_SN, BATH_SN]) if sn in available]
    fleet = load_fleet_bins(wanted, start=ROOM_CUTOVER, end=FLEET_END)
    print(f"  Aerosol zone: {aerosol_zone}")
    if TARGET_SN not in fleet:
        print(
            "  [WARN] MODULAIR-PM fleet data unavailable; inside concentration "
            "left as raw MOD-PM-00195 for the full record."
        )
        return corrected.reset_index()

    totals = build_position_totals(fleet)
    groups = load_group_events(ROOM_CUTOVER, FLEET_END) if apply_pre_cutover_ratio else {}

    fleet_index = pd.date_range(ROOM_CUTOVER, FLEET_END, freq="1min", name="datetime")
    fleet_frame = pd.DataFrame(index=fleet_index, columns=bin_cols, dtype=float)

    # Pre-cutover events: resolve each event's window and water-temp bucket once,
    # shared across all 12 bins below. Only needed when applying the ratio correction.
    pre_event_info = []
    if apply_pre_cutover_ratio:
        for event in events:
            shower_on = event.get("shower_on")
            if shower_on is None or pd.isna(shower_on) or shower_on >= ROOM_CUTOVER:
                continue
            bucket = get_water_temp_bucket(event.get("water_temp", ""))
            if bucket is None:
                continue
            deposition_end = event.get("deposition_end")
            if pd.isna(deposition_end):
                deposition_end = event.get("shower_off", shower_on) + pd.Timedelta(
                    hours=DEPOSITION_WINDOW_HOURS
                )
            window_start = shower_on - PRE_SHOWER_LEAD
            win_mask = (corrected.index >= window_start) & (corrected.index <= deposition_end)
            idx = corrected.index[win_mask]
            if len(idx) == 0:
                continue
            minute_offsets = ((idx - shower_on).total_seconds() / 60).round().astype(int)
            pre_event_info.append((idx, minute_offsets, bucket))

    print(f"  Fleet-period replacement window: {len(fleet_index)} minutes")
    if apply_pre_cutover_ratio:
        print(f"  Pre-cutover events to correct: {len(pre_event_info)}")

    for bin_num in PARTICLE_BINS:
        bin_col = f"opc_bin{bin_num}"
        if bin_col not in corrected.columns:
            continue

        cave = compute_room_frame(totals, bin_col)
        if cave.empty:
            print(f"  [WARN] Bin {bin_num}: no fleet data; leaving raw MOD-PM-00195.")
            continue

        # Fleet period: full continuous replacement, masked to the >8-sensor filter.
        fleet_frame[bin_col] = _zone_series(cave, aerosol_zone, MIN_QUANTS).reindex(fleet_index)

        if not apply_pre_cutover_ratio:
            continue

        # Pre-cutover: one ratio curve per bucket, built from this bin's fleet data.
        bucket_curves: Dict[str, pd.Series] = {}
        for bucket, bucket_events in groups.items():
            c_bed1_curve = group_average_curve(cave, bucket_events, "C_bed1")
            c_room_curve = group_average_curve(cave, bucket_events, "C_room")
            if c_bed1_curve.empty or c_room_curve.empty:
                continue
            common = c_bed1_curve.index.intersection(c_room_curve.index)
            safe_bed1 = c_bed1_curve.loc[common].where(c_bed1_curve.loc[common] != 0)
            bucket_curves[bucket] = (c_room_curve.loc[common] / safe_bed1).sort_index()

        for idx, minute_offsets, bucket in pre_event_info:
            curve = bucket_curves.get(bucket)
            if curve is None or curve.empty:
                continue
            ratio_vals = _ratio_at_minutes(curve, minute_offsets)
            raw_vals = corrected.loc[idx, bin_col].to_numpy(dtype=float)
            corrected.loc[idx, bin_col] = raw_vals * ratio_vals

    _blank_pre_live_minutes(fleet_frame, events, aerosol_zone)
    pre_part = corrected[corrected.index < ROOM_CUTOVER]
    post_fleet_part = corrected[corrected.index > FLEET_END]
    result = pd.concat([pre_part, fleet_frame, post_fleet_part]).sort_index()
    return result.reset_index().rename(columns={"index": "datetime"})


def build_corrected_inside_data(
    events: List[Dict], aerosol_zone: str = DEFAULT_AEROSOL_ZONE
) -> pd.DataFrame:
    """
    Build the ratio-corrected "inside" particle concentration series
    (C_adjusted_room(t) pre-cutover, C_room(t) during the fleet period).

    Used for the E(t)3 emission-rate variant only (single-monitor events,
    prior to 2026-06-03/06-02).

    Parameters
    ----------
    events : list of dict
        See _build_inside_data.

    Returns
    -------
    pd.DataFrame
        Columns datetime, opc_bin0..opc_bin11.
    """
    return _build_inside_data(events, apply_pre_cutover_ratio=True, aerosol_zone=aerosol_zone)


def build_croom_data(aerosol_zone: str = DEFAULT_AEROSOL_ZONE) -> pd.DataFrame:
    """
    Build the standalone fleet-average indoor series: C_zone(t) from
    BATH_LIVE_FROM on and C_room(t) before it ("bed_bath", default), or the
    bedroom-only C_room(t) throughout ("bedroom"). The function name is kept
    for its callers; the series is the zone concentration in bed_bath mode.

    Unlike build_raw_inside_data/build_corrected_inside_data, this does not
    blend with the raw MOD-PM-00195 reading outside the fleet window -- it
    returns only the fleet-period series (ROOM_CUTOVER to FLEET_END), with NaN
    wherever MIN_QUANTS or fewer fleet sensors report. Used by
    scripts/particle_inhalation_dose_analysis.py to compute inhaled dose from
    C_room as its own series, separate from (not substituted into) the raw
    QuantAQ-inside series.

    Returns
    -------
    pd.DataFrame
        Columns datetime, opc_bin0..opc_bin11, 1-minute resolution, spanning
        ROOM_CUTOVER to FLEET_END.
    """
    from scripts.moduair_cave_ratio import (
        FLEET_SNS,
        MIN_QUANTS,
        TARGET_SN,
        build_position_totals,
        compute_room_frame,
    )
    from src.moduair_loader import list_available_sensors, load_fleet_bins

    bin_cols = [f"opc_bin{n}" for n in PARTICLE_BINS]
    fleet_index = pd.date_range(ROOM_CUTOVER, FLEET_END, freq="1min", name="datetime")
    fleet_frame = pd.DataFrame(index=fleet_index, columns=bin_cols, dtype=float)

    print("\nBuilding standalone C_room(t) fleet-average concentration...")
    available = set(list_available_sensors("raw"))
    wanted = [sn for sn in (FLEET_SNS + [TARGET_SN, BATH_SN]) if sn in available]
    fleet = load_fleet_bins(wanted, start=ROOM_CUTOVER, end=FLEET_END)
    print(f"  Aerosol zone: {aerosol_zone}")
    if TARGET_SN not in fleet:
        print("  [WARN] MODULAIR-PM fleet data unavailable; C_room left all-NaN.")
        return fleet_frame.reset_index()

    totals = build_position_totals(fleet)
    for bin_num in PARTICLE_BINS:
        bin_col = f"opc_bin{bin_num}"
        cave = compute_room_frame(totals, bin_col)
        if cave.empty:
            print(f"  [WARN] Bin {bin_num}: no fleet data; C_room left NaN.")
            continue
        fleet_frame[bin_col] = _zone_series(cave, aerosol_zone, MIN_QUANTS).reindex(fleet_index)

    return fleet_frame.reset_index()


def build_raw_inside_data(
    events: List[Dict], aerosol_zone: str = DEFAULT_AEROSOL_ZONE
) -> pd.DataFrame:
    """
    Build the raw "inside" particle concentration series (uncorrected
    C_bed1(t) pre-cutover, C_room(t) during the fleet period).

    Used for the E(t)1, E(t)2, and E(t)4 emission-rate variants (the primary
    concentration series consumed everywhere else in the pipeline).

    Parameters
    ----------
    events : list of dict
        See _build_inside_data.

    Returns
    -------
    pd.DataFrame
        Columns datetime, opc_bin0..opc_bin11.
    """
    return _build_inside_data(events, apply_pre_cutover_ratio=False, aerosol_zone=aerosol_zone)
