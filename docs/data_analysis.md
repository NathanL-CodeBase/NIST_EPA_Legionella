# Data Analysis

> **Author note:** Equation numbers and section cross-references require PI review before
> submission. Equation numbering uses the format (3-N) for Section 3; renumber when
> assembled into the full report. Items marked `[CHECK: ...]` are unresolved conflicts
> between this repository and the draft report; each names both values so the correct one
> can be confirmed rather than guessed.
>
> This document describes the code as of 2026-12-15 and the V2 draft report
> ("Legionella Relevant Aerosol Emissions from Showers to Adjacent Rooms V2"). The aerosol
> mass balance changed four times between September and December 2026; Section 3.8 records
> the earlier methods so older figures can be dated. Section 3.9 lists what the V2 draft
> describes that the code does not yet do.

---

## 3.1 Overview

Raw sensor data, shower event logs, and CO₂ injection logs are processed through a Python pipeline (Python 3.14.2; NumPy 2.4.1, SciPy 1.17.0, pandas 2.3.3, Bokeh for interactive figures). All scripts and source modules are archived in the companion data and code repository (DOI: 10.18434/mds2-4153). Five analysis domains are treated:

1. **Air change rate (CO₂ decay).** The air exchange rate of the bedroom plus bathroom zone is determined from the exponential decay of injected CO₂ after each event (Section 3.3).
2. **Room uniformity and the room-average concentration.** The MODULAIR-PM fleet installed 2026-06-04 establishes whether the bedroom can be treated as a single well-mixed zone, and produces the position-weighted room average C_room and the correction that transfers it to the single-monitor record (Sections 3.4.1 to 3.4.3).
3. **Aerosol mass balance.** Penetration factor, aerosol loss rate, and shower emission rate are estimated per event and per size bin from the room-average concentration (Sections 3.4.4 to 3.4.7).
4. **Cumulative inhaled count.** The particle count inhaled at the Bed 1 position, and from C_room, over the shower and the 2 hours after (Section 3.4.8).
5. **Environmental conditions.** Relative humidity, temperature, and wind are summarized over pre- and post-shower windows and over the onset and decay windows (Section 3.5).

All five are driven by a unified event registry (Section 3.2) that assigns a consistent event number, test name, and metadata record to every shower event.

### 3.1.1 Pipeline Scripts

`run_analysis_workflow.py` runs the pipeline in this order: `process_quantaq_data.py`, `process_co2_log.py`, `process_shower_log.py`, `event_registry.py --force`, `co2_decay_analysis.py --entry-stop`, `rh_temp_other_analysis.py`, `particle_decay_analysis.py`, and `particle_emission_variant_figures.py`. The default CO₂ zone ignores `--entry-stop` (Section 3.3.4).

| Script or module | Role |
|---|---|
| `scripts/event_registry.py` | Event registry, naming, exclusions; runs the CO₂ analysis internally |
| `scripts/co2_decay_analysis.py`, `src/co2_zone.py` | Air change rate λ for the bedroom plus bathroom zone |
| `src/moduair_loader.py` | MODULAIR-PM fleet chunk loader |
| `scripts/moduair_event_peak_times.py` | Per-monitor delta peak times (room uniformity) |
| `scripts/moduair_bin2_timeseries.py` | Per-bin fleet time series with C_room overlay |
| `scripts/moduair_correction_factor.py` | Inter-sensor ratios and the 195/813 Deming fit |
| `scripts/moduair_cave_ratio.py` | C_room, C_zone, and the C_bed1 to C_zone comparison (`--reference`) |
| `src/particle_room_correction.py` | Indoor concentration series for the mass balance (C_room, C_bed1, C_adjusted room) |
| `scripts/particle_decay_analysis.py` | Aerosol mass balance orchestration and per-event figures |
| `src/particle_calculations.py`, `src/deposition_model.py` | p and β fit, emission rate, forward-Euler prediction; Lai and Nazaroff (2000) β_lit |
| `src/particle_emission_variants.py` | The four emission-rate variants E(t)1 to E(t)4 |
| `src/particle_results_export.py` | `particle_analysis_summary.xlsx`, including the Table 6 sheet |
| `scripts/particle_emission_variant_figures.py` | Summary, boxplot, and E1 against E3/E4 figures |
| `scripts/particle_parameter_timeseries_figures.py` | p and β time series per bin, λ_out and λ_entry (report Figs. 14 and 15) |
| `scripts/particle_inhalation_dose_analysis.py`, `src/inhalation_dose.py` | Cumulative inhaled count |
| `scripts/particle_inhalation_dose_boxplots.py` | Inhaled count boxplots |
| `scripts/export_config_timeseries_fleet.py` | Per-sensor and C_room config time-series exports |
| `scripts/rh_temp_other_analysis.py` | RH, temperature, and wind summaries |
| `scripts/hobo_onset_decay_figures.py` | HOBO onset/decay and pre/post figures |

---

## 3.2 Event Identification and Registry

### 3.2.1 Shower Event Detection

Shower start and stop times are recorded by the automated control system in `shower_log_file.csv`. Each row is a discrete state change: shower on, shower off, bathroom fan on, or bathroom fan off, with a timestamp in local clock time (the column is labelled `datetime_EDT`, but the clock followed EST before the 2026-03-08 daylight saving change; Section 2.3.2). Consecutive on/off pairs per device are parsed into individual events characterized by start time, stop time, and duration. Only events beginning on or after 2026-01-15 15:00 are retained.

Analysis events run at 03:00 and 15:00 local clock time (Section 2.3.2): 174 and 171 of the 352 numbered events. From 2026-01-15 to 2026-01-21 the protocol also ran at 09:00 and 21:00, which accounts for the remaining 7. `scripts/moduair_event_peak_times.py` keeps only ON transitions within ±5 minutes of 03:00 or 15:00 so that off-hour water temperature verification runs are dropped before any fleet figure is built.

### 3.2.2 CO₂ Event Matching

CO₂ injection events are logged independently in `CO2_log_file.csv`, which records valve state changes and mixing fan activations. Each injection event is matched one to one to the shower whose expected injection time, shower_on − 20 min, lies within ±10 min of the logged injection start (`src/event_matching.py`). Unmatched shower events receive a synthetic CO₂ placeholder record with a duration inferred from neighboring matched events, so the registry stays complete and consistently numbered regardless of CO₂ data availability.

### 3.2.3 Event Numbering and Naming

Matched shower and CO₂ pairs receive sequential integer event numbers from 1. Each event also receives a structured test name (Section 2.2.6) based on the configuration active at its start time, resolved from the time-stamped transition tables in `src/event_manager.py`. The registry stores λ_average, λ_out, and λ_entry with their R², and the `co2_monitors` flag (Section 3.3.4), for every event with a valid CO₂ match.

Events with a synthetic CO₂ record (`is_co2_synthetic = True`, 17 numbered events) are neither dropped nor given a borrowed λ. The CO₂ analysis fits them from the measured Aranet4 data in the same decay window as every other event. In the 2026-12-15 run, 9 of them have λ, 3 fail the R² check, 4 have no source or zone CO₂ data, and 1 (2026-03-08 03:00) falls in an excluded date range.

### 3.2.4 Exclusion Criteria

Excluded events stay in the registry with `is_excluded = True` and an `exclusion_reason`. Exclusions are applied before any analysis step and excluded events do not appear in summary outputs.

**Duration-based exclusion.** Any shower event measuring outside 9 min 55 s to 10 min 5 s is treated as a manual water temperature verification run or a control-system test and excluded with a null event number and `exclusion_reason = "Water temperature testing (duration: X.X min, expected: 10 min ±5s)"`.

**Predefined individual event exclusions.** Five dates are listed in `EXCLUDED_EVENTS` for documented confounding activity. The 2026-05-13 15:00 entry matches no event: the shower log records no shower from 2026-05-11 03:00 to 2026-05-14 16:07, inside the 2026-05-11 to 2026-05-15 CO₂ failure range. The other four each exclude one event.

| Date and time | Reason |
|---|---|
| 2026-01-22 15:00 | Tour in house during test |
| 2026-01-29 15:00 | People in house |
| 2026-04-09 15:00 | ACH much higher than expected for test configuration (test misconfigured) |
| 2026-05-13 15:00 | LVP flooring installation |
| 2026-05-21 15:00 | Bathroom flooring removal |

The flooring entries are also permanent changes to the interior surfaces of the test rooms, not one-day disturbances. See the note at the end of Section 2.8.

**Predefined date range exclusions.** Four ranges are excluded:

| Excluded range | Reason |
|---|---|
| 2026-02-11 08:00 to 2026-02-13 11:00 | Conflicting log entries during a water temperature configuration change |
| 2026-03-08 00:00 to 2026-03-10 00:00 | Daylight saving clock change, instrument data misalignment, and elevated bedroom RH of uncertain origin |
| 2026-03-14 00:00 to 2026-03-15 12:00 | CO₂ injection system failure |
| 2026-05-11 00:00 to 2026-05-15 10:00 | CO₂ injection system failure |

Together the predefined exclusions remove 17 of the 352 numbered events.

**Poor-fit exclusion.** Events whose λ_average regression R² falls below 0.75 are excluded from every analysis domain, CO₂ included (`scripts/event_registry.py`, `_apply_pm_exclusion_checks`). The registry first saves a log without these exclusions, runs the CO₂ analysis, then applies the check, so a rerun never inherits the previous run's poor-fit flags. With the bedroom plus bathroom zone (Section 3.3.4) this removes 40 of the 352 numbered events, 19 of them among the 81 events from 2026-06-03 on. The bedroom-only fit removed 35 of those 81.

---

## 3.3 Air Change Rate Determination (CO₂ Decay Analysis)

### 3.3.1 Tracer Gas Decay Model

Bedroom #1 and Bathroom #1 are treated as a single well-mixed zone (Section 3.3.4). After the mixing fan stops there are no internal CO₂ sources, and the CO₂ mass balance on the zone reduces to:

$$V \frac{dC}{dt} = Q\,C_{bg} - Q\,C \quad\Longrightarrow\quad \frac{dC}{dt} = \lambda \left( C_{bg} - C \right) \tag{3-1}$$

where $C(t)$ [ppm] is the zone CO₂ concentration, $\lambda = Q/V$ [h⁻¹] is the air change rate, and $C_{bg}$ [ppm] is a time-constant background concentration representing the mixed composition of air entering the zone. Three assumptions underlie Eq. (3-1): CO₂ outside and in the entryway does not change appreciably during the decay, airflow into and out of the zone is balanced, and there are no interior CO₂ sources or sinks.

Integrating with $C(0) = C_0$ and rearranging into a form suitable for linear regression:

$$y(t) \equiv -\ln\!\left[\frac{C(t) - C_{bg}}{C_0 - C_{bg}}\right] = \lambda \cdot t \tag{3-2}$$

A linear regression of $y$ against $t$, with the intercept forced through the origin, gives $\lambda$ as the slope:

$$\hat{\lambda} = \frac{\displaystyle\sum_i t_i \cdot y_i}{\displaystyle\sum_i t_i^2} \tag{3-3}$$

Volume does not enter Eq. (3-3); it matters only in the volume weighting of the zone concentration (Section 3.3.4) and in the aerosol emission rate (Section 3.4.7).

### 3.3.2 Source Concentration Methods

$C_{bg}$ is not directly measured. Air enters the bedroom through the gap under the bedroom door, which draws from the entryway, and through envelope cracks, which draw from outdoors. Both contribute in unknown proportion, so three values are computed for every event to bracket the result:

| Method | $C_{bg}$ | Symbol |
|---|---|---|
| Outside only | $C_{out}$ | $\lambda_{out}$ |
| Entry only | $C_{ent}$ | $\lambda_{ent}$ |
| Average | $0.5\,C_{out} + 0.5\,C_{ent}$ | $\lambda_{avg}$ |

Each is averaged over the full decay window to give a single scalar for the regression. All three values, with their R², are written to `co2_lambda_summary.csv` and stored in the event registry. The draft report carries $\lambda_{out}$ and $\lambda_{ent}$ separately through the mass balance; $\lambda_{avg}$ drives only the poor-fit exclusion (Section 3.2.4).

### 3.3.3 Data Preprocessing

Aranet4 data from Bedroom, Bathroom, Entry, and Outside are loaded from manufacturer-exported files (`.xlsx` through March 2026, `.csv` from 2026-03-27), resampled to a regular 1-minute grid by linear interpolation, then smoothed with a 6-minute trailing rolling average (`center=False`) before the regression. Bedroom, Entry, and Outside log every 2 min and Bathroom every 1 min, so the 1-minute grid interpolates every other Bedroom, Entry, and Outside value.

### 3.3.4 Bedroom + Bathroom Zone and Regression Window

Since 2026-12-14 the default (`--co2-zone bed_bath`, `src/co2_zone.py`) treats Bedroom #1 and Bathroom #1 as one zone. After a shower, bathroom CO₂ rises above the bedroom and stays 300 to 500 ppm higher through the decay. With the bathroom door open, that CO₂ returns to the bedroom, and the bedroom-only fit failed R² ≥ 0.75 for 35 of 69 events with CO₂ data from 2026-06-03 on (25 of them 03:00 showers).

1. The bathroom series is shifted by the bedroom minus bathroom mean over shower_on − 60 min to shower_on − 45 min, before the CO₂ injection at 22 min before the shower. Over all 160 events with both monitors in that window the bathroom read 82 ppm higher (median, SD 35 ppm); over the 39 such events from 2026-06-03 on it read 110 ppm higher (median, SD 19 ppm). The offset is computed per event.
2. With both monitors, $C = (V_{bed}C_{bed} + V_{bath}C_{bath}) / (V_{bed} + V_{bath})$ with $V_{bed}$ = 36.11 m³ and $V_{bath}$ = 16.88 m³. With one monitor, that monitor is used alone and the event is flagged in `co2_monitors` (`both`, `bedroom_only`, `bathroom_only`, or `none`). A bathroom series with no data in the baseline window counts as missing, since it cannot be offset. A monitor counts as present when it covers at least 80 % of the decay window.
3. The decay window is 1 h to 2 h after shower off, the same window as the particle β fit.

Of the 255 events with an air change rate, 155 used both monitors, 96 the bedroom only, and 4 the bathroom only. The bathroom Aranet4 started logging 2026-02-26 and stopped for 12 h to 8.5 d on 13 occasions, most beginning at a data export (Section 2.5.2).

For the 69 events with CO₂ data from 2026-06-03 on, the zone method gives a valid $\lambda_{out}$ for 50 (37 with both monitors, 13 bedroom only), against 32 for the bedroom-only fit. For the 28 events valid both ways, the zone value is 0.75 times the bedroom-only value (median ratio).

The earlier bedroom-only fit (`--co2-zone bedroom`) runs from shower_on + 10 min to shower_on + 2 h 10 min. In that mode only, `--entry-stop` truncates the window at the first minute where $C_{bedroom} \leq C_{ent} + 50$ ppm (falling back to $C_{out}$ where entry data is missing), with a 30-minute minimum window.

In both modes $C_0$ is the first data point at window start, and $C_{bg}$ is computed once over the full window. A fit is skipped when $C_0 - C_{bg} < 50$ ppm, when fewer than 10 points fall in the window, when λ falls outside 0 h⁻¹ to 10 h⁻¹, or when R² < 0.75 (`MIN_R_SQUARED`).

### 3.3.5 Air Change Rate Results

From the 2026-12-15 run: of the 352 numbered events, 17 carry a predefined exclusion, 40 fail the R² check, and 40 have no λ (sensor outages, injection failures, or too small a CO₂ excess), leaving 255 with an air change rate. Events 351 and 352 (2026-07-15 15:00 and 2026-07-16 03:00) have no λ_out because the Outside Aranet4 record ends 2026-07-15 09:40 and the later data are lost; λ_entry fails the 50 ppm minimum excess for both. Excluded events carry no λ, R², or `co2_monitors` value in either `event_log.csv` or `co2_lambda_summary.csv`; the R² behind a poor-fit exclusion is kept in `exclusion_reason`.

| Event set | λ_out (h⁻¹) | λ_entry (h⁻¹) |
|---|---|---|
| All events | 0.49 ± 0.43 (n 253; median 0.29) | 0.74 ± 0.86 (n 236) |
| From 2026-06-03 | 0.19 ± 0.06 (n 50; median 0.19) | 0.30 ± 0.15 (n 50) |

Values are mean ± standard deviation.

### 3.3.6 Uncertainty Considerations

1. **Source concentration assumption.** The spread between $\lambda_{out}$ and $\lambda_{ent}$ is the dominant inter-method uncertainty and is reported as a bracket rather than collapsed to a single value.
2. **Statistical fitting uncertainty.** Standard error of the regression slope, from sensor noise and short-term concentration fluctuation.
3. **Well-mixed zone assumption.** The zone model treats the bedroom plus bathroom as uniform in CO₂ from 1 h after shower off. Section 3.4.3 shows the bedroom is close to uniform for aerosol in that hour and not in the first hour after a warm shower.
4. **CO₂ sensor accuracy and offset.** ±(30 ppm + 3 % of reading) (Aranet4 PRO datasheet TDSPC003); at the 1500 ppm to 2000 ppm injection peak, approximately ±75 ppm to ±90 ppm. The per-event bathroom offset removes the bedroom-to-bathroom bias but not any bias between the indoor monitors and the entry or outside monitors, which enter λ as the background concentration.
5. **Mixed methods.** Single-monitor events (100 of 255) use one room's concentration; that room's value need not equal the volume-weighted zone value.
6. **Ambient variability.** Outdoor wind speed and direction drive infiltration. The reported λ is a 1-hour time average, not an instantaneous value.

---

## 3.4 Aerosol Analysis

All aerosol analyses run independently on each of the 12 OPC-N3 size bins in Table 2-3 (0.35 µm to 10.0 µm, indexed 0 to 11). Concentrations are number per cm³. Bin 2 (0.66 µm to 1.0 µm) is used for illustrative figures.

The mass balance in Section 3.4.4 requires that the bedroom be representable as a single uniform concentration. Sections 3.4.1 to 3.4.3 test that requirement, and the answer determines what concentration series the mass balance is given.

### 3.4.1 Room Uniformity Assessment

From 2026-06-04 the bedroom carried 10 monitors, and from 2026-07-08 it carried 14 (Section 2.5.1). Two analyses use that period.

**Per-bin concentration time series.** `scripts/moduair_bin2_timeseries.py` plots each bin's concentration for the co-located bedroom monitors over 2026-06-04 to 2026-07-16 as one interactive Bokeh figure per bin, one trace per monitor on a shared datetime axis, with the position-weighted C_room overlaid as a black trace. MOD-PM-00785 (outdoor) is excluded, and MOD-PM-00401 is dropped because it reads exactly zero for a large share of the window. Traces break at genuine data gaps so that missing periods are visible rather than interpolated across.

**Delta peak time.** `scripts/moduair_event_peak_times.py` computes, for every event and every monitor, the elapsed time from shower on to the maximum of the summed bins 0 to 11 within [shower_on, shower_off + 2 h]. Monitors installed late are gated to their install time, so events before a monitor went live are blank for that monitor only rather than being filled with a spurious value. The output is a CSV of event by monitor in minutes and an interactive figure.

The uniformity result is stratified by water temperature and is the reason a single-monitor concentration cannot be used directly:

- At 38 °C to 41 °C, the two High monitors peak approximately 20 min after shower on, the Mid monitors at 30 min to 40 min, and the Low monitors at 40 min to 120 min. Peak concentration at High 1, under the ceiling pitch, reaches roughly 1.5 times the peak at the Middle Bathroom monitor less than 1 m from the shower head, and reaches it sooner. A thermal plume carries aerosol through the doorway above 1.1 m, bypassing the bathroom monitor, then spills down the walls. Thermal stratification then prevents vertical mixing for the rest of the analysis window.
- At 23 °C the pattern inverts. The bathroom monitor peaks first and highest, the second monitor to respond is a Low monitor rather than a High one, bedroom peaks are similar across monitors, and decay is uniform with no second rise. There is little evidence of a thermal plume when water temperature is near air temperature.
- At 51 °C the plume is stronger and longer lived. Concentrations peak and fall at one monitor before peaking at another, some monitors peak twice, and the larger bins above 2.3 µm carry much higher concentrations than at the other two temperatures.

No single monitor represents the room average at any water temperature during the first hour.

### 3.4.2 MOD-PM-00195 Campaign Correction

Installing the fleet in June 2026 revealed that the historical MOD-PM-00195 record was biased. MOD-PM-00813 was placed alongside it at the Bed position, and `scripts/moduair_correction_factor.py` builds the co-located correlation over 2026-06-04 to 2026-07-16.

Three diagnostic ratios are computed per bin on a shared time base:

| Ratio | Definition |
|---|---|
| 813 | 195 / 813 |
| quad | 195 / mean(515, 465, 943, 516) |
| others | 195 / mean(remaining bedroom monitors, excluding 195, 785, 813, and the quad set) |

A value near 1.0 means 195 agrees with the reference; a sustained offset is a candidate multiplicative correction.

The correction itself is a per-bin orthogonal-distance (Deming) regression with 195 on the x-axis and 813 on the y-axis:

$$C_{195,\text{corrected}} = m \cdot C_{195,\text{measured}} + b \tag{3-4}$$

Deming rather than ordinary least squares, because OLS assumes the x variable is error free and would bias the slope. Both instruments are the same MODULAIR-PM model, so equal x and y error variance is assumed (delta = 1). Per-bin slope, intercept, and their standard errors are written to `moduair_correction_195_813_fit_jun04_jul16.csv`. The script fits and reports only; it does not modify the historical record.

[CHECK: the fit is produced but no module in `src/` applies it (checked 2026-12-15). The single-monitor series used by the mass balance and the inhaled count is the raw MOD-PM-00195 reading. Confirm whether the correction should be applied.]

### 3.4.3 Position-Weighted Room Average and Transfer to the Single-Monitor Record

`scripts/moduair_cave_ratio.py` implements the room average. The bedroom is divided into four elevation zones, with each zone's upper and lower bound set at half the distance between the mean monitor heights of adjacent zones:

| Zone | Monitors | High (m) | Low (m) | Weight |
|---|---|---|---|---|
| High | 402, 816 | 2.34 | 1.59 | 0.32 |
| Mid | 814, 554, 942, 401, 815 | 1.59 | 0.94 | 0.28 |
| Bed | 195, 813 | 0.94 | 0.47 | 0.20 |
| Low | 515, 465, 943, 516, 467 | 0.47 | 0.00 | 0.20 |

The High zone's upper bound of 2.34 m is the average height of the sloping ceiling. MOD-PM-00555 is excluded from the Mid zone because it is in the bathroom, not the bedroom. Weights are the fraction of total room height each zone spans. Each zone average is taken over its working monitors, and:

$$C_{room} = 0.32\,C_{high} + 0.28\,C_{mid} + 0.20\,C_{bed} + 0.20\,C_{low} \tag{3-5}$$

**Aerosol zone (V2 Equation 1).** From 2026-12-23 the indoor series is the bedroom plus bathroom zone concentration:

$$C_{zone} = \frac{V_{bed}\,C_{room} + V_{bath}\,C_{bath}}{V_{bed} + V_{bath}} \tag{3-5b}$$

with $V_{bed}$ = 36.1086 m³, $V_{bath}$ = 16.8817 m³, and $C_{bath}$ from MOD-PM-00555. MOD-PM-00555 shows bathroom-scale shower peaks only from 2026-06-26 01:00 (`BATH_LIVE_FROM`), so the series is C_room before that timestamp and C_zone after it, and a minute after it with no bathroom reading is NaN. Events are flagged per event in `aerosol_monitors` (`both` or `bedroom_only`), the same way CO2 events carry `co2_monitors`: 23 of the 50 events with λ are `both`, 27 are `bedroom_only`. For a `both` event whose fit window starts before the cutoff, the pre-cutoff minutes are set to NaN so that one event never mixes C_room and C_zone. `--aerosol-zone bedroom` restores the bedroom-only C_room everywhere. The output column names keep the `croom` key.

[CHECK: the 2026-06-26 cutoff assumes MOD-PM-00555 was moved into the bathroom around then; Table 3 of the report lists it at the bathroom coordinates for the whole campaign. Asked Dustin Poppendieck to confirm its location between 2026-06-22 and 2026-06-26 (comment in the 2026-12-23 redline).]

**Reporting-monitor filter.** C_room is computed only at 1-minute timestamps where more than eight fleet monitors report a finite, positive reading (`MIN_QUANTS = 8`, applied as strictly greater than). Minutes below that threshold are dropped rather than averaged over a partial fleet. For the aligned per-event curves the filter is applied per timestamp before averaging across events.

**Comparison of C_bed1 to C_room.** Concentrations are the raw `opc_bin{N}` values on a shared 1-minute grid with no smoothing. Three comparisons are produced per bin:

1. A scatter of C_bed1 against C_room over all qualifying 1-minute samples in the window, with a Deming fit and a 1:1 line, and a per-bin fit table of slope, intercept, r², and n.
2. The ratio of the event-averaged C_bed1 to the event-averaged C_room against time, aligned on minute index with 0 at shower on, from 15 min before shower on through the 2-hour deposition window. Events are grouped by registry water temperature code into W38-W41, W49, and W24. A ±1 standard deviation band is drawn only at minutes where at least three events contribute.
3. The same scatter restricted to W38-W41 events and split into two windows, each with its own Deming fit: **onset**, shower_on to shower_on + 60 min inclusive, and **decay**, shower_off + 60 min to shower_off + 120 min inclusive.

The onset and decay split is the substantive result. Correlation between C_bed1 and the reference is weak during onset and strong during decay. Against C_zone, averaged over bins 0 to 6 (up to 3.0 µm), `moduair_zone_ratio_fit_w38_w41.csv` gives r² = 0.62 and slope 0.96 for onset, and r² = 0.93 and slope 1.14 for decay (the fit is C_bed1 on the reference, so a slope above 1 means Bed 1 read higher). Against the bedroom-only C_room, `moduair_room_ratio_fit_w38_w41.csv` gives r² = 0.56 and slope 1.17 for onset, and r² = 0.92 and slope 1.29 for decay; `--reference room` reproduces it. The 2026-12-23 redline puts the C_zone values in the V2 draft. The room is therefore not uniform during the first hour, and is close to uniform during the second.

[CHECK: the V2 draft body text describes 73 experiments at 38 °C to 41 °C, while its Fig. 12 caption and several other passages give 77. The registry lists 81 analysis events from 2026-06-03 03:00 to 2026-07-16 03:00. 77 of them are at W38, the other 4 at W49 (2026-07-14 15:00, 2026-07-15 03:00) and W24 (2026-07-15 15:00, 2026-07-16 03:00), so 77 is the W38 count. 2 of the 81 (events 272 and 273, 2026-06-03) came before the fleet; the fleet reports from the 2026-06-04 03:00 event on (`moduair_event_peak_times.csv`). The 73 does not match any registry count; the 2026-12-23 redline changes the body text to 77, which is what the scatter uses.]

**Transfer to the single-monitor record.** The bin-specific ratio of the averaged curves can be applied to an event that had only Bed 1, to estimate a room average:

$$C_{adjusted\,room}(t) = C_{bed\,1}(t) \cdot \frac{C_{room,average}(t)}{C_{bed\,1,average}(t)} \tag{3-6}$$

`src/particle_room_correction.py` (`build_corrected_inside_data`) applies Eq. (3-6) to MOD-PM-00195 before 2026-06-03, inside each event's window (shower_on − 15 min to deposition_end), choosing the ratio curve by water temperature: the W24 curve below 38 °C, the W38-W41 curve at 38 °C to 41 °C, and the W49 curve above 41 °C. Interior gaps in a curve are interpolated, and minutes past its end reuse the nearest value. Outside the event window MOD-PM-00195 is left raw.

The V2 draft drops this transfer: it concludes that a single monitor cannot represent the room before 2026-06-03, computes emission rates only for events from 2026-06-03 on, and reports the cumulative inhaled count (Section 3.4.8) for the single-monitor period. The default `--start-date 2026-06-03` in `particle_decay_analysis.py` matches that, so the E(t)3 variant that uses Eq. (3-6) (Section 3.4.7) is empty in a default run.

Two limits on the transfer remain for anyone running `--all-events`. The ratio curves for temperatures other than 38 °C to 41 °C rest on two events each, so no uncertainty band is computed for them. And the ratio is derived entirely from the June to July fleet period, then applied backwards across a five-month single-monitor record during which the room's floor surfaces changed twice (Section 2.8).

### 3.4.4 Mass Balance Model

Indoor particle concentration in Bedroom #1 for size bin $k$ follows a first-order single-zone mass balance:

$$V \frac{dC}{dt} = p\,Q\,C_{out}(t) - Q\,C(t) - \beta_{loss} V C(t) + E(t) \tag{3-7}$$

Dividing by $V$ and substituting $\lambda = Q/V$:

$$\frac{dC}{dt} = p\,\lambda\,C_{out}(t) - \lambda\,C(t) - \beta_{loss}\,C(t) + \frac{E(t)}{V} \tag{3-8}$$

| Symbol | Description | Units |
|---|---|---|
| $C(t)$ | Indoor particle concentration, bin $k$ | # cm⁻³ |
| $C_{out}(t)$ | Outdoor particle concentration, bin $k$ (MOD-PM-00785) | # cm⁻³ |
| $p$ | Penetration factor, fraction of outdoor particles crossing the envelope | dimensionless |
| $\lambda$ | Air change rate from CO₂ decay (Section 3.3) | h⁻¹ |
| $\beta_{loss}$ | First-order aerosol loss rate, surface deposition | h⁻¹ |
| $E(t)$ | Shower aerosol emission rate into the control volume | # min⁻¹ |
| $V$ | Control volume | m³ |
| $Q$ | Balanced airflow to and from outside the room | m³ h⁻¹ |

Eq. (3-8) assumes all particle loss is first order and does not separate surface deposition from growth of particles into a larger bin. A negative $\beta_{loss}$ is therefore interpretable as net growth of smaller particles into the bin of interest, not as an error.

The indoor concentration $C(t)$ is the primary series from `src/particle_room_correction.py` (`build_raw_inside_data`): C_room from Eq. (3-5) from 2026-06-03 to 2026-07-16 at every minute with more than eight reporting monitors, with no fallback to MOD-PM-00195 at minutes below that, and the raw MOD-PM-00195 reading before 2026-06-03.

By default only events from 2026-06-03 on are analyzed (`ANALYSIS_START_DATE`; `--start-date` changes it and `--all-events` removes it). $p$, $\lambda$, and $\beta_{loss}$ are determined first, then $E(t)$ is solved for.

### 3.4.5 Penetration Factor and Aerosol Loss Rate

One MODULAIR-PM (MOD-PM-00785) sat outdoors for the whole campaign, approximately 5 m from the north wall at 1.5 m above grade. Its concentrations define $C_{out}$.

With the shower off there is no emission term. Discretizing Eq. (3-8) with a forward difference over 1-minute steps gives one residual per pair of consecutive valid minutes:

$$r_t = p\,\lambda\,C_{out,t} + C_t\left(\frac{1}{\Delta t} - \lambda - \beta_{loss}\right) - \frac{C_{t+1}}{\Delta t} \tag{3-9}$$

Eq. (3-9) is linear in $p$ and $\beta_{loss}$, so both can be found by bounded linear least squares (`scipy.optimize.lsq_linear`), minimizing $\sum r_t^2$. $p$ and $\beta_{loss}$ act together in Eq. (3-9) and are poorly separated by one window: a joint fit on the 1 h to 2 h decay (2026-12-09) put $p$ at its upper bound of 1 in 60 % to 65 % of bin fits and at 0 in 20 % to 28 %. The default two-step fit (`--fit-window two_step`, `fit_beta_then_p`, 2026-12-10) uses two windows instead:

1. **β step.** Hold $p = 1$ and fit $\beta_{loss}$ over 1 h to 2 h after shower off, where Section 3.4.3 shows the room is close to uniform and the $p\lambda C_{out}$ term is small next to the two loss terms.
2. **Acceptance.** Run a forward-Euler decay with the fitted values over the same window. If R² < 0.75 against the measured concentration, the bin is invalid for that λ source: $p = \beta_{loss}$ = NaN, and no emission rate or prediction is computed.
3. **p step.** Hold the fitted $\beta_{loss}$ and fit $p$ over shower_on − 6 h to shower_on, where outdoor air is the only source and the $p\lambda C_{out}$ term is of similar size to the loss terms. A bin with no valid data in this window is invalid.

**Bounds.** $0 \leq p \leq 1$, and $-\beta_{lit} \leq \beta_{loss} \leq 10\,\beta_{lit}$. $\beta_{lit}$ is the smooth-surface deposition rate from Lai and Nazaroff (2000), Table 2 (`src/deposition_model.py`), for the bedroom at each bin's geometric-mean diameter: plan 3.778 m by 3.893 m (14.71 m²), ceiling 2.1 m to 2.7 m, closet excluded, $V$ = 36.1086 m³, friction velocity $u^*$ = 1 cm s⁻¹, particle density 1.0 g cm⁻³, air at 293 K. The negative lower bound admits net growth into the bin.

| Bin (µm) | 0.35–0.46 | 0.46–0.66 | 0.66–1.0 | 1.0–1.3 | 1.3–1.7 | 1.7–2.3 | 2.3–3.0 | 3.0–4.0 | 4.0–5.2 |
|---|---|---|---|---|---|---|---|---|---|
| β_lit (h⁻¹) | 0.011 | 0.018 | 0.036 | 0.066 | 0.11 | 0.19 | 0.32 | 0.56 | 0.95 |

Two fits are made per bin and event, one with $\lambda_{out}$ and one with $\lambda_{ent}$. The other two modes remain for comparison: `pre_shower` fits $p$ and $\beta_{loss}$ together on the 6 h before shower on and checks R² on the 1 h to 2 h decay; `decay` fits both together on the 1 h to 2 h decay.

**Pre-shower ratio (reported only).** Over shower_on − 6 h to shower_on − 1 h, the steady-state ratio $(\overline{C}/\overline{C_{out}}) / (p\lambda/(\lambda + \beta_{loss}))$ is written to the `steady_state_ratio` sheet. In the two-step mode this window overlaps the window where $p$ is fitted, so it is not an independent check; the V2 draft no longer reports it.

**Results, 2026-12-15 run** (two-step fit, bedroom plus bathroom λ, 50 events from 2026-06-03). Mean ± standard deviation over valid fits; n is λ_out / λ_entry.

| Bin (µm) | n | β_loss,out (h⁻¹) | β_loss,entry (h⁻¹) | p_out | p_entry |
|---|---|---|---|---|---|
| 0.35–0.46 | 26 / 19 | 0.053 ± 0.044 | 0.061 ± 0.047 | 0.85 ± 0.22 | 0.83 ± 0.20 |
| 0.46–0.66 | 45 / 38 | 0.093 ± 0.051 | 0.049 ± 0.062 | 0.95 ± 0.18 | 0.94 ± 0.20 |
| 0.66–1.0 | 45 / 44 | 0.14 ± 0.059 | 0.073 ± 0.077 | 0.98 ± 0.15 | 0.97 ± 0.15 |
| 1.0–1.3 | 45 / 44 | 0.20 ± 0.068 | 0.13 ± 0.088 | 0.98 ± 0.073 | 0.96 ± 0.10 |
| 1.3–1.7 | 45 / 44 | 0.26 ± 0.076 | 0.19 ± 0.11 | 0.99 ± 0.045 | 0.95 ± 0.10 |
| 1.7–2.3 | 43 / 42 | 0.40 ± 0.087 | 0.32 ± 0.12 | 0.97 ± 0.094 | 0.92 ± 0.15 |
| 2.3–3.0 | 44 / 44 | 0.56 ± 0.15 | 0.49 ± 0.19 | 0.93 ± 0.15 | 0.86 ± 0.21 |
| 3.0–4.0 | 28 / 27 | 0.89 ± 0.26 | 0.81 ± 0.31 | 0.95 ± 0.14 | 0.91 ± 0.22 |
| 4.0–5.2 | 13 / 14 | 1.2 ± 0.34 | 1.2 ± 0.37 | 1.0 ± 0 | 0.97 ± 0.067 |

The 5.2 µm to 6.5 µm bin has one valid fit and the two larger bins none. $\beta_{loss,out}$ is below the mean $\lambda_{out}$ of 0.19 h⁻¹ for bins below 1.0 µm (0.053 h⁻¹ to 0.14 h⁻¹), about equal at 1.0 µm to 1.3 µm (0.20 h⁻¹), and above it from 1.3 µm (0.26 h⁻¹ and up). Against the bedroom-only λ of 2026-12-10, $\beta_{loss,out}$ rose 0.02 h⁻¹ to 0.07 h⁻¹ and $\beta_{loss,entry}$ 0.02 h⁻¹ to 0.08 h⁻¹ below 3 µm, which offsets the 25 % lower λ.

### 3.4.6 Peak Time and Forward-Euler Prediction

The peak time for each bin is the global maximum of the indoor concentration between shower off and 2 h after shower off, with no smoothing. It does not depend on λ, so one peak time is shared by every variant.

The predicted concentration runs from shower on to 2 h after shower off as one forward-Euler simulation with time-varying $C_{out}$:

$$C_{t+1} = C_t + \Delta t\left[p\,\lambda\,C_{out,t} - C_t(\lambda + \beta_{loss}) + E_t/V\right] \tag{3-10}$$

with $E_t = E_{average}$ (Section 3.4.7) from shower on to the peak time and $E_t = 0$ after. $C_0$ is the measured concentration at shower on. The emission-phase R² compares the prediction with the measured concentration from shower on to the peak.

### 3.4.7 Emission Rate

Solving Eq. (3-8) for the emission term at each 1-minute step:

$$E_t = \frac{V\left(C_{t+1} - C_t\right)}{\Delta t} - p\,\lambda\,V\,C_{out,t} + \lambda\,V\,C_t + \beta_{loss}\,V\,C_t \tag{3-11}$$

$E_t$ is computed from shower on to the peak time (Section 3.4.6). $E_{average}$ is the mean of the positive $E_t$ values in that window, in # min⁻¹. The window must hold at least 3 one-minute rows (`MIN_POINTS_EMISSION`) and give at least one positive $E_t$; steps with a missing value are skipped, and no minimum count of valid steps is applied. The reported standard deviation of $E_t$ divides by $n$, not $n - 1$ (`np.std`). $E_{total}$ is the trapezoidal integral of $\max(E_t, 0)$ over the same window, in particles.

[CHECK: the V2 draft's Equation 11 (Equation 9 in the 2026-12-15 v2 redline, after the duplicate equation numbers were corrected) writes $E_{average} = \Delta t \cdot (E_{t_i} + \dots + E_{t_n})/n$, which has units of particles, and takes $n$ as the steps where the concentration rises. The code reports the mean of positive $E_t$ without the $\Delta t$ factor, and the integral separately as $E_{total}$. The 2026-12-15 tracked corrections to the V2 draft align the text with the code and flag the equation.]

**Four emission variants** (`src/particle_emission_variants.py`):

| Variant | λ and β source | Concentration series | Volume | Output prefix |
|---|---|---|---|---|
| E(t)1 | λ_out, with its own p and β | primary | 52.9903 m³ (bedroom plus bathroom) | `bin{n}_outside_*` |
| E(t)2 | λ_entry, with its own p and β | primary | 52.9903 m³ | `bin{n}_entry_*` |
| E(t)3 | λ_out, with its own p and β | C_adjusted room, events before 2026-06-03 only | 36.1086 m³ | `bin{n}_adjusted_*` |
| E(t)4 | λ_out, reusing E(t)1's p, β, and peak time | primary | 36.1086 m³ (bedroom alone) | `bin{n}_bathroom_*` |

With `--aerosol-zone bedroom` the two volumes swap, so E(t)1 and E(t)2 use 36.1086 m³ and E(t)4 uses 52.9903 m³.

Both volumes are from the architectural CAD drawings. E(t)4 does not refit $p$ or $\beta_{loss}$, because Eq. (3-9) has no volume term. Since 2026-12-23 the primary variants carry the zone volume that matches C_zone, and E(t)4 is the bedroom-alone alternative. The V2 draft's three variants map to these as draft E(t)1 = E(t)1, draft E(t)2 = E(t)2, and draft E(t)3 = E(t)4; its 54.6 m³ was corrected to 53.0 m³ (Dustin Poppendieck, 2026-12-09).

E(t)1 and E(t)2 feed the downstream water temperature, spray pattern, and door boxplots. For the 30 events valid in both the 2026-12-10 bedroom-only λ run and the 2026-12-15 zone run, the ratio of new to old $E_{average}$ has a median of 0.99 to 1.00 in every bin, because the $V\,\Delta C/\Delta t$ term in Eq. (3-11) is larger than the λ and β terms during the rising limb.

### 3.4.8 Cumulative Inhaled Count

`scripts/particle_inhalation_dose_analysis.py` (with `src/inhalation_dose.py`) computes, per event and bin, the particle count inhaled by a sedentary person breathing 5.0 L min⁻¹ (EPA Exposure Factors Handbook, Chapter 6):

$$N_{total} = \sum_{t = 0}^{130\,\text{min}} Q_{resp} \left[C(t) - C_{background}\right] \Delta t \tag{3-12}$$

$C_{background}$ is the mean concentration over the 15 minutes before shower on, and the sum runs from shower on to 130 min after (the 10-minute shower and 2 hours). Two series are computed and never blended: `quantaq`, from MOD-PM-00195 at the Bed 1 position for every event, and `croom`, which holds C_zone (C_room before 2026-06-26 01:00) for 2026-06-03 to 2026-07-16 only. Excluded events are skipped. In the 2026-12-23 run, 62 events after 2026-06-03 have a zone value and 54 have both for bin 2; the mean absolute difference is 17 % of the Bed 1 value, the mean signed difference is +11 %, and the zone value is the larger of the two for 43 of the 54 pairs. `--report-bin` writes the static report figure (Fig. 12) as `plots/particle/{date}_inhaled_count_bed1_vs_zone_bin{N}.png` at 600 dpi.

### 3.4.9 Significance Testing

Added 2026-12-23. Two questions are answered separately.

**Between conditions.** Each comparison boxplot (mannequin, spray setting,
shower head, door position, fan) runs Welch's t-test between the groups it
draws, per particle-size bin. Welch rather than Student, because the groups
differ in size (7 to 38 experiments) and in spread. Which pairs are tested is
explicit per family (`compare_keys`): the mannequin family tests the two
within-setting pairs, and the shower-head family tests every head against
Shower Head 1. A figure with two pairs carries brackets with the p value; one
with a reference and many groups carries a marker above each group, since
brackets stop being readable past a handful.

**Between bins.** The same experiments supply every bin, so
`scripts/bin_size_significance.py` uses a paired t-test on the per-event
differences, both between adjacent bins and between each bin and the report
bin. In the 2026-12-23 run, 111 of 135 paired tests are significant at
p < 0.05: the metrics do separate by size.

No multiple-comparison correction is applied. Each table reports the test
count so a Bonferroni or Benjamini-Hochberg threshold can be applied by the
reader; with these group sizes the tests are exploratory.

Output: `output/stats/stats_tests_{emission,inhaled_dose,event_ranges,bin_size}.csv`
and the matching `.md` tables, each row carrying the figure, bin, both group
names, n, means, percent difference, t, degrees of freedom, p and marker.

---

---

## 3.5 Environmental Conditions Analysis

### 3.5.1 Pre- and Post-Shower Windows

`scripts/rh_temp_other_analysis.py` summarizes RH, temperature, and wind over two windows per event:

- **Pre-shower baseline:** 30 minutes before shower onset (`PRE_SHOWER_MINUTES = 30`).
- **Post-shower response:** 2 hours after shower offset (`POST_SHOWER_HOURS = 2`).

Mean and standard deviation are computed per sensor per window. The post-shower window matches the aerosol deposition window, so environmental conditions and aerosol behavior can be compared directly.

The script also draws per-event RH, temperature, and wind time series for every event. On 2026-12-15 that step ran out of memory after 45 minutes on a laptop with all 352 events; `--max-plot-events` or `--events` limits it. The summary workbook is written before the plots.

### 3.5.2 Onset and Decay Windows

`scripts/hobo_onset_decay_figures.py` uses the same two windows as the C_bed1 to C_room scatter in Section 3.4.3, so that HOBO temperature and RH can be read against the aerosol uniformity result:

- **onset:** shower_on to shower_on + 60 min, inclusive
- **decay:** shower_off + 60 min to shower_off + 120 min, inclusive

Only HOBO measurements falling inside an onset or decay window of some event are retained, over 2026-01-15 00:00 to 2026-07-16 23:59:59. Onset points are drawn as circles and decay points as squares, one color per sensor.

Sensor display labels follow the report section and intentionally differ from the loader room configuration for MB_E; see the CHECK in Section 2.5.3.

### 3.5.3 Paired Pre and Post Change

A second figure pair reduces each event to two points: the pooled mean across all five HOBO sensors' raw points in the 30-minute pre window and in the 2-hour post window, with pooled standard deviation whiskers, plotted at the window midpoints and colored by window.

Below each figure, a summary reports the paired change from pre to post: the mean difference and standard deviation across all events with data in both windows, and a paired t-test (`scipy.stats.ttest_rel`) of post against pre. The t statistic and p value are reported as NaN when fewer than two events qualify.

The pairing matters. Each event is its own control, so the test measures the within-event shift caused by the shower rather than the between-event variation caused by the room warming from January to July.

### 3.5.4 Bedroom Reference Conditions

For boxplot annotations and environmental stratification, bedroom RH and temperature per event are computed from five channels: Vaisala HMP155 Bed1, HOBO MB_Bed, HOBO MB_F, HOBO MB_C, and Aranet4 Bedroom.

The MODULAIR-PM `met_rh` and `met_temp` channels are excluded from all bedroom characterization. They read the instrument's internal flow cell, not room air.

Mean and standard deviation across the five sensors are computed over the 30-minute pre-shower window, with combined uncertainty estimated as:

$$u_{RH} = \frac{1.96\,\sigma_{RH}}{\sqrt{n}} \tag{3-13}$$

where $\sigma_{RH}$ is the sample standard deviation across the $n$ available sensors and 1.96 is the 97.5th percentile of the standard normal distribution. Temperature is treated identically. These values are written to the `Bedroom_Conditions` sheet of `rh_temp_wind_summary.xlsx` and are exempt from the significant-figure rounding in Section 3.7.1.

### 3.5.5 Sensors Excluded from RH Time-Series Figures

For event-level RH time-series figures, sensors with limited relevance to the bathroom-to-bedroom pathway are omitted to reduce clutter: Vaisala MBa RH, Vaisala Liv RH, Aranet4 Entry RH, Aranet4 Outside RH, and AIO2 outdoor RH. All remain in the full summary tables.

---

## 3.6 Quality Assurance and Data Exclusions

### 3.6.1 Consolidated Exclusion Criteria

**Table 3-2. Exclusion criteria across all analysis domains.**

| Criterion | Applied at | Disposition |
|---|---|---|
| Shower duration outside 10.0 min ± 5 s | All analysis | `is_excluded = True`; `event_number = NaN`; retained in registry |
| Five predefined individual event dates (four match an event) | All analysis | `is_excluded = True`; retained in registry |
| Four predefined date ranges | All analysis | `is_excluded = True`; retained in registry |
| Shower before 2026-06-03 | Aerosol mass balance (default) | Not analyzed unless `--all-events` or `--start-date` is given |
| Initial CO₂ concentration excess below 50 ppm, fewer than 10 points, or λ outside 0 h⁻¹ to 10 h⁻¹ | CO₂ decay (λ) | λ for that source is NaN |
| λ_average regression R² below 0.75 | All analysis | `is_excluded = True`; event excluded from CO₂, aerosol, and RH/temp analysis alike |
| Fewer than nine fleet monitors reporting at a minute | C_room | Minute dropped; no partial-fleet average |
| Monitor not yet installed at event time | Fleet per-sensor exports and delta peak times | That monitor blank for that event; other monitors unaffected |
| Forward-Euler decay R² below 0.75, or no valid data in the β or p window | p and β fit | Bin invalid for that λ source; no E or prediction |
| No air change rate for the event | p, β, and emission rate | Event skipped |
| Fewer than 3 valid steps from shower on to peak | Emission rate | E is NaN for that bin |

Two monitor-level exclusions are permanent rather than per-event. MOD-PM-00401 reads exactly zero for roughly 90 % of the fleet window and is dropped from the per-bin time series and flagged in the delta-peak output. MOD-PM-00555 is in the bathroom and is excluded from the C_mid zone average.

### 3.6.2 Flow Rate Filter for Summary Figures

For summary boxplots and categorical comparisons, events with measured flow outside 4.1 L min⁻¹ to 5.9 L min⁻¹ are excluded, so that head type or water temperature effects are not confounded with flow rate. The filter does not affect per-event time-series figures or the event registry.

`scripts/export_config_timeseries_fleet.py` treats flow differently on purpose, and keeps its own 4.1 L min⁻¹ to 5.6 L min⁻¹ lumping range (`FLOW_RATE_LUMP_MIN`/`MAX`), which is not the figure filter above: standard flow and 4.1 L min⁻¹ to 5.6 L min⁻¹ tagged events are pooled under the base configuration key, while restricted-flow events are reported as separate groups.

### 3.6.3 Registry Exclusion Flag and the Fleet Exports

The registry `is_excluded` flag is no longer applied to the MODULAIR-PM configuration exports. Excluded events still appear in those workbooks. The exports are a data product for inspection rather than a summary statistic, and dropping events silently made gaps hard to distinguish from missing data.

---

## 3.7 Reporting Conventions

### 3.7.1 Significant Figures

Numerical results are reported to three significant figures in data output files and to two in figure annotations, applied programmatically through `src/sig_figs.py`. Full precision is available by passing `--no-sig-figs` to any analysis script. The `Bedroom_Conditions` sheet of `rh_temp_wind_summary.xlsx` is exempt and is always written at full precision.

### 3.7.2 Summary Statistics

Unless a figure caption or table header says otherwise:

- **Mean:** arithmetic mean across replicate events within a configuration, or across configurations within a water temperature group.
- **Standard deviation:** sample standard deviation, divisor $n - 1$. The per-event $E_t$ standard deviation (`E_std`, Section 3.4.7) is the exception: it divides by $n$.
- **Uncertainty bars:** ±1.96 × standard error of the mean, an approximate 95 % confidence interval assuming approximate normality.
- **Boxplots:** center line is the median; box edges are the 25th and 75th percentiles; whiskers reach the most extreme observation within 1.5 × IQR of the nearest box edge; observations beyond the whiskers are plotted as open circles.
- **Standard deviation bands on aligned time series:** drawn only at minutes where at least three events contribute.

Water temperature groupings in boxplots include only baseline configurations, meaning standard nominal flow rate, no mannequin, and standard door and fan positions, unless stated otherwise. Variant runs conducted at W40 appear only in the categorical comparison figures specific to those variables.

### 3.7.3 Output Files

**Table 3-3. Principal analysis outputs.**

| Script | Output | Contents |
|---|---|---|
| `event_registry.py` | `event_log.csv` | Event registry: numbers, test names, λ, `co2_monitors`, exclusion flags |
| `co2_decay_analysis.py` | `co2_lambda_summary.csv` | Per-event λ for all three source methods, R², window, `co2_zone`, `co2_monitors`, `bath_offset_ppm` |
| `co2_decay_analysis.py` | `co2_lambda_overall_summary.csv` | λ statistics aggregated by configuration |
| `co2_decay_analysis.py` | `plots/event_figures/co2_decay/event_NN-*.png` | Per-event CO₂ concentration and decay fit |
| `co2_decay_analysis.py` | `plots/air_change_rate_boxplot.png` | λ by water temperature, baseline configurations |
| `co2_lambda_source_figure.py` | `plots/co2/co2_lambda_entry_outside.html` | λ_entry against λ_out |
| `co2_lambda_source_figure.py --png` | `plots/co2/<date>_air_change_rate_timeseries.png` | λ_out and λ_entry against shower start date, 600 dpi (report Fig. 13) |
| `moduair_correction_factor.py` | `moduair_correction_195_813_fit_jun04_jul16.csv` | Per-bin Deming fit of 813 against 195: slope, intercept, standard errors |
| `moduair_correction_factor.py` | `moduair_correction_factor_ratios_jun04_jul16.csv` | The three diagnostic ratios per bin |
| `moduair_correction_factor.py` | `moduair_correction_factor_summary_jun04_jul16.csv` | Ratio summary statistics |
| `moduair_correction_factor.py` | `plots/moduair_correction/jun04_jul16/correction_factor_bin{N}.html` | Three ratios per bin on shared axes |
| `moduair_cave_ratio.py` | `moduair_zone_ratio_fit.csv`, `moduair_room_ratio_fit.csv` | Per-bin C_bed1 against C_zone (default) or C_room Deming fit; `plots/moduair_{zone,room}/{date}_c_bed1_vs_c_{ref}_bin{N}_onset_decay.png` is the static report figure |
| `moduair_cave_ratio.py` | `moduair_room_ratio_fit_w38_w41.csv` | Per-bin fit split by onset and decay window |
| `moduair_cave_ratio.py` | `plots/moduair_room/c_bed1_vs_c_room_bin{N}[_onset\|_decay].html` | Scatter with Deming fit and 1:1 line |
| `moduair_cave_ratio.py` | `plots/moduair_room/c_bed1_c_room_ratio_time_bin{N}.html` | Ratio against aligned time by temperature group |
| `moduair_bin2_timeseries.py` | `plots/moduair_correction/bin{0-10}_timeseries.html` | Fleet concentration per bin with C_room overlay |
| `moduair_event_peak_times.py` | `moduair_event_peak_times.csv` | Event by monitor delta peak time, minutes |
| `moduair_event_peak_times.py` | `plots/moduair_correction/event_delta_peak_times.html` | Delta peak time figure |
| `particle_decay_analysis.py` | `particle_analysis_summary.xlsx` | Sheets `all_results`, `run_info` (fit mode, windows, bounds, start date), `p_penetration`, `beta_deposition`, `steady_state_ratio`, `table6`, `beta_r_squared`, `E_emission`, `E_total_particles`, `E_r_squared`, `peak_comparison` |
| `particle_decay_analysis.py` | `plots/event_figures/pm_decay/event_NN-*.png` | Per-event measured and predicted concentration with emission panels (E(t)1) |
| `particle_emission_variant_figures.py` | `plots/*.html`, `plots/*.png` | Summary, boxplot, and E1 against E3/E4 figures |
| `particle_parameter_timeseries_figures.py` | `plots/parameter_timeseries/<date>_{beta_loss,penetration}_timeseries_bin{N}_*.png` | β and p against shower start date for bins 0 to 7, 600 dpi; hollow markers are fits on a bound |
| `particle_inhalation_dose_analysis.py` | `inhaled_dose_summary.xlsx` | Per-event, per-bin cumulative inhaled count, quantaq and croom series |
| `particle_inhalation_dose_boxplots.py` | `plots/*.png` | Inhaled count boxplots |
| `export_config_timeseries_fleet.py` | `output/event_config_timeseries_fleet/MOD-PM-<sn>/*.xlsx` | Per-monitor aggregated and raw config time series |
| `export_config_timeseries_fleet.py` | `output/event_config_timeseries_fleet/C_room/*.xlsx` | C_room aggregated and raw config time series |
| `export_config_timeseries.py` | `output/event_config_timeseries.xlsx` | Single-sensor 1-min config time series |
| `export_event_timeseries.py` | `output/event_N_timeseries.csv` | Single-event predicted and measured concentration, all bins |
| `rh_temp_other_analysis.py` | `rh_temp_wind_summary.xlsx` | RH, temperature, wind statistics; `Bedroom_Conditions`; `Event_Log` |
| `rh_temp_other_analysis.py` | `plots/event_figures/{rh,temperature,wind}_timeseries/event_NN-*.png` | Per-event environmental figures |
| `hobo_onset_decay_figures.py` | `output/plots/hobo/hobo_{temp,rh}_onset_decay.html` | HOBO onset and decay scatter |
| `hobo_onset_decay_figures.py` | `output/plots/hobo/hobo_{temp,rh}_pre_post.html` | Paired pre and post per event with t-test summary |

The fleet exports cover events whose shower_on falls in 2026-06-03 through 2026-07-16, with per-monitor install gating. The C_room pass uses the full window event set with no gating, since a not-yet-installed monitor is simply absent from the reporting count at those minutes.

---

## 3.8 Earlier Mass Balance Methods

Older figures and workbooks were produced by methods that are no longer the default. They are listed by date so those outputs can be identified. Each change is also recorded in the update logs of `scripts/particle_decay_analysis.py`, `src/particle_calculations.py`, and `scripts/co2_decay_analysis.py`.

| Dates | Method |
|---|---|
| to 2026-09-17 | MOD-PM-00195 alone, one λ (λ_average), one volume (36.1 m³). p from paired 6-hour windows before and after the event, chosen by time of day, averaged and capped at 1.0. β from a trimmed mean of per-step values over the 2 hours after shower off (5.0 h⁻¹ cap, 5th to 95th percentile trim), accepted through a four-step hierarchy (unclamped, clamped ≥ 0, β = 0, NaN) at forward-Euler R² ≥ 0.80. |
| 2026-09-16 | λ_out and λ_entry carried separately; poor-fit exclusion threshold corrected from 0.65 to 0.75. |
| 2026-09-18 | C_room replaces MOD-PM-00195 in the fleet period; Eq. (3-6) correction before it. |
| 2026-09-22 | Four variants E(t)1 to E(t)4; volumes 36.1086 m³ and 52.9903 m³; β reduced to one step (trimmed mean kept if R² ≥ 0.75, else NaN). |
| 2026-12-09 | Joint bounded least-squares fit of p and β on the 1 h to 2 h decay (Eq. (3-9)); bounds from Lai and Nazaroff (2000). |
| 2026-12-10 | Events limited to 2026-06-03 on; `pre_shower` trial, then the two-step fit as default. |
| 2026-12-14 | λ from the offset-corrected bedroom plus bathroom zone, 1 h to 2 h after shower off. |
| 2026-12-23 | Figures moved to sans serif and the comparison-boxplot headers removed; report example bin moved from bin 2 to bin 3 (1.0 um to 1.3 um); shower heads labelled Shower Head 1 to 4 (`src/shower_heads.py`); Welch t-tests on every comparison figure and paired t-tests between bins (`src/stats_tests.py`, `scripts/bin_size_significance.py`, written to `output/stats/`); flow-rate window widened to 4.1-5.9 LPM so the 5.8 LPM rainfall setting is included; figures with fewer than two populated groups are no longer written; the E(t)3 comparison pair, the summary bar charts, the inhaled-dose ACR and beta families and the zone series in the dose boxplots were dropped; entry-against-outside 1:1 correlation figures added. |
| 2026-12-23 | Indoor series is C_zone (V2 Equation 1) from 2026-06-26 01:00, with the per-event `aerosol_monitors` flag; E(t)1, E(t)2 move to the 52.9903 m³ zone volume and E(t)4 to 36.1086 m³; `--aerosol-zone` on `particle_decay_analysis.py` and `particle_inhalation_dose_analysis.py`, `--reference` on `moduair_cave_ratio.py`. |

---

## 3.9 Divergence Between This Repository and the V2 Draft Report

| Report element | Status in this repository |
|---|---|
| C_zone with a bathroom aerosol term (V2 Equation 1) | Implemented 2026-12-23 (Section 3.4.3). C_zone from 2026-06-26 01:00, bedroom-only C_room before it, per-event `aerosol_monitors` flag |
| Equation 11, Equation 9 in the v2 redline ($\Delta t$ times the mean of $E_t$; $n$ = rising steps) | Code takes the mean of positive $E_t$ from shower on to the peak, without $\Delta t$ (Section 3.4.7) |
| Bedroom floor area 16.5 m² | CAD gives 14.71 m² (3.778 m by 3.893 m), closet excluded |
| 195/813 correction | Fit produced, never applied (Section 3.4.2) |
| Event counts 77 and 73 for the fleet period | Registry lists 81 analysis events from 2026-06-03, 77 of them at W38; 50 have λ. The 2026-12-23 redline uses 77 for the scatter and 62 for the inhaled-count comparison |

Items resolved since the 2026-09-16 version of this document: the C_adjusted room transfer (implemented in `src/particle_room_correction.py`, then dropped from the report), the emission variants (implemented in `src/particle_emission_variants.py`), the control volumes (36.1086 m³ and 52.9903 m³ from CAD; the report's 54.6 m³ corrected to 53.0 m³), the penetration window (replaced by the two-step fit), and the β_loss,entry copy-paste value (the report's Table 6 now comes from `particle_analysis_summary.xlsx`).
