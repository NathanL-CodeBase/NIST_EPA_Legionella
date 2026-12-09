#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Literature Starting Values for the Aerosol Loss Rate (V2 Table 6)
=================================================================

Computes the deposition loss rate beta_lit for each of the 12 OPC-N3 bins
from the Lai and Nazaroff (2000) Table 2 equations, using the Bedroom #1
geometry. beta_lit is the starting value of the beta_loss fit in Section
3.4.5.2 of the V2 report, which bounds the fit to -beta_lit < beta_loss <
10*beta_lit.

Bedroom #1 geometry (CAD floor plan; both closet doors closed, so the walk-in
closet is outside the control volume):
    - Plan 12 ft 4.75 in (east-west) by 12 ft 9.25 in (north-south), 14.71 m^2
    - Ceiling slopes from 2.1 m at the window wall to 2.7 m at the closet wall
    - Volume BEDROOM_VOLUME_M3 (CAD) from src/particle_calculations.py

Each bin is evaluated at its geometric-mean diameter, with the bin edges
reported to show the spread across the bin. The starting value uses the
paper's typical friction velocity, u* = 1 cm/s; 0.3 and 3 cm/s are reported
for sensitivity. The paper's Fig. 5 room (3 m x 4 m x 5 m) is also computed
so the values Dustin read from Fig. 5 can be compared like for like.

Outputs (in <data_root>/output):
    - YYYY-MM-DD_beta_lit_starting_values.csv
    - YYYY-MM-DD_beta_lit_starting_values.md

Author: Nathan Lima
Institution: National Institute of Standards and Technology (NIST)
Created: 2026-12-09
Update log:
    2026-12-09  Created.
"""

import sys
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent.parent))

from src.data_paths import get_data_root  # noqa: E402
from src.deposition_model import TYPICAL_FRICTION_VELOCITY_M_S, room_beta  # noqa: E402
from src.particle_calculations import BEDROOM_VOLUME_M3, PARTICLE_BINS  # noqa: E402

UM = 1e-6
S_PER_H = 3600.0
INCH_M = 0.0254

# Bedroom #1 plan dimensions from the CAD floor plan
BEDROOM_EW_M = (12 * 12 + 4.75) * INCH_M
BEDROOM_NS_M = (12 * 12 + 9.25) * INCH_M
CEILING_LOW_M = 2.1  # window (north) wall
CEILING_HIGH_M = 2.7  # closet (south) wall

U_STAR_SENSITIVITY_M_S = (0.003, 0.03)

# Values read from Lai and Nazaroff (2000) Fig. 5 for the V2 draft Table 6
DRAFT_TABLE6_BETA_H = [0.007, 0.010, 0.014, 0.036, 0.072, 0.14, 0.25, 0.72]


def bedroom_surfaces() -> dict:
    """Bedroom #1 surface areas and volume for the deposition model.

    The ceiling slopes along the north-south direction, so the east and west
    walls are trapezoids and the ceiling area is the sloped length times the
    east-west width.

    Returns
    -------
    dict
        Areas (m^2) and volume (m^3) keyed as ``room_beta`` expects.
    """
    mean_height = 0.5 * (CEILING_LOW_M + CEILING_HIGH_M)
    walls = (
        BEDROOM_EW_M * CEILING_LOW_M
        + BEDROOM_EW_M * CEILING_HIGH_M
        + 2.0 * BEDROOM_NS_M * mean_height
    )
    floor = BEDROOM_EW_M * BEDROOM_NS_M
    ceiling = BEDROOM_EW_M * np.hypot(BEDROOM_NS_M, CEILING_HIGH_M - CEILING_LOW_M)
    return {
        "area_vertical_m2": walls,
        "area_up_m2": floor,
        "area_down_m2": ceiling,
        "volume_m3": BEDROOM_VOLUME_M3,
    }


def fig5_room_surfaces() -> dict:
    """Surface areas and volume of the 3 m x 4 m x 5 m room in the paper's Fig. 5."""
    return {
        "area_vertical_m2": 2.0 * (4.0 + 5.0) * 3.0,
        "area_up_m2": 20.0,
        "area_down_m2": 20.0,
        "volume_m3": 60.0,
    }


def beta_h(d_um: float, u_star: float, room: dict) -> float:
    """beta in h^-1 for a diameter in um."""
    return room_beta(d_um * UM, u_star, **room) * S_PER_H


def build_table() -> pd.DataFrame:
    """Compute beta_lit and its sensitivity for all 12 OPC-N3 bins."""
    bedroom = bedroom_surfaces()
    fig5 = fig5_room_surfaces()
    u0 = TYPICAL_FRICTION_VELOCITY_M_S
    u_lo, u_hi = U_STAR_SENSITIVITY_M_S

    rows = []
    for bin_num, info in PARTICLE_BINS.items():
        d_gm = float(np.sqrt(info["min"] * info["max"]))
        beta_lit = beta_h(d_gm, u0, bedroom)
        rows.append(
            {
                "bin": bin_num,
                "bin_um": info["name"],
                "d_gm_um": d_gm,
                "beta_lit_bedroom_h": beta_lit,
                "beta_lower_bound_h": -beta_lit,
                "beta_upper_bound_h": 10.0 * beta_lit,
                "beta_bin_min_edge_h": beta_h(info["min"], u0, bedroom),
                "beta_bin_max_edge_h": beta_h(info["max"], u0, bedroom),
                "beta_ustar_0p3_h": beta_h(d_gm, u_lo, bedroom),
                "beta_ustar_3_h": beta_h(d_gm, u_hi, bedroom),
                "beta_fig5_room_h": beta_h(d_gm, u0, fig5),
                "beta_draft_table6_h": (
                    DRAFT_TABLE6_BETA_H[bin_num] if bin_num < len(DRAFT_TABLE6_BETA_H) else np.nan
                ),
            }
        )
    return pd.DataFrame(rows)


def versioned_path(path: Path) -> Path:
    """Return ``path``, or ``path`` with _v2, _v3, ... if it already exists."""
    if not path.exists():
        return path
    n = 2
    while True:
        candidate = path.with_name(f"{path.stem}_v{n}{path.suffix}")
        if not candidate.exists():
            return candidate
        n += 1


def to_markdown(df: pd.DataFrame) -> str:
    """Pipe table with 3 significant figures; avoids a tabulate dependency."""

    def fmt(val) -> str:
        if isinstance(val, float):
            return "" if np.isnan(val) else f"{val:.3g}"
        return str(val)

    lines = [
        "| " + " | ".join(df.columns) + " |",
        "|" + "---|" * len(df.columns),
    ]
    for row in df.itertuples(index=False):
        lines.append("| " + " | ".join(fmt(v) for v in row) + " |")
    return "\n".join(lines)


def main() -> None:
    room = bedroom_surfaces()
    print("Bedroom #1 surfaces:")
    for key, val in room.items():
        print(f"  {key}: {val:.2f}")

    df = build_table()

    beta_cols = [c for c in df.columns if c.endswith("_h")]
    print("\nConverted columns (h^-1):")
    for col in beta_cols:
        print(f"  {col}: min {df[col].min():.4g}, max {df[col].max():.4g} h^-1")

    out_dir = get_data_root() / "output"
    out_dir.mkdir(parents=True, exist_ok=True)
    stem = f"{date.today().isoformat()}_beta_lit_starting_values"
    csv_path = versioned_path(out_dir / f"{stem}.csv")
    md_path = versioned_path(out_dir / f"{stem}.md")

    df.to_csv(csv_path, index=False, float_format="%.4g")

    md = to_markdown(
        df[
            [
                "bin_um",
                "d_gm_um",
                "beta_lit_bedroom_h",
                "beta_bin_min_edge_h",
                "beta_bin_max_edge_h",
                "beta_ustar_0p3_h",
                "beta_ustar_3_h",
                "beta_fig5_room_h",
                "beta_draft_table6_h",
            ]
        ]
    )
    md_path.write_text(
        "# Literature beta_loss starting values (Lai and Nazaroff, 2000)\n\n"
        "Units: h^-1. Bedroom #1 geometry, u* = 1 cm/s unless noted, "
        "particle density 1.0 g/cm^3, 293 K.\n\n" + md + "\n",
        encoding="utf-8",
    )
    print(f"\nSaved {csv_path}\nSaved {md_path}")
    print("\n" + md)


if __name__ == "__main__":
    main()
