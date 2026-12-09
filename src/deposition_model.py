#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Indoor Particle Deposition Model (Lai and Nazaroff, 2000)
=========================================================

First-order particle deposition loss rate (beta) for a rectangular room from
the smooth-surface model of Lai and Nazaroff (2000), Table 2. These values
set the starting point and bounds of the beta_loss fit in Section 3.4.5.2 of
the V2 report.

Reference:
    Lai, A. C. K. and Nazaroff, W. W. (2000) Modeling indoor particle
    deposition from turbulent flow onto smooth surfaces. J. Aerosol Sci.
    31(4), 463-476. doi:10.1016/S0021-8502(99)00536-4

Key Functions:
    - slip_correction, brownian_diffusivity, settling_velocity: particle
      properties at the fixed air state
    - deposition_integral: the integral I of the paper's Eq. 11, evaluated
      with the analytical form in Table 2 (valid for d_p > 0.01 um)
    - deposition_velocities: v_dv, v_du, v_dd for vertical, upward-facing,
      and downward-facing surfaces
    - room_beta: beta = (v_dv*A_v + v_du*A_u + v_dd*A_d) / V
    - bedroom_surfaces: Bedroom #1 wall, floor, and ceiling areas
    - bin_beta_lit_h: beta in h^-1 at a bin's geometric-mean diameter for
      the bedroom at the typical friction velocity

Bedroom #1 geometry (CAD floor plan; both closet doors were closed, so the
walk-in closet is outside the control volume):
    - Plan 12 ft 4.75 in (east-west) by 12 ft 9.25 in (north-south), 14.71 m^2
    - Ceiling slopes from 2.1 m at the window wall to 2.7 m at the closet wall

Assumptions:
    - Air at 293 K and 1 atm, the conditions behind the paper's Figs. 4 and 5.
    - Smooth surfaces; no thermophoresis, electrostatic drift, or surface
      roughness, so beta is a lower bound for a furnished room.
    - All functions use SI units (m, s, kg); callers convert beta to h^-1.

Author: Nathan Lima
Institution: National Institute of Standards and Technology (NIST)
Date: 2026-12-09
Update log:
    2026-12-09  Created for the V2 Table 6 literature beta_loss values.
    2026-12-09  Moved the Bedroom #1 geometry here from
        scripts/calc_beta_starting_values.py so the beta_loss fit in
        src/particle_calculations.py uses the same beta_lit values.
"""

from typing import Dict

import numpy as np

# Air state for the paper's Figs. 4 and 5 (293 K, 1 atm)
T_AIR_K = 293.15
AIR_VISCOSITY_PA_S = 1.81e-5
AIR_DENSITY_KG_M3 = 1.204
AIR_KINEMATIC_VISCOSITY_M2_S = AIR_VISCOSITY_PA_S / AIR_DENSITY_KG_M3
MEAN_FREE_PATH_M = 0.0665e-6
BOLTZMANN_J_K = 1.380649e-23
GRAVITY_M_S2 = 9.81

# Shower aerosol is water; the paper's figures also assume 1.0 g/cm^3
PARTICLE_DENSITY_KG_M3 = 1000.0

# Paper's "typical" friction velocity for a mechanically ventilated room
# (Section 3: U_inf = 15 cm/s, L = 3 m gives u* = 1.0 cm/s)
TYPICAL_FRICTION_VELOCITY_M_S = 0.01

# Bedroom #1 plan dimensions from the CAD floor plan
_INCH_M = 0.0254
BEDROOM_EW_M = (12 * 12 + 4.75) * _INCH_M
BEDROOM_NS_M = (12 * 12 + 9.25) * _INCH_M
CEILING_LOW_M = 2.1  # window (north) wall
CEILING_HIGH_M = 2.7  # closet (south) wall

S_PER_H = 3600.0


def slip_correction(d_m: float) -> float:
    """Cunningham slip correction factor.

    Parameters
    ----------
    d_m : float
        Particle diameter (m).

    Returns
    -------
    float
        Slip correction factor C_c (-).
    """
    kn = 2.0 * MEAN_FREE_PATH_M / d_m
    return 1.0 + kn * (1.257 + 0.4 * np.exp(-1.1 / kn))


def brownian_diffusivity(d_m: float) -> float:
    """Brownian diffusivity D = k T C_c / (3 pi mu d) in m^2/s."""
    return BOLTZMANN_J_K * T_AIR_K * slip_correction(d_m) / (3.0 * np.pi * AIR_VISCOSITY_PA_S * d_m)


def settling_velocity(d_m: float, rho_p: float = PARTICLE_DENSITY_KG_M3) -> float:
    """Stokes settling velocity v_s = rho_p d^2 g C_c / (18 mu) in m/s."""
    return rho_p * d_m**2 * GRAVITY_M_S2 * slip_correction(d_m) / (18.0 * AIR_VISCOSITY_PA_S)


def deposition_integral(d_m: float, u_star: float) -> float:
    """Integral I from Lai and Nazaroff (2000) Table 2.

    The analytical form neglects Brownian diffusivity against eddy
    diffusivity for y+ >= 4.3, which the paper states is accurate to 1% for
    d_p > 0.01 um.

    Parameters
    ----------
    d_m : float
        Particle diameter (m).
    u_star : float
        Friction velocity (m/s).

    Returns
    -------
    float
        Dimensionless integral I (-).
    """
    sc = AIR_KINEMATIC_VISCOSITY_M2_S / brownian_diffusivity(d_m)
    r_plus = d_m * u_star / (2.0 * AIR_KINEMATIC_VISCOSITY_M2_S)
    k = 10.92 * sc ** (-1.0 / 3.0)
    sqrt3 = np.sqrt(3.0)

    a = 0.5 * np.log((k + 4.3) ** 3 / (1.0 / sc + 0.0609)) + sqrt3 * np.arctan(
        (8.6 - k) / (sqrt3 * k)
    )
    b = 0.5 * np.log((k + r_plus) ** 3 / (1.0 / sc + 7.669e-4 * r_plus**3)) + sqrt3 * np.arctan(
        (2.0 * r_plus - k) / (sqrt3 * k)
    )
    return 3.64 * sc ** (2.0 / 3.0) * (a - b) + 39.0


def deposition_velocities(
    d_m: float, u_star: float, rho_p: float = PARTICLE_DENSITY_KG_M3
) -> Dict[str, float]:
    """Deposition velocities to vertical, upward, and downward surfaces (m/s).

    Parameters
    ----------
    d_m : float
        Particle diameter (m).
    u_star : float
        Friction velocity (m/s).
    rho_p : float
        Particle density (kg/m^3).

    Returns
    -------
    dict
        Keys ``v_dv``, ``v_du``, ``v_dd`` in m/s.
    """
    i_val = deposition_integral(d_m, u_star)
    v_s = settling_velocity(d_m, rho_p)
    x = v_s * i_val / u_star
    # v_dd = v_s / (exp(x) - 1) overflows for supermicron particles; the
    # exp(-x) form is algebraically identical and stays finite
    denom = -np.expm1(-x)
    return {
        "v_dv": u_star / i_val,
        "v_du": v_s / denom,
        "v_dd": v_s * np.exp(-x) / denom,
    }


def room_beta(
    d_m: float,
    u_star: float,
    area_vertical_m2: float,
    area_up_m2: float,
    area_down_m2: float,
    volume_m3: float,
    rho_p: float = PARTICLE_DENSITY_KG_M3,
) -> float:
    """First-order deposition loss rate for a rectangular room (s^-1).

    Parameters
    ----------
    d_m : float
        Particle diameter (m).
    u_star : float
        Friction velocity (m/s).
    area_vertical_m2, area_up_m2, area_down_m2 : float
        Wall, floor, and ceiling areas (m^2).
    volume_m3 : float
        Room volume (m^3).
    rho_p : float
        Particle density (kg/m^3).

    Returns
    -------
    float
        beta (s^-1), Lai and Nazaroff (2000) Eq. 24.
    """
    v = deposition_velocities(d_m, u_star, rho_p)
    return (
        v["v_dv"] * area_vertical_m2 + v["v_du"] * area_up_m2 + v["v_dd"] * area_down_m2
    ) / volume_m3


def bedroom_surfaces(volume_m3: float) -> Dict[str, float]:
    """Bedroom #1 surface areas for the deposition model.

    The ceiling slopes along the north-south direction, so the east and west
    walls are trapezoids and the ceiling area is the sloped length times the
    east-west width. The volume is passed in rather than taken from the
    sloped-ceiling geometry (35.3 m^3) so the caller can use the CAD volume.

    Parameters
    ----------
    volume_m3 : float
        Bedroom volume (m^3).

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
    return {
        "area_vertical_m2": walls,
        "area_up_m2": BEDROOM_EW_M * BEDROOM_NS_M,
        "area_down_m2": BEDROOM_EW_M * np.hypot(BEDROOM_NS_M, CEILING_HIGH_M - CEILING_LOW_M),
        "volume_m3": volume_m3,
    }


def bin_beta_lit_h(
    d_min_um: float,
    d_max_um: float,
    volume_m3: float,
    u_star: float = TYPICAL_FRICTION_VELOCITY_M_S,
) -> float:
    """Literature beta for one size bin in Bedroom #1 (h^-1).

    Evaluated at the bin's geometric-mean diameter.

    Parameters
    ----------
    d_min_um, d_max_um : float
        Bin edges (um).
    volume_m3 : float
        Bedroom volume (m^3).
    u_star : float
        Friction velocity (m/s).

    Returns
    -------
    float
        beta_lit (h^-1).
    """
    d_gm_m = np.sqrt(d_min_um * d_max_um) * 1e-6
    return room_beta(d_gm_m, u_star, **bedroom_surfaces(volume_m3)) * S_PER_H
