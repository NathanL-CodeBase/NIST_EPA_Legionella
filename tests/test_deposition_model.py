"""
Tests for src/deposition_model.py against Lai and Nazaroff (2000).

Purpose: confirm the Table 2 equations reproduce the paper's own Table 3,
Fig. 4a, and Fig. 5 before the model is applied to the test bedroom. Figure
values are read from log-scale plots, so those tolerances are loose.

Author: Nathan Lima
Created: 2026-12-09
Update log:
    2026-12-09  Created.
"""

import numpy as np
import pytest

from src.deposition_model import deposition_integral, deposition_velocities, room_beta

UM = 1e-6
CM_S = 0.01

# Fig. 5 room: 3 m high x 4 m x 5 m
FIG5_ROOM = {
    "area_vertical_m2": 2 * (4.0 + 5.0) * 3.0,
    "area_up_m2": 20.0,
    "area_down_m2": 20.0,
    "volume_m3": 60.0,
}


def test_integral_matches_table3_at_0p01_um():
    # Table 3 lists I = 579.3 at 0.01 um from full numerical integration
    assert deposition_integral(0.01 * UM, 1.0 * CM_S) == pytest.approx(579.3, rel=0.05)


def test_fig4a_vertical_velocity():
    # Fig. 4a: u* = 1 cm/s marker near 0.04 um, v_dv ~ 3e-4 cm/s
    v_dv = deposition_velocities(0.04 * UM, 1.0 * CM_S)["v_dv"]
    assert v_dv / CM_S == pytest.approx(3e-4, rel=0.3)


@pytest.mark.parametrize("u_star_cm_s", [0.3, 1.0, 3.0])
def test_fig5_settling_limit_at_10_um(u_star_cm_s):
    beta = room_beta(10 * UM, u_star_cm_s * CM_S, **FIG5_ROOM)
    assert beta == pytest.approx(1e-3, rel=0.2)


def test_fig5_u_star_3_at_0p01_um():
    beta = room_beta(0.01 * UM, 3.0 * CM_S, **FIG5_ROOM)
    assert beta == pytest.approx(1e-4, rel=0.3)


def test_fig5_curves_converge_above_1_um():
    low = room_beta(2 * UM, 0.3 * CM_S, **FIG5_ROOM)
    high = room_beta(2 * UM, 3.0 * CM_S, **FIG5_ROOM)
    assert low == pytest.approx(high, rel=0.1)


def test_fig5_minimum_for_u_star_1():
    d = np.logspace(-2, 0, 200) * UM
    beta = np.array([room_beta(x, 1.0 * CM_S, **FIG5_ROOM) for x in d])
    i_min = int(np.argmin(beta))
    assert 0.08 * UM < d[i_min] < 0.35 * UM
    assert 0.8e-6 < beta[i_min] < 2e-6
