#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Shower Head Naming
==================

One mapping from the registry's shower-head codes to the Shower Head 1 to 4
names used in Table 1 of the report, so every figure, label, and caption
names a head the same way.

The registry records heads by how they were obtained (Standard, Pepco,
FilterWand, Used); Table 1 numbers them. The mapping below follows Table 1's
wand column and approximate age:

    Shower Head 1  Standard    no wand, 1 setting, ~20 years, rarely used
    Shower Head 2  FilterWand  wand, 1 setting, age unknown
    Shower Head 3  Pepco       no wand, new, never used
    Shower Head 4  Used        wand, 4 settings, ~14 years, daily use

One conflict is unresolved: Table 1 gives Shower Head 3 two spray settings,
while the registry records three Pepco patterns (Wide, Narrow, Mid). The
mapping is otherwise unambiguous, since no other head is new and wandless.
Dustin Poppendieck was asked to confirm Shower Head 3 and its setting count
in the 2026-12-23 review (see docs/materials_and_methods.md Section 2.2.2).

Key Functions:
    - head_number: Table 1 number for a registry code
    - head_label: "Shower Head 3" for a registry code
    - spray_label: display name for a spray pattern
    - config_label: head plus spray label for a figure axis
    - head_from_config, spray_from_config, temp_from_config: read a config_key
    - select_experiments: filter a results frame to one head, setting, and
      water-temperature range, so a figure varies only what it is about

Author: Nathan Lima
Institution: National Institute of Standards and Technology (NIST)
Created: 2026-12-23
Update log:
    2026-12-23  Created so figures carry the Table 1 names rather than the
        registry codes (Dustin Poppendieck review, 2026-12-23).
"""

import re
from typing import Optional

import pandas as pd

# Registry code -> Table 1 number
HEAD_NUMBERS = {
    "Standard": 1,
    "FilterWand": 2,
    "Pepco": 3,
    "Used": 4,
}

# Spray patterns as the registry writes them -> display text
SPRAY_LABELS = {
    "rainfall": "Rainfall",
    "12Nozzle": "12 Nozzle",
    "SingleWide": "Single Wide",
    "SingleNarrow": "Single Narrow",
    "Wide": "Wide",
    "Narrow": "Narrow",
    "Mid": "Mid",
    "none": "",
    "": "",
}

#: Codes ordered by Table 1 number, for figures that show every head.
HEAD_CODES = sorted(HEAD_NUMBERS, key=lambda c: HEAD_NUMBERS[c])


def head_number(code: str) -> Optional[int]:
    """Table 1 number for a registry shower-head code.

    Parameters
    ----------
    code : str
        Registry code: "Standard", "Pepco", "FilterWand", or "Used".

    Returns
    -------
    int or None
        1 to 4, or None when the code is not one of the four heads.
    """
    return HEAD_NUMBERS.get(str(code).strip())


def head_label(code: str, short: bool = False) -> str:
    """Display name for a registry shower-head code.

    Parameters
    ----------
    code : str
        Registry code.
    short : bool
        True gives "Head 3", for a crowded axis; False gives "Shower Head 3".

    Returns
    -------
    str
        The display name, or the code unchanged when it is not a known head.
    """
    num = head_number(code)
    if num is None:
        return str(code)
    return f"Head {num}" if short else f"Shower Head {num}"


def spray_label(pattern: Optional[str]) -> str:
    """Display text for a spray pattern, empty when the head has one setting."""
    if pattern is None:
        return ""
    key = str(pattern).strip()
    return SPRAY_LABELS.get(key, key)


def config_label(code: str, pattern: Optional[str] = None, short: bool = True,
                 separator: str = "\n") -> str:
    """Axis label for one head and spray setting, e.g. "Head 4\\nRainfall".

    Parameters
    ----------
    code : str
        Registry shower-head code.
    pattern : str, optional
        Spray pattern; omitted or "none" gives the head name alone.
    short : bool
        Passed to head_label.
    separator : str
        Text between the head name and the spray setting.

    Returns
    -------
    str
        The label.
    """
    head = head_label(code, short=short)
    spray = spray_label(pattern)
    return f"{head}{separator}{spray}" if spray else head


# config_key looks like "W38_Used_rainfall_Mannequin_BathDoorOpen_..." for the
# three named heads, and "W48_BathDoorOpen_..." for the standard head.
_TEMP_RE = re.compile(r"W(\d+)")
_SPRAY_RE = re.compile(r"_(?:Used|Pepco)_([A-Za-z0-9]+)_")
_NAMED_HEADS = ("Pepco", "FilterWand", "Used")


def head_from_config(config_key: object) -> Optional[str]:
    """Registry head code for a config_key, or None when it is not a string."""
    if not isinstance(config_key, str) or not config_key:
        return None
    for code in _NAMED_HEADS:
        if f"_{code}" in config_key:
            return code
    return "Standard"


def spray_from_config(config_key: object) -> str:
    """Spray pattern recorded in a config_key; "none" when the head has one."""
    if not isinstance(config_key, str):
        return "none"
    match = _SPRAY_RE.search(config_key)
    if not match:
        return "none"
    # SingleWide was split into SingleWide1/SingleWide2 partway through
    return re.sub(r"[12]$", "", match.group(1))


def temp_from_config(config_key: object) -> Optional[int]:
    """Nominal water temperature in C from a config_key, or None."""
    if not isinstance(config_key, str):
        return None
    match = _TEMP_RE.search(config_key)
    return int(match.group(1)) if match else None


def select_experiments(
    frame: "pd.DataFrame",
    head: Optional[str] = None,
    spray: Optional[str] = None,
    temp_range: Optional[tuple] = None,
    column: str = "config_key",
) -> "pd.DataFrame":
    """Rows matching one head, spray setting, and water-temperature range.

    Parameters
    ----------
    frame : pd.DataFrame
        Results frame with a config_key column.
    head : str, optional
        Registry head code to keep.
    spray : str, optional
        Spray pattern to keep; "none" for the heads with one setting.
    temp_range : tuple of (float, float), optional
        Inclusive nominal water-temperature bounds in C.
    column : str
        Name of the config_key column.

    Returns
    -------
    pd.DataFrame
        The matching rows, as a copy.
    """
    keys = frame[column]
    mask = pd.Series(True, index=frame.index)
    if head is not None:
        mask &= keys.map(head_from_config) == head
    if spray is not None:
        mask &= keys.map(spray_from_config) == spray
    if temp_range is not None:
        low, high = temp_range
        temps = keys.map(temp_from_config)
        mask &= temps.notna() & (temps >= low) & (temps <= high)
    return frame[mask].copy()
