"""
AEDT values as numbers (pure Python, no AEDT): `aedt_value('20mm')` -> 0.02, lengths in metres
and angles in degrees, for variables read from a design or an export's metadata.
"""

import re

UNITS = {"meter": 1.0, "m": 1.0, "mm": 1e-3, "cm": 1e-2, "deg": 1.0, "": 1.0}


def aedt_value(text):
    """'4meter' -> 4.0, '20mm' -> 0.02 (lengths in m), '1deg' -> 1.0 (angles in deg), '8' -> 8."""
    match = re.fullmatch(r"\s*([-+]?[\d.]+(?:[eE][-+]?\d+)?)\s*([a-z]*)\s*", str(text))
    if not match or match[2] not in UNITS:
        raise ValueError(f"Cannot read the AEDT value '{text}'.")
    return float(match[1]) * UNITS[match[2]]
