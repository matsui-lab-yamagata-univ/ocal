"""Element properties (vdW radii, atomic numbers) and the Bohr radius."""
from __future__ import annotations

import csv
import math
from pathlib import Path

#: Bohr radius in Å.
a0 = 0.5291772083

ELEMENT_PROP_PATH = (
    Path(__file__).resolve().parent.parent / "constants" / "element_properties.csv"
)


def load_element_tables(
    path: Path = ELEMENT_PROP_PATH,
) -> tuple[dict[str, float], dict[str, int], dict[int, str]]:
    """
    Load vdW radii and atomic-number tables from element_properties.csv.

    Reads with ``utf-8-sig`` so a leading BOM does not corrupt the first
    column name. Rows with ``number == 0`` (Dummy ``X``) are omitted from
    the atomic-number maps. Empty, non-finite, or non-positive
    ``vdw_radius`` values are omitted from the radius map (lookups then
    fail explicitly). For ``number → symbol``, the first CSV row wins
    (so ``1 → "H"``, not ``"D"``).

    Parameters
    ----------
    path : Path
        Path to ``element_properties.csv``.

    Returns
    -------
    tuple[dict[str, float], dict[str, int], dict[int, str]]
        ``(van_der_waals_radius, elements_num, rev_elements_num)``.
    """
    van_der_waals_radius: dict[str, float] = {}
    elements_num: dict[str, int] = {}
    rev_elements_num: dict[int, str] = {}

    with path.open(encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            try:
                number = int(row["number"])
            except (KeyError, TypeError, ValueError):
                continue

            symbol = (row.get("symbol") or "").strip()
            if not symbol:
                continue

            if number != 0:
                elements_num[symbol] = number
                if number not in rev_elements_num:
                    rev_elements_num[number] = symbol

            try:
                radius = float(row["vdw_radius"])
            except (KeyError, TypeError, ValueError):
                continue
            if not (math.isfinite(radius) and radius > 0.0):
                continue
            van_der_waals_radius[symbol] = radius

    return van_der_waals_radius, elements_num, rev_elements_num


van_der_waals_radius, elements_num, rev_elements_num = load_element_tables()
