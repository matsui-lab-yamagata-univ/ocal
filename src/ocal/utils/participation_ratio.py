"""Participation ratio (PR) on an atom-centered integration grid."""
from __future__ import annotations

import math
from collections.abc import Sequence
from typing import NamedTuple

import numpy as np

from .ao_evaluator import evaluate_orbitals
from .atomic_grid import iter_atomic_grid
from .element_table import a0
from .fchk_reader import FchkData


class ParticipationRatio(NamedTuple):
    """PR of one orbital and the norm obtained on the same grid."""

    #: Participation ratio in Å³.
    pr_ang3: float
    #: ``∫ψ² dr`` on the PR grid (should be ~1). Only a check: PR is not
    #: renormalized with it.
    norm: float


def calc_participation_ratios(
    data: FchkData, mo_indices: Sequence[int]
) -> list[ParticipationRatio]:
    """
    Compute ``PR = 1 / ∫ψ⁴ dr`` for several orbitals of one molecule.

    The orbitals are assumed to be normalized; no renormalization is applied.

    Parameters
    ----------
    data : FchkData
        Molecule, basis set, and MO coefficients.
    mo_indices : Sequence[int]
        MO indices, starting at 1 as in ``cubegen``.

    Returns
    -------
    list[ParticipationRatio]
        Results in the order of ``mo_indices``.

    Raises
    ------
    ValueError
        If an MO index or element is unsupported, or a result is not finite
        and positive.
    """
    norms = np.zeros(len(mo_indices))
    fourth_moments = np.zeros(len(mo_indices))
    for points, weights in iter_atomic_grid(data.atomic_numbers, data.coords_bohr):
        density = evaluate_orbitals(data, points, mo_indices) ** 2
        norms += weights @ density
        fourth_moments += weights @ density**2

    results: list[ParticipationRatio] = []
    for index, norm, fourth_moment in zip(
        mo_indices, norms.tolist(), fourth_moments.tolist()
    ):
        if not (math.isfinite(fourth_moment) and fourth_moment > 0.0):
            raise ValueError(
                f"MO {index}: ∫ψ⁴ must be finite and > 0, got {fourth_moment}"
            )
        results.append(ParticipationRatio(pr_ang3=a0**3 / fourth_moment, norm=norm))
    return results
