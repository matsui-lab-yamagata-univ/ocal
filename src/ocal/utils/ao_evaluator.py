"""Evaluation of molecular orbitals at arbitrary points from fchk data."""
from __future__ import annotations

from collections.abc import Sequence

import numpy as np

from .fchk_reader import FchkData


def evaluate_orbitals(
    data: FchkData,
    points_bohr: np.ndarray,
    mo_indices: Sequence[int],
) -> np.ndarray:
    """
    Evaluate molecular orbitals at the given points.

    Cartesian d functions follow the Gaussian order XX, YY, ZZ, XY, XZ, YZ,
    and each component is normalized individually.

    Parameters
    ----------
    data : FchkData
        Basis set and MO coefficients.
    points_bohr : np.ndarray
        Points in Bohr, shape ``(n_points, 3)``.
    mo_indices : Sequence[int]
        MO indices, starting at 1 as in ``cubegen``.

    Returns
    -------
    np.ndarray
        Orbital values in Bohr^(-3/2), shape ``(n_points, n_orbitals)``.

    Raises
    ------
    ValueError
        If an MO index is out of range.
    """
    n_orbitals = data.mo_coefficients.shape[0]
    for index in mo_indices:
        if not 1 <= index <= n_orbitals:
            raise ValueError(f"MO index {index} is out of range (1–{n_orbitals})")
    mo = data.mo_coefficients[[index - 1 for index in mo_indices]]

    values = np.zeros((len(points_bohr), len(mo_indices)))
    for atom, center in enumerate(data.coords_bohr):
        shells = [shell for shell in data.shells if shell.atom == atom]
        if not shells:
            continue
        delta = points_bohr - center
        x, y, z = delta.T
        r2 = np.einsum("ij,ij->i", delta, delta)

        # Shells on one atom often share exponents (e.g. s and p of an sp
        # shell), so each distinct exponential is evaluated only once.
        exponents = np.unique(np.concatenate([shell.exponents for shell in shells]))
        exponentials = np.exp(-np.outer(r2, exponents))

        for shell in shells:
            norms = (2.0 * shell.exponents / np.pi) ** 0.75 * (
                4.0 * shell.exponents
            ) ** (shell.ang_mom / 2.0)
            columns = np.searchsorted(exponents, shell.exponents)
            radial = exponentials[:, columns] @ (shell.coefficients * norms)

            if shell.ang_mom == 0:
                angular = np.ones((len(x), 1))
            elif shell.ang_mom == 1:
                angular = delta
            else:
                angular = np.column_stack(
                    (x * x, y * y, z * z, x * y, x * z, y * z)
                )
                angular[:, :3] /= np.sqrt(3.0)
            c = mo[:, shell.offset : shell.offset + angular.shape[1]]
            values += radial[:, None] * (angular @ c.T)
    return values
