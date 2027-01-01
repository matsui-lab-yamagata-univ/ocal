"""
Atom-centered integration grid.

Each atom carries a Treutler–Ahlrichs (M4) radial grid combined with a
Lebedev angular grid, and the atoms are joined by Becke partitioning with
Treutler's size adjustment based on Bragg radii. The numbers of points and
the element parameters are those of PySCF ``dft.gen_grid.Grids`` with ``level=3`` and
``prune=None``.

References
----------
A. D. Becke, J. Chem. Phys. 88, 2547 (1988).
O. Treutler, R. Ahlrichs, J. Chem. Phys. 102, 346 (1995).
"""
from __future__ import annotations

from collections.abc import Iterator

import numpy as np
from scipy.integrate import lebedev_rule

#: ``(last atomic number, radial points, Lebedev degree)`` for each period.
#: Degree 29 has 302 points and degree 35 has 434 points.
_PERIOD_GRIDS = ((2, 50, 29), (10, 75, 29), (18, 80, 35), (36, 90, 35))

#: Bragg radii in Å for H–Kr. Only their ratios are used.
_BRAGG_RADII = (
    0.35, 1.40,
    1.45, 1.05, 0.85, 0.70, 0.65, 0.60, 0.50, 1.50,
    1.80, 1.50, 1.25, 1.10, 1.00, 1.00, 1.00, 1.80,
    2.20, 1.80,
    1.60, 1.40, 1.35, 1.40, 1.40, 1.40, 1.35, 1.35, 1.35, 1.35,
    1.30, 1.25, 1.15, 1.15, 1.15, 1.90,
)

#: Treutler–Ahlrichs radial scale factors ξ for H–Kr.
_RADIAL_SCALES = (
    0.8, 0.9,
    1.8, 1.4, 1.3, 1.1, 0.9, 0.9, 0.9, 0.9,
    1.4, 1.3, 1.3, 1.2, 1.1, 1.0, 1.0, 1.0,
    1.5, 1.4,
    1.3, 1.2, 1.2, 1.2, 1.2, 1.2, 1.2, 1.1, 1.1, 1.1,
    1.1, 1.0, 0.9, 0.9, 0.9, 0.9,
)

#: Points handled at once; small enough for the work arrays to stay in cache.
CHUNK = 2000


def _radial_grid(n: int, xi: float) -> tuple[np.ndarray, np.ndarray]:
    """
    Build the Treutler–Ahlrichs M4 radial grid.

    Parameters
    ----------
    n : int
        Number of radial points.
    xi : float
        Element-specific scale factor ξ.

    Returns
    -------
    tuple[np.ndarray, np.ndarray]
        Radii in Bohr and weights including the ``r²`` factor.
    """
    step = np.pi / (n + 1)
    theta = step * np.arange(1, n + 1)
    x = np.cos(theta)
    log_term = np.log(2.0 / (1.0 - x))
    scale = xi * (1.0 + x) ** 0.6 / np.log(2.0)
    r = scale * log_term
    dr = step * np.sin(theta) * scale * (0.6 / (1.0 + x) * log_term + 1.0 / (1.0 - x))
    return r, dr * r**2


def sqrt_bragg_radii(
    atomic_numbers: np.ndarray, coords_bohr: np.ndarray
) -> np.ndarray:
    """
    Check the molecule and return the radii used by ``becke_weights``.

    Parameters
    ----------
    atomic_numbers : np.ndarray
        Atomic numbers, shape ``(n_atoms,)``.
    coords_bohr : np.ndarray
        Atomic coordinates in Bohr, shape ``(n_atoms, 3)``.

    Returns
    -------
    np.ndarray
        Square roots of the Bragg radii, shape ``(n_atoms,)``.

    Raises
    ------
    ValueError
        If an element is outside H–Kr or two atoms share the same position.
    """
    numbers = [int(z) for z in atomic_numbers]
    for z in numbers:
        if not 1 <= z <= len(_BRAGG_RADII):
            raise ValueError(
                f"no integration grid for atomic number {z}; "
                f"only 1–{len(_BRAGG_RADII)} (H–Kr) are supported"
            )
    for i in range(1, len(numbers)):
        if np.any(np.linalg.norm(coords_bohr[:i] - coords_bohr[i], axis=1) < 1e-6):
            raise ValueError("two atoms share the same position")
    return np.sqrt([_BRAGG_RADII[z - 1] for z in numbers])


def becke_weights(
    points: np.ndarray, coords: np.ndarray, sqrt_radii: np.ndarray, owner: int
) -> np.ndarray:
    """
    Compute the share of each point that belongs to one atom.

    Parameters
    ----------
    points : np.ndarray
        Points in Bohr, shape ``(n_points, 3)``.
    coords : np.ndarray
        Atomic coordinates in Bohr, shape ``(n_atoms, 3)``.
    sqrt_radii : np.ndarray
        Square roots of the Bragg radii, shape ``(n_atoms,)``.
    owner : int
        Index of the atom whose share is returned.

    Returns
    -------
    np.ndarray
        Values between 0 and 1, shape ``(n_points,)``. The shares of all
        atoms add up to 1 at every point.
    """
    n_atoms = len(coords)
    distances = np.linalg.norm(points[None, :, :] - coords[:, None, :], axis=-1)
    cells = np.ones((n_atoms, len(points)))
    for i in range(n_atoms):
        for j in range(i):
            mu = (distances[i] - distances[j]) / np.linalg.norm(coords[i] - coords[j])
            ratio = sqrt_radii[i] / sqrt_radii[j]
            shift = np.clip(0.25 * (1.0 / ratio - ratio), -0.5, 0.5)
            mu += shift * (1.0 - mu * mu)
            for _ in range(3):
                mu *= 1.5 - 0.5 * mu * mu
            cells[i] *= 0.5 * (1.0 - mu)
            cells[j] *= 0.5 * (1.0 + mu)
    return cells[owner] / cells.sum(axis=0)


def iter_atomic_grid(
    atomic_numbers: np.ndarray, coords_bohr: np.ndarray
) -> Iterator[tuple[np.ndarray, np.ndarray]]:
    """
    Generate the molecular integration grid in chunks.

    ``∫ f(r) dr`` is the sum of ``weights · f(points)`` over all chunks.

    Parameters
    ----------
    atomic_numbers : np.ndarray
        Atomic numbers, shape ``(n_atoms,)``.
    coords_bohr : np.ndarray
        Atomic coordinates in Bohr, shape ``(n_atoms, 3)``.

    Yields
    ------
    tuple[np.ndarray, np.ndarray]
        Points in Bohr, shape ``(n, 3)``, and weights in Bohr³, shape ``(n,)``.

    Raises
    ------
    ValueError
        If an element is outside H–Kr or two atoms share the same position.
    """
    sqrt_radii = sqrt_bragg_radii(atomic_numbers, coords_bohr)

    for owner, z in enumerate(atomic_numbers.tolist()):
        _, n_radial, degree = next(row for row in _PERIOD_GRIDS if z <= row[0])
        r, radial_weights = _radial_grid(n_radial, _RADIAL_SCALES[z - 1])
        directions, angular_weights = lebedev_rule(degree)
        points = (r[:, None, None] * directions.T).reshape(-1, 3) + coords_bohr[owner]
        weights = np.outer(radial_weights, angular_weights).ravel()
        for start in range(0, len(points), CHUNK):
            chunk = points[start : start + CHUNK]
            share = becke_weights(chunk, coords_bohr, sqrt_radii, owner)
            yield chunk, weights[start : start + CHUNK] * share
