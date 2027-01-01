"""
Orbital tail fraction (OTF) integrated along rays from the atoms.

The squared orbital is integrated over the region outside all van der Waals
spheres. Rays start from every atom in Lebedev directions, and the parts of
each ray outside the spheres are found analytically, so the integration never
crosses the discontinuity at the sphere surfaces. The atoms are joined by the
same Becke partitioning as the participation ratio grid.
"""
from __future__ import annotations

import math
from collections.abc import Sequence

import numpy as np
from scipy.integrate import lebedev_rule

from .ao_evaluator import evaluate_orbitals
from .atomic_grid import CHUNK, becke_weights, sqrt_bragg_radii
from .element_table import a0, rev_elements_num, van_der_waals_radius
from .fchk_reader import FchkData

# These settings are fixed so that OTF values stay comparable across runs.
#: Lebedev degree of the ray directions (2354 directions).
_LEBEDEV_DEGREE = 83
#: Gauss–Legendre points per interval outside the spheres.
_N_RADIAL = 12
#: Scale in Bohr of the mapping for the last, unbounded interval.
_TAIL_SCALE = 2.0
#: Points at this distance from the ray origin or farther are dropped (Bohr).
_CUTOFF = 40.0


def get_vdw_radii(atomic_numbers: np.ndarray) -> np.ndarray:
    """
    Look up the van der Waals radii of the atoms.

    Parameters
    ----------
    atomic_numbers : np.ndarray
        Atomic numbers, shape ``(n_atoms,)``.

    Returns
    -------
    np.ndarray
        Radii in Å, shape ``(n_atoms,)``.

    Raises
    ------
    ValueError
        If an element has no van der Waals radius.
    """
    radii: list[float] = []
    for z in atomic_numbers.tolist():
        radius = van_der_waals_radius.get(rev_elements_num.get(z, ""))
        if radius is None:
            raise ValueError(f"no van der Waals radius for atomic number {z}")
        radii.append(radius)
    return np.array(radii)


def _exterior_points(
    origin: np.ndarray,
    directions: np.ndarray,
    coords: np.ndarray,
    radii: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Place integration points on the parts of rays outside all spheres.

    Parameters
    ----------
    origin : np.ndarray
        Common origin of the rays in Bohr, shape ``(3,)``.
    directions : np.ndarray
        Unit vectors of the rays, shape ``(n_rays, 3)``.
    coords : np.ndarray
        Sphere centers in Bohr, shape ``(n_atoms, 3)``.
    radii : np.ndarray
        Sphere radii in Bohr, shape ``(n_atoms,)``.

    Returns
    -------
    tuple[np.ndarray, np.ndarray, np.ndarray]
        Ray index, distance from the origin, and weight for ``dt`` of each
        point, each of shape ``(n_points,)``.
    """
    offsets = coords - origin
    middle = directions @ offsets.T
    discriminant = radii**2 - (np.sum(offsets**2, axis=1) - middle**2)
    half = np.sqrt(np.maximum(discriminant, 0.0))
    # Spheres that a ray misses, or that lie behind its origin, get an empty
    # interval that sorts last.
    hit = (discriminant > 0.0) & (middle + half > 0.0)
    enter = np.where(hit, np.maximum(middle - half, 0.0), np.inf)
    leave = np.where(hit, middle + half, 0.0)
    order = np.argsort(enter, axis=1)
    enter = np.take_along_axis(enter, order, axis=1)
    leave = np.take_along_axis(leave, order, axis=1)

    # covered[:, k] is where the union of the first k spheres ends.
    covered = np.maximum.accumulate(
        np.hstack((np.zeros((len(directions), 1)), leave)), axis=1
    )
    gap_ray, k = np.nonzero(np.isfinite(enter) & (enter > covered[:, :-1]))
    gap_start = covered[gap_ray, k][:, None]
    gap_length = enter[gap_ray, k][:, None] - gap_start
    tail_start = covered[:, -1:]

    x, g = np.polynomial.legendre.leggauss(_N_RADIAL)
    gap_t = gap_start + gap_length * (1.0 + x) / 2.0
    gap_weights = gap_length / 2.0 * g
    tail_t = tail_start + _TAIL_SCALE * (1.0 + x) / (1.0 - x)
    tail_weights = np.broadcast_to(2.0 * _TAIL_SCALE / (1.0 - x) ** 2 * g, tail_t.shape)

    rays = np.concatenate((gap_ray, np.arange(len(directions)))).repeat(_N_RADIAL)
    t = np.concatenate((gap_t, tail_t)).ravel()
    weights = np.concatenate((gap_weights, tail_weights)).ravel()
    keep = t < _CUTOFF
    return rays[keep], t[keep], weights[keep]


def calc_orbital_tail_fractions(
    data: FchkData, mo_indices: Sequence[int]
) -> list[float]:
    """
    Compute the OTF of several orbitals of one molecule.

    The orbitals are assumed to be normalized; no renormalization is applied.

    Parameters
    ----------
    data : FchkData
        Molecule, basis set, and MO coefficients.
    mo_indices : Sequence[int]
        MO indices, starting at 1 as in ``cubegen``.

    Returns
    -------
    list[float]
        ``∫ψ² dr`` outside all van der Waals spheres, in the order of
        ``mo_indices``.

    Raises
    ------
    ValueError
        If an MO index or element is unsupported, or a result is not finite.
    """
    coords = data.coords_bohr
    radii = get_vdw_radii(data.atomic_numbers) / a0
    sqrt_radii = sqrt_bragg_radii(data.atomic_numbers, coords)
    directions, angular_weights = lebedev_rule(_LEBEDEV_DEGREE)
    directions = directions.T

    totals = np.zeros(len(mo_indices))
    for owner, origin in enumerate(coords):
        rays, t, weights = _exterior_points(origin, directions, coords, radii)
        points = origin + t[:, None] * directions[rays]
        weights = angular_weights[rays] * weights * t**2
        for start in range(0, len(points), CHUNK):
            chunk = points[start : start + CHUNK]
            share = becke_weights(chunk, coords, sqrt_radii, owner)
            density = evaluate_orbitals(data, chunk, mo_indices) ** 2
            totals += (weights[start : start + CHUNK] * share) @ density

    for index, total in zip(mo_indices, totals.tolist()):
        if not math.isfinite(total):
            raise ValueError(f"MO {index}: OTF must be finite, got {total}")
    return totals.tolist()
