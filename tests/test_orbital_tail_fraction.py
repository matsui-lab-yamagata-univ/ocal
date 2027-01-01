"""Tests for the ray-based orbital tail fraction."""
from __future__ import annotations

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.spatial.transform import Rotation

from ocal.utils.element_table import a0, van_der_waals_radius
from ocal.utils.fchk_reader import FchkData, Shell
from ocal.utils.orbital_tail_fraction import (
    _exterior_points,
    calc_orbital_tail_fractions,
    get_vdw_radii,
)

ALPHA = 0.15


def _s_orbital(atomic_numbers: list[int], coords: np.ndarray) -> FchkData:
    """
    Build a molecule whose only orbital is an s Gaussian on the first atom.

    Parameters
    ----------
    atomic_numbers : list[int]
        Atomic numbers.
    coords : np.ndarray
        Coordinates in Bohr, shape ``(n_atoms, 3)``.

    Returns
    -------
    FchkData
        Test molecule.
    """
    shell = Shell(0, 0, 0, np.array([ALPHA]), np.array([1.0]))
    return FchkData(np.array(atomic_numbers), coords, 1, [shell], np.ones((1, 1)))


def _exact_otf(radius: float, other: float = 0.0, distance: float = 1.0) -> float:
    """
    Integrate the s orbital outside its own sphere and one other sphere.

    At each distance from the first atom, the part of the spherical shell
    covered by the other sphere is a cap of known area.

    Parameters
    ----------
    radius : float
        Radius of the sphere around the orbital in Bohr.
    other : float
        Radius of the other sphere in Bohr.
    distance : float
        Distance between the two centers in Bohr.

    Returns
    -------
    float
        Exact OTF.
    """

    def shell_density(r: float) -> float:
        cosine = (r**2 + distance**2 - other**2) / (2.0 * r * distance)
        free = np.clip((1.0 + cosine) / 2.0, 0.0, 1.0) if other else 1.0
        density = (2.0 * ALPHA / np.pi) ** 1.5 * np.exp(-2.0 * ALPHA * r**2)
        return 4.0 * np.pi * r**2 * density * free

    edges = sorted({radius, max(radius, distance - other), max(radius, distance + other), 30.0})
    return sum(quad(shell_density, a, b)[0] for a, b in zip(edges, edges[1:]))


def test_single_atom_matches_exact_value() -> None:
    """The OTF of an s Gaussian on one atom is exact."""
    radius = van_der_waals_radius["C"] / a0
    (otf,) = calc_orbital_tail_fractions(_s_orbital([6], np.zeros((1, 3))), [1])
    assert otf == pytest.approx(_exact_otf(radius), rel=1e-5)


@pytest.mark.parametrize("distance", [2.3, 5.0, 8.0])
def test_two_atoms_match_exact_value(distance: float) -> None:
    """
    Overlapping spheres, and spheres with a gap between them, are handled.

    Parameters
    ----------
    distance : float
        Distance between the atoms in Bohr. The spheres are separate at 8.0.
    """
    carbon, oxygen = (van_der_waals_radius[s] / a0 for s in ("C", "O"))
    coords = np.array([[0.0, 0.0, 0.0], [0.3, 0.4, 0.5]])
    coords[1] *= distance / np.linalg.norm(coords[1])
    (otf,) = calc_orbital_tail_fractions(_s_orbital([6, 8], coords), [1])
    assert otf == pytest.approx(_exact_otf(carbon, oxygen, distance), rel=3e-3)


def test_exterior_intervals_of_one_ray() -> None:
    """Gaps and the tail are found, and spheres behind the origin are ignored."""
    coords = np.array([[0, 0, 0], [0, 0, 5], [0, 0, 6], [0, 0, 12], [0, 0, -9], [0, 9, 0.0]])
    radii = np.array([1.0, 1.0, 1.5, 1.0, 2.0, 1.0])
    rays, t, weights = _exterior_points(
        coords[0], np.array([[0.0, 0.0, 1.0]]), coords, radii
    )
    # Outside: [1, 4], [7.5, 11], and [13, ∞).
    assert not rays.any()
    for low, high in ((1.0, 4.0), (7.5, 11.0)):
        inside = (t > low) & (t < high)
        assert inside.sum() == 12
        assert weights[inside].sum() == pytest.approx(high - low)
    assert np.all(((t > 1) & (t < 4)) | ((t > 7.5) & (t < 11)) | (t > 13))
    tail = t > 13
    assert weights[tail] @ np.exp(-(t[tail] - 13)) == pytest.approx(1.0, rel=1e-4)


def test_otf_is_nearly_invariant_to_rotation() -> None:
    """Rotating and moving a molecule changes the OTF by less than 0.3%."""
    coords = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 2.3], [2.0, 0.0, -1.2]])
    matrix = Rotation.from_euler("xyz", [0.4, 1.1, -0.7]).as_matrix()
    (base,) = calc_orbital_tail_fractions(_s_orbital([6, 16, 1], coords), [1])
    moved = _s_orbital([6, 16, 1], coords @ matrix.T + np.array([3.1, -2.0, 5.0]))
    assert calc_orbital_tail_fractions(moved, [1]) == pytest.approx([base], rel=3e-3)


def test_otf_is_not_renormalized() -> None:
    """Scaling an orbital by c changes the OTF by exactly c**2."""
    data = _s_orbital([6], np.zeros((1, 3)))
    scaled = data._replace(mo_coefficients=data.mo_coefficients * 1.1)
    (base,) = calc_orbital_tail_fractions(data, [1])
    assert calc_orbital_tail_fractions(scaled, [1]) == pytest.approx([base * 1.21])


def test_unknown_element_has_no_radius() -> None:
    """An element without a van der Waals radius is rejected."""
    with pytest.raises(ValueError, match="no van der Waals radius"):
        get_vdw_radii(np.array([0]))
