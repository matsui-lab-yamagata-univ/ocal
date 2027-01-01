"""Reader for the basis set and orbitals in a Gaussian formatted checkpoint file."""
from __future__ import annotations

from pathlib import Path
from typing import NamedTuple

import numpy as np

#: Number of basis functions of each supported fchk shell type:
#: s, p, Cartesian d (6 components), and combined sp.
_SHELL_SIZE = {0: 1, 1: 3, 2: 6, -1: 4}

_INT_SCALARS = (
    "Number of alpha electrons",
    "Number of basis functions",
)
_INT_ARRAYS = (
    "Atomic numbers",
    "Shell types",
    "Number of primitives per shell",
    "Shell to atom map",
)
_REAL_ARRAYS = (
    "Current cartesian coordinates",
    "Primitive exponents",
    "Contraction coefficients",
    "Alpha MO coefficients",
)
_SP_COEFFICIENTS = "P(S=P) Contraction coefficients"


class Shell(NamedTuple):
    """One contracted Gaussian shell of a single angular momentum."""

    #: Index of the atom the shell is centered on.
    atom: int
    #: Angular momentum: 0 (s), 1 (p), or 2 (Cartesian d).
    ang_mom: int
    #: Index of the first basis function of the shell.
    offset: int
    #: Primitive exponents in Bohr⁻², shape ``(n_prim,)``.
    exponents: np.ndarray
    #: Contraction coefficients of normalized primitives, shape ``(n_prim,)``.
    coefficients: np.ndarray


class FchkData(NamedTuple):
    """Molecule, basis set, and alpha orbitals read from an fchk file."""

    #: Atomic numbers, shape ``(n_atoms,)``.
    atomic_numbers: np.ndarray
    #: Atomic coordinates in Bohr, shape ``(n_atoms, 3)``.
    coords_bohr: np.ndarray
    #: Number of alpha electrons.
    n_alpha: int
    #: Contracted shells; combined sp shells are split into s and p.
    shells: list[Shell]
    #: Alpha MO coefficients, shape ``(n_orbitals, n_basis)``.
    mo_coefficients: np.ndarray


def _read_sections(fchk_path: Path) -> dict[str, list[str]]:
    """
    Collect the raw values of the fchk sections used by ocal.

    Parameters
    ----------
    fchk_path : Path
        Path to a ``.fchk`` file.

    Returns
    -------
    dict[str, list[str]]
        Value strings of each section found; scalars have one element.

    Raises
    ------
    ValueError
        If a section holds fewer or more values than its header states.
    """
    wanted = {*_INT_SCALARS, *_INT_ARRAYS, *_REAL_ARRAYS, _SP_COEFFICIENTS}
    sections: dict[str, list[str]] = {}
    with fchk_path.open(encoding="utf-8") as fh:
        for line in fh:
            # Header layout: 40-character name, type, then "N= count" or a value.
            name = line[:40].strip()
            if name not in wanted:
                continue
            fields = line[40:].split()
            if "N=" not in fields:
                sections[name] = fields[-1:]
                continue
            count = int(fields[-1])
            values: list[str] = []
            while len(values) < count:
                data_line = fh.readline()
                if not data_line:
                    break
                values.extend(data_line.split())
            if len(values) != count:
                raise ValueError(
                    f"{fchk_path}: expected {count} values in {name!r}, "
                    f"got {len(values)}"
                )
            sections[name] = values
    return sections


def read_fchk(fchk_path: Path) -> FchkData:
    """
    Read the molecule, basis set, and alpha orbitals from an fchk file.

    Parameters
    ----------
    fchk_path : Path
        Path to a ``.fchk`` file.

    Returns
    -------
    FchkData
        Parsed data. Lengths are in Bohr.

    Raises
    ------
    ValueError
        If a required section is missing or inconsistent, or the basis set
        contains shells other than s, p, sp, and Cartesian d.
    """
    sections = _read_sections(fchk_path)
    for name in (*_INT_SCALARS, *_INT_ARRAYS, *_REAL_ARRAYS):
        if name not in sections:
            raise ValueError(f"{fchk_path}: {name!r} not found")

    try:
        n_alpha = int(sections["Number of alpha electrons"][0])
        n_basis = int(sections["Number of basis functions"][0])
        ints = {name: np.array(sections[name], dtype=int) for name in _INT_ARRAYS}
        reals = {name: np.array(sections[name], dtype=float) for name in _REAL_ARRAYS}
        sp_coefficients = (
            np.array(sections[_SP_COEFFICIENTS], dtype=float)
            if _SP_COEFFICIENTS in sections
            else None
        )
    except ValueError as exc:
        raise ValueError(f"{fchk_path}: unreadable value: {exc}") from exc

    atomic_numbers = ints["Atomic numbers"]
    shell_types = ints["Shell types"]
    n_primitives = ints["Number of primitives per shell"]
    shell_atoms = ints["Shell to atom map"] - 1
    exponents = reals["Primitive exponents"]
    coefficients = reals["Contraction coefficients"]

    unsupported = sorted(set(shell_types.tolist()) - set(_SHELL_SIZE))
    if unsupported:
        raise ValueError(
            f"{fchk_path}: unsupported shell types {unsupported}; the PR "
            "calculation supports only s, p, sp, and Cartesian (6-component) d "
            "shells, as in 6-31G(d,p)"
        )
    if -1 in shell_types and sp_coefficients is None:
        raise ValueError(f"{fchk_path}: {_SP_COEFFICIENTS!r} not found")

    n_atoms = len(atomic_numbers)
    mo_values = reals["Alpha MO coefficients"]
    if (
        n_atoms == 0
        or reals["Current cartesian coordinates"].size != 3 * n_atoms
        or not len(shell_types) == len(n_primitives) == len(shell_atoms)
        or np.any((shell_atoms < 0) | (shell_atoms >= n_atoms))
        or not int(n_primitives.sum()) == len(exponents) == len(coefficients)
        or sum(_SHELL_SIZE[t] for t in shell_types.tolist()) != n_basis
        or mo_values.size == 0
        or mo_values.size % n_basis
    ):
        raise ValueError(f"{fchk_path}: inconsistent section sizes")

    shells: list[Shell] = []
    start = 0
    offset = 0
    for shell_type, n_prim, atom in zip(
        shell_types.tolist(), n_primitives.tolist(), shell_atoms.tolist()
    ):
        prim = slice(start, start + n_prim)
        if shell_type == -1 and sp_coefficients is not None:
            shells.append(Shell(atom, 0, offset, exponents[prim], coefficients[prim]))
            shells.append(
                Shell(atom, 1, offset + 1, exponents[prim], sp_coefficients[prim])
            )
        else:
            shells.append(
                Shell(atom, shell_type, offset, exponents[prim], coefficients[prim])
            )
        start += n_prim
        offset += _SHELL_SIZE[shell_type]

    return FchkData(
        atomic_numbers=atomic_numbers,
        coords_bohr=reals["Current cartesian coordinates"].reshape(-1, 3),
        n_alpha=n_alpha,
        shells=shells,
        mo_coefficients=mo_values.reshape(-1, n_basis),
    )
