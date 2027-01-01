"""Tests for the fchk-based participation ratio."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from ocal.ocal import (
    Ocal,
    OrbitalMetrics,
    _print_norm_warnings,
    _print_results,
    main,
)
from ocal.utils.ao_evaluator import evaluate_orbitals
from ocal.utils.atomic_grid import iter_atomic_grid
from ocal.utils.cube_reader import a0
from ocal.utils.fchk_reader import FchkData, Shell, read_fchk
from ocal.utils.participation_ratio import calc_participation_ratios

ALPHA = 1.3


def _section(name: str, values: np.ndarray) -> str:
    """
    Format one array section of an fchk file.

    Parameters
    ----------
    name : str
        Section name.
    values : np.ndarray
        Integer or real values.

    Returns
    -------
    str
        Header line and data lines.
    """
    values = np.asarray(values).ravel()
    is_int = np.issubdtype(values.dtype, np.integer)
    per_line = 6 if is_int else 5
    text = [f"{v:12d}" if is_int else f"{v:16.8E}" for v in values.tolist()]
    lines = [f"{name:<40}   {'I' if is_int else 'R'}   N={len(values):12d}"]
    lines += ["".join(text[i : i + per_line]) for i in range(0, len(text), per_line)]
    return "\n".join(lines) + "\n"


def _write_fchk(path: Path, d_type: int = 2) -> None:
    """
    Write a small C–O fchk with s, sp, and d shells and four orthogonal MOs.

    Parameters
    ----------
    path : Path
        Output path.
    d_type : int
        Shell type of the d shell: 2 (Cartesian) or -2 (pure).
    """
    n_basis = 1 + 4 + 6 + 4
    mo = np.zeros((4, n_basis))
    mo[0, 0] = 1.0  # s on C
    mo[1, 3] = 1.0  # p_y on C
    mo[2, 8] = 1.0  # d_xy on C
    mo[3, 14] = 1.0  # p_z on O
    path.write_text(
        "test\nSP        RB3LYP    6-31G(d,p)\n"
        f"{'Number of alpha electrons':<40}   I     {2:12d}\n"
        f"{'Number of basis functions':<40}   I     {n_basis:12d}\n"
        + _section("Atomic numbers", np.array([6, 8]))
        + _section("Current cartesian coordinates", np.array([0, 0, 0, 0, 0, 2.3]))
        + _section("Shell types", np.array([0, -1, d_type, -1]))
        + _section("Number of primitives per shell", np.array([1, 1, 1, 1]))
        + _section("Shell to atom map", np.array([1, 1, 1, 2]))
        + _section("Primitive exponents", np.array([ALPHA] * 4))
        + _section("Contraction coefficients", np.ones(4))
        + _section("P(S=P) Contraction coefficients", np.array([0.0, 1.0, 0.0, 1.0]))
        + _section("Alpha MO coefficients", mo),
        encoding="utf-8",
    )


def _write_cube(path: Path, data: FchkData, mo_index: int) -> None:
    """
    Write a coarse cubegen-style MO cube.

    Parameters
    ----------
    path : Path
        Output path.
    data : FchkData
        Molecule and orbitals.
    mo_index : int
        1-based MO index.
    """
    n, step, origin = 30, 0.4, -5.8
    axis = origin + step * np.arange(n)
    points = np.stack(np.meshgrid(axis, axis, axis, indexing="ij"), -1).reshape(-1, 3)
    values = evaluate_orbitals(data, points, [mo_index])[:, 0]
    lines = ["test", "MO", f"{-len(data.atomic_numbers)} {origin} {origin} {origin} 1"]
    lines += [
        " ".join([str(n), *(str(step if i == j else 0.0) for j in range(3))])
        for i in range(3)
    ]
    lines += [
        f"{z} {float(z)} {r[0]} {r[1]} {r[2]}"
        for z, r in zip(data.atomic_numbers, data.coords_bohr)
    ]
    lines.append(f"1 {mo_index}")
    lines += [f"{v:.5E}" for v in values]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


@pytest.fixture
def fchk(tmp_path: Path) -> Path:
    """
    Provide the C–O test fchk.

    Parameters
    ----------
    tmp_path : Path
        Temporary directory.

    Returns
    -------
    Path
        Path to the fchk file.
    """
    path = tmp_path / "co.fchk"
    _write_fchk(path)
    return path


def test_pr_matches_analytic_values(fchk: Path) -> None:
    """Norms and PRs of s, p, and d Gaussians agree with the exact integrals."""
    results = calc_participation_ratios(read_fchk(fchk), [1, 2, 3, 4])
    fourth = (ALPHA / np.pi) ** 1.5 * np.array([1.0, 0.75, 0.5625, 0.75])
    assert [r.norm for r in results] == pytest.approx([1.0] * 4, abs=1e-5)
    assert [r.pr_ang3 for r in results] == pytest.approx(a0**3 / fourth, rel=1e-4)


def test_diagonal_d_normalization(fchk: Path) -> None:
    """The XX component is normalized individually."""
    data = read_fchk(fchk)
    mo = np.zeros((1, data.mo_coefficients.shape[1]))
    mo[0, 5] = 1.0
    (result,) = calc_participation_ratios(data._replace(mo_coefficients=mo), [1])
    fourth = (ALPHA / np.pi) ** 1.5 * 105 / 144
    assert result.norm == pytest.approx(1.0, abs=1e-5)
    assert result.pr_ang3 == pytest.approx(a0**3 / fourth, rel=1e-4)


def test_pr_is_not_renormalized(fchk: Path) -> None:
    """Scaling an orbital by c changes PR by exactly c**-4."""
    data = read_fchk(fchk)
    scaled = data._replace(mo_coefficients=data.mo_coefficients * 1.1)
    (base,) = calc_participation_ratios(data, [2])
    (result,) = calc_participation_ratios(scaled, [2])
    assert result.norm == pytest.approx(base.norm * 1.1**2)
    assert result.pr_ang3 == pytest.approx(base.pr_ang3 / 1.1**4)


def test_pr_is_invariant_to_rotation_and_translation() -> None:
    """Moving a molecule with a delocalized s/p orbital does not change PR."""
    coords = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 2.3], [2.0, 0.0, -1.2]])
    vectors = np.array([[0.2, 0.9, 0.4], [0.5, -0.6, 0.3], [0.1, 0.2, 0.3]])
    prs = []
    for matrix, shift in (
        (np.eye(3), np.zeros(3)),
        (Rotation.from_euler("xyz", [0.4, 1.1, -0.7]).as_matrix(), np.array([3.1, -2, 5])),
    ):
        shells = []
        mo = np.zeros((1, 12))
        for atom in range(3):
            exponent = np.array([40.0, 0.5])
            weight = np.array([0.4, 0.7])
            shells.append(Shell(atom, 0, 4 * atom, exponent, weight))
            shells.append(Shell(atom, 1, 4 * atom + 1, exponent, weight))
            mo[0, 4 * atom] = 0.2
            mo[0, 4 * atom + 1 : 4 * atom + 4] = matrix @ vectors[atom]
        data = FchkData(np.array([6, 16, 1]), coords @ matrix.T + shift, 1, shells, mo)
        prs.append(calc_participation_ratios(data, [1])[0].pr_ang3)
    assert prs[1] == pytest.approx(prs[0], rel=1e-4)


@pytest.mark.parametrize(
    ("z", "n_points"), [(1, 50 * 302), (6, 75 * 302), (16, 80 * 434), (34, 90 * 434)]
)
def test_grid_size(z: int, n_points: int) -> None:
    """
    No point is pruned from the grid of an element.

    Parameters
    ----------
    z : int
        Atomic number.
    n_points : int
        Expected number of points.
    """
    grid = list(iter_atomic_grid(np.array([z]), np.zeros((1, 3))))
    assert sum(len(weights) for _, weights in grid) == n_points


@pytest.mark.parametrize("z", [0, 53])
def test_unsupported_element(z: int) -> None:
    """
    Elements outside H–Kr are rejected.

    Parameters
    ----------
    z : int
        Atomic number.
    """
    with pytest.raises(ValueError, match="no integration grid"):
        next(iter_atomic_grid(np.array([z]), np.zeros((1, 3))))


def test_pure_d_shell_is_rejected(tmp_path: Path) -> None:
    """
    Pure d shells raise an error instead of giving a wrong PR.

    Parameters
    ----------
    tmp_path : Path
        Temporary directory.
    """
    path = tmp_path / "pure.fchk"
    _write_fchk(path, d_type=-2)
    with pytest.raises(ValueError, match="unsupported shell types"):
        read_fchk(path)


def test_truncated_fchk_is_rejected(fchk: Path) -> None:
    """
    An fchk cut off in the MO coefficients raises an error.

    Parameters
    ----------
    fchk : Path
        Test fchk.
    """
    lines = fchk.read_text(encoding="utf-8").splitlines(keepends=True)
    fchk.write_text("".join(lines[:-2]), encoding="utf-8")
    with pytest.raises(ValueError, match="Alpha MO coefficients"):
        read_fchk(fchk)


def test_mo_index_out_of_range(fchk: Path) -> None:
    """
    MO indices are 1-based, so 0 and n + 1 are rejected.

    Parameters
    ----------
    fchk : Path
        Test fchk.
    """
    for index in (0, 5):
        with pytest.raises(ValueError, match="out of range"):
            calc_participation_ratios(read_fchk(fchk), [index])


def test_fchk_pipeline(fchk: Path) -> None:
    """
    OTF comes from the cubes and PR from the fchk, matched by orbital.

    Parameters
    ----------
    fchk : Path
        Test fchk.
    """
    data = read_fchk(fchk)
    labels = {"NLUMO": 4, "LUMO": 3, "HOMO": 2, "NHOMO": 1}
    for label, index in labels.items():
        _write_cube(fchk.with_name(f"co_{label}.cube"), data, index)
    results = Ocal(str(fchk)).calc_otf_pr()
    assert list(results) == list(labels)
    for label, index in labels.items():
        (expected,) = calc_participation_ratios(data, [index])
        metrics = results[label]
        assert metrics.pr_ang3 == pytest.approx(expected.pr_ang3)
        assert metrics.pr_over_volume == pytest.approx(
            expected.pr_ang3 / metrics.vdw_volume_ang3
        )
        assert metrics.norm_atomic == pytest.approx(expected.norm)
        assert metrics.norm_cube == pytest.approx(1.0, abs=0.05)


def test_cube_input_reports_no_pr(
    fchk: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """
    A lone cube gives OTF and V, and N/A for the PR columns.

    Parameters
    ----------
    fchk : Path
        Test fchk.
    monkeypatch : pytest.MonkeyPatch
        Used to set the command line.
    capsys : pytest.CaptureFixture[str]
        Used to read the printed table.
    """
    cube = fchk.with_name("single.cube")
    _write_cube(cube, read_fchk(fchk), 2)
    monkeypatch.setattr("sys.argv", ["ocal", str(cube), "-s", "--debug"])
    main()
    row = next(
        line for line in capsys.readouterr().out.splitlines() if line.startswith(" single")
    )
    fields = row.split()
    assert [fields[2], fields[3], fields[6]] == ["N/A"] * 3
    assert float(fields[4]) > 0
    assert float(fields[5]) == pytest.approx(1.0, abs=0.05)


@pytest.mark.parametrize("debug", [False, True])
def test_norm_columns_only_in_debug(
    debug: bool, capsys: pytest.CaptureFixture[str]
) -> None:
    """
    The norm columns appear only with debug.

    Parameters
    ----------
    debug : bool
        Debug flag passed to the table printer.
    capsys : pytest.CaptureFixture[str]
        Used to read the printed table.
    """
    good = OrbitalMetrics(0.02, 0.15, 42.0, 280.0, 1.0009, 0.9991)
    _print_results({"HOMO": good}, debug=debug)
    out = capsys.readouterr().out
    assert ("norm_cube" in out) is debug
    assert ("norm_atomic" in out) is debug
    assert len({len(line) for line in out.splitlines() if line.startswith("-")}) == 1


def test_no_warning_within_tolerance(capsys: pytest.CaptureFixture[str]) -> None:
    """
    Norms within the tolerances, and a missing PR norm, print nothing.

    Parameters
    ----------
    capsys : pytest.CaptureFixture[str]
        Used to read the output.
    """
    _print_norm_warnings(
        {
            "HOMO": OrbitalMetrics(0.02, 0.15, 42.0, 280.0, 1.0049, 0.9991),
            "cube": OrbitalMetrics(0.02, None, None, 280.0, 0.9951, None),
        }
    )
    assert capsys.readouterr().out == ""


def test_warnings_list_only_affected_orbitals(
    capsys: pytest.CaptureFixture[str],
) -> None:
    """
    Each warning names the affected value and only the orbitals out of range.

    Parameters
    ----------
    capsys : pytest.CaptureFixture[str]
        Used to read the output.
    """
    _print_norm_warnings(
        {
            "NLUMO": OrbitalMetrics(0.02, 0.15, 42.0, 280.0, 0.9912, 1.0),
            "LUMO": OrbitalMetrics(0.02, 0.15, 42.0, 280.0, 1.0, 1.0),
            "HOMO": OrbitalMetrics(0.02, 0.15, 42.0, 280.0, 1.0, 0.995),
            "NHOMO": OrbitalMetrics(0.02, 0.15, 42.0, 280.0, 1.0066, float("nan")),
        }
    )
    assert capsys.readouterr().out.splitlines() == [
        "Warning: OTF may be inaccurate. "
        "The standard cube grid may not be sufficient for these orbitals.",
        "         Total probability on the cube grid (should be 1): "
        "NLUMO 0.9912, NHOMO 1.0066",
        "         Run ocal again. If this remains, do not change the grid; "
        "compare this OTF with caution.",
        "Warning: PR may be inaccurate. The fchk file may be damaged or unsupported.",
        "         Total probability on the PR grid (should be 1): HOMO 0.9950, NHOMO nan",
        "         Recreate the fchk file with formchk and run ocal again.",
    ]


def test_cube_input_warning_points_to_the_standard_grid(
    capsys: pytest.CaptureFixture[str],
) -> None:
    """
    For cube input the advice is to recompute from the fchk file.

    Parameters
    ----------
    capsys : pytest.CaptureFixture[str]
        Used to read the output.
    """
    results = {"x_HOMO": OrbitalMetrics(0.02, None, None, 280.0, 0.99, None)}
    _print_norm_warnings(results, cube_input=True)
    assert capsys.readouterr().out.splitlines() == [
        "Warning: OTF may be inaccurate. "
        "This cube may not have been made with the standard grid.",
        "         Total probability on the cube grid (should be 1): x_HOMO 0.9900",
        "         Recompute from the fchk file with the standard grid: ocal xxx.fchk -s",
    ]
