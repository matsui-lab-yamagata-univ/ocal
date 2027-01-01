"""
ocal: single-molecule orbital tail fraction (OTF) and participation ratio (PR) calculator.

Reports the orbital tail fraction (OTF) and the participation ratio
``PR(Å³)``, together with the supplementary PR per molecular volume
``PR(Å³) / V_vdW(Å³)``, where ``V_vdW`` is the all-atom vdW-sphere
union volume. The PR is integrated on an atom-centered grid from the
orbitals in the fchk file, while the OTF is computed from cube files, so a
lone cube input yields the OTF but no PR.

Assumes a neutral closed-shell molecule (charge/spin fixed to ``0 1``).
Input charge/spin information in structure files is ignored.
Gaussian functional/basis is fixed to B3LYP/6-31G(d,p) for comparability
with previous results; only ``Ocal._create_gjf(method=...)`` may override.

Cube inputs must be Gaussian cubegen MO cubes with a Bohr-unit,
orthogonal grid. Å-unit and non-orthogonal grids are rejected.
"""
from __future__ import annotations

import argparse
import functools
import os
import subprocess
from datetime import datetime
from pathlib import Path
from time import time
from typing import NamedTuple

from . import __date__, __version__
from .utils.cube_reader import calc_cube_metrics as _calc_cube_metrics
from .utils.fchk_reader import FchkData, read_fchk
from .utils.gaus_log_reader import check_normal_termination as _check_normal_termination
from .utils.gjf_maker import GjfMaker
from .utils.participation_ratio import calc_participation_ratios
from .utils.structure_reader import read_structure

print = functools.partial(print, flush=True)

# To make results comparable to previous results, the functional and basis set are fixed.
_METHOD = "B3LYP/6-31G(d,p)"
# Grid spacing (Å) for integrating the vdW union volume V; fixed (not
# user-configurable) so V and the supplementary PR/V stay comparable across runs.
_VDW_GRID_SPACING = 0.2
_ORBITALS = ("NLUMO", "LUMO", "HOMO", "NHOMO")
_STRUCTURE_SUFFIXES = {".gjf", ".com", ".xyz", ".mol", ".mol2", ".cif"}
_SUPPORTED_SUFFIXES = _STRUCTURE_SUFFIXES | {".fchk", ".cube"}
# Deviations of the total probability from 1 above which a warning is printed.
# Even a proper cubegen -3 grid deviates by up to ~0.003 when heavy atoms such
# as Se are present, so the cube tolerance must stay above that.
_CUBE_NORM_TOLERANCE = 0.005
_ATOMIC_NORM_TOLERANCE = 0.001


class OrbitalMetrics(NamedTuple):
    """OTF, PR, and related results for one orbital."""

    #: Orbital tail fraction.
    otf: float
    #: Participation ratio in Å³, or ``None`` for cube input.
    pr_ang3: float | None
    #: Participation ratio divided by the vdW union volume (dimensionless),
    #: or ``None`` for cube input.
    pr_over_volume: float | None
    #: vdW union volume of the molecule in Å³.
    vdw_volume_ang3: float
    #: Sum of the normalized density over the cube grid (should be ~1).
    norm_cube: float
    #: Norm of the orbital on the PR grid (should be ~1), or ``None`` for
    #: cube input.
    norm_atomic: float | None


def main() -> None:
    """
    Run the ocal CLI: compute OTF and PR for one molecule from a structure, fchk, or cube.
    """
    parser, args = parse_args()

    title = f" ocal {__version__} ({__date__}) by Matsui Lab. "
    print("-" * len(title))
    print(title)
    print("-" * len(title))
    print()

    suffix = Path(args.file).suffix.lower()
    if suffix not in _SUPPORTED_SUFFIXES:
        parser.error(
            f"unsupported file extension {Path(args.file).suffix!r}; "
            "expected .gjf, .com, .xyz, .mol, .mol2, .cif, .fchk, or .cube"
        )

    if suffix in {".fchk", ".cube"}:
        if not args.skip_gaussian:
            parser.error(
                "-s/--skip-gaussian is required when input is .fchk or .cube"
            )
    elif args.skip_gaussian:
        parser.error(
            "-s/--skip-gaussian is only valid for .fchk or .cube input"
        )

    print(f"Input File Name: {args.file}")
    Ocal.print_timestamp()
    print()
    start_time = time()

    ocal = Ocal(
        file=args.file,
        cpu=args.cpu,
        mem=args.mem,
    )

    if ocal.suffix in _STRUCTURE_SUFFIXES:
        ocal.create_gjf()
        ocal.run_gaussian()
        ocal.create_fchk()
        ocal.create_cube()
        results = ocal.calc_otf_pr()
    elif ocal.suffix == ".fchk":
        ocal.create_cube()
        results = ocal.calc_otf_pr()
    else:
        results = ocal.calc_otf_pr()

    print()
    _print_results(results, debug=args.debug)
    _print_norm_warnings(results, cube_input=ocal.suffix == ".cube")
    print()

    Ocal.print_timestamp()
    _print_elapsed(time() - start_time)


def _print_results(results: dict[str, OrbitalMetrics], debug: bool = False) -> None:
    """
    Print the result table.

    Parameters
    ----------
    results : dict[str, OrbitalMetrics]
        Mapping of orbital label to its metrics.
    debug : bool
        If ``True``, add the ``norm_cube`` and ``norm_atomic`` columns.
    """
    header = (
        f" {'orbital':<10} {'OTF':>14} {'PR(Å³)':>12} {'PR/V':>14} {'V(Å³)':>12}"
    )
    if debug:
        header += f" {'norm_cube':>14} {'norm_atomic':>14}"
    rule = "-" * (len(header) + 1)

    print(rule)
    print(header)
    print(rule)
    for label, m in results.items():
        row = (
            f" {label:<10} {m.otf:>14.10f} "
            f"{_format_optional(m.pr_ang3, 12, 6)} "
            f"{_format_optional(m.pr_over_volume, 14, 10)} {m.vdw_volume_ang3:>12.6f}"
        )
        if debug:
            row += f" {m.norm_cube:>14.10f} {_format_optional(m.norm_atomic, 14, 10)}"
        print(row)
    print(rule)


def _print_norm_warnings(
    results: dict[str, OrbitalMetrics], cube_input: bool = False
) -> None:
    """
    Warn about orbitals whose total probability is not close to 1.

    The advice never suggests changing the grid, because OTF values are
    comparable only when they are computed with the same grid setting.

    Parameters
    ----------
    results : dict[str, OrbitalMetrics]
        Mapping of orbital label to its metrics.
    cube_input : bool
        ``True`` if the cube file was given by the user rather than
        generated by ocal with the standard grid.
    """
    # "not (... <= tolerance)" also catches NaN.
    cube = [
        f"{label} {m.norm_cube:.4f}"
        for label, m in results.items()
        if not abs(m.norm_cube - 1.0) <= _CUBE_NORM_TOLERANCE
    ]
    atomic = [
        f"{label} {m.norm_atomic:.4f}"
        for label, m in results.items()
        if m.norm_atomic is not None
        and not abs(m.norm_atomic - 1.0) <= _ATOMIC_NORM_TOLERANCE
    ]
    if cube:
        if cube_input:
            cause = "This cube may not have been made with the standard grid."
            advice = (
                "Recompute from the fchk file with the standard grid: "
                "ocal xxx.fchk -s"
            )
        else:
            cause = "The standard cube grid may not be sufficient for these orbitals."
            advice = (
                "Run ocal again. If this remains, do not change the grid; "
                "compare this OTF with caution."
            )
        print(f"Warning: OTF may be inaccurate. {cause}")
        print(
            "         Total probability on the cube grid (should be 1): "
            + ", ".join(cube)
        )
        print(f"         {advice}")
    if atomic:
        print(
            "Warning: PR may be inaccurate. "
            "The fchk file may be damaged or unsupported."
        )
        print(
            "         Total probability on the PR grid (should be 1): "
            + ", ".join(atomic)
        )
        print("         Recreate the fchk file with formchk and run ocal again.")


def _format_optional(value: float | None, width: int, digits: int) -> str:
    """
    Format a table value, or ``N/A`` when it is not available.

    Parameters
    ----------
    value : float | None
        Value to format.
    width : int
        Field width.
    digits : int
        Number of decimal places.

    Returns
    -------
    str
        Right-aligned text of the given width.
    """
    return f"{'N/A':>{width}}" if value is None else f"{value:>{width}.{digits}f}"


def parse_args() -> tuple[argparse.ArgumentParser, argparse.Namespace]:
    """
    Parse command-line arguments.

    Returns
    -------
    tuple[argparse.ArgumentParser, argparse.Namespace]
        The parser (for ``parser.error``) and parsed arguments.
    """
    parser = argparse.ArgumentParser(
        prog="ocal",
        description=(
            "Calculate orbital tail fraction (OTF) and participation ratio "
            "(PR) for a single molecule. "
            "Charge/spin are fixed to 0 1 (neutral singlet)."
        ),
    )
    parser.add_argument(
        "file",
        help=(
            "input file (.gjf/.com/.xyz/.mol/.mol2/.cif/.fchk/.cube); "
            ".cube must be a Gaussian cubegen MO cube with a Bohr-unit, "
            "orthogonal grid; Å-unit and non-orthogonal grids are rejected. "
            "PR is not available for .cube input"
        ),
        type=str,
    )
    parser.add_argument("-c", "--cpu", help="setting the number of cpu (default is 4)", type=int, default=4)
    parser.add_argument(
        "-m", "--mem",
        help="setting the number of memory (GB) (default is 10 GB)",
        type=int,
        default=10,
    )
    parser.add_argument(
        "-s", "--skip-gaussian",
        action="store_true",
        help="skip Gaussian calculation (required when input is .fchk or .cube)",
    )

    parser.add_argument(
        "--debug",
        action="store_true",
        help="also show norm_cube and norm_atomic in the result table",
    )
    args = parser.parse_args()
    return parser, args


def _print_elapsed(elapsed_time: float) -> None:
    """
    Print elapsed time in a human-readable form (mcal-style, simplified).

    Parameters
    ----------
    elapsed_time : float
        Elapsed seconds.
    """
    elapsed_time_h = int(elapsed_time // 3600)
    elapsed_time_min = int((elapsed_time - elapsed_time_h * 3600) // 60)
    elapsed_time_sec = int(
        elapsed_time - elapsed_time_h * 3600 - elapsed_time_min * 60
    )
    elapsed_time_ms = (
        elapsed_time
        - elapsed_time_h * 3600
        - elapsed_time_min * 60
        - elapsed_time_sec
    ) * 1000
    if elapsed_time < 1:
        print(f"Elapsed Time: {elapsed_time_ms:.0f} ms")
    elif elapsed_time < 60:
        print(f"Elapsed Time: {elapsed_time_sec} sec")
    elif elapsed_time < 3600:
        print(f"Elapsed Time: {elapsed_time_min} min {elapsed_time_sec} sec")
    else:
        print(
            f"Elapsed Time: {elapsed_time_h} h "
            f"{elapsed_time_min} min {elapsed_time_sec} sec"
        )


def _gaussian_env(base_path: Path) -> dict[str, str]:
    """
    Build environment dict with GAUSS_SCRDIR and GAUSS_ARCDIR.

    Parameters
    ----------
    base_path : Path
        Base path without extension. The parent directory is used
        for both ``GAUSS_SCRDIR`` and ``GAUSS_ARCDIR``.

    Returns
    -------
    dict[str, str]
        Copy of the current environment with Gaussian directories set.
    """
    work_dir = str(base_path.parent)
    env = os.environ.copy()
    env["GAUSS_SCRDIR"] = work_dir
    env["GAUSS_ARCDIR"] = work_dir
    return env


_LOG_SUFFIXES = (".log", ".out")


def _find_gaussian_log(base_path: Path) -> Path | None:
    """
    Locate the Gaussian output file for a job.

    Gaussian on Linux writes ``{base}.log`` while the Windows build writes
    ``{base}.out``; both are searched.

    Parameters
    ----------
    base_path : Path
        Job base path without extension.

    Returns
    -------
    Path | None
        The first existing log path among ``.log`` and ``.out``, or ``None``
        if neither exists.
    """
    for suffix in _LOG_SUFFIXES:
        candidate = Path(f"{base_path}{suffix}")
        if candidate.is_file():
            return candidate
    return None


def _frontier_mo_indices(data: FchkData) -> dict[str, int]:
    """
    Return the 1-based MO indices of the four frontier orbitals.

    Parameters
    ----------
    data : FchkData
        Parsed fchk data.

    Returns
    -------
    dict[str, int]
        Mapping of orbital label to MO index, in the order of ``_ORBITALS``.
    """
    na = data.n_alpha
    return dict(zip(_ORBITALS, (na + 2, na + 1, na, na - 1)))


class Ocal:
    """
    Calculate orbital tail fraction (OTF) and participation ratio (PR) for a single molecule.

    Charge and spin multiplicity are fixed to ``0 1`` (neutral singlet).
    Structure-file inputs always run Opt=Tight at B3LYP/6-31G(d,p).
    """

    def __init__(
        self,
        file: str,
        cpu: int = 4,
        mem: int = 10,
    ) -> None:
        """
        Initialize Ocal for one input file.

        Parameters
        ----------
        file : str
            Path to the input file.
        cpu : int
            Number of CPUs for Gaussian / cubegen (default 4).
        mem : int
            Memory in GB for Gaussian (default 10).

        Raises
        ------
        ValueError
            If the file suffix is not supported.
        """
        self.file = Path(file).resolve()
        self.suffix = self.file.suffix.lower()
        self.base_path = self.file.with_suffix("")
        self.cpu = cpu
        self.mem = mem
        self.gau_com = "g16"

        if self.suffix not in _SUPPORTED_SUFFIXES:
            raise ValueError(
                f"unsupported file extension {self.file.suffix!r}; "
                "expected .gjf, .com, .xyz, .mol, .mol2, .cif, .fchk, or .cube"
            )

        # Avoid overwriting input .gjf/.com when export_gjf writes {stem}.gjf
        if self.suffix in {".gjf", ".com"}:
            self.work_base = self.file.parent / f"{self.file.stem}_ocal"
        else:
            self.work_base = self.base_path

    @staticmethod
    def check_normal_termination(log_file: str) -> bool:
        """
        Check whether a Gaussian log ended with normal termination.

        Parameters
        ----------
        log_file : str
            Path to the Gaussian log file.

        Returns
        -------
        bool
            True if the calculation terminated normally.
        """
        return _check_normal_termination(log_file)

    @staticmethod
    def print_timestamp() -> None:
        """Print timestamp."""
        month = {
            1: "Jan", 2: "Feb", 3: "Mar", 4: "Apr", 5: "May", 6: "Jun",
            7: "Jul", 8: "Aug", 9: "Sep", 10: "Oct", 11: "Nov", 12: "Dec",
        }
        dt_now = datetime.now()
        print(
            f"Timestamp: {dt_now.strftime('%a')} {month[dt_now.month]} "
            f"{dt_now.strftime('%d %H:%M:%S %Y')}"
        )

    def create_gjf(self) -> None:
        """
        Read the structure file and write a Gaussian input (``.gjf``).
        """
        symbols, coordinates = read_structure(self.file)
        self._create_gjf(symbols, coordinates)

    def _create_gjf(
        self,
        symbols: list[str],
        coordinates: list[tuple[float, float, float]],
        method: str = _METHOD,
    ) -> None:
        """
        Build and export a Gaussian gjf via GjfMaker.

        Parameters
        ----------
        symbols : list[str]
            Atomic symbols.
        coordinates : list[tuple[float, float, float]]
            Cartesian coordinates in Angstrom.
        method : str
            Functional/basis string (default ``B3LYP/6-31G(d,p)``).
            Kept as an argument for future extension; not exposed on the CLI.
        """
        gjf_maker = GjfMaker()
        gjf_maker.set_resource(self.cpu, self.mem)
        gjf_maker.create_chk_file()
        gjf_maker.opt(tight=True)
        gjf_maker.set_function(method)
        gjf_maker.set_symbols(symbols)
        gjf_maker.set_coordinates(coordinates)
        gjf_maker.set_charge_spin(0, 1)
        gjf_maker.set_title(self.work_base.name)
        gjf_maker.export_gjf(
            file_name=self.work_base.name,
            save_dir=str(self.work_base.parent),
            chk_rwf_name=str(self.work_base),
        )
        print(f"Created: {self.work_base}.gjf")

    def run_gaussian(self, gau_com: str = "g16") -> None:
        """
        Run Gaussian on the generated gjf.

        The subprocess runs with ``cwd`` set to the work directory and a
        relative gjf filename so Windows Gaussian does not concatenate an
        absolute path onto the current directory.

        Parameters
        ----------
        gau_com : str
            Gaussian executable name (default ``g16``). Stored on the instance
            as ``gau_com`` for future CLI extension (e.g. g09).

        Raises
        ------
        RuntimeError
            If the subprocess fails, no ``.log``/``.out`` is found, or the
            log does not show normal termination.
        """
        self.gau_com = gau_com
        work_dir = self.work_base.parent
        gjf_name = f"{self.work_base.name}.gjf"
        command = [gau_com, gjf_name]
        print(f"> {' '.join(command)}")
        try:
            res = subprocess.run(
                command,
                cwd=work_dir,
                env=_gaussian_env(self.work_base),
            )
        except FileNotFoundError as exc:
            raise RuntimeError(f"Failed to execute {' '.join(command)}: {exc}") from exc
        if res.returncode:
            raise RuntimeError(
                f"Failed to execute {' '.join(command)} (returncode={res.returncode})"
            )
        log_path = _find_gaussian_log(self.work_base)
        if log_path is None:
            candidates = ", ".join(f"{self.work_base}{s}" for s in _LOG_SUFFIXES)
            raise RuntimeError(
                f"Gaussian output not found (looked for: {candidates})"
            )
        if not self.check_normal_termination(str(log_path)):
            raise RuntimeError(
                f"Gaussian did not terminate normally: {log_path}"
            )
        print("Gaussian calculation completed")
        print(f" {log_path}")

    def create_fchk(self) -> None:
        """
        Convert the checkpoint file to a formatted checkpoint via formchk.

        Raises
        ------
        RuntimeError
            If formchk fails.
        """
        work_dir = self.work_base.parent
        chk_name = f"{self.work_base.name}.chk"
        fchk_name = f"{self.work_base.name}.fchk"
        command = ["formchk", chk_name, fchk_name]
        print(f"> {' '.join(command)}")
        try:
            res = subprocess.run(
                command,
                cwd=work_dir,
                env=_gaussian_env(self.work_base),
            )
        except FileNotFoundError as exc:
            raise RuntimeError(f"Failed to execute {' '.join(command)}: {exc}") from exc
        if res.returncode:
            raise RuntimeError(
                f"Failed to execute {' '.join(command)} (returncode={res.returncode})"
            )
        print(f"Created: {self.work_base}.fchk")

    def _fchk_path(self) -> Path:
        """
        Return the fchk file holding the orbitals of this job.

        Returns
        -------
        Path
            The input file for ``.fchk`` input, else the generated fchk.
        """
        if self.suffix == ".fchk":
            return self.file
        return Path(f"{self.work_base}.fchk")

    def create_cube(self) -> None:
        """
        Generate NLUMO/LUMO/HOMO/NHOMO cube files with cubegen.

        MO indices are derived from the number of alpha electrons ``na`` in
        the fchk: NLUMO=na+2, LUMO=na+1, HOMO=na, NHOMO=na-1.

        Raises
        ------
        ValueError
            If the fchk cannot be used for the PR calculation.
        RuntimeError
            If cubegen fails for any orbital.
        """
        fchk_src = self._fchk_path()
        # Parsing the whole fchk here reports an unsupported basis set
        # before any cube file is generated.
        mo_indices = _frontier_mo_indices(read_fchk(fchk_src))

        work_dir = self.work_base.parent
        fchk_name = fchk_src.name
        for orb in _ORBITALS:
            cube_name = f"{self.work_base.name}_{orb}.cube"
            command = [
                "cubegen",
                str(self.cpu),
                f"MO={mo_indices[orb]}",
                fchk_name,
                cube_name,
                "-3",
                "h",
            ]
            print(f"> {' '.join(command)}")
            try:
                res = subprocess.run(
                    command,
                    cwd=work_dir,
                    env=_gaussian_env(self.work_base),
                )
            except FileNotFoundError as exc:
                raise RuntimeError(
                    f"Failed to execute {' '.join(command)}: {exc}"
                ) from exc
            if res.returncode:
                raise RuntimeError(
                    f"Failed to execute {' '.join(command)} "
                    f"(returncode={res.returncode})"
                )
            print(f"Created: {self.work_base}_{orb}.cube")

    def calc_otf_pr(self) -> dict[str, OrbitalMetrics]:
        """
        Compute OTF, PR, and related quantities for the target orbital(s).

        The OTF comes from the cube files and the PR from the fchk file. For
        cube input there is no fchk, so the PR fields are ``None``.

        For the four-orbital path, the vdW union volume from the first
        orbital is reused for the remaining three (same molecule).

        Returns
        -------
        dict[str, OrbitalMetrics]
            Mapping of orbital label (or cube stem) to its metrics.
        """
        results: dict[str, OrbitalMetrics] = {}
        if self.suffix == ".cube":
            cube = _calc_cube_metrics(self.file, spacing=_VDW_GRID_SPACING)
            results[self.file.stem] = OrbitalMetrics(
                otf=cube.otf,
                pr_ang3=None,
                pr_over_volume=None,
                vdw_volume_ang3=cube.vdw_volume_ang3,
                norm_cube=cube.density_sum,
                norm_atomic=None,
            )
            return results

        data = read_fchk(self._fchk_path())
        mo_indices = _frontier_mo_indices(data)
        ratios = calc_participation_ratios(data, list(mo_indices.values()))

        shared_volume: float | None = None
        for orb, ratio in zip(mo_indices, ratios):
            cube_path = Path(f"{self.work_base}_{orb}.cube")
            cube = _calc_cube_metrics(
                cube_path,
                spacing=_VDW_GRID_SPACING,
                vdw_volume_ang3=shared_volume,
            )
            shared_volume = cube.vdw_volume_ang3
            results[orb] = OrbitalMetrics(
                otf=cube.otf,
                pr_ang3=ratio.pr_ang3,
                pr_over_volume=ratio.pr_ang3 / cube.vdw_volume_ang3,
                vdw_volume_ang3=cube.vdw_volume_ang3,
                norm_cube=cube.density_sum,
                norm_atomic=ratio.norm,
            )
        return results


if __name__ == "__main__":
    main()
