# ocal: Program for the calculation of orbital tail fraction (OTF) and participation ratio (PR) for organic semiconductor molecules
[![Python](https://img.shields.io/badge/python-3.11%20or%20newer-blue)](https://www.python.org)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/licenses/MIT)
[![PyPI](https://img.shields.io/pypi/v/yu-ocal)](https://pypi.org/project/yu-ocal/)
[![docs](https://img.shields.io/badge/docs-here-11419572)](https://matsui-lab-yamagata-univ.github.io/ocal/)

English / [日本語](https://github.com/matsui-lab-yamagata-univ/ocal/blob/main/README_ja.md)

# Overview
`ocal` is a tool for calculating the orbital tail fraction (OTF) and the participation ratio (PR) of a single molecule. Starting from a molecular or crystal structure file, it generates a Gaussian input, runs a geometry optimization, converts the checkpoint file, and generates molecular-orbital cube files for the four frontier orbitals (NLUMO, LUMO, HOMO, NHOMO). It then computes the OTF and the PR for each orbital, as well as PR/V (PR divided by the molecular volume `V`).

The OTF quantifies how much of a molecular orbital spills out of the molecular van der Waals volume, i.e. how much of it is available for intermolecular overlap. PR has the dimension of volume and expresses the volume the orbital effectively occupies, i.e. how widely the orbital is delocalized. `ocal` also reports the dimensionless PR/V, obtained by dividing PR by the molecular volume `V`.

<p align="center">
  <img src="https://raw.githubusercontent.com/matsui-lab-yamagata-univ/ocal/main/assets/OTF.gif" alt="Orbital tail fraction (OTF) illustration" width="400">
</p>

## Definitions
The OTF is the integral of the squared absolute value of the wavefunction over the region **outside** the van der Waals radii of the atoms:

```math
\mathrm{OTF} = \int_{\text{out of vdW}} |\psi(\mathbf{r})|^2 \, d\mathbf{r}
```

The participation ratio PR (in Å³) and PR/V are defined as

```math
\mathrm{PR} = \frac{1}{\int |\psi(\mathbf{r})|^4 \, d\mathbf{r}},
\qquad
\mathrm{PR/V} = \frac{\mathrm{PR}}{V}
```

where

- `ψ` is the normalized molecular orbital ($`\int |\psi(\mathbf{r})|^2 \, d\mathbf{r} = 1`$),
- `V_vdW` is the union of the van der Waals spheres of all atoms (a point lies outside it when its distance to every atom exceeds that atom's van der Waals radius), and
- `V` is the volume of `V_vdW`.

The OTF is integrated on the uniform grid of the `cubegen` cube files. The PR is integrated on an **atom-centered grid** from the orbitals in the fchk file, because `|ψ|⁴` has sharp peaks near the nuclei that a uniform grid does not resolve:

```math
\mathrm{PR} = \frac{1}{\sum_g w_g \, |\psi(\mathbf{r}_g)|^4}
```

| Item | Setting |
|------|---------|
| Radial grid | Treutler–Ahlrichs M4; 50 (H, He), 75 (Li–Ne), 80 (Na–Ar), 90 (K–Kr) points |
| Angular grid | Lebedev; 302 (H–Ne) or 434 (Na–Kr) points, no pruning |
| Partitioning | Becke, with Treutler's adjustment based on Bragg radii |

These settings are the same as those of PySCF's numerical integration grid (`level=3`, `prune=None`).

# Requirements
* Python 3.11 or newer
* NumPy 2.0.2 or newer
* Pandas 2.3.3 or newer
* SciPy 1.15.0 or newer

## Quantum Chemistry Calculation Tools
The following is required:
* Gaussian 16 (the `g16`, `formchk`, and `cubegen` executables must be on `$PATH`)

# Important notice
* The path of the Gaussian executable must be set. `ocal` invokes `g16`, `formchk`, and `cubegen` as subprocesses.
* The molecule is always treated as a **neutral closed-shell singlet**. Charge and spin multiplicity are fixed to `0 1`; any charge/spin information contained in the input file is ignored.
* The functional and basis set are fixed to **B3LYP/6-31G(d,p)** so that OTF and PR values remain comparable with previously published results. This is not exposed as a command-line option.
* The molecular volume `V` used for PR/V is always integrated on a cubic grid with a fixed spacing of **0.2 Å**, so that PR/V values remain comparable as well. This is not exposed as a command-line option either.
* The supported elements are **H–Ca and Ga–Kr**. Sc–Zn are currently not supported, because 6-31G(d,p) includes f functions for these elements and validation on molecules with f functions is insufficient. The PR calculation handles only s, p, and Cartesian (6-component) d functions. An `.fchk` file with other basis functions or elements is rejected.
* PR and PR/V values differ from those of version 0.3.0 and earlier, which integrated the PR on the cube grid. The difference depends on the orbital and the version: for molecules containing S or Se, a difference of about 3% was found for 0.3.0, and differences can exceed 20% for 0.2.1, which used `cubegen -2`. OTF and `V` are unchanged from 0.3.0.
* Structure-file inputs are always geometry-optimized with `Opt=Tight` before the cube files are generated.

# Installation
`ocal` is distributed on PyPI under the name **`yu-ocal`** (the import name and the command name are both `ocal`).

```bash
pip install yu-ocal
```

NumPy, Pandas, and SciPy are installed automatically. Gaussian 16 is **not** included and must be installed separately.

## Verify Installation

After installation, you can verify by running:

```bash
ocal --help
```

# ocal Usage Manual

## Basic Usage

```bash
ocal <filename> [options]
```

### Required Arguments

- `filename`: Path to the input file.

`ocal` accepts three classes of input and enters the pipeline at the corresponding stage:

| Input | Extensions | Pipeline stages executed |
|-------|------------|--------------------------|
| Structure file | `.gjf`, `.com`, `.xyz`, `.mol`, `.mol2`, `.cif` | gjf generation → Gaussian (Opt=Tight) → formchk → cubegen → OTF, PR |
| Formatted checkpoint | `.fchk` | cubegen → OTF, PR |
| Cube file | `.cube` | OTF only (no PR) |

For `.fchk` and `.cube` input, `-s, --skip-gaussian` is **required**; conversely it is rejected for structure-file input.

> **Note:** A `.cube` input must be a Gaussian `cubegen` MO cube with a Bohr-unit (positive voxel counts), orthogonal grid. Å-unit grids, non-orthogonal grids, and cubes whose number of voxel values does not match the header are rejected.

> **Note:** The PR cannot be computed from a `.cube` input, because the cube file does not contain the MO coefficients. `PR(Å³)` and `PR/V` are shown as `N/A`; use the `.fchk` file to obtain them.

> **Note:** For a `.cif` input, only the **first unique molecule** is used. If the cell contains more than one unique molecule (`Z' > 1`), a message is printed to that effect.

### Basic Examples

```bash
# Full run from a molecular structure
ocal xxx.xyz

# Start from an existing Gaussian formatted checkpoint file
ocal xxx.fchk -s

# Compute the OTF for a single cube file that already exists
ocal xxx_HOMO.cube -s
```

## Options

### Calculation Settings

#### `-c, --cpu <number>`
Specify the number of CPUs used by Gaussian and `cubegen`.
- **Default**: `4`
- **Example**: `ocal xxx.xyz -c 8`

#### `-m, --mem <memory>`
Specify the amount of memory in GB used by Gaussian.
- **Default**: `10`
- **Example**: `ocal xxx.xyz -m 16`

### Calculation Control

#### `-s, --skip-gaussian`
Skip the Gaussian calculation and reuse existing results. Required when the input is `.fchk` or `.cube`, and invalid for any other input type.
- **Default**: off
- **Example**: `ocal xxx.fchk -s`

### Debugging

#### `--debug`
Add the `norm_cube` and `norm_atomic` columns to the result table to check integration accuracy.
- **Default**: off
- **Example**: `ocal xxx.fchk -s --debug`

## Practical Usage Examples

### Basic Calculations
```bash
# Default run (Gaussian 16, B3LYP/6-31G(d,p), Opt=Tight)
ocal xxx.xyz

# Use 8 CPUs and 16 GB memory
ocal xxx.mol -c 8 -m 16

# Take the first unique molecule out of a crystal structure
ocal xxx.cif
```

### Reusing Results
```bash
# Re-generate the cube files from an existing fchk and recompute OTF and PR
ocal xxx.fchk -s

# Recompute the OTF from a single existing cube file
ocal xxx_LUMO.cube -s
```

## Output

### Standard Output
`ocal` prints the input file name, timestamps, and every external command it runs, followed by a table of results:

```
--------------------------------------------------------------------
 orbital               OTF       PR(Å³)           PR/V        V(Å³)
--------------------------------------------------------------------
 NLUMO        0.0276205399    47.367101   0.1736330669   272.800000
 LUMO         0.0271919243    46.614143   0.1708729568   272.800000
 HOMO         0.0239657755    42.188394   0.1546495367   272.800000
 NHOMO        0.0258890899    49.304041   0.1807332882   272.800000
--------------------------------------------------------------------
```

- **`OTF`**: the orbital tail fraction, i.e. the sum of the normalized probability density over voxels whose distance to every atom exceeds that atom's van der Waals radius.
- **`PR(Å³)`**: the participation ratio itself, i.e. the volume the orbital effectively occupies.
- **`PR/V`**: the participation ratio divided by the molecular volume (dimensionless).
- **`V(Å³)`**: the union volume of the van der Waals spheres of all atoms, integrated on a cubic grid with a fixed spacing of 0.2 Å. In the four-orbital run the volume computed for the first orbital is reused for the remaining three, since they describe the same molecule.

With `--debug`, two columns for checking are added:

- **`norm_cube`**: `∫|ψ|²` over the whole cube grid (a check for the OTF).
- **`norm_atomic`**: `∫|ψ|²` on the atom-centered grid used for the PR (a check for the PR).

Both should be close to `1.0`. A large deviation of `norm_cube` from 1 indicates that the cube grid may not capture the orbital sufficiently, and the resulting OTF may be inaccurate.

A warning is printed below the table, with or without `--debug`, when `norm_cube` deviates from 1 by more than 0.005 or `norm_atomic` by more than 0.001.

When the input is a single `.cube` file, the row is labelled with the cube file stem instead of an orbital name.

### Generated Files
All generated files are written next to the input file, sharing its base name:

```
<input dir>/
├── <NAME>.gjf          # Generated Gaussian input (Opt=Tight, B3LYP/6-31G(d,p))
├── <NAME>.log          # Gaussian output (.out on the Windows build)
├── <NAME>.chk          # Gaussian checkpoint file
├── <NAME>.fchk         # Formatted checkpoint file (formchk)
├── <NAME>_NLUMO.cube   # Molecular-orbital cube files (cubegen)
├── <NAME>_LUMO.cube
├── <NAME>_HOMO.cube
└── <NAME>_NHOMO.cube
```

#### Output file naming
For `.gjf` / `.com` input, the base name becomes `<NAME>_ocal` so that the input file is never overwritten. The cube files are named after the base name with the orbital appended: `<NAME>_NLUMO`, `<NAME>_LUMO`, `<NAME>_HOMO`, `<NAME>_NHOMO`.

The MO indices passed to `cubegen` are derived from the number of alpha electrons `na` in the fchk: NLUMO = `na+2`, LUMO = `na+1`, HOMO = `na`, NHOMO = `na-1`.

## Notes

1. **Calculation Time**: Almost all of the runtime is the Gaussian geometry optimization; it grows quickly with the number of atoms.
2. **Memory Usage**: Ensure sufficient memory for large molecules (`-m`).
3. **Gaussian Installation**: Gaussian 16 is required. `formchk` and `cubegen` ship with Gaussian and must also be callable.
4. **Cube Grid**: The cube files are generated with `cubegen`'s `-3` (medium, 6 points/Bohr) grid and header option `h`. They are used for the OTF only. Check `norm_cube` with `--debug` when in doubt about an OTF value.
5. **Molecular Volume**: `V` is a grid approximation of the union of van der Waals spheres; the grid spacing is fixed to 0.2 Å so that PR/V values can always be compared under the same conditions.

## Troubleshooting

### `Failed to execute g16 / formchk / cubegen` / `Gaussian did not terminate normally`
The executable was not found, or the Gaussian calculation did not terminate normally.

- **Executable not found**: Make sure the Gaussian environment is loaded (e.g. by sourcing the Gaussian profile script) so that `g16`, `formchk`, and `cubegen` are on `$PATH`.
- **Gaussian did not terminate normally**: For `g16`, this is typically an SCF convergence or geometry optimization failure. Check the `.log` (`.out` on Windows) file in the working directory, fix the underlying problem, and re-run. For `.gjf` / `.com` input, the log file is named `xxx_ocal.log`.

### `Å-unit cube grids ... are not supported` / `non-orthogonal grid vectors` / `expected N voxel values, got M`
The cube file is in an unsupported format (such as an Å-unit or non-orthogonal grid) or is truncated. Re-generate it with Gaussian's `cubegen` (e.g. by running `ocal xxx.fchk -s`).

### `unsupported shell types` / `no integration grid for atomic number`
The fchk file contains basis functions or elements that the PR calculation does not support. Use B3LYP/6-31G(d,p) with Cartesian d functions (the Gaussian default for this basis set) and the elements H–Ca and Ga–Kr. Sc–Zn are not supported, because 6-31G(d,p) includes f functions for them.

### `Warning: OTF may be inaccurate` / `Warning: PR may be inaccurate`
The total probability `∫|ψ|²` of the listed orbitals is not close to 1. The calculation is not stopped, and the values are still shown.

**Do not change the grid settings to remove the warning.** `ocal` always uses the same settings (`cubegen -3` for the OTF and a fixed atom-centered grid for the PR), so that values can be compared between molecules under the same conditions.

- **OTF, `.cube` input**: The cube file may have been made with a different grid. Run `ocal xxx.fchk -s` to recompute with the standard grid. This overwrites `xxx_NLUMO.cube`, `xxx_LUMO.cube`, `xxx_HOMO.cube`, and `xxx_NHOMO.cube` in the same directory.
- **OTF, `.fchk` or structure-file input**: Run `ocal` again, in case a cube file was damaged. If the warning remains, the standard grid is not sufficient for that orbital (e.g. because of heavy atoms or a very diffuse orbital). Keep the grid as it is, and compare that OTF with caution.
- **PR**: The fchk file may be damaged or unsupported. Recreate it with `formchk` and run `ocal` again.

### If a structure file cannot be read
Structure files come in various formats, and some may not be readable by ocal. Please try the following:

1. **Convert the format using another software**: Use software such as [Mercury](https://www.ccdc.cam.ac.uk/solutions/software/mercury/) or Open Babel to re-export the file, which may resolve the issue.
2. **Contact us**: If you send the unreadable file to us by email, we will work on adding support for it. Please contact us at the email address listed below.

> **Note:** For `.gjf` / `.com` input only the plain `symbol x y z` Cartesian format is supported. Atomic numbers instead of symbols, freeze flags, Z-matrices, and ONIOM layers are rejected.

# Authors
[Matsui Laboratory, Research Center for Organic Electronics (ROEL), Yamagata University](https://matsui-lab.yz.yamagata-u.ac.jp/index-e.html)  
Tomoharu Okada, Koki Ozawa, Hiroyuki Matsui  
Email: h-matsui[at]yz.yamagata-u.ac.jp  
Please replace [at] with @
