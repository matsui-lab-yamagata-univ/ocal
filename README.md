# ocal: Program for the calculation of orbital tail fraction (OTF) and participation ratio (PR) for organic semiconductor molecules
[![Python](https://img.shields.io/badge/python-3.11%20or%20newer-blue)](https://www.python.org)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/licenses/MIT)
[![PyPI](https://img.shields.io/pypi/v/yu-ocal)](https://pypi.org/project/yu-ocal/)
[![docs](https://img.shields.io/badge/docs-here-11419572)](https://matsui-lab-yamagata-univ.github.io/ocal/)

English / [日本語](https://github.com/matsui-lab-yamagata-univ/ocal/blob/main/README_ja.md)

# Overview
`ocal` is a tool for calculating the orbital tail fraction (OTF) and the participation ratio (PR) of a single molecule. Starting from a molecular or crystal structure file, it generates a Gaussian input, runs a geometry optimization, and converts the checkpoint file. It then computes the OTF and the PR of the four frontier orbitals (NLUMO, LUMO, HOMO, NHOMO) from the fchk file, as well as PR/V (PR divided by the molecular volume `V`). With `--cube`, cube files of the four orbitals are also generated for visualization.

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

Both are integrated from the orbitals in the fchk file, without renormalization.

### OTF integration
Rays are drawn from every atom, and the sections of each ray outside all van der Waals spheres are found analytically. Integration points are placed only on these sections, so the sphere surfaces are treated exactly along each ray:

```math
\mathrm{OTF} = \sum_g w_g \, |\psi(\mathbf{r}_g)|^2
```

| Item | Setting |
|------|---------|
| Ray directions | Lebedev; 2354 per atom |
| Points per section | 12 (Gauss–Legendre) |
| Outermost section | Mapped with a scale of 2 Bohr; points 40 Bohr or farther from the atom are dropped |
| Partitioning | Becke, same as for the PR |

The integration error is usually within 0.06% of the OTF value, and up to about 0.3% (checked on 78 molecules containing H, B, C, N, O, and S).

### PR integration
The PR is integrated on an **atom-centered grid**, because `|ψ|⁴` has sharp peaks near the nuclei that a uniform grid does not resolve:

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
* Gaussian 16 (the `g16` and `formchk` executables must be on `$PATH`; `cubegen` is needed only with `--cube`)

# Important notice
* The path of the Gaussian executable must be set. `ocal` invokes `g16`, `formchk`, and, with `--cube`, `cubegen` as subprocesses.
* The molecule is always treated as a **neutral closed-shell singlet**. Charge and spin multiplicity are fixed to `0 1`; any charge/spin information contained in the input file is ignored.
* The functional and basis set are fixed to **B3LYP/6-31G(d,p)** so that OTF and PR values remain comparable with previously published results. This is not exposed as a command-line option.
* The molecular volume `V` used for PR/V is always integrated on a cubic grid with a fixed spacing of **0.2 Å**, so that PR/V values remain comparable as well. This is not exposed as a command-line option either.
* The supported elements are **H–Ca and Ga–Kr**. Sc–Zn are currently not supported, because 6-31G(d,p) includes f functions for these elements and validation on molecules with f functions is insufficient. The OTF and PR calculations handle only s, p, and Cartesian (6-component) d functions. An `.fchk` file with other basis functions or elements is rejected.
* PR and PR/V values differ from those of version 0.3.0 and earlier, which integrated the PR on the cube grid. The difference depends on the orbital and the version: for molecules containing S or Se, a difference of about 3% was found for 0.3.0, and differences can exceed 20% for 0.2.1, which used `cubegen -2`. `V` is unchanged from 0.3.0.
* OTF values also differ slightly from those of version 0.3.0 and earlier, which integrated the OTF on the cube grid. The difference is usually below 1%; up to about 2% was found for values computed with `cubegen -2`.
* Structure-file inputs are always geometry-optimized with `Opt=Tight` before the OTF and PR are computed.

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

`ocal` accepts two classes of input and enters the pipeline at the corresponding stage:

| Input | Extensions | Pipeline stages executed |
|-------|------------|--------------------------|
| Structure file | `.gjf`, `.com`, `.xyz`, `.mol`, `.mol2`, `.cif` | gjf generation → Gaussian (Opt=Tight) → formchk → OTF, PR |
| Formatted checkpoint | `.fchk` | OTF, PR |

For `.fchk` input, `-s, --skip-gaussian` is **required**; conversely it is rejected for structure-file input.

> **Note:** `.cube` files are no longer accepted as input. Use the `.fchk` file instead, so that the OTF is always computed by the same method.

> **Note:** For a `.cif` input, only the **first unique molecule** is used. If the cell contains more than one unique molecule (`Z' > 1`), a message is printed to that effect.

### Basic Examples

```bash
# Full run from a molecular structure
ocal xxx.xyz

# Start from an existing Gaussian formatted checkpoint file
ocal xxx.fchk -s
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
Skip the Gaussian calculation and reuse existing results. Required when the input is `.fchk`, and invalid for any other input type.
- **Default**: off
- **Example**: `ocal xxx.fchk -s`

### Visualization

#### `--cube`
Generate cube files of the four orbitals with `cubegen` after the calculation. Existing files with the same names are overwritten.
- **Default**: off
- **Example**: `ocal xxx.fchk -s --cube`

### Debugging

#### `--debug`
Add the `norm_atomic` column to the result table to check the orbitals.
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
# Recompute OTF and PR from an existing fchk
ocal xxx.fchk -s

# Also generate the cube files for visualization
ocal xxx.fchk -s --cube
```

## Output

### Standard Output
`ocal` prints the input file name, timestamps, and every external command it runs, followed by a table of results:

```
--------------------------------------------------------------------
 orbital               OTF       PR(Å³)           PR/V        V(Å³)
--------------------------------------------------------------------
 NLUMO        0.0276571134    47.367101   0.1736330669   272.800000
 LUMO         0.0271865073    46.614143   0.1708729568   272.800000
 HOMO         0.0239441419    42.188394   0.1546495367   272.800000
 NHOMO        0.0258915956    49.304041   0.1807332882   272.800000
--------------------------------------------------------------------
```

- **`OTF`**: the orbital tail fraction, i.e. the integral of the squared orbital over the region outside the van der Waals radii of all atoms.
- **`PR(Å³)`**: the participation ratio itself, i.e. the volume the orbital effectively occupies.
- **`PR/V`**: the participation ratio divided by the molecular volume (dimensionless).
- **`V(Å³)`**: the union volume of the van der Waals spheres of all atoms, integrated on a cubic grid with a fixed spacing of 0.2 Å. It is the same for all four orbitals.

With `--debug`, a column for checking is added:

- **`norm_atomic`**: `∫|ψ|²` on the atom-centered grid used for the PR. It checks the orbitals read from the fchk file and should be close to `1.0`.

A warning is printed below the table, with or without `--debug`, when `norm_atomic` deviates from 1 by more than 0.001.

### Generated Files
All generated files are written next to the input file, sharing its base name:

```
<input dir>/
├── <NAME>.gjf          # Generated Gaussian input (Opt=Tight, B3LYP/6-31G(d,p))
├── <NAME>.log          # Gaussian output (.out on the Windows build)
├── <NAME>.chk          # Gaussian checkpoint file
├── <NAME>.fchk         # Formatted checkpoint file (formchk)
├── <NAME>_NLUMO.cube   # Molecular-orbital cube files (cubegen, only with --cube)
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
3. **Gaussian Installation**: Gaussian 16 is required. `formchk` ships with Gaussian and must also be callable, as must `cubegen` when `--cube` is used.
4. **Cube Grid**: With `--cube`, the cube files are generated with `cubegen`'s `-3` (medium, 6 points/Bohr) grid and header option `h`. They are for visualization only; the OTF and PR calculations do not use them.
5. **Molecular Volume**: `V` is a grid approximation of the union of van der Waals spheres; the grid spacing is fixed to 0.2 Å so that PR/V values can always be compared under the same conditions.

## Troubleshooting

### `Failed to execute g16 / formchk / cubegen` / `Gaussian did not terminate normally`
The executable was not found, or the Gaussian calculation did not terminate normally.

- **Executable not found**: Make sure the Gaussian environment is loaded (e.g. by sourcing the Gaussian profile script) so that `g16` and `formchk` (and `cubegen` for `--cube`) are on `$PATH`.
- **Gaussian did not terminate normally**: For `g16`, this is typically an SCF convergence or geometry optimization failure. Check the `.log` (`.out` on Windows) file in the working directory, fix the underlying problem, and re-run. For `.gjf` / `.com` input, the log file is named `xxx_ocal.log`.

### `unsupported shell types` / `no integration grid for atomic number`
The fchk file contains basis functions or elements that the OTF and PR calculations do not support. Use B3LYP/6-31G(d,p) with Cartesian d functions (the Gaussian default for this basis set) and the elements H–Ca and Ga–Kr. Sc–Zn are not supported, because 6-31G(d,p) includes f functions for them.

### `Warning: OTF and PR may be inaccurate`
The total probability `∫|ψ|²` of the listed orbitals is not close to 1. The calculation is not stopped, and the values are still shown.

The integration settings are fixed, so that values can be compared between molecules under the same conditions.

The fchk file may be damaged or unsupported. Recreate it with `formchk` and run `ocal` again.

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
