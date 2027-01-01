ocal documentation
==================

``ocal`` is a program for the calculation of the orbital tail fraction (OTF) and the
participation ratio (PR) of organic semiconductor molecules.

Overview
--------

Starting from a molecular or crystal structure file, ``ocal`` generates a Gaussian
input, runs a geometry optimization, and converts the checkpoint file. It then computes
the OTF and the PR of the four frontier orbitals (NLUMO, LUMO, HOMO, NHOMO) from the fchk
file, as well as PR/V (PR divided by the molecular volume :math:`V`). With ``--cube``, cube files of the
four orbitals are also generated for visualization.

The OTF quantifies how much of a molecular orbital extends outside the molecular van der
Waals (vdW) radii. Because neighboring molecules can only approach each other to roughly
the vdW radii, greater orbital extension outside the vdW radii is expected to lead to
larger intermolecular orbital overlap.

PR has the dimension of volume and expresses the volume the orbital effectively occupies
(how widely the orbital is delocalized). ``ocal`` also reports the dimensionless PR/V,
obtained by dividing PR by the molecular volume :math:`V`.

.. raw:: html

   <p align="center">
     <img src="_static/OTF.gif" alt="Orbital tail fraction (OTF) illustration" width="400">
   </p>

Definitions
~~~~~~~~~~~

The OTF is the integral of the squared absolute value of the wavefunction over the region
outside the van der Waals radii of the atoms:

.. math::

   \mathrm{OTF} = \int_{\text{out of vdW}} |\psi(\mathbf{r})|^2 \, d\mathbf{r}

PR (in Å³) and PR/V are defined as

.. math::

   \mathrm{PR} = \frac{1}{\int |\psi(\mathbf{r})|^4 \, d\mathbf{r}},
   \qquad
   \mathrm{PR/V} = \frac{\mathrm{PR}}{V}

where

* :math:`\psi` is the normalized molecular orbital
  (:math:`\int |\psi(\mathbf{r})|^2 \, d\mathbf{r} = 1`),
* :math:`V_\mathrm{vdW}` is the union of the van der Waals spheres of all atoms (a point
  lies outside it when its distance to every atom exceeds that atom's van der Waals
  radius), and
* :math:`V` is the volume of :math:`V_\mathrm{vdW}`.

Both are integrated from the orbitals in the fchk file, without renormalization.

OTF integration
^^^^^^^^^^^^^^^

Rays are drawn from every atom, and the sections of each ray outside all van der Waals
spheres are found analytically. Integration points are placed only on these sections, so
the sphere surfaces are treated exactly along each ray:

.. math::

   \mathrm{OTF} = \sum_g w_g \, |\psi(\mathbf{r}_g)|^2

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Item
     - Setting
   * - Ray directions
     - Lebedev; 2354 per atom
   * - Points per section
     - 12 (Gauss–Legendre)
   * - Outermost section
     - Mapped with a scale of 2 Bohr; points 40 Bohr or farther from the atom are dropped
   * - Partitioning
     - Becke, same as for the PR

PR integration
^^^^^^^^^^^^^^

The PR is integrated on an atom-centered grid, because :math:`|\psi|^4` has sharp peaks
near the nuclei that a uniform grid does not resolve:

.. math::

   \mathrm{PR} = \frac{1}{\sum_g w_g \, |\psi(\mathbf{r}_g)|^4}

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Item
     - Setting
   * - Radial grid
     - Treutler–Ahlrichs M4; 50 (H, He), 75 (Li–Ne), 80 (Na–Ar), 90 (K–Kr) points
   * - Angular grid
     - Lebedev; 302 (H–Ne) or 434 (Na–Kr) points, no pruning
   * - Partitioning
     - Becke, with Treutler's adjustment based on Bragg radii

These settings are the same as those of PySCF's numerical integration grid
(``level=3``, ``prune=None``).

.. note::

   The molecule is always treated as a neutral closed-shell singlet (charge/spin fixed
   to ``0 1``), and the functional and basis set are fixed to B3LYP/6-31G(d,p) so
   that OTF and PR values remain comparable with previously published results.
   The molecular volume :math:`V` used for PR/V is always integrated
   on a cubic grid with a fixed spacing of 0.2 Å, so that PR/V values remain comparable
   as well.

Requirements
------------

* Python 3.11 or newer
* NumPy 2.0.2 or newer
* Pandas 2.3.3 or newer
* SciPy 1.15.0 or newer
* Gaussian 16 (the ``g16`` and ``formchk`` executables must be on ``$PATH``; ``cubegen``
  is needed only with ``--cube``)

Installation
------------

``ocal`` is distributed on PyPI under the name ``yu-ocal`` (the import name and the
command name are both ``ocal``):

.. code-block:: bash

   pip install yu-ocal

NumPy, Pandas, and SciPy are installed automatically; Gaussian 16 is not included and must be
installed separately.

Verify the installation with:

.. code-block:: bash

   ocal --help

Basic usage
-----------

.. code-block:: bash

   ocal <filename> [options]

``ocal`` accepts two classes of input and enters the pipeline at the corresponding
stage:

.. list-table::
   :header-rows: 1
   :widths: 20 30 50

   * - Input
     - Extensions
     - Pipeline stages executed
   * - Structure file
     - ``.gjf``, ``.com``, ``.xyz``, ``.mol``, ``.mol2``, ``.cif``
     - gjf generation → Gaussian (Opt=Tight) → formchk → OTF, PR
   * - Formatted checkpoint
     - ``.fchk``
     - OTF, PR

For ``.fchk`` input, ``-s, --skip-gaussian`` is required; conversely it is rejected for
structure-file input. ``.cube`` files are no longer accepted as input.

Options
~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 15 55

   * - Option
     - Default
     - Description
   * - ``-c, --cpu <number>``
     - ``4``
     - Number of CPUs used by Gaussian and ``cubegen``.
   * - ``-m, --mem <memory>``
     - ``10``
     - Amount of memory in GB used by Gaussian.
   * - ``-s, --skip-gaussian``
     - off
     - Skip the Gaussian calculation and reuse existing results.
   * - ``--cube``
     - off
     - Also generate cube files of the four orbitals with ``cubegen`` for visualization.
   * - ``--debug``
     - off
     - Also show ``norm_atomic`` in the result table.

Examples
~~~~~~~~

.. code-block:: bash

   # Full run from a molecular structure
   ocal xxx.xyz

   # Use 8 CPUs and 16 GB memory
   ocal xxx.mol -c 8 -m 16

   # Start from an existing Gaussian formatted checkpoint file
   ocal xxx.fchk -s

The full usage manual, including the description of the generated files and
troubleshooting notes, is available in the
`README <https://github.com/matsui-lab-yamagata-univ/ocal>`_.

API reference
-------------

.. toctree::
   :maxdepth: 2

   ocal

Authors
-------

`Matsui Laboratory, Research Center for Organic Electronics (ROEL), Yamagata University
<https://matsui-lab.yz.yamagata-u.ac.jp/index-e.html>`_

Tomoharu Okada, Koki Ozawa, Hiroyuki Matsui

Email: h-matsui[at]yz.yamagata-u.ac.jp (please replace [at] with @)

Indices and tables
------------------

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
