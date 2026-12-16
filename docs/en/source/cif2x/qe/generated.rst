.. _sec-cif2x-qe-generated:

What is determined automatically
================================================================

This page summarizes what cif2x decides for the Quantum ESPRESSO target and what it writes out as given. For the ideas common to all targets, see :ref:`sec-cif2x-concepts`; for the details of the individual parameters, see :ref:`sec-cif2x-qe-parameters`.

.. list-table::
   :header-rows: 1
   :widths: 45 55

   * - Item
     - How it is determined
   * - ``calculation`` of ``&control``
     - Set to the ``mode`` of the task.
   * - ``ibrav`` and the lattice constants, ``nat``, and ``ntyp`` of ``&system``
     - Determined by the crystal structure data.
   * - The cards ``CELL_PARAMETERS``, ``ATOMIC_SPECIES``, ``ATOMIC_POSITIONS``, ``K_POINTS``
     - Generated from the crystal structure data.
   * - ``ecutwfc``, ``ecutrho``
     - Left blank, filled in with the values of ``cutoff_file`` or the UPF files.
   * - ``nbnd``
     - Left blank, estimated from the information in ``pp_file``.
   * - ``pseudo_dir`` of ``&control``
     - Left blank, filled in with ``pseudo_dir`` of the ``optional`` section.
   * - ``nspin``, ``noncolin``, ``starting_magnetization``, and related keys
     - Generated for magnetic structure data.
   * - All other items
     - Written out as given in the template and ``content``.

Only the keys that are written are generated
----------------------------------------------------------------

``ibrav``, ``nat``, ``ntyp``, and the cards such as ``CELL_PARAMETERS`` are written only when their keys (the card names) appear in the template or ``content``. Otherwise no value is generated and nothing is written. All of them are needed to run pw.x, so list them, left blank, as follows.

.. code-block:: yaml

    content:
      namelist:
        system:
          ibrav:
          nat:
          ntyp:
          ecutwfc:
          ecutrho:
      CELL_PARAMETERS:
      ATOMIC_SPECIES:
      ATOMIC_POSITIONS:
        option: crystal
      K_POINTS:
        option: automatic

Likewise, ``calculation`` and ``pseudo_dir`` of ``&control`` are set only when ``&control`` appears in the template or ``content``.

Items determined by the structure data
----------------------------------------------------------------

- **Lattice**: with ``use_ibrav`` of the ``structure`` section set to ``false``, ``ibrav`` is 0 and the lattice vectors are written to ``CELL_PARAMETERS`` in angstrom. With ``true``, ``ibrav`` gets the index of the Bravais lattice, ``a`` and the other lattice constants are written, and no ``CELL_PARAMETERS`` is written.
- **Atoms**: ``nat`` and ``ntyp`` are the numbers of atoms and of species in the structure. ``ATOMIC_POSITIONS`` holds the species and the coordinates.
- **Species**: ``ATOMIC_SPECIES`` holds the atomic mass and the name of the pseudo-potential file for each species. The file name follows from ``pp_file`` of the ``optional`` section.
- **k points**: the mesh of ``K_POINTS`` is the value of ``grid`` if given; otherwise it follows from ``vol_density`` or ``k_resolution`` (default 0.15) and the size of the cell.

These values are replaced by the values that cif2x obtains, whatever is written in the template or ``content``. The settings of the ``structure`` section (``use_primitive``, ``supercell``, and ``cell_shape`` for the structure data of a molecule) are applied to the structure before the values are obtained. Input cannot be generated from structure data with partially occupied (disordered) sites; cif2x stops with an error.

Items filled in when left blank
----------------------------------------------------------------

For the following items, a value that is given is used as it is, and a blank is filled in by cif2x.

- **Cutoffs** (``ecutwfc``, ``ecutrho``): for each element, ``cutoff_file`` is looked up first and then the UPF file in ``pseudo_dir``; the largest value over the elements is written. When ``ecutwfc`` cannot be found, cif2x stops with an error. When ``ecutrho`` cannot be found, the key is not written and the default of pw.x (four times ``ecutwfc``) applies. An ``ecutrho`` found in this way that is below four times ``ecutwfc`` is raised to that value.
- **Number of bands** (``nbnd``): estimated from the ``nexclude`` and ``orbitals`` columns of ``pp_file``.
- **Directory of the pseudo-potentials** (``pseudo_dir`` of ``&control``): gets the value of ``pseudo_dir`` of the ``optional`` section.

``ecutwfc`` is filled in also when the key itself is not written.

Magnetic structure data
----------------------------------------------------------------

When structure data with magnetic moments (an mCIF file, for example) are given, the items related to spin are generated. For ``sample/cif2x/qe/NiO`` (antiferromagnetic NiO), the result is as follows (only the relevant lines are shown).

.. code-block:: text

    &system
        ntyp = 3
        nspin = 2
        starting_magnetization(1) = 0.19
        starting_magnetization(2) = -0.19
    /

    ATOMIC_SPECIES
    Ni0  58.6934000000  Ni.pbe-n-rrkjus_psl.0.1.UPF
    Ni1  58.6934000000  Ni.pbe-n-rrkjus_psl.0.1.UPF
    O0  15.9994000000  O.pbe-n-rrkjus_psl.0.1.UPF

- Atoms of the same element with different moments become separate species (``Ni0`` and ``Ni1``).
- When neither ``nspin`` nor ``noncolin`` is given, ``nspin = 2`` is chosen for collinear moments and ``noncolin`` for non-collinear ones.
- ``starting_magnetization`` is the moment divided by the valence charge of the pseudo-potential. The valence charge is taken from the ``zval`` column of ``pp_file`` or from the UPF file.

All other items
----------------------------------------------------------------

- The template with ``content`` laid over it is written out. When both have the same key, the value of ``content`` is used. The namelists are written in the order in which they appear in the template and ``content``.
- A key that is left blank and is not among the items above is not written. A warning is given.
- The output starts with the comment line ``! generated by cif2x.py``.
- For the input of a program other than pw.x (``mode: dos``, for example), the namelists written in ``content`` are written out as they are (:ref:`sec-cif2x-qe-bands`).

Where the file is written
----------------------------------------------------------------

The input file is written to the directory given as ``output_dir`` of the task, under the name given as ``output_file``. Without ``output_dir``, it is written to the directory in which cif2x is run. When ``content`` uses a parameter set (:ref:`sec-cif2x-sweep`), a subdirectory is made for each value. With ``degauss: ${[0.01, 0.02]}`` in a task with ``output_dir: scf``, for example, ``scf/0.01/scf.in`` and ``scf/0.02/scf.in`` are made.
