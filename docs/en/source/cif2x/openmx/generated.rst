.. _sec-cif2x-openmx-generated:

What is determined automatically
================================================================

This page summarizes which keywords cif2x decides for the OpenMX target and which it writes out as given. For the ideas common to all targets, see :ref:`sec-cif2x-concepts`.

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - Keyword
     - How it is determined
   * - ``Species.Number``, ``Definition.of.Atomic.Species``
     - Determined by the elements of the structure and a table built into cif2x.
   * - ``Atoms.Number``, ``Atoms.SpeciesAndCoordinates``, ``Atoms.SpeciesAndCoordinates.Unit``
     - Determined by the crystal structure data.
   * - ``Atoms.UnitVectors``, ``Atoms.UnitVectors.Unit``
     - Determined by the crystal structure data.
   * - ``System.Name``
     - If not given, determined by the name of the structure data file.
   * - ``DATA.PATH``
     - The value of ``data_path`` of the ``optional`` section.
   * - ``scf.SpinPolarization``
     - Set to ``on`` if not given, for magnetic structure data only.
   * - All other keywords
     - Written out as given in the template and ``content``.

The keywords of the first three rows of the table are replaced by the values that cif2x obtains, whatever is written in the template or ``content``.

Definition of the species
----------------------------------------------------------------

- ``Definition.of.Atomic.Species`` holds the names of the pseudo-atomic orbitals and the pseudo-potential for each element of the structure. The names are taken from a table built into cif2x, and the basis set of the pseudo-atomic orbitals is chosen by ``precision`` of the task.
- Fe, Co, Ni, Cu, and Zn have two pseudo-potentials (a hard one and a soft one). The hard one is used unless told otherwise; ``vps_variant`` of the ``optional`` section chooses for each element.
- Input cannot be generated from structure data that contain an element missing from the table; cif2x stops with an error.
- For magnetic structure data, atoms with different moments are put into one species as long as they are of the same element.

Atomic positions and the cell
----------------------------------------------------------------

- The atomic positions are written in Cartesian coordinates (in angstrom). The settings of the ``structure`` section (``use_primitive``, ``supercell``, and ``cell_shape`` for the structure data of a molecule) are applied to the structure before it is written.
- Each line of ``Atoms.SpeciesAndCoordinates`` ends with the initial numbers of up-spin and down-spin electrons. With :math:`N` the number of valence electrons of the pseudo-potential, each is :math:`N/2`. For magnetic structure data with a collinear moment :math:`m` (in Bohr magnetons), they are :math:`(N + m)/2` and :math:`(N - m)/2`.
- ``Atoms.UnitVectors`` holds the lattice vectors of the cell in angstrom. It is not written when ``cell_shape: auto`` is given for the structure data of a molecule.
- Input cannot be generated from structure data with partially occupied (disordered) sites, nor from magnetic structure data with non-collinear moments; cif2x stops with an error.

System.Name and DATA.PATH
----------------------------------------------------------------

- When ``System.Name`` is written neither in the template nor in ``content``, the name of the structure data file without its extension is used (``NaCl`` for ``NaCl.cif``).
- ``DATA.PATH`` gets the value of ``data_path`` of the ``optional`` section. A ``DATA.PATH`` written in ``content`` takes precedence. With neither, no ``DATA.PATH`` is written.

Spin polarization
----------------------------------------------------------------

For magnetic structure data, ``on`` is written for ``scf.SpinPolarization`` when the keyword appears neither in the template nor in ``content``. A value that is already given is not changed. If the template says ``scf.SpinPolarization off``, the spin polarization stays off although the initial numbers of up and down electrons differ. When using magnetic structure data, remove this line from the template, or give ``on`` in ``content``.

All other keywords
----------------------------------------------------------------

- The keywords of the template with ``content`` laid over them are written out. When both have the same keyword, the value of ``content`` is used.
- cif2x fills in no keyword other than those listed above. Without ``scf.energycutoff``, for example, the keyword is not written to the input file, and the default of OpenMX applies.
- A keyword whose value is a list is written on one line, separated by spaces. A list of lists is written as a block from ``<Keyword`` to ``Keyword>``.
- A keyword left blank in ``content`` is not written. A warning is given.
- Decimal numbers are written with six digits after the decimal point. The comments of the template are not carried over.

Where the file is written
----------------------------------------------------------------

The input file is written to the directory given as ``output_dir`` of the task, under the name given as ``output_file``. Without ``output_dir``, it is written to the directory in which cif2x is run. When ``content`` uses a parameter set (:ref:`sec-cif2x-sweep`), a subdirectory is made for each value, and the input file is written into it. With ``scf.energycutoff: ${[150, 200, 250]}``, for example, ``150/test.dat``, ``200/test.dat``, and ``250/test.dat`` are made.
