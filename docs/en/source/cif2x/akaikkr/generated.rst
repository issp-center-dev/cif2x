.. _sec-cif2x-akaikkr-generated:

What is determined automatically
================================================================

This page summarizes what cif2x decides for the AkaiKKR target and what it writes out as given. For the ideas common to all targets, see :ref:`sec-cif2x-concepts`.

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - Item
     - How it is determined
   * - ``brvtyp`` and the lattice parameters (``a``, ``c/a``, ``b/a``, ``alpha``, ``beta``, ``gamma``)
     - Determined by the crystal structure data.
   * - The types (``ntyp``, the type names, ``ncmp``, ``mxl``, ``anclr``, ``conc``)
     - Determined by the crystal structure data.
   * - ``rmt``, ``field``
     - 0.0 if not given. A list in ``content`` with one value per type is used instead.
   * - The atomic positions (``natm``, ``atmicx``, ``atmtyp``)
     - Determined by the crystal structure data.
   * - All other items (``go``, ``potentialfile``, ``edelt`` to ``pmix``)
     - Written out as given in the template and ``content``.

The items determined by the crystal structure data are replaced by the values that cif2x obtains, whatever is written in the template or ``content``.

Conversion of the structure data
----------------------------------------------------------------

In an AkaiKKR input, the crystal structure is given by the type of the Bravais lattice (``brvtyp``) and the lattice parameters, together with the types and the positions of the atoms. ``cif2x`` determines them from the crystal structure data as follows. The conversion is taken over from AkaiKKRPythonUtil and is part of ``cif2x``; no additional package is needed.

- The symmetry of the structure is analyzed, and the standardized conventional cell is obtained. The result is the same whether the structure data hold a primitive cell or a conventional cell.
- ``brvtyp`` (``fcc``, ``bcc``, ``hcp``, ``rhb``, ``st``, ``bct``, and so on) follows from the space group, and the lattice constant ``a`` (in bohr), ``c/a``, ``b/a``, ``alpha``, ``beta``, and ``gamma`` are obtained. For the rhombohedral lattice (``rhb``), ``a`` and ``alpha`` are those of the rhombohedral cell.
- The atomic positions in the primitive cell are obtained, and the sites are grouped into types by composition and Wyckoff position.

The oxidation states and the magnetic moments of the structure data are not used. Structure data with partially occupied (disordered) sites can be handled.

Giving ``use_primitive`` or ``supercell`` in the ``structure`` section does not change the generated input file. Whatever cell is given, the symmetry analysis converts it to the same standard cell.

Type names
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A type is named automatically in the form ``<composition>_<multiplicity><Wyckoff letter>_<index>``. The multiplicity is the number of symmetry-equivalent atoms in the conventional cell, and the index is the serial number of the first of them (counted from 0).

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Example of a type name
     - Meaning
   * - ``Fe_1a_0``
     - the 1a site occupied by Fe
   * - ``Cl2_4b_4``
     - the 4b site occupied by Cl. The composition is written as pymatgen writes a formula, which gives ``Cl2`` for chlorine
   * - ``Pt0.5Rh0.5_1d_1``
     - the 1d site occupied half by Pt and half by Rh (two components)
   * - ``Zn0.8Og_1b_0``
     - a Zn site with occupancy 0.8. The rest is treated as a vacancy, and ``Og`` is appended to the type name

The following values are set for each type.

- ``ncmp``: the number of components. For a site whose occupancies add up to less than 1, a vacancy component (atomic number 0) is added.
- ``anclr``, ``conc``: the atomic number and the concentration (in percent) of each component. The components are listed in the order of increasing electronegativity (and of the element symbol when it is equal).
- ``rmt`` is 0.0, ``field`` is 0.0, and ``mxl`` is 2. ``rmt`` and ``field`` can be given in the input parameter file (see below).

The surest way to learn the names and the order of the types is to run with ``--dry-run`` and to look at the output.

.. code-block:: bash

    $ cif2x -t AkaiKKR --dry-run input.yaml FeRh0.5Pt0.5.cif

.. code-block:: text

    c   typ ncmp rmt field mxl [anclr conc]
        Fe_1a_0  1  0.0  0.0  2
                                  26  100.0
        Pt0.5Rh0.5_1d_1  2  0.0  0.0  2
                                  78  50.0
                                  45  50.0

When the conversion fails
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``cif2x`` stops with an error when the shape of the standardized conventional cell does not agree with the type of the Bravais lattice, or when the number of sites obtained differs from that of the standard primitive cell. Check the lattice parameters, the atomic coordinates, and the occupancies of the structure data.

All other items
----------------------------------------------------------------

- The values of the template with ``content`` laid over them are written out. When both have the same item, the value of ``content`` is used.
- An item that is given neither in the template nor in ``content`` is written as a blank. For a blank item, the default built into AkaiKKR applies.
- ``go`` must always be given, in the template or in ``content``. With neither, cif2x stops with an error.
- The option block and the k-point path are given by ``option``, ``kpath``, and ``kdiv`` of ``content`` (:ref:`sec-cif2x-akaikkr-parameters`). The k-point path is not generated from the crystal structure data.
- The output has separator lines that start with ``c`` and comment lines with the names of the items. The comments of the template are not carried over.

Where the file is written
----------------------------------------------------------------

The input file is written to the directory given as ``output_dir`` of the task, under the name given as ``output_file``. Without ``output_dir``, it is written to the directory in which cif2x is run. When ``content`` uses a parameter set (:ref:`sec-cif2x-sweep`), a subdirectory is made for each value, and the input file is written into it. With ``bzqlty: ${[6, 8, 10]}``, for example, ``6/test.in``, ``8/test.in``, and ``10/test.in`` are made.
