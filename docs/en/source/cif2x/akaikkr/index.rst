.. _sec-cif2x-akaikkr:

****************************************************************
AkaiKKR
****************************************************************

This chapter describes the AkaiKKR target (``-t AkaiKKR``). Samples are found in ``sample/cif2x/akaikkr/`` of the repository.

Conversion of the structure data
================================

In an AkaiKKR input, the crystal structure is given by the type of the Bravais lattice (``brvtyp``) and the lattice parameters, together with the types and the positions of the atoms. ``cif2x`` determines them from the crystal structure data as follows. The conversion is taken over from AkaiKKRPythonUtil and is part of ``cif2x``; no additional package is needed.

- The symmetry of the structure is analyzed, and the standardized conventional cell is obtained. The result is the same whether the structure data hold a primitive cell or a conventional cell.
- ``brvtyp`` (``fcc``, ``bcc``, ``hcp``, ``rhb``, ``st``, ``bct``, and so on) follows from the space group, and the lattice constant ``a`` (in bohr), ``c/a``, ``b/a``, ``alpha``, ``beta``, and ``gamma`` are obtained. For the rhombohedral lattice (``rhb``), ``a`` and ``alpha`` are those of the rhombohedral cell.
- The atomic positions in the primitive cell are obtained, and the sites are grouped into types by composition and Wyckoff position.

The oxidation states and the magnetic moments of the structure data are not used. Structure data with partially occupied (disordered) sites can be handled.

Type names
----------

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
-------------------------

``cif2x`` stops with an error when the shape of the standardized conventional cell does not agree with the type of the Bravais lattice, or when the number of sites obtained differs from that of the standard primitive cell. Check the lattice parameters, the atomic coordinates, and the occupancies of the structure data.

Parameters for AkaiKKR
===============================

The entries of ``optional`` section, and of ``template`` and ``content`` of the ``tasks`` section, specific to AkaiKKR are explained below.

optional
--------

  ``workdir``

    Accepted for compatibility with earlier versions and ignored: the structure used to be passed to the converter through a temporary file in this directory, and is now converted in memory.


template
--------

The template is an input file of AkaiKKR. It is read by the following rules.

- A line that starts with ``c``, ``C``, or ``#`` is a comment and is skipped. A line of a type whose name starts with ``Co`` or ``Cl`` becomes a comment too when it is placed at the beginning of the line, so indent the data lines.
- The values are separated by blanks or commas and are read in the order of the AkaiKKR input: ``go``, ``potentialfile``, ``brvtyp``, the lattice parameters, ``edelt``, ``ewidth``, ``reltyp``, ``sdftyp``, ``magtyp``, ``record``, ``outtyp``, ``bzqlty``, ``maxitr``, ``pmix``, ``ntyp`` and the type information, ``natm`` and the atomic positions. No item in between may be left out.
- The option block from ``begin_option`` to ``end_option``, and the k-path data placed after ``end``, are read as well.

The values of the lattice, the types, and the atomic positions are replaced by those obtained from the crystal structure data, so that placeholder values are sufficient for them in the template.

content
--------

The ``content`` part contains the input parameters of AkaiKKR, with the item names above as keys.
A blank is written to the input file for an unspecified parameter, to which the default value defined in AkaiKKR will be assumed.
The parameter values listed below are replaced by the values obtained from the crystal structure data.

- ``brvtyp``, except when it is set to ``aux`` (or a string that contains ``aux``).

- lattice parameters, ``a``, ``c/a``, ``b/a``, ``alpha``, ``beta``, ``gamma``, ``r1``, ``r2``, ``r3``.

- type information, ``ntyp``, ``type``, ``ncmp``, ``rmt``, ``field``, ``mxl``, ``anclr``, ``conc``.

- element information, ``natm``, ``atmicx``, ``atmtyp``.

For ``rmt`` and ``field``, the values specified in the input parameter file will be used only when they are lists having the same number of elements as ``ntyp``. The elements of the list correspond to the types in their order. A list with a different number of elements, or a value that is not a list, is not used, and a warning is given.

.. code-block:: yaml

    content:
      rmt: [1.1, 1.2]       # in the order Fe_1a_0, Pt0.5Rh0.5_1d_1
      field: [0.5, 0.0]

The following keys can be given in addition.

  ``option``

    The contents of the option block of AkaiKKR, as a mapping. An entry is written as a line ``key = value``, and an entry whose value is a list as a block from ``begin_<key>`` to ``end_<key>``. Without this key, no option block is written.

    .. code-block:: yaml

        content:
          option:
            ewidth_fine: 0.5

  ``kpath``, ``kdiv``

    The k-path used, for example, in a band calculation. ``kpath`` is a list with one k point per row, and ``kdiv`` is the number of divisions. When the value of ``go`` contains ``spc``, they are written at the end of the input file (after ``end``), ``kdiv`` first and then the k points. The k-path is not generated from the crystal structure data; give it in ``content`` or in the template when it is needed.

    .. code-block:: yaml

        content:
          go: spc
          kdiv: 100
          kpath:
            - [0.0, 0.0, 0.0]
            - [0.5, 0.0, 0.0]
