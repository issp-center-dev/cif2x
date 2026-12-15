.. _sec-cif2x-akaikkr-parameters:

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
