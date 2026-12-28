.. _sec-cif2x-akaikkr-tutorial:

Tutorial
================================================================

This tutorial generates an AkaiKKR input file for NaCl. The files are found in ``sample/cif2x/akaikkr/NaCl``.

For the AkaiKKR target, one task generates one input file. Its content is determined as follows.

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - Content of the input file
     - Where it comes from
   * - The calculation conditions (``go``, ``potentialfile``, ``edelt`` to ``pmix``)
     - The template, and ``content`` of the input parameter file
   * - The lattice (``brvtyp`` and the lattice parameters)
     - The crystal structure data
   * - The types and the atomic positions
     - The crystal structure data

Preparation
----------------------------------------------------------------

Prepare the following.

- **Crystal structure data**: ``NaCl.cif`` in this example.
- **An input parameter file**: ``input.yaml`` in this example.
- **A template** (optional): an AkaiKKR input file with the calculation conditions. It is ``test.in_tmpl`` in this example.

No other file is needed. The conversion of the structure data needs no additional package.

Input parameter file
----------------------------------------------------------------

.. literalinclude:: ../../../../../sample/cif2x/akaikkr/NaCl/input.yaml
   :language: yaml

The ``structure`` section tells how the crystal structure data are handled. Nothing is given in this example. The AkaiKKR target has no item to set in the ``optional`` section, so that section is left out.

The ``tasks`` section describes the input file to generate.

- ``output_file``: the name of the file to write.
- ``template``: the template file.
- ``content``: the values, with the names of the items of the AkaiKKR input as keys. When the template has the same item, the value written here takes precedence. The names of the items are case-insensitive.

Template
----------------------------------------------------------------

The file ``test.in_tmpl`` given as ``template`` is as follows.

.. literalinclude:: ../../../../../sample/cif2x/akaikkr/NaCl/test.in_tmpl
   :language: text

A template is written in the format of an AkaiKKR input file. Lines that start with ``c``, ``C``, or ``#`` are skipped as comments, and the values on the other lines are read in the order of the AkaiKKR input. In this example, the names of the items are written on comment lines that start with ``#``.

The values of the lattice (the line of ``brvtyp``), the types (from ``ntyp`` on), and the atomic positions (from ``natm`` on) are replaced by the values that cif2x obtains from the crystal structure data. Placeholder values will do in the template, but the items in between cannot be left out, so a placeholder structure with one type and one atom is written, as in this example.

Generating the input file
----------------------------------------------------------------

Run cif2x with the input parameter file and the crystal structure data.

.. code-block:: bash

    $ cd sample/cif2x/akaikkr/NaCl
    $ cif2x -t AkaiKKR input.yaml NaCl.cif

``test.in``, the name given as ``output_file``, is written to the directory in which cif2x is run. To write it to another directory, give ``output_dir`` in the task. The generated file looks as follows.

.. literalinclude:: ../../../../../sample/cif2x/akaikkr/NaCl/test.in_ref
   :language: text

The file is put together as follows.

- The calculation conditions are the values of the template. ``potentialfile`` and ``bzqlty`` are replaced by the values of ``content``.
- ``brvtyp`` and the lattice parameters are determined by the crystal structure data. NaCl has a face-centered cubic lattice, so ``brvtyp`` is ``fcc``, and the lattice constant ``a`` is written in bohr.
- ``NaCl.cif`` holds the conventional cell with eight atoms, but the two atoms of the primitive cell are written to the input file. cif2x analyzes the symmetry of the structure and converts it to the cell that suits an AkaiKKR input.
- There are two types, the site of Na and the site of Cl, and their names (``Na_4a_0``, ``Cl2_4b_4``) are given automatically. ``rmt`` and ``field`` are 0.0, and ``mxl`` is 2.
- The output has separator lines that start with ``c`` and comment lines with the names of the items.

To check the content without writing any file, add ``--dry-run``.

.. code-block:: bash

    $ cif2x -t AkaiKKR --dry-run input.yaml NaCl.cif

Using the structure data of a disordered alloy
----------------------------------------------------------------

The AkaiKKR target also handles structure data with partially occupied (disordered) sites. ``sample/cif2x/akaikkr/FeRh05Pt05`` is an example of an alloy in which Rh and Pt each occupy half of one site. The input parameter file is written in the same way as for NaCl.

.. literalinclude:: ../../../../../sample/cif2x/akaikkr/FeRh05Pt05/input.yaml
   :language: yaml

.. code-block:: bash

    $ cd sample/cif2x/akaikkr/FeRh05Pt05
    $ cif2x -t AkaiKKR input.yaml FeRh0.5Pt0.5.cif

The part of the generated input file with the types looks as follows.

.. literalinclude:: ../../../../../sample/cif2x/akaikkr/FeRh05Pt05/test.in_ref
   :language: text
   :start-at: c   typ ncmp
   :end-at: 45  50.0

The site of Fe becomes a type with one component, and the site occupied by Rh and Pt a type with two components; the atomic number (``anclr``) and the concentration (``conc``) are written for each component.

Giving values per type
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``rmt`` and ``field`` can be given as lists with a value for each type. The elements of the list correspond to the types in their order, so first display the result with ``--dry-run`` and check the names and the order of the types. Then write a list with one value per type in ``content``.

.. code-block:: yaml

    content:
      go: go
      potentialfile: pot.dat
      rmt: [1.1, 1.2]       # in the order Fe_1a_0, Pt0.5Rh0.5_1d_1
      field: [0.5, 0.0]

.. code-block:: text

    c   typ ncmp rmt field mxl [anclr conc]
        Fe_1a_0  1  1.1  0.5  2
                                  26  100.0
        Pt0.5Rh0.5_1d_1  2  1.2  0.0  2
                                  78  50.0
                                  45  50.0

When the number of elements of the list does not match the number of types, the setting is not used and the values stay 0.0. A warning is given in this case.

Where to go next
----------------------------------------------------------------

- The list of the parameters: :ref:`sec-cif2x-akaikkr-parameters`
- A summary of what cif2x decides, and the rule for the type names: :ref:`sec-cif2x-akaikkr-generated`
- Generating inputs for several calculation conditions at once: :ref:`sec-cif2x-sweep`
- The meaning of the error messages and what to do about them: :ref:`sec-troubleshooting`
