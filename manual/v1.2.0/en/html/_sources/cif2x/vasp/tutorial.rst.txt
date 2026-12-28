.. _sec-cif2x-vasp-tutorial:

Tutorial
================================================================

This tutorial generates a set of VASP input files for NaCl. The files are found in ``sample/cif2x/vasp/NaCl``.

For the VASP target, one task generates the following four files.

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - File
     - Where its content comes from
   * - ``INCAR``
     - The ``INCAR`` of the template, and ``content.incar`` of the input parameter file
   * - ``KPOINTS``
     - ``content.kpoints`` of the input parameter file; without it, the ``KPOINTS`` of the template
   * - ``POSCAR``
     - The crystal structure data
   * - ``POTCAR``
     - The POTCAR files of the elements. The ``optional`` section tells where they are found

Preparation
----------------------------------------------------------------

Prepare the following.

- **Crystal structure data**: ``NaCl.cif`` in this example.
- **An input parameter file**: ``input.yaml`` in this example.
- **A template** (optional): a directory that holds an ``INCAR`` with the calculation conditions. It is ``base_input`` in this example.
- **POTCAR files**: they are distributed with VASP and are included neither in cif2x nor in the samples.

The sample is set up to leave out the ``POTCAR``, so that it can be tried without POTCAR files. How to generate the ``POTCAR`` as well is described in :ref:`sec-cif2x-vasp-tutorial-potcar`.

Input parameter file
----------------------------------------------------------------

.. literalinclude:: ../../../../../sample/cif2x/vasp/NaCl/input.yaml
   :language: yaml

The ``structure`` section tells how the crystal structure data are handled. Nothing is given in this example, so the cell written in ``NaCl.cif`` (the conventional cell with eight atoms) is used as it is.

The ``optional`` section tells where the POTCAR files are found.

The ``tasks`` section describes the input files to generate. The names of the output files are fixed for VASP, so the destination is given as a directory (``output_dir``). ``template_dir`` is the directory that holds the template.

``content`` has a block for each file.

- ``incar``: the tags and values of the INCAR. When the ``INCAR`` of the template has the same tag, the value written here takes precedence. The tag names are case-insensitive.
- ``kpoints``: the k points. This example asks for a :math:`6 \times 6 \times 6` mesh centred at the :math:`\Gamma` point.
- ``potcar``: with ``skip: true``, no ``POTCAR`` is generated.

Template
----------------------------------------------------------------

The directory ``base_input`` given as ``template_dir`` holds the following ``INCAR``.

.. literalinclude:: ../../../../../sample/cif2x/vasp/NaCl/base_input/INCAR
   :language: text

The calculation conditions that stay the same from material to material and from run to run can be written in the template, and those that change can be overridden in ``content``. In this example, ``ENCUT`` and ``PREC`` are overridden by ``content.incar``. It is also possible to do without a template and to write all tags in ``content.incar``.

Generating the input files
----------------------------------------------------------------

Run cif2x with the input parameter file and the crystal structure data.

.. code-block:: bash

    $ cd sample/cif2x/vasp/NaCl
    $ cif2x -t VASP input.yaml NaCl.cif

``INCAR``, ``KPOINTS``, and ``POSCAR`` are written to ``default``, the directory given as ``output_dir``.

The ``INCAR`` looks as follows.

.. literalinclude:: ../../../../../sample/cif2x/vasp/NaCl/default_ref/INCAR
   :language: text

The settings of ``content.incar`` are laid over the content of the template, and ``ENCUT`` and ``PREC`` are replaced. The output is in the format of pymatgen, so it looks different from the template. The tags are in alphabetical order, and logical values are written as ``True`` / ``False``. The notation of a value may change too, as ``600`` becomes ``600.0``. Comments written in the template are not carried over.

The ``KPOINTS`` is generated from ``content.kpoints``.

.. literalinclude:: ../../../../../sample/cif2x/vasp/NaCl/default_ref/KPOINTS
   :language: text

The ``POSCAR`` is generated from the crystal structure data.

.. literalinclude:: ../../../../../sample/cif2x/vasp/NaCl/default_ref/POSCAR
   :language: text

``Na+`` and ``Cl-`` at the end of the lines are annotations added by pymatgen: the species written in the crystal structure data (with oxidation states in this CIF file).

To check the content without writing any file, add ``--dry-run``. What would be generated is printed to the standard output, each file under a heading such as ``# === default/INCAR ===``.

.. code-block:: bash

    $ cif2x -t VASP --dry-run input.yaml NaCl.cif

Using the primitive cell
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

With ``use_primitive: true`` in the ``structure`` section, the structure is reduced to the primitive cell before the input files are generated.

.. code-block:: yaml

    structure:
      use_primitive: true

For NaCl, the ``POSCAR`` then holds a cell with two atoms.

.. code-block:: text

    Na1 Cl1
    1.0
      -2.8100000000000001   -2.8100000000000001    0.0000000000000000
      -2.8100000000000001    0.0000000000000000   -2.8100000000000001
       0.0000000000000002   -2.8100000000000001   -2.8100000000000001
    Cl Na
    1 1
    direct
       0.4999999999999999    0.5000000000000000    0.5000000000000000 Cl-
       0.0000000000000000    0.0000000000000000    0.0000000000000000 Na+

As in this example, the reduction may change the order of the elements. The ``POTCAR`` is generated to match the order of the elements in the ``POSCAR``, so the order needs no attention. For the other parameters of the ``structure`` section (a supercell, for instance), see :ref:`sec-cif2x-fileformat`.

.. _sec-cif2x-vasp-tutorial-potcar:

Generating the POTCAR
----------------------------------------------------------------

To generate the ``POTCAR`` as well, remove the ``potcar`` block (``skip: true``) from ``content``, and tell in the ``optional`` section where the POTCAR files are found. There are two ways to do so.

With an index file
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Write the POTCAR file of each element in a CSV file, and give that file as ``pp_file``. The paths of the files are relative to ``pseudo_dir``.

.. code-block:: text

    element,pseudopotential
    Na,PBE/Na/POTCAR
    Cl,PBE/Cl/POTCAR

.. code-block:: yaml

    optional:
      pp_file: ../list_PBE.csv
      pseudo_dir: /path/to/potcar

In this example, ``/path/to/potcar/PBE/Na/POTCAR`` is used as the POTCAR file of Na. Change ``pseudo_dir`` to where the POTCAR files are placed. ``sample/cif2x/vasp/list_PBE.csv`` is an index file that maps each element to ``PBE/<element symbol>/POTCAR``. To use another variant of a POTCAR, such as ``Na_pv``, change the path in the row of that element.

With the settings of pymatgen
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Without ``pp_file``, the POTCAR files are located according to the settings of pymatgen. Give the directory in which the POTCAR files are arranged in the layout of pymatgen as ``PMG_VASP_PSP_DIR`` in the configuration file ``~/.config/.pmgrc.yaml``, or by the environment variable of the same name.

.. code-block:: yaml

    PMG_VASP_PSP_DIR: /path/to/pymatgen_psp

The input parameter file gives the functional and, if needed, the variant of the POTCAR for each element. The ``optional`` section of the NaCl sample is written in this way.

.. code-block:: yaml

    optional:
      pseudo_functional: PBE
      pseudo_map: ../element_map_PBE.csv

In this example, ``/path/to/pymatgen_psp/POT_GGA_PAW_PBE/POTCAR.Na`` and so on are used. ``pseudo_map`` is a CSV file that maps the elements to the variants of the POTCAR; a row ``Na,Na_pv``, for example, selects ``POTCAR.Na_pv``. For an element without a row, the POTCAR named after the element symbol is used.

In either way, the POTCAR files of the elements are concatenated in the order of the elements in the ``POSCAR`` and written out as ``POTCAR``. When the ``POTCAR`` cannot be assembled, for example because a POTCAR file is not found, cif2x stops with an error. For the details of the parameters, see :ref:`sec-cif2x-vasp-parameters`.

Using magnetic structure data
----------------------------------------------------------------

When structure data with magnetic moments (an mCIF file, for example) are given, the moments are carried into the ``INCAR``. ``sample/cif2x/vasp/NiO`` is an example of antiferromagnetic NiO. The input parameter file is written in the same way as for NaCl.

.. code-block:: bash

    $ cd sample/cif2x/vasp/NiO
    $ cif2x -t VASP input.yaml NiO_afm.mcif

The generated ``INCAR`` gains the following two lines, which are written neither in the input parameter file nor in the template.

.. code-block:: text

    ISPIN = 2
    MAGMOM = 1*1.9 1*-1.9 2*0.0

The values of ``MAGMOM`` are in the order of the atoms in the ``POSCAR`` (Ni, Ni, O, O in this example). To use values of your own instead of the moments of the structure data, write ``MAGMOM`` in ``content.incar``. In that case, cif2x changes neither ``MAGMOM`` nor ``ISPIN``. For non-collinear moments, see :ref:`sec-cif2x-vasp-parameters`.

Where to go next
----------------------------------------------------------------

- The list of the parameters: :ref:`sec-cif2x-vasp-parameters`
- A summary of what cif2x decides: :ref:`sec-cif2x-vasp-generated`
- Generating inputs for several cutoffs or k-point meshes at once: :ref:`sec-cif2x-sweep`
- The meaning of the error messages and what to do about them: :ref:`sec-troubleshooting`
