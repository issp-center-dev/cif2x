.. _sec-cif2x-fileformat:

Input parameter file
======================

An input parameter file describes information necessary to generate input files for first-principles calculation software by ``cif2x``. It should be given in YAML format, and consist of the following sections.

  1. structure section: describes how to handle crystal structure data.

  2. optional section: describes pseudo-potential files, and symbol definitions for reference feature of YAML.

  3. tasks section: describes contents of input files.

A worked example is given in :ref:`sec-cif2x-tutorial` (Quantum ESPRESSO). The parameters specific to each target application are described in the chapter of that target.

structure
---------

  ``use_ibrav`` (default value: ``false``)

    This parameter specifies whether ``ibrav`` parameter is used for Quantum ESPRESSO as the input of the crystal structure. When it is set to ``true``, the lattice is transformed to match the convention of Quantum ESPRESSO, and the lattice parameters ``a``, ``b``, ``c``, ``cosab``, ``cosac``, and ``cosbc`` are written to the input file as needed. The reconstructed structure is checked against the original one with a fixed tolerance of ``0.01``; the ``tolerance`` parameter below does not affect this check.

  ``use_primitive`` (default value: ``false``)

    When it is set to ``true``, the structure is reduced to the primitive cell (by ``get_primitive_structure`` of pymatgen) before the input files are generated. It is required for the ``respack`` target and strongly recommended for the ``bands`` mode of Quantum ESPRESSO, because the high-symmetry k-path is defined in the standardized primitive cell: for ``bands`` without it, the run proceeds with a warning, but the k-path may be wrong.

  ``tolerance`` (default value: 0.01)

    This parameter specifies the tolerance used in the primitive-cell reduction when ``use_primitive`` is set to ``true``. It has no effect otherwise.

  ``supercell`` (default value: none)

    This parameter specifies the size of supercell, when it is adopted, in the form of  [:math:`n_x`, :math:`n_y`, :math:`n_z`]. For example, to build a supercell doubled along each axis:

    .. code-block:: yaml

      structure:
        supercell: [2, 2, 2]

    Applied to the conventional cell of NaCl (eight atoms, an edge of 5.62 angstrom), this gives a cell with 64 atoms and an edge of 11.24 angstrom. When ``use_primitive: true`` is given as well, the structure is reduced to the primitive cell (two atoms) before the supercell is built, which gives a cell with 16 atoms. When the k-point mesh of Quantum ESPRESSO is derived from ``k_resolution``, the mesh gets coarser as the cell gets larger (:math:`8 \times 8 \times 8` becomes :math:`4 \times 4 \times 4` in this example).

  ``cell_shape`` (required for molecular structure data)

    When the structure file holds an isolated molecule (for example an XYZ file) instead of a periodic structure, this parameter specifies the box in which the molecule is placed. The molecule is placed with its center of mass at the origin of the box. It takes a scalar ``L`` (a cubic box of side ``L`` angstrom), a list ``[Lx, Ly, Lz]`` (box lengths in angstrom), or ``auto``. With ``auto``, a tentative cubic box of 10 angstrom is used and, for OpenMX, the ``Atoms.UnitVectors`` block is omitted so that OpenMX determines the cell automatically. ``cif2x`` stops with an error when a molecular structure is given without ``cell_shape``.

  ``tol_deg`` (default value: 5.0)

    When the structure data carries magnetic moments (for example an mCIF file), this parameter specifies the angle tolerance in degrees used to decide whether the moments are collinear. If they are not collinear, a noncollinear calculation is enforced for Quantum ESPRESSO even when ``nspin = 2`` is given.


optional
--------
This section contains global settings needed for the first-principles calculation software. The available parameters are described in the chapter of each target. A task may carry its own ``optional`` block with the same keys; a task-level entry overrides the global one, so one task can use, for example, a different ``pseudo_dir``. Entries whose value is a mapping (such as ``vps_variant``) are merged key by key rather than replaced as a whole.

tasks
-----
This section defines contents of the input files. It is organized as a list of blocks, each corresponding to an input file, to allow for generating a set of input files for an input. The terms described in each block are explained in the following.


  ``mode`` (Quantum ESPRESSO, RESPACK)

    This parameter specifies the type of calculation. For pw.x of Quantum ESPRESSO, ``scf``, ``nscf``, ``relax``, ``vc-relax``, and ``bands`` are supported; the value is written to the ``calculation`` parameter of ``&control``. If an unsupported mode is specified, the settings in ``content`` will be exported as is. For the ``respack`` target, the tasks with ``scf``, ``nscf``, and ``bands`` are generated as Quantum ESPRESSO inputs, and a task with ``respack`` generates the RESPACK input (see :ref:`sec-cif2x-filespec-respack`).

  ``output_file`` (required for Quantum ESPRESSO, OpenMX, AkaiKKR, and RESPACK)

    This parameter specifies the file name of the output. For VASP, the file names are fixed (``INCAR``, ``KPOINTS``, ``POSCAR``, ``POTCAR``) and this parameter is not used.

  ``output_dir``

    This parameter specifies the directory name of the output. The default value is the current directory.

  ``content``

    This parameter describes the content of the output.
    For Quantum ESPRESSO, it contains the namelist data (blocks starting from ``&system``, ``&control``, etc.) in ``namelist`` block, and other card data (such as ``K_POINTS``) as individual blocks. Some card data may take parameters.

  ``template`` (Quantum ESPRESSO, OpenMX, AkaiKKR, RESPACK)

  ``template_dir`` (VASP)

    These parameters specify the template file and the template directory for the input files, respectively. If they are not given, templates will not be used. The content of the template file is merged with those of ``content``. The entries in the template file will be superseded by those of ``content`` if the entries of the same keys appear both.

  ``precision`` (OpenMX)

    This parameter specifies the set of pseudo-atomic orbitals listed in Tables 1 and 2 of Section 10.6 of the OpenMX manual. It is one of ``quick``, ``standard``, or ``precise``. The default value is ``quick``. Note that it is a parameter of the task itself, not of ``content``.

  ``optional``

    Task-level overrides of the global ``optional`` section (see above). The keys are the same; an entry given here takes precedence over the global one for this task only.
