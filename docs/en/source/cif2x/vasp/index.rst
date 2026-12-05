.. _sec-cif2x-vasp:

****************************************************************
VASP
****************************************************************

This chapter describes the VASP target (``-t VASP``). Samples are found in ``sample/cif2x/vasp/`` of the repository.

Parameters for VASP
===============================

The entries of ``optional`` section and ``content`` part of the ``tasks`` section specific to VASP are explained below.

optional
--------

The ``optional`` section tells where the POTCAR files come from. There are two ways; the first one is used when ``pp_file`` is given.

1. An index file of POTCAR files (``pp_file`` and ``pseudo_dir``)

  ``pp_file``

    An index file in CSV format with a header line and the columns ``element,pseudopotential``: the element symbol and the path of its POTCAR file (plain or ``.gz``). A relative path is taken from ``pseudo_dir`` when that is given. Every element of the structure must have a row. For example:

    .. code-block::

      element,pseudopotential
      Na,Na_pv/POTCAR
      Cl,Cl/POTCAR

  ``pseudo_dir``

    The directory that the paths in ``pp_file`` are relative to.

2. The pymatgen convention (``pseudo_functional`` and ``pseudo_map``)

  Without ``pp_file``, the POTCAR files are located as pymatgen does: ``PMG_VASP_PSP_DIR``/*functional*/POTCAR.{symbol}(.gz) or ``PMG_VASP_PSP_DIR``/*functional*/{symbol}/POTCAR, where ``PMG_VASP_PSP_DIR`` is given in the configuration file ``~/.config/.pmgrc.yaml`` or by the environment variable of the same name, and *functional* is a directory name such as ``POT_GGA_PAW_PBE`` or ``POT_LDA_PAW``. ``PMG_VASP_PSP_DIR`` must be set in this case.

  ``pseudo_functional``

    The functional, mapped to the *functional* directory by pymatgen's table (for example ``PBE`` to ``POT_GGA_PAW_PBE``, ``LDA`` to ``POT_LDA_PAW``). The pymatgen default is used when omitted.

  ``pseudo_map``

    A CSV file with the columns ``element,symbol`` that maps an element to the POTCAR symbol to use (for example ``Na,Na_pv``). Elements not listed use their plain symbol.

If the POTCAR cannot be assembled (``pp_file`` or ``pseudo_map`` unreadable or faulty, an element missing from ``pp_file``, a POTCAR file that cannot be read or is not the POTCAR of one element, ``PMG_VASP_PSP_DIR`` not set, or pymatgen unable to find a POTCAR for the functional and symbol), ``cif2x`` stops with an error so that an input set is never written without its POTCAR by accident. To omit the POTCAR deliberately, for example when it is added later on the compute node, set ``skip: true`` in the ``potcar`` part of ``content`` (see below).

tasks
-----

The template files are assumed to be placed in the directory specified by the ``template_dir`` parameter by the names ``INCAR`` and ``KPOINTS``. The missing files will be ignored. ``POSCAR`` is always generated from the crystal structure and ``POTCAR`` from the ``optional`` settings; files of these names in ``template_dir`` are not used.


content
-------

  **incar**

  - This block contains parameters described in the INCAR file. The keys are case-insensitive.

  - For magnetic structure data (for example an mCIF file), ``MAGMOM`` is generated from the moments, one value per atom in the order of ``POSCAR`` for collinear moments (with ``ISPIN = 2``), or three values per atom for non-collinear moments (with ``LNONCOLLINEAR = .TRUE.``). A ``MAGMOM`` given here is kept as it is, and ``ISPIN`` / ``LNONCOLLINEAR`` given here are not changed. When ``LNONCOLLINEAR`` or ``LSORBIT`` is set to true here, three values per atom are written for collinear moments as well, as VASP expects.

  **kpoints**

  - ``KPOINTS`` is generated from the parameters given here. When ``kpoints`` is not given (or left blank), the ``KPOINTS`` file of ``template_dir`` is used as it is. When there is neither, no ``KPOINTS`` file is written if ``KSPACING`` is set in the INCAR, since VASP then determines the mesh itself; otherwise ``cif2x`` stops with an error.

  - ``type``

    The ``type`` parameter describes how KPOINTS are specified. The default value is ``gamma_automatic``. The following values are allowed, with some types accepting parameters; the parameter names below are the keys to be written under ``kpoints`` (they are case-insensitive). See pymatgen.io.vasp manual for the meaning of each scheme.

    - ``automatic``

      parameter: ``grid`` (a single integer, the subdivision length; default: 1)

    - ``gamma_automatic``

      parameter: ``kpoints`` (a list :math:`[n_x, n_y, n_z]`; default: ``[1, 1, 1]``), ``shift`` (default: ``[0, 0, 0]``)

    - ``monkhorst_automatic``

      parameter: ``kpoints`` (a list :math:`[n_x, n_y, n_z]`; default: ``[2, 2, 2]``), ``shift`` (default: ``[0, 0, 0]``)

    - ``automatic_density``

      parameter: ``grid_density`` (k points per reciprocal atom; default: 0.1), ``force_gamma`` (default: ``false``)

    - ``automatic_gamma_density``

      parameter: ``grid_density`` (default: 0.1)

    - ``automatic_density_by_vol``

      parameter: ``grid_density`` (k points per reciprocal volume; default: 1), ``force_gamma`` (default: ``false``)

    - ``automatic_density_by_lengths``

      parameter: ``length_density`` (a list of three lengths; default: ``[10.0, 10.0, 10.0]``), ``force_gamma`` (default: ``false``)

    - ``automatic_linemode``

      parameter: ``division`` (default: 1), ``path_type`` (corresponding to the ``path_type`` parameter of HighSymmKpath.)

    For example, a :math:`6 \times 6 \times 6` :math:`\Gamma`-centered mesh is written as:

    .. code-block:: yaml

      kpoints:
        type: gamma_automatic
        kpoints: [6, 6, 6]

  **poscar**

  - ``POSCAR`` is generated from the crystal structure. ``fix_species`` takes an element symbol or a list of symbols; the atoms of these elements get ``F F F`` in the selective-dynamics flags and all others ``T T T``. An empty list removes a ``selective_dynamics`` property carried by the structure data.

  - When the atoms of an element are not contiguous in the structure data (a POSCAR-format file with the species ``Na Cl Na Cl``, say), the element appears in more than one group of the ``POSCAR``, and the ``POTCAR`` repeats the entries accordingly. VASP counts every group as a species, so INCAR tags that take one value per species (``LDAUL``, ``LDAUU`` and others) need one value per group; ``cif2x`` gives a warning in this case. Structure data read from CIF or XYZ files are grouped by element, so this does not happen with them.

  **potcar**

  - ``skip: true`` omits the ``POTCAR`` from the generated set (see the ``optional`` section above). There are no other parameters.
