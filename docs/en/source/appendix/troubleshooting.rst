.. _sec-troubleshooting:

Troubleshooting
===============

cif2x
-----

Common errors that may occur when running ``cif2x`` and how to resolve them are summarized below.

``cif2x`` validates the target and ``input.yaml`` before generating any files. When the target name or the input is invalid, it logs a single error message and exits with status ``1`` (no Python traceback).

- **unsupported target '...'**

  Reported when the ``-t``/``--target`` value is not one of ``quantum_espresso`` (``qe``, ``espresso``), ``vasp``, ``openmx``, ``akaikkr``, or ``respack``. The message lists the valid choices.

- **task N: 'mode' is required for target '...'**

  Reported for a Quantum ESPRESSO or RESPACK run when an element of ``tasks`` does not have ``mode``. Specify ``mode`` (such as ``scf`` or ``nscf``) for each task.

- **task N: 'output_file' is required for target '...'**

  Reported when a task that needs an output file name does not have ``output_file``. Specify the output file name by ``output_file`` for each task. (Required for ``quantum_espresso``, ``openmx``, ``akaikkr``, and ``respack``.)

- **task N: unknown key '...' for target '...'**

  Reported when a task contains an unrecognized key, for example a typo such as ``output_fil``. The message lists the keys allowed for the target. The free-form blocks (``content``, ``optional``, ``structure``) are not key-checked.

- **input file not found: ...** / **failed to parse input file '...'**

  The input parameter file is not found, or cannot be read as YAML. Check the file name, and the YAML format such as the indentation and matching brackets.

- **structure file not found: ...** / **cannot read '...' as a crystal structure nor as a molecule**

  The crystal structure data file is not found, or cannot be read. Check the file name and the format of the file. The format is determined from the extension or the file name, so give the file a name that pymatgen can recognize: ``.cif`` for a CIF file, a name that contains ``POSCAR`` for a file in POSCAR format, and so on.

- **structure.cell_shape is required for molecular structure data** / **unknown structure.cell_shape '...'**

  The structure data of a molecule, in XYZ format for example, were given, but ``cell_shape`` is missing from the ``structure`` section, or its value is not valid. Give the length of an edge, a list of three lengths ``[Lx, Ly, Lz]``, or ``auto``.

- **provide either a CIF file or --mp-id, not both.** / **provide a CIF file or --mp-id.**

  The crystal structure data are given either as a file or by ``--mp-id``. The messages appear when both are given, and when neither is given.

- **material '...' not found in the Materials Project.** / **failed to fetch '...' from the Materials Project: ...**

  The material with the ID given by ``--mp-id`` is not found, or it could not be fetched from the Materials Project. Check the material ID (in the form ``mp-3163``), the network connection, and the API key. The API key is set up in the same way as for getcif (see "API key not found" below).

- **Warnings: pp_file / cutoff_file / pseudo_dir not specified or not found**

  A warning is emitted (and the run continues) when these parameters are not given in the ``optional`` section, or when the specified path does not exist. Check that the paths of the pseudo-potential index file (``pp_file``), the cutoff index file (``cutoff_file``), and the pseudo-potential directory (``pseudo_dir``) are correct. ``pp_file`` is required as soon as ``ATOMIC_SPECIES`` is generated or ``nbnd`` is left blank: the run then stops with **ATOMIC_SPECIES: optional.pp_file ... is required** or **nbnd is left blank but ...**.

- **cutoff information (ecutwfc) not found for element '...'**

  ``ecutwfc`` was left blank (or omitted) and could not be resolved for the element: ``pp_file`` is not given, or ``cutoff_file`` has no row for its pseudo-potential file and the ``.UPF`` file in ``pseudo_dir`` carries no cutoff information. Add the row to ``cutoff_file``, make the ``.UPF`` file available, or set ``content.namelist.system.ecutwfc`` explicitly. A missing ``ecutrho`` is not an error: the key is omitted and ``pw.x`` uses ``4 * ecutwfc``.

- **cannot determine the valence charge of '...'**

  The structure data carry magnetic moments and ``starting_magnetization(i)`` is to be generated, but the valence charge of the pseudo-potential is unknown. Add a ``zval`` column to ``pp_file``, make the ``.UPF`` file available in ``pseudo_dir``, or set ``starting_magnetization(i)`` explicitly in ``content.namelist.system``.

- **POTCAR: ...** (VASP)

  The POTCAR could not be assembled: ``pp_file`` or ``pseudo_map`` could not be read or has a fault (a missing column, an element listed twice, an empty entry), an element has no row in ``pp_file``, a POTCAR file could not be read, is not a valid POTCAR file or holds the POTCARs of several elements, neither ``pp_file`` nor ``PMG_VASP_PSP_DIR`` is set, or pymatgen found no POTCAR for the functional and symbol. Fix the ``optional`` section (see :ref:`sec-cif2x-vasp`), or set ``content.potcar.skip: true`` to omit the POTCAR deliberately.

- **KPOINTS: no k-point setting is given** (VASP)

  Neither ``kpoints`` in ``content`` nor a ``KPOINTS`` file in ``template_dir`` is given, and the INCAR does not set ``KSPACING``. Add ``kpoints`` to ``content`` (for example ``type: gamma_automatic`` with ``kpoints: [6, 6, 6]``), put a ``KPOINTS`` file in ``template_dir``, or set ``KSPACING`` in the INCAR to let VASP determine the mesh.

- **kpoints: unknown type '...'** (VASP)

  ``type`` of ``content.kpoints`` has a value that is not supported. The message lists the values that can be given (see :ref:`sec-cif2x-vasp-parameters`).

- **template_dir not found: ...** (VASP)

  The directory given as ``template_dir`` of the task does not exist. The path is taken relative to the directory in which cif2x is run.

- **cannot read template file ...** (Quantum ESPRESSO, OpenMX, AkaiKKR)

  The file given as ``template`` of the task cannot be read. The path is taken relative to the directory in which cif2x is run.

- **precision must be one of quick, standard, precise** (OpenMX)

  ``precision`` of the task has a value that is not supported. Give one of ``quick``, ``standard``, and ``precise``.

- **OpenMX: element '...' is not in the built-in pseudo-atomic orbital table** (OpenMX)

  The structure data contain an element that is missing from the table of pseudo-atomic orbitals and pseudo-potentials built into cif2x. No OpenMX input file can be generated from structure data that contain this element.

- **OpenMX: no pseudopotential variant '...' for ...** (OpenMX)

  ``vps_variant`` of the ``optional`` section names a pseudo-potential that the element does not have. The message lists the names that can be given (see :ref:`sec-cif2x-openmx-parameters`).

- **the structure data carry non-collinear magnetic moments** (OpenMX)

  Structure data with non-collinear magnetic moments were given. The OpenMX target can generate the initial numbers of electrons for collinear moments only. For a non-collinear calculation, generate the input file from structure data without moments, and rewrite ``Atoms.SpeciesAndCoordinates`` by hand.

- **template file ...: ...** (OpenMX, AkaiKKR)

  The template has a fault in its format. The message gives the name of the template file and says what is wrong. For OpenMX, this is a line with a keyword and no value, a block that is not closed, or a block closed by another name; the line number is given as well. For AkaiKKR, this is a file that ends before all items up to the atomic positions are given (the message names the item that was expected), or an option block that is not closed.

- **AkaiKKR: 'go' is not given** (AkaiKKR)

  ``go`` is given neither in the template nor in ``content``. Give ``go`` in one of them (for example ``go: go``).

- **akaikkr: ...** (AkaiKKR)

  The crystal structure data could not be converted to an AkaiKKR input: the standardized conventional cell could not be built, the shape of the conventional cell does not agree with the type of the Bravais lattice (does not have the shape of the ... lattice), the number of sites obtained differs from that of the standard primitive cell (the KKR cell has ... sites), or the structure contains an unknown element. Check the lattice parameters, the atomic coordinates, and the occupancies of the structure data (see :ref:`sec-cif2x-akaikkr-generated`).

- **target 'respack' requires structure.use_primitive: true and use_ibrav: false** (RESPACK)

  The ``respack`` target needs ``use_primitive: true`` and ``use_ibrav: false`` in the ``structure`` section, because the path through the high-symmetry k points is defined for the standardized primitive cell.

- **respack: ...** / **respack template: ...** / **respack content: ...** (RESPACK)

  The template or ``content`` of the RESPACK input has a fault: the template holds a namelist other than ``&param_*`` or something outside the namelists, ``N_wannier`` is not a positive integer, the energy window is missing or its lower bound is not below its upper bound, ``dense`` is not three integers, and the like. For the conditions, see :ref:`sec-cif2x-filespec-respack`.

- **the structure has partially occupied (disordered) sites**

  Quantum ESPRESSO, VASP, and OpenMX input generation needs an ordered structure. Use an ordered (supercell) model of the alloy, or the ``akaikkr`` target, which handles disordered sites through the coherent potential approximation.

- **parameter set: ...**

  A parameter set (``${...}``) is not written correctly: the content of ``${...}`` is neither a list nor ``range(...)`` (cannot parse), ``${...}`` is written as part of a value (must be the whole value of a parameter), or the number or the values of the arguments of ``range()`` are wrong. For the format, see :ref:`sec-cif2x-sweep`.

- **file error: ...**

  A file could not be read or written: the output directory cannot be made (a file of the same name exists, or there is no write permission), the disk is full, and the like. Check the path given in the message.

getcif
------

Common issues that may occur when running ``getcif`` and how to resolve them are summarized below.

- **The search returns no results**

  When the search conditions are too narrow, no material may match and the result becomes empty. Relax the conditions in ``properties``, or check the actual query sent to the database with the ``--dry-run`` option and revise the conditions.

- **API key not found**

  If no API key can be obtained, the connection to the Materials Project fails. ``getcif`` first reads the file specified by ``api_key_file`` in the ``database`` section (default ``materials_project.key``); a present file takes precedence and its first line that is neither blank nor a comment is used. If the default file is not found (or the file holds no key), key resolution is delegated to ``MPRester``, which falls back to the ``MP_API_KEY`` environment variable or the ``PMG_MAPI_KEY`` entry in the pymatgen configuration file ``~/.config/.pmgrc.yaml``. An explicitly named file that does not exist is reported as an error. Make sure a valid API key is provided by one of these means (see "Getting an API key" in :ref:`sec-getcif-tutorial`).

- **fields check failed / unknown query key**

  Specifying a non-existent item name in ``fields`` raises ``unknown field name`` followed by a ``fields check failed`` error. Likewise, specifying an unknown search-condition key in ``properties`` raises an ``unknown query key`` error. Refer to the list of fields and the table of search-condition keywords in :ref:`sec-getcif-params`, and check the spelling of the item names.
