.. _sec-troubleshooting:

Troubleshooting
===============

This page describes how to find out what went wrong, and what the messages of cif2x and getcif mean and what to do about them. When a message is shown, look for the entry that has the message as its heading. When there is no error but the generated input file is not what you expected, see "When the result is not what you expected".

.. _sec-troubleshooting-howto:

How to investigate
------------------

**The form of the messages**

The messages of cif2x are written to standard error in the following form.

.. code-block:: text

    ERROR:cif2x:task 1: 'mode' is required for target 'quantum_espresso'.
    WARNING:cif2x.struct2qe:pseudo_dir not specified

- A line that starts with ``ERROR`` is an error. cif2x exits with status 1 without generating the input files.
- A line that starts with ``WARNING`` is a warning. The run continues and the input files are generated. Some warnings can be ignored; for others, the generated input files should be checked.
- The second field (``cif2x``, ``cif2x.struct2qe``, and so on) is the name of the part of the program that gave the message. The headings on this page are the third field, the text of the message. ``...`` stands for a part that varies, such as a file name or a value.

When the input has a fault, cif2x shows a one-line error message and exits. A Python traceback (several lines that start with ``Traceback (most recent call last):``) means an input that cif2x did not foresee, or a defect of cif2x. If no entry on this page applies, report it to the Issues of the `GitHub repository <https://github.com/issp-center-dev/cif2x>`_, with the command that was run, the input parameter file, and what was shown.

**Seeing the result without writing files**

With ``--dry-run``, cif2x prints what it would generate to standard output and writes no input files. Use it to check the result while correcting the input parameter file. The messages go to standard error, so the following takes only the generated content into a file.

.. code-block:: bash

    $ cif2x -t qe --dry-run input.yaml NaCl.cif > out.txt

**Showing more messages**

With ``-v``, cif2x shows how it read the structure data: whether they were read as a crystal or as a molecule, whether there were magnetic moments, the list of the atoms and of the species, which task is being processed, and so on. This helps when the number of atoms or the species are not what you expected.

.. code-block:: text

    $ cif2x -v -t qe --dry-run input.yaml NaCl.cif > out.txt
    INFO:Cif2Struct:init: cif_file=NaCl.cif, params={'use_ibrav': False, 'tolerance': 0.05}
    INFO:Cif2Struct:init: structure data
    INFO:Cif2Struct:init: magnetic moment not found
    INFO:Cif2Struct:set_atom_info: atoms:
    [Species Na+, Species Na+, Species Na+, Species Na+, Species Cl-, Species Cl-, Species Cl-, Species Cl-]
    INFO:Cif2Struct:set_atom_info: atom_types, elem_names, atom_names:
    [Species Na+, 'Na', 'Na']
    [Species Cl-, 'Cl', 'Cl']
    INFO:cif2x:start task 1

Repeating the option, as in ``-vv``, shows still more. For the Quantum ESPRESSO target this is the template and ``content`` as they were read, where the cutoffs of each element were taken from, and what was generated for each card. Messages of the libraries that cif2x uses are shown among them.

With ``-q``, the warnings are not shown. With ``-qq`` the error messages are not shown either, so that the outcome has to be judged from the exit status.

.. _sec-troubleshooting-install:

Installation
------------

For the installation procedure, see :ref:`sec-install`. The entries below are the errors shown when ``python3 -m pip install .`` is run, and the problems that appear after the installation.

- **error: externally-managed-environment**

  The Python in use is set up to refuse the installation of packages outside a virtual environment. The Python of Homebrew and that of recent Debian / Ubuntu show this error. As the text of the error says, make a virtual environment and install into it (the procedure of :ref:`sec-install` uses one). The text also mentions the option ``--break-system-packages``; do not use it, because it may damage the Python environment that the operating system or the package manager relies on.

- **ERROR: Package 'htp-tools-cif2x' requires a different Python: ... not in '<4.0,>=3.11'**

  The Python is older than 3.11, so cif2x cannot be installed. The message gives the version of the Python that was used; check it with ``python3 --version``. The ``/usr/bin/python3`` that comes with macOS is 3.9. Get a Python of version 3.11 or later, and make the virtual environment with that Python (for example ``python3.12 -m venv ~/cif2x-env``). ``python3`` inside a virtual environment is the Python that the environment was made with.

- **ERROR: Could not find a version that satisfies the requirement poetry-core>=1.0.0 (from versions: none)**

  The package index (PyPI) cannot be reached. Besides the packages that cif2x depends on, the installation fetches poetry-core, which is used to build cif2x, so a connection is needed even when the source code is at hand. The warning ``Retrying ... after connection broken`` is shown several times before the error. Check the network connection and the proxy settings (the environment variable ``https_proxy``, for example). On a computer that cannot reach the outside, use the method of :ref:`sec-install-offline`.

- **command not found: cif2x** (or, depending on the shell, **cif2x: command not found**)

  cif2x is installed, but the virtual environment is not active. The virtual environment has to be activated in every new shell.

  .. code-block:: bash

      $ source ~/cif2x-env/bin/activate

  Without activating it, the command can also be run with its path, as in ``~/cif2x-env/bin/cif2x``. In a job script, write one of the two.

- **The installation takes long, or there is not enough disk space**

  cif2x depends on about 70 packages, and the virtual environment takes about 800 MB. A little more than a third of that is mp-api, which getcif and ``cif2x --mp-id`` use, and the packages that mp-api needs. On a computer with a quota on the home directory, make the virtual environment where there is enough room.

cif2x
-----

``cif2x`` validates the target and ``input.yaml`` before generating any files. When the target name or the input is invalid, it logs a single error message and exits with status ``1`` (no Python traceback).

The errors and warnings are listed below for the input parameter file, for the structure data, and for each target.

Input parameter file
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **unsupported target '...'**

  Reported when the ``-t``/``--target`` value is not one of ``quantum_espresso`` (``qe``, ``espresso``), ``vasp``, ``openmx``, ``akaikkr``, or ``respack``. The message lists the valid choices.

- **input file not found: ...** / **failed to parse input file '...'**

  The input parameter file is not found, or cannot be read as YAML. Check the file name, and the YAML format such as the indentation and matching brackets.

- **input file is empty.** / **input file must be a mapping at the top level.**

  The input parameter file has no content (it is empty, or holds comments only), or its top level is not of the form ``key: value``. The top level holds the sections ``structure``, ``optional``, and ``tasks`` (see :ref:`sec-cif2x-fileformat`).

- **unknown top-level key '...'**

  The top level has a key other than ``structure``, ``optional``, and ``tasks``. This is reported for a misspelling such as ``task``, and when a key that belongs inside a task (``mode``, ``content``, and so on) has lost its indentation.

- **'tasks' is required but missing.** / **'tasks' must be a list.** / **'tasks' is empty; nothing to generate.**

  The ``tasks`` section is missing (this includes the key with nothing under it), is not a list, or holds no task. Write each task under ``tasks`` as a list item that starts with ``-``. The leading ``-`` is needed also when there is only one task.

  .. code-block:: yaml

      tasks:
        - mode: scf
          output_file: scf.in

- **'...' must be a mapping.** / **task N: each task must be a mapping.** / **task N: '...' must be a mapping.**

  ``structure``, ``optional``, a task, or ``content`` or ``optional`` of a task is not a sequence of ``key: value`` lines. This is reported when a value is written directly (``structure: primitive``, for example), and when the indentation is off.

- **task N: '...' must be a string.**

  One of ``mode``, ``output_file``, ``output_dir``, ``template``, and ``template_dir`` of the task has a value that is not a string. For a name that consists of digits only, enclose it in quotes, as in ``output_dir: "001"``.

- **task N: 'mode' is required for target '...'**

  Reported for a Quantum ESPRESSO or RESPACK run when an element of ``tasks`` does not have ``mode``. Specify ``mode`` (such as ``scf`` or ``nscf``) for each task.

- **task N: 'output_file' is required for target '...'**

  Reported when a task that needs an output file name does not have ``output_file``. Specify the output file name by ``output_file`` for each task. (Required for ``quantum_espresso``, ``openmx``, ``akaikkr``, and ``respack``.)

- **task N: unknown key '...' for target '...'**

  Reported when a task contains an unrecognized key, for example a typo such as ``output_fil``. The message lists the keys allowed for the target. The free-form blocks (``content``, ``optional``, ``structure``) are not key-checked.

Structure data
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **structure file not found: ...** / **cannot read '...' as a crystal structure nor as a molecule**

  The crystal structure data file is not found, or cannot be read. Check the file name and the format of the file. The format is determined from the extension or the file name, so give the file a name that pymatgen can recognize: ``.cif`` for a CIF file, a name that contains ``POSCAR`` for a file in POSCAR format, and so on.

- **structure.cell_shape is required for molecular structure data** / **unknown structure.cell_shape '...'**

  The structure data of a molecule, in XYZ format for example, were given, but ``cell_shape`` is missing from the ``structure`` section, or its value is not valid. Give the length of an edge, a list of three lengths ``[Lx, Ly, Lz]``, or ``auto``.

- **provide either a CIF file or --mp-id, not both.** / **provide a CIF file or --mp-id.**

  The crystal structure data are given either as a file or by ``--mp-id``. The messages appear when both are given, and when neither is given.

- **material '...' not found in the Materials Project.** / **failed to fetch '...' from the Materials Project: ...**

  The material with the ID given by ``--mp-id`` is not found, or it could not be fetched from the Materials Project. Check the material ID (in the form ``mp-3163``), the network connection, and the API key. The API key is set up in the same way as for getcif (see "API key not found" below).

- **the structure has partially occupied (disordered) sites**

  Quantum ESPRESSO, VASP, and OpenMX input generation needs an ordered structure. Use an ordered (supercell) model of the alloy, or the ``akaikkr`` target, which handles disordered sites through the coherent potential approximation. ``cif2x-sqs`` makes such a model, a special quasirandom structure, from the structure data (:ref:`sec-cif2x-sqs`).

Quantum ESPRESSO
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The entries are in this order: pseudo-potentials and cutoffs, namelists, k points and band calculations, ``use_ibrav``, and templates. The warnings are collected in the next section.

- **ATOMIC_SPECIES: optional.pp_file ... is required but not specified or not found.**

  ``ATOMIC_SPECIES`` was to be generated, but ``pp_file`` of the ``optional`` section is not given, or the file named there does not exist. The warning **pp_file not specified** or **pp_file ... not found** is shown just before. Give in ``pp_file`` the CSV file that relates the elements to the pseudo-potentials (see :ref:`sec-cif2x-qe-parameters`). The path is taken relative to the directory in which cif2x is run.

- **optional.pp_file has no row for element '...'; add one to generate ATOMIC_SPECIES.**

  ``pp_file`` has no row for an element of the structure data. Add a row for the element. This error is reported not only when ``ATOMIC_SPECIES`` is generated, but also when the file name of the pseudo-potential is needed to find the cutoffs.

- **cutoff information (ecutwfc) not found for element '...'**

  ``ecutwfc`` was left blank (or omitted) and could not be resolved for the element: ``pp_file`` is not given, or ``cutoff_file`` has no row for its pseudo-potential file and the ``.UPF`` file in ``pseudo_dir`` carries no cutoff information. Add the row to ``cutoff_file``, make the ``.UPF`` file available, or set ``content.namelist.system.ecutwfc`` explicitly. A missing ``ecutrho`` is not an error: the key is omitted and ``pw.x`` uses ``4 * ecutwfc``.

  The message names ``cutoff_file``, but it is also shown when the path of ``pp_file`` or ``cutoff_file`` is wrong. Check whether a warning **... not found** was shown just before. Running cif2x in a directory other than that of the input parameter file gives this result, because the files given by relative paths are not found.

- **content.namelist.system.ecutwfc must be numeric, got ...** / **content.namelist.system.ecutrho must be numeric, got ...**

  ``ecutwfc`` or ``ecutrho`` has a value that cannot be read as a number. Write a number, or leave the key blank to let cif2x find the value.

- **cannot determine the valence charge of '...'**

  The structure data carry magnetic moments and ``starting_magnetization(i)`` is to be generated, but the valence charge of the pseudo-potential is unknown. Add a ``zval`` column to ``pp_file``, make the ``.UPF`` file available in ``pseudo_dir``, or set ``starting_magnetization(i)`` explicitly in ``content.namelist.system``.

- **pw.x input requires a &system namelist; ...**

  A task whose ``mode`` is ``scf``, ``nscf``, ``relax``, ``vc-relax``, or ``bands`` has ``&system`` neither in the template nor in ``namelist`` of ``content``. Write ``content.namelist.system``, or give a template that contains ``&system``. The error is also reported when only the key ``system:`` is written with nothing under it, and when a namelist of the template is not closed by ``/`` (it is then not read as a namelist).

- **content.namelist... must be a mapping ..., got ...** / **content.... must be a mapping (for example 'option: ...') or left blank, got ...**

  A namelist or a card of ``content`` is not a sequence of ``key: value`` lines. This is reported when a value is written directly, as in ``K_POINTS: automatic``. Write the parameters of a card one level below it, as follows. A card that needs no parameters is left blank, as in ``CELL_PARAMETERS:``.

  .. code-block:: yaml

      K_POINTS:
        option: automatic

- **content.namelist.system.nspin is left blank; ...**

  ``nspin`` is left blank. A blank ``nspin`` is not filled in. Write ``1`` or ``2``, or remove the key. Without the key, cif2x decides from the moments when the structure data are magnetic.

- **nbnd is left blank but ...**

  ``nbnd`` was left blank, but the information for estimating the number of bands is not complete. The second half of the message says what is missing.

  - **optional.pp_file ... is not available**: ``pp_file`` is not given, or the file does not exist.
  - **pp_file lacks the column(s) ...**: ``pp_file`` has no ``nexclude`` column or no ``orbitals`` column.
  - **pp_file has no row for element(s) ...**: ``pp_file`` has no row for the element.

  Complete ``pp_file``, or write a value for ``nbnd``. For how the number is estimated, see :ref:`sec-cif2x-qe-parameters`.

- **K_POINTS: invalid grid ...**

  The value of ``grid`` of ``K_POINTS`` is not valid. Give a list of three integers of 1 or more (``[8, 8, 8]``), or one integer (``8``, which is used for all three directions).

- **K_POINTS: k_resolution must be a positive number (1/angstrom), got ...**

  ``k_resolution`` of ``K_POINTS`` is not a positive number. The error is also reported when only the key is written and the value is left blank. To use the default (0.15), do not write the key.

- **K_POINTS: vol_density must be a number ..., got ...**

  ``vol_density`` of ``K_POINTS`` is not a number. The error is also reported when only the key is written and the value is left blank. When ``vol_density`` is not used, do not write the key.

- **K_POINTS: kshifts must be a list of three values, each 0 or 1, got ...**

  ``kshifts`` of ``K_POINTS`` (the shifts of the mesh) is given as a list of three values, each 0 or 1, as in ``[1, 1, 1]``.

- **mode 'bands' requires a band-path K_POINTS option such as 'crystal_b' (got option '...').**

  In a task with ``mode: bands``, ``option`` of ``K_POINTS`` has to name a band path. When ``option`` is not written it counts as ``automatic``, which gives this error. Give ``option: crystal_b`` (see :ref:`sec-cif2x-qe-bands`).

- **K_POINTS: no high-symmetry path could be determined for this structure; ...**

  No path through the high-symmetry points could be found for the structure. The path is chosen from the table that pymatgen holds for each type of lattice, and some structures have no path there. A rectangular cell without symmetry (a molecule placed in a box, for example) has a path or not, depending on the version of pymatgen. Write the lines of the k points in ``data`` of ``K_POINTS``; the lines are written out as they are.

- **K_POINTS option 'tpiba_b' is not generated automatically; ...**

  cif2x can generate a path for ``crystal_b`` only. To use ``tpiba_b``, write the lines of the k points in ``data`` of ``K_POINTS``; the lines are written out as they are.

- **K_POINTS 'line_npoints' must be a positive integer (got ...).**

  Give ``line_npoints`` (the number of points between two high-symmetry points) as an integer of 1 or more.

- **K_POINTS 'path' must be a list of label sequences ..., not a flat list of labels.**

  ``path`` is written as a list of lists: one list of labels for every continuous stretch of the path. The brackets are doubled also when the path has one stretch only.

  .. code-block:: yaml

      K_POINTS:
        option: crystal_b
        path: [['\Gamma', 'X', 'W'], ['L', '\Gamma']]

- **unknown high-symmetry label '...'. Available: ...**

  ``path`` has a label that is not among the high-symmetry points of the structure. The message lists the labels that can be used. The label of the :math:`\Gamma` point is ``\Gamma`` (not ``G`` or ``Gamma``). In YAML, write it in single quotes, as in ``'\Gamma'``.

- **use_ibrav: ...**

  ``use_ibrav: true`` was given in the ``structure`` section, but the structure could not be converted to the ``ibrav`` form of Quantum ESPRESSO: the space group is not supported (space group ... is not supported), the directions of the magnetic moments cannot be carried over through the conversion (the lattice transformation is not a rotation), or the converted structure does not agree with the original one (does not match the original structure). Give ``use_ibrav: false`` to have the lattice vectors written to ``CELL_PARAMETERS``.

- **template file ...: QE template: ...**

  The template of Quantum ESPRESSO cannot be read: a namelist of the same name is written twice (namelist &... appears more than once), or a namelist has a fault in its format (cannot parse namelists). The latter is reported for a quote of a string that is not closed, among other things. Check that the quotes of the template are paired.

  Most faults in the format of a namelist do not give an error. See "What is written in the template does not appear in the output" under "When the result is not what you expected".

Warnings of Quantum ESPRESSO
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The input files are generated even when a warning is shown. The end of each entry says whether the warning can be ignored or the generated input file should be checked.

- **Warnings: pp_file / cutoff_file / pseudo_dir not specified or not found**

  A warning is emitted (and the run continues) when these parameters are not given in the ``optional`` section, or when the specified path does not exist. Check that the paths of the pseudo-potential index file (``pp_file``), the cutoff index file (``cutoff_file``), and the pseudo-potential directory (``pseudo_dir``) are correct. ``pp_file`` is required as soon as ``ATOMIC_SPECIES`` is generated or ``nbnd`` is left blank: the run then stops with **ATOMIC_SPECIES: optional.pp_file ... is required** or **nbnd is left blank but ...**.

  A warning about a parameter that is not used can be ignored: for example **pseudo_dir ... not found** when the cutoffs are taken from ``cutoff_file`` and no UPF files are in place, and **cutoff_file not specified** when ``ecutwfc`` and ``ecutrho`` are given as values.

- **<path of the UPF file>: [Errno 2] No such file or directory: ...**

  The cutoffs or the valence charge were to be read from a UPF file, but the file is not in ``pseudo_dir``. cif2x turns to the UPF file when ``cutoff_file`` has no row for the pseudo-potential, and when the row is there but its ``ecutrho`` cell is empty. If ``ecutwfc`` cannot be found, the error **cutoff information (ecutwfc) not found** follows. When the input file is generated, check that ``ecutwfc`` and ``ecutrho`` are written in it. If ``ecutrho`` is not written, pw.x uses its default (four times ``ecutwfc``).

- **unparseable cutoff value ...; treated as unspecified**

  The ``ecutwfc`` or ``ecutrho`` column of ``cutoff_file``, or the ``zval`` column of ``pp_file``, has a value that cannot be read as a number. The value counts as not given, and the UPF file is looked up. Check the CSV file.

- **ecutrho not suggested for element(s) ...; covered by the 4*ecutwfc floor**

  Some elements have a value of ``ecutrho`` and some have none. The ``ecutrho`` that is written is the larger of the maximum among the elements that have a value and four times ``ecutwfc``. An element without a value thus gets the default of pw.x or more, so the warning can be ignored in most cases.

- **overwrite calculation to ...**

  ``calculation`` is written in ``&control`` of the template or of ``content``, and its value was replaced by ``mode`` of the task. ``calculation`` always takes the value of ``mode``. The warning is shown also when the value that was written is the same as ``mode``. It can be ignored. To get rid of it, remove the line with ``calculation`` from the template.

- **... is empty; skipped** / **namelist section &... is empty; skipped**

  A key whose value is blank, or a namelist with nothing in it, was left out of the output. The beginning of the message names the namelist and the key in the form ``system.degauss``. Only certain items, such as ``ecutwfc`` and ``nbnd``, can be left blank for cif2x to fill in (see :ref:`sec-cif2x-qe-generated`). For any other key, write a value or remove the key. Check that no namelist that pw.x needs even when it is empty, such as ``&electrons``, has been left out.

- **card ... is empty; skipped**

  A card left blank (``CELL_PARAMETERS:``, for example) was left out of the output. cif2x generates the cards only for a task whose ``mode`` is ``scf``, ``nscf``, ``relax``, ``vc-relax``, or ``bands``. For any other ``mode``, what is written in ``content`` is written out as it is, so there is nothing to write for a blank card. If the input was meant for pw.x, check the spelling of ``mode`` (see "Nothing about the structure is written" under "When the result is not what you expected").

- **nspin = 2 given but the magnetic moments are not collinear; switching to noncolin.**

  ``nspin: 2`` was given, but the magnetic moments of the structure data are not collinear, so the calculation was switched to a non-collinear one (``noncolin = .true.``). ``nspin`` is not written to the output. For a collinear calculation, give ``noncolin: false`` instead of ``nspin`` (the next entry). If the warning is shown although the moments are nearly collinear, adjust ``tol_deg`` of the ``structure`` section (the angle within which moments count as collinear, 5 degrees by default).

- **noncolin: false given but the magnetic moments are not collinear; ...**

  ``noncolin: false`` was given for structure data with non-collinear moments, so the output is that of a collinear calculation (``nspin = 2``). The moments are projected on the axis of the first finite moment. Check that the generated ``starting_magnetization`` is what you intend.

- **starting_magnetization(i): moment ... muB exceeds the valence charge ... of ...; clipped to ±1**

  A moment of the structure data is larger than the valence charge of the pseudo-potential, so ``starting_magnetization`` was clipped to ±1. Check the unit of the moments of the structure data (Bohr magnetons) and the values of the ``zval`` column of ``pp_file``.

- **generate_k_points: passing through unrecognized option '...'**

  ``option`` of ``K_POINTS`` is not one of the values for which cif2x can generate the k points (``automatic``, ``crystal``, ``gamma``, ``crystal_b``). No k points are generated in this case, and the lines written in ``data`` are written out as they are. Without ``data``, only the heading line is written. If the option was given on purpose, as with ``tpiba``, the warning can be ignored as long as ``data`` is written. A misspelling such as ``automatc`` gives this warning as well, so check the value of ``option``.

- **band path: The input structure does not match the expected standard primitive! The path may be incorrect. Use at your own risk.**

  This is a warning of pymatgen, given when a band path (``option: crystal_b``) is generated. It is shown for the ``respack`` target as well. The coordinates of the high-symmetry points are defined for the standard primitive cell of pymatgen. When the structure given differs from that cell in its orientation only, cif2x uses the coordinates as they are. When it is a primitive cell with other basis vectors, cif2x converts the coordinates to the cell that is written. The warning is shown in neither of these cases, and then the path that is written is not necessarily right for the lattice of ``CELL_PARAMETERS``.

  - For a conventional cell, give ``use_primitive: true`` in the ``structure`` section. With ``NaCl.cif`` of ``sample/cif2x/qe/NaCl`` (a conventional cell), this removes the warning.
  - For a supercell, the warning cannot be avoided. The path is that of the original primitive cell.
  - For structure data with magnetic moments, the warning is shown when the magnetic unit cell is larger than the non-magnetic primitive cell, and when the basis vectors of the primitive cell are chosen in another way than in the standard cell. The path is found for the structure without its magnetic moments, and the coordinates are not converted.
  - If the warning remains with ``use_primitive: true`` (structure data with magnetic moments, for example), give the standard primitive cell of pymatgen as the structure data (it is obtained with ``get_primitive_standard_structure(international_monoclinic=False)`` of ``SpacegroupAnalyzer``).

  No warning is given for a cell that differs from the standard primitive cell in its orientation only. A CIF file does not hold the orientation of the lattice vectors, so the cell that is read may be oriented differently from the standard cell of pymatgen; when the edge lengths, the angles, and the arrangement of the atoms agree, the path applies as it is. With ``-v``, the line **band path: the cell is the standard primitive cell in another orientation** is shown in that case. No warning is given either for a primitive cell with other basis vectors (which ``use_primitive: true`` gives for body-, face- and base-centred lattices and for rhombohedral lattices); the line **band path: the cell is a primitive cell with other basis vectors than the standard one; the path is converted to this cell** is shown then.

- **band path: 'magmom' entry found in site properties but will be ignored for the Setyawan and Curtarolo convention.**

  This is a warning of pymatgen, given when a band path is generated for magnetic structure data. The path through the high-symmetry points is found from the crystal structure without its magnetic moments. If the magnetic unit cell is the same as the non-magnetic primitive cell, the warning can be ignored. If it is not, the warning **band path: The input structure does not match ...** above is shown as well.

VASP
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **POTCAR: ...** (VASP)

  The POTCAR could not be assembled: ``pp_file`` or ``pseudo_map`` could not be read or has a fault (a missing column, an element listed twice, an empty entry), an element has no row in ``pp_file``, a POTCAR file could not be read, is not a valid POTCAR file or holds the POTCARs of several elements, neither ``pp_file`` nor ``PMG_VASP_PSP_DIR`` is set, or pymatgen found no POTCAR for the functional and symbol. Fix the ``optional`` section (see :ref:`sec-cif2x-vasp`), or set ``content.potcar.skip: true`` to omit the POTCAR deliberately.

- **KPOINTS: no k-point setting is given** (VASP)

  Neither ``kpoints`` in ``content`` nor a ``KPOINTS`` file in ``template_dir`` is given, and the INCAR does not set ``KSPACING``. Add ``kpoints`` to ``content`` (for example ``type: gamma_automatic`` with ``kpoints: [6, 6, 6]``), put a ``KPOINTS`` file in ``template_dir``, or set ``KSPACING`` in the INCAR to let VASP determine the mesh.

- **kpoints: unknown type '...'** (VASP)

  ``type`` of ``content.kpoints`` has a value that is not supported. The message lists the values that can be given (see :ref:`sec-cif2x-vasp-parameters`).

- **template_dir not found: ...** (VASP)

  The directory given as ``template_dir`` of the task does not exist. The path is taken relative to the directory in which cif2x is run.

The following three are warnings. The input files are generated.

- **POSCAR: the species line is '...': an element is in more than one group, ...** (VASP)

  The atoms of one element are not contiguous in the structure data (a file in POSCAR format with the order ``Na Cl Na Cl``, for example). VASP counts every group of an element as a species of its own, so the ``POTCAR`` repeats the element once for every group. INCAR tags that take one value per species, such as ``MAGMOM`` and ``LDAUU``, need one value per group. If the order is not intended, put the atoms of the structure data together element by element. A structure read from a CIF file comes out grouped by element and does not give this warning (:ref:`sec-cif2x-vasp-generated`).

- **MAGMOM vectors are written in cartesian coordinates of the POSCAR cell, but SAXIS is set: ...** (VASP)

  ``MAGMOM`` was generated from structure data with non-collinear magnetic moments, but ``SAXIS`` is set in the INCAR. cif2x writes ``MAGMOM`` in the cartesian coordinates of the cell of the ``POSCAR``, whereas VASP takes the directions relative to ``SAXIS``. Check that the directions of the generated ``MAGMOM`` are what you intend, or write ``MAGMOM`` in ``incar`` of ``content`` (a value that is written is used as it is).

- **selective_dynamics is set: ...** (VASP)

  The structure data carry flags that fix atoms (a file in POSCAR format with a ``Selective dynamics`` line, for example). The flags are written to the ``POSCAR`` as they are. Check that this is intended. When ``fix_species`` of ``content.poscar`` is given, the flags of the structure data are not used and are replaced by those determined from ``fix_species`` (no warning is given then).

OpenMX
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **precision must be one of quick, standard, precise** (OpenMX)

  ``precision`` of the task has a value that is not supported. Give one of ``quick``, ``standard``, and ``precise``.

- **OpenMX: element '...' is not in the built-in pseudo-atomic orbital table** (OpenMX)

  The structure data contain an element that is missing from the table of pseudo-atomic orbitals and pseudo-potentials built into cif2x. No OpenMX input file can be generated from structure data that contain this element.

- **OpenMX: no pseudopotential variant '...' for ...** (OpenMX)

  ``vps_variant`` of the ``optional`` section names a pseudo-potential that the element does not have. The message lists the names that can be given (see :ref:`sec-cif2x-openmx-parameters`).

- **the structure data carry non-collinear magnetic moments** (OpenMX)

  Structure data with non-collinear magnetic moments were given. The OpenMX target can generate the initial numbers of electrons for collinear moments only. For a non-collinear calculation, generate the input file from structure data without moments, and rewrite ``Atoms.SpeciesAndCoordinates`` by hand.

- **optional.vps_variant must be a mapping of element to variant (for example {Fe: S}).** (OpenMX)

  ``vps_variant`` of the ``optional`` section is written as a relation of elements to the variants of their pseudo-potentials. The error is reported when a value is written directly, as in ``vps_variant: S``.

  .. code-block:: yaml

      optional:
        vps_variant:
          Fe: S

- **atom N (...): moment ... muB exceeds the ... valence electrons of its pseudopotential.** (OpenMX)

  A magnetic moment of the structure data is larger than the number of valence electrons of the pseudo-potential of the element, so the initial numbers of up-spin and down-spin electrons cannot be made. Check the values and the unit (Bohr magnetons) of the moments of the structure data.

- **OpenMX: the keyword '...' has no value; it is not written to the input file.** (OpenMX)

  This is a warning. A keyword whose value is left blank in ``content`` is not written to the input file (also when the template has the same keyword, which then is not written either). The OpenMX target has no keywords that are filled in when left blank. Write a value, or remove the keyword.

AkaiKKR
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **AkaiKKR: 'go' is not given** (AkaiKKR)

  ``go`` is given neither in the template nor in ``content``. Give ``go`` in one of them (for example ``go: go``).

- **akaikkr: ...** (AkaiKKR)

  The crystal structure data could not be converted to an AkaiKKR input: the standardized conventional cell could not be built (the conventional standard cell could not be built), the shape of the conventional cell does not agree with the type of the Bravais lattice (does not have the shape of the ... lattice), the number of sites obtained differs from that of the standard primitive cell (the KKR cell has ... sites), or the structure contains an unknown element (unknown element). Check the lattice parameters, the atomic coordinates, and the occupancies of the structure data (see :ref:`sec-cif2x-akaikkr-generated`).

- **AkaiKKR: '...' in content ..., but the structure has ... types; it is not used.** (AkaiKKR)

  This is a warning. ``rmt`` or ``field`` of ``content`` is not a list with as many values as there are types, so it was not used (the message says has ... values for a list of another length, and is not a list for a value that is not a list). The default, 0.0, is written to the output. Check the number and the order of the types in the output of ``--dry-run``, and give one value for every type (:ref:`sec-cif2x-akaikkr-generated`).

RESPACK
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **target 'respack' requires structure.use_primitive: true and use_ibrav: false** (RESPACK)

  The ``respack`` target needs ``use_primitive: true`` and ``use_ibrav: false`` in the ``structure`` section, because the path through the high-symmetry k points is worked out for the primitive cell.

- **respack: ...** / **respack template: ...** / **respack content: ...** (RESPACK)

  The template or ``content`` of the RESPACK input has a fault. The errors are reported in cases such as the following. For the conditions, see :ref:`sec-cif2x-filespec-respack`.

  - The template holds a namelist other than ``&param_*``. There is something outside the namelists elsewhere than right after ``&param_wannier`` (the initial guess) and right after ``&param_visualization`` (the list of numbers for ``N_write_wannier``).
  - ``N_wannier`` is not a positive integer. The energy window is missing, or its lower bound is not below its upper bound. With the bands chosen by index (``flg_specify_bandindices``), ``bandindex_min`` and ``bandindex_max`` are not right.
  - The number of lines of the initial guess does not agree with ``N_initial_guess`` or ``N_wannier``. An orbital name is none of ``s``, ``px``, ``py``, ``pz``, ``dxy``, ``dyz``, ``dz2``, ``dzx``, ``dx2``. A line has the wrong number of items. The initial guess is given both in the template and in ``initial_guess`` of ``content``.
  - ``initial_guess`` of ``content`` is not written correctly (the three keys ``element``, ``orbitals``, ``exponent`` are needed). The element given is not in the structure.
  - ``dense`` is not three integers. ``N_write_wannier`` and the count or the values of the list of numbers do not agree.

  An error of this form is also reported when no path through the high-symmetry points can be found for the structure (no high-symmetry path could be determined).

- **task N: unsupported mode '...' for target 'respack' (use scf, nscf, bands, or respack).** (RESPACK)

  ``mode`` of a task of the ``respack`` target can only be ``scf``, ``nscf``, ``bands`` (inputs of Quantum ESPRESSO), or ``respack`` (the input of RESPACK). Unlike the Quantum ESPRESSO target, it does not accept any other ``mode`` (``dos``, for example).

- **respack task: 'template' is required.** / **respack template not found: ...** / **failed to parse RESPACK template '...': ...** (RESPACK)

  A task with ``mode: respack`` needs a template of the RESPACK input. The errors are reported when ``template`` is not given for the task, when the file named there does not exist, and when it cannot be read as namelists. The path is taken relative to the directory in which cif2x is run. If the file cannot be read, check that the quotes are paired and that every namelist is closed by ``/``.

- **respack: no initial guess is given, so N_initial_guess = 0 is written. ...** (RESPACK)

  This is a warning. The initial guess of the Wannier functions is neither in the template nor in ``initial_guess`` of ``content``. The input is written with ``N_initial_guess = 0``, which ``calc_wannier`` of RESPACK does not accept. Give the initial guess (:ref:`sec-cif2x-respack-initial-guess`).

- **respack: &... has '...', which RESPACK (20240804) does not have in that namelist; ...** (RESPACK)

  This is a warning. The template or ``content`` has a variable name that the namelist does not have in RESPACK (version 20240804). The value is written as it is, but the RESPACK programs stop while reading a namelist with a name they do not know. Check the spelling of the name.

- **calc_wannier stops with wrong input: nigs/=n_occ** (RESPACK)

  This is a message of ``calc_wannier`` of RESPACK: ``N_initial_guess`` is not equal to ``N_wannier``. With an input from cif2x this happens when no initial guess was given (``N_initial_guess = 0``), in which case cif2x gave the warning above. Give the initial guess (:ref:`sec-cif2x-respack-initial-guess`).

Templates, parameter sets, and output
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **cannot read template file ...** (Quantum ESPRESSO, OpenMX, AkaiKKR)

  The file given as ``template`` of the task cannot be read. The path is taken relative to the directory in which cif2x is run.

- **template file ...: ...** (OpenMX, AkaiKKR)

  The template has a fault in its format. The message gives the name of the template file and says what is wrong. For OpenMX, this is a line with a keyword and no value, a block that is not closed, or a block closed by another name; the line number is given as well. For AkaiKKR, this is a file that ends before all items up to the atomic positions are given (the message names the item that was expected), or an option block that is not closed. For Quantum ESPRESSO, see **template file ...: QE template: ...** above.

- **parameter set: ...**

  A parameter set (``${...}``) is not written correctly: the content of ``${...}`` is neither a list nor ``range(...)`` (cannot parse), ``${...}`` is written as part of a value (must be the whole value of a parameter), or the number or the values of the arguments of ``range()`` are wrong. For the format, see :ref:`sec-cif2x-sweep`.

- **file error: ...**

  A file could not be read or written: the output directory cannot be made (a file of the same name exists, or there is no write permission), the disk is full, and the like. Check the path given in the message.

.. _sec-troubleshooting-symptoms:

When the result is not what you expected
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The entries below give, symptom by symptom, the causes of a generated input file that is not what you expected although no error was reported. The details are in the places that each entry refers to. ``--dry-run`` and ``-v`` (:ref:`sec-troubleshooting-howto`) make it easier to check.

- **A file given by a relative path is not found**

  A relative path written in the ``optional`` section or in a task (``pp_file``, ``pseudo_dir``, ``template``, and so on) is taken relative to the directory in which cif2x is run, not to the place of the input parameter file. Run cif2x in the directory of the input parameter file, or write absolute paths.

- **Cards such as CELL_PARAMETERS, or ibrav, nat, and ntyp, are not written** (Quantum ESPRESSO)

  These are written only when their keys (the card names) appear in the template or in ``content``. Write the keys; their values may be left blank ("Only the keys that are written are generated" in :ref:`sec-cif2x-qe-generated`). ``calculation`` of ``&control`` is not written either unless ``&control`` is written. The same holds for ``&ions`` and ``&cell``, which ``relax`` and ``vc-relax`` need: they are not written unless they are given, and no warning is shown (:ref:`sec-cif2x-qe-bands`).

- **Nothing about the structure is written** (Quantum ESPRESSO)

  A task whose ``mode`` is none of ``scf``, ``nscf``, ``relax``, ``vc-relax``, and ``bands`` is treated as the input of a program other than pw.x, and what is in ``content`` and in the template is written out as it is. A misspelling such as ``mode: scff`` is not an error; neither ``calculation`` nor the items determined by the structure nor the cutoffs are written. The warnings **... is empty; skipped** and **card ... is empty; skipped** are shown, one after another, for the keys and cards that were left blank; take them as a hint to check the value of ``mode``.

- **A value written in the template or in content turns into another value** (Quantum ESPRESSO)

  ``ibrav`` and the lattice parameters, ``nat``, ``ntyp``, ``calculation``, and the content of the cards ``CELL_PARAMETERS``, ``ATOMIC_SPECIES``, ``ATOMIC_POSITIONS``, and ``K_POINTS`` are replaced by what cif2x obtains from the structure data and the settings of the task, whatever is written. A mesh written in ``K_POINTS`` of the template, for example, is not used. Give the mesh by ``grid`` of ``K_POINTS`` in ``content`` (:ref:`sec-cif2x-qe-generated`).

- **What is written in the template does not appear in the output** (Quantum ESPRESSO)

  A fault in the format of a namelist of the template does not give an error in most cases; only the part that could be read is used. A line without its ``=`` (``prefix 'pwscf'``), for example, is ignored without a message. Compare the output of ``--dry-run`` with the template. When ``content`` has the same key, the value of ``content`` is used.

- **The cutoffs are not the values you expected** (Quantum ESPRESSO)

  For ``ecutwfc`` and ``ecutrho`` left blank, the largest of the values of the elements is written. For each element, the value of its row in ``cutoff_file`` is used if there is one, and it takes precedence over the value of the UPF file. When the ``ecutrho`` found is less than four times ``ecutwfc``, it is raised to that value. A value that is written is written out as it is ("Items filled in when left blank" in :ref:`sec-cif2x-qe-generated`).

- **The k-point mesh is not what you expected** (Quantum ESPRESSO)

  The mesh is determined by the first of ``grid``, ``vol_density``, and ``k_resolution`` that is given. When none is given, the default of ``k_resolution`` (0.15) is used. A mesh determined from ``vol_density`` or ``k_resolution`` depends on the size of the cell, so the numbers of divisions change with ``use_primitive`` and ``supercell``. For ``sample/cif2x/qe/NaCl``, the mesh is :math:`8 \times 8 \times 8` for the conventional cell, :math:`13 \times 13 \times 13` for the primitive cell, and :math:`4 \times 4 \times 4` for a :math:`2 \times 2 \times 2` supercell (K_POINTS in :ref:`sec-cif2x-qe-parameters`).

- **The number of atoms differs from that of the structure data file**

  ``use_primitive: true`` of the ``structure`` section converts the cell to the primitive cell, and ``supercell`` enlarges it. ``use_ibrav: true`` of Quantum ESPRESSO converts the cell to the primitive cell as well. The AkaiKKR target always uses the standard cell found by the symmetry analysis, whatever these settings are (:ref:`sec-cif2x-fileformat`, :ref:`sec-cif2x-akaikkr-generated`). With ``-v``, the list of the atoms that cif2x works with is shown.

- **The species names carry numbers, or there are more species than elements** (Quantum ESPRESSO)

  For structure data with magnetic moments, atoms of one element with different moments are separate species and are numbered, as in ``Fe0`` and ``Fe1`` ("Magnetic structure data" in :ref:`sec-cif2x-qe-generated`). For the OpenMX target, atoms of one element are one species even when their moments differ (:ref:`sec-cif2x-openmx-generated`).

- **The spin polarization is not set as you expected**

  cif2x generates the items of the spin polarization only when the structure data carry magnetic moments.

  - Quantum ESPRESSO: with ``nspin: 2`` for structure data without moments, ``nspin = 2`` is written but no ``starting_magnetization`` is generated. Write it in ``content``. With ``nspin: 1`` for magnetic structure data, no items of the spin are generated (:ref:`sec-cif2x-qe-parameters`).
  - VASP: ``MAGMOM`` and ``ISPIN`` that are given are used as they are (:ref:`sec-cif2x-vasp-generated`).
  - OpenMX: when the template says ``scf.SpinPolarization off``, it stays ``off`` even for magnetic structure data. Remove the line from the template, or give ``on`` in ``content`` ("Spin polarization" in :ref:`sec-cif2x-openmx-generated`).

- **ENCUT or scf.energycutoff is not written** (VASP, OpenMX)

  Only the Quantum ESPRESSO target finds cutoffs from the pseudo-potentials. For VASP and OpenMX, an item that is written neither in the template nor in ``content`` is not written, and the default of the program is used (:ref:`sec-cif2x-vasp-generated`, :ref:`sec-cif2x-openmx-generated`).

- **No POTCAR is generated** (VASP)

  ``skip: true`` is given in ``content.potcar``. The samples under ``sample/cif2x/vasp`` have this setting so that they run without POTCAR files. To generate the POTCAR, remove the setting and give the place of the POTCAR files in the ``optional`` section (:ref:`sec-cif2x-vasp-tutorial-potcar`).

- **The values given for rmt or field have no effect** (AkaiKKR)

  ``rmt`` and ``field`` of ``content`` are given as lists with as many values as there are types. A list of another length is not used, and the warning **AkaiKKR: '...' in content ..., but the structure has ... types; it is not used.** is shown. The number and the order of the types can be checked in the output of ``--dry-run`` (:ref:`sec-cif2x-akaikkr-generated`).

- **${...} is not expanded** (RESPACK)

  Parameter sets do not apply to a task with ``mode: respack`` (:ref:`sec-cif2x-sweep`).

.. _sec-troubleshooting-pymatgen:

Warnings of pymatgen
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The structure data and the POTCAR files are read with pymatgen, so warnings of pymatgen may be shown. Unlike the messages of cif2x, they give a file name and a line number, the kind of the warning and then its text, followed by the line of the program on the next line, as below.

.. code-block:: text

    .../site-packages/pymatgen/io/cif.py:1817: UserWarning: Issues encountered while parsing CIF: 4 fractional coordinates rounded to ideal values to avoid issues with finite precision.
      return parser.parse_structures(primitive=primitive)[0]

The run continues and the input files are generated. The ones that are shown often are listed below. What follows ``Issues encountered while parsing CIF:`` is what pymatgen did while reading the CIF file.

- **... fractional coordinates rounded to ideal values to avoid issues with finite precision.**

  Fractional coordinates of the CIF file that are 1/3 or 2/3 cut short, such as ``0.3333`` and ``0.6667``, were replaced by the exact values. This is shown often for hexagonal and trigonal structures. The coordinates in the generated input are of the form ``0.333333``. The warning can be ignored.

- **Skipping relative stoichiometry check because CIF does not contain formula keys.**

  The CIF file has no item for the chemical formula (``_chemical_formula_sum`` and the like), so the composition of the structure that was read was not compared with it. This is shown for ``sample/cif2x/qe/FeRh05Pt05``, among others. The warning can be ignored.

- **No _symmetry_equiv_pos_as_xyz type key found. Spacegroup from _symmetry_space_group_name_H-M used.**

  The CIF file has no list of symmetry operations, so the operations were derived from the symbol of the space group. Check in the output of ``-v`` or in the generated input that the number of atoms is what you expect.

- **No magnetic symmetry detected, using primitive symmetry.**

  A CIF file with magnetic moments (mCIF) has no symmetry operations of a magnetic space group. The atoms and moments written in the file are used as they are. This is shown for an mCIF file written by pymatgen. Check in the output of ``-v`` that the atoms and the moments are what you expect.

- **POTCAR data with symbol ... is not known to pymatgen. Your POTCAR may be corrupted or pymatgen's POTCAR database is incomplete.** (VASP)

  The content of a POTCAR file that was read does not agree with the list of POTCARs that pymatgen holds. This is shown for a damaged POTCAR file, and also for a POTCAR of a version that is not in the list of pymatgen. The ``POTCAR`` is generated. Check where the POTCAR file comes from and which version it is; if these are in order, the warning can be ignored.

.. _sec-troubleshooting-pp-cutoff:

cif2x-pp-cutoff
---------------

The messages of ``cif2x-pp-cutoff`` (:ref:`sec-cif2x-pp-cutoff`) are written to standard error in the form ``<file name>: <what happened>``, without ``ERROR`` or ``WARNING``. A file that could not be read is left out of the table, and the remaining files are processed. The exit status is 0 even when some of the files could not be read. Check the number of rows of the table and the messages that were shown.

- **...: unknown pseudopotential file format**

  The file is not in UPF format (version 1 or 2). It is not included in the table.

- **...: [Errno 2] No such file or directory: ...**

  The file that was named does not exist. For a directory, ``[Errno 21] Is a directory`` is shown. Check the file name. When the files are given as ``pseudo/*.UPF``, mind the case of the extension (``.UPF`` and ``.upf``).

  For a pseudo-potential file, the file is skipped and the run continues. When the list file given by ``-f`` cannot be read, or the file given by ``-o`` cannot be written, a message of the same form is shown and the command exits with status 1 without writing the table.

- **...: cutoff info not found in header**

  The header of the UPF file lacks the suggested value of ``ecutwfc``, of ``ecutrho``, or of both. A value that is missing is taken from the "Suggested minimum cutoff" lines of ``PP_INFO``. If it is found there, the row is written to the table.

- **...: wfc_cutoff not found**

  Neither the header nor ``PP_INFO`` has a suggested value of ``ecutwfc``. The file is not included in the table. Many pseudo-potential files carry no suggested values (the norm-conserving ONCV ones, for example); write the row of the table by hand in that case, with the values that the distributor gives.

- **...: rho_cutoff not found; leaving the CSV cell blank**

  There is no suggested value of ``ecutrho``. The row is written to the table with an empty ``ecutrho`` cell. With this row, cif2x does not write ``ecutrho`` and leaves it to the default of pw.x (four times ``ecutwfc``). For ultrasoft and PAW pseudo-potentials the default may not be enough, so add the value by hand.

.. _sec-troubleshooting-sqs:

cif2x-sqs
---------

The messages of ``cif2x-sqs`` (:ref:`sec-cif2x-sqs`) have the same form as those of cif2x (``ERROR:cif2x-sqs:...``). The exit status is 1 for an error, and no CIF file is written. A message that starts with ``usage:`` reports an option that is missing or was given a value it does not take, with the name of the option; the exit status is then 2. With ``--workdir``, the whole output of ``mcsqs`` is kept in ``clusters.log`` and ``search1.log`` (one file for each instance) in that directory.

- **... not found: the programs of ATAT (mcsqs, corrdump and getclus) must be in PATH.**

  The programs of ATAT that are named were not found. ATAT is not installed together with cif2x. Install it, and add the directory that holds ``mcsqs`` to ``PATH``. ``corrdump`` and ``getclus`` are called by ``mcsqs`` and are in the same directory. Without ATAT, the search can be done by icet (``--method icet`` or ``--method icet-enum``).

- **the structure has no partially occupied site; ...**

  The structure data are an ordered structure, for which there is nothing to arrange. Such data can be given to cif2x as they are.

- **site N (...) has a total occupancy of ...; vacancies are not supported.**

  The occupancies of the site do not add up to 1. Vacancies are not supported. When the sum is off only by rounding (``0.33`` three times, for example), write the occupancies with more digits; a difference of up to 0.001 is accepted.

- **the sites shared by ... are equivalent apart from their occupancies, which differ; ...**

  The structure is partially ordered: two sites differ in nothing but the occupancies (Fe0.75Pt0.25 and Fe0.25Pt0.75 on the two sites of an L1\ :sub:`0` cell, for example). Neither ``mcsqs`` nor icet can make an SQS of it, and it is not supported.

- **cannot read '...' as a crystal structure: ...**

  The file could not be read as structure data of a crystal. The reason given by pymatgen follows the colon. Magnetic structure data (mCIF) with partially occupied sites are reported in this way (``Disordered magnetic structures not currently supported``). For a file that does not exist, ``structure file not found: ...`` is shown.

- **the output file '...' is the structure file itself; ...** / **the output file '...' cannot be written: ...**

  The file given by ``-o`` is the structure data that are read, or its directory does not exist or cannot be written to. This is checked before the search, so that a result is not lost. Give another name by ``-o``.

- **--tolerance cannot be used without --use-primitive.**

  ``--tolerance`` is the tolerance of the reduction to the primitive cell and has no meaning without ``--use-primitive``. Add ``--use-primitive``, or remove ``--tolerance``.

- **unknown clusters ...: give size:shell pairs separated by commas, ...**

  The value of ``--clusters`` is not of the form ``2:3,3:2,4:1``. The number of points is from 2 to 6 and may be given once; the shell is 1 or more.

- **the clusters (...) do not include the pairs: ...**

  The list given by ``--clusters`` replaces the default one, and it has no entry for the pairs. Without the pairs, an arrangement in which like atoms line up is reported as a perfect match. Add an entry such as ``2:3``.

- **no cluster of N points lies within ... angstrom: the entry ... of the clusters has no effect.** (warning)

  The lattice of the partially occupied sites has no cluster of that many points within the range of the entry, so that the entry does not enter the search. The CIF file is written. Give a wider range (a larger number after the colon) if clusters of this size are to be matched.

- **no partially occupied site has another one within ... angstrom, ...**

  The partially occupied sites are so far apart that no pair of them is found. There is nothing for an SQS to match in such a structure.

- **the composition does not fit a cell of this size: ...**

  On a group of equivalent sites, the number of atoms of the species that is named does not come out as an integer in a supercell of the size given by ``-n``. Change the size: where two species share a site half and half, the SQS must hold an even number of these sites. When the occupancies of the file are rounded so much that no number of atoms is near (``0.33`` for a third on many sites), write them with more digits.

- **work directory '...' exists and is not empty; ...**

  The directory given by ``--workdir`` holds files. Files of an earlier run could be taken for the result, so the search is not started. Give a new directory or an empty one.

- **mcsqs could not generate the clusters: ...**

  ``mcsqs`` did not write the list of clusters. The end of its output follows the colon.

- **mcsqs stopped with an error: ...**

  ``mcsqs`` ended with an error; the end of its output follows the colon, with the reason usually before the last word (``Aborting.``).

- **mcsqs found no structure within the search time of ... min; ...** / **mcsqs wrote no structure: ...**

  The search ended without a structure. Give a longer time by ``--search-time``, or a larger number of steps by ``--max-steps``. A large cell needs more time before the first structure is written.

- **the structure found ...**

  The structure that the search returned does not agree with the structure data: its number of atoms is not the one asked for, an atom is not on a site of the structure data, or a group of equivalent sites does not hold the atoms that the occupancies ask for (``the structure found does not keep the occupancies: ...``). No CIF file is written. With ``mcsqs``, this happens when ``--match-tol`` is so large that a wrong composition counts as a match; use a smaller value. With icet, it happens when inequivalent sites share the same species: icet fixes their composition in all, not on each of them; use ``mcsqs``, or another size.

- **icet not found: ...**

  ``--method icet`` or ``--method icet-enum`` was given, and the Python package icet is not installed. icet is an optional dependency of cif2x; install it as described in :ref:`sec-cif2x-sqs`.

- **... cannot be used with the method '...'.**

  The options that are named have no counterpart in icet: ``--instances``, ``--temperature``, ``--wn``, ``--wd``, and ``--workdir`` with ``icet`` and ``icet-enum``, and also ``--search-time``, ``--seed``, ``--max-steps``, and a size of three integers (``-n 2x2x2``) with ``icet-enum``. Remove them, or use ``mcsqs``.

- **species with oxidation states (...) are not supported with icet; ...**

  The structure data hold species with oxidation states. Use ``mcsqs``, which keeps them, or remove the oxidation states from the structure data.

- **the sites shared by ... have different occupancies, which icet cannot express ...** / **... is on two kinds of partially occupied sites (...), which icet cannot express; ...**

  icet takes all the sites that share the same species as one sublattice with one composition, and fixes the number of atoms of a species in all, not on each kind of site. Sites that share the same species with different occupancies, and a species that is on two kinds of partially occupied sites, cannot be expressed in this way. Use ``mcsqs`` for such structure data.

- **icet goes through all the supercell shapes of ... primitive cells and has no time limit unless --search-time is given; ...** (warning)

  The annealing of icet is run in every shape of supercell of the size, and the number of shapes grows quickly with the size. The search goes on after this warning and may take very long. Give a time limit by ``--search-time``, or use a fixed shape (``-n 2x2x2``) or ``mcsqs``, which are quicker for a size like this.

- **finding the supercell shapes was stopped at half of the time limit: ...** (warning)

  With ``--search-time``, icet did not find all the shapes of supercell of the size in half of the time. The annealing is done in the shapes found up to then, so that a better shape may have been left out. Give a longer time, or a fixed shape (``-n 2x2x2``).

- **the time limit of ... min allows ... of the ... steps of the annealing; ...** (warning)

  The annealing of icet was run with fewer steps than ``--max-steps`` asks for (3000 for each shape by default), so that it ends within the time given by ``--search-time``. The CIF file is written. The number of steps depends on the speed of the computer, so the same seed need not give the same structure; when only a few steps are left for each shape, the structure is a poor one. Give a longer time, or a smaller size.

- **the time limit cannot be applied with this version of icet; ...** (warning)

  The installed version of icet lacks a function that cif2x uses to run the annealing in steps of its own. The search is run by icet as a whole, for the number of steps shown, without a time limit; an interrupt then writes no structure.

- **icet stopped with an error: ...**

  icet ended with an error; its message follows the colon.

- **the search was stopped by the time limit of ... min; ...** (warning)

  ``mcsqs`` was stopped at the time limit (one minute unless ``--search-time`` or ``--max-steps`` is given), and the best structure found so far was written. A longer search may give a better structure: repeat it with a longer ``--search-time`` or with ``--max-steps`` and compare the values of the objective function.

- **the search was interrupted; the best structure found so far is taken.** (warning) / **the run was interrupted; no structure is written.**

  The run was interrupted from the keyboard (Ctrl-C). During the search of ``mcsqs`` and during the annealing of ``icet``, the best structure found so far is written. Otherwise (while icet finds the supercell shapes or enumerates the arrangements, for example) nothing is written and the exit status is 130.

- **a seed is given without max_steps: ...** (warning)

  ``--seed`` was given without ``--max-steps``. The search is then stopped by the time limit, at a step that differs from run to run, so the same seed need not give the same structure. To obtain the same structure again, give ``--max-steps`` as well. The CIF file is written.

- **the magnetic moments of the structure are not carried over to the special quasirandom structure.** (warning)

  The structure data hold magnetic moments, which the search does not keep. The CIF file is written without them.

getcif
------

Common issues that may occur when running ``getcif`` and how to resolve them are summarized below. The messages of getcif have the same form as those of cif2x (``ERROR:getcif:...``). The exit status is 1 for an error. With ``--dry-run``, getcif only checks the input parameter file and sends no query to the Materials Project.

- **input file is empty**

  The input parameter file has no content (it is empty, or holds comments only). For a file that does not exist, ``[Errno 2] No such file or directory: ...`` is shown; for a file that cannot be read as YAML, the YAML error that starts with ``while parsing ...`` is shown, with the line and the column.

- **input file must be a mapping at the top level** / **'...' must be a mapping**

  The top level of the input parameter file, or one of the sections ``database``, ``option``, and ``properties``, is not a sequence of ``key: value`` lines. This is reported, for example, when the search conditions of ``properties`` are written as a list whose items start with ``-``. Write the search conditions as pairs of a keyword and a value, as follows (:ref:`sec-getcif-fileformat`).

  .. code-block:: yaml

      properties:
        band_gap: [1.0, 3.0]
        is_stable: true

- **The search returns no results**

  When the search conditions are too narrow, no material may match and the result becomes empty. Relax the conditions in ``properties``, or check the actual query sent to the database with the ``--dry-run`` option and revise the conditions.

- **API key not found**

  If no API key can be obtained, the connection to the Materials Project fails. ``getcif`` first reads the file specified by ``api_key_file`` in the ``database`` section (default ``materials_project.key``); a present file takes precedence and its first line that is neither blank nor a comment is used. If the default file is not found (or the file holds no key), key resolution is delegated to ``MPRester``, which falls back to the ``MP_API_KEY`` environment variable or the ``PMG_MAPI_KEY`` entry in the pymatgen configuration file ``~/.config/.pmgrc.yaml``. An explicitly named file that does not exist is reported as an error. Make sure a valid API key is provided by one of these means (see "Getting an API key" in :ref:`sec-getcif-tutorial`).

- **unknown field name ...** / **fields check failed** / **unknown query key ...** / **properties check failed**

  Specifying a non-existent item name in ``fields`` raises ``unknown field name`` followed by a ``fields check failed`` error. Likewise, specifying an unknown search-condition key in ``properties`` raises an ``unknown query key`` error. Refer to the list of fields and the table of search-condition keywords in :ref:`sec-getcif-params`, and check the spelling of the item names.

- **invalid value for ...: ... (...)**

  The value of a search condition of ``properties`` does not fit the type of its keyword. The message gives the keyword, the value that was written, and the reason, and is followed by ``properties check failed``. The main reasons are these.

  - **a range takes two values, [min, max]**: a keyword that takes a range (``band_gap``, for example) was given something other than a list of two values.
  - **illegal string: ...**: a range written as a string is not in the right form (``'1 2 3'``, for example). Write it as ``'1 ~ 3'``, or give the list ``[1, 3]``.
  - **could not convert string to float: ...** / **invalid literal for int() with base 10: ...**: a keyword that takes a number was given a value that cannot be read as a number.
  - **unknown ... '...'; choose from ...**: a keyword that takes one of a fixed set of names (``crystal_system``, ``has_props``, and so on) was given a name that is not in the set. The message lists the names that can be given.
  - **a string or a list of strings is expected** / **an integer or a list of integers is expected**: a keyword that takes a string or an integer (or a list of them) was given a value of another kind.

  For the type of each keyword, see the table in :ref:`sec-getcif-params`.

- **invalid fields parameter**

  The value of ``fields`` is neither a string nor a list. Give ``fields`` as a string with the names of the fields separated by spaces or line breaks, or as a list of the names.

- **API key file not found: ...**

  The file given as ``api_key_file`` in the ``database`` section does not exist. The default file (``materials_project.key``) may be absent without an error, but a file that is named explicitly has to exist.

- **API key file ... holds no key**

  This is a warning. The API key file exists, but it holds only blank lines and comment lines. The API key is then looked for in the environment variable ``MP_API_KEY`` or in the configuration file of pymatgen (see "API key not found" above). If there is no valid key there either, the query fails.
