.. _sec-cif2x-command:

Command reference
================================================================

cif2x
----------------------------------------------------------------

  Generate input files for first-principles calculation software

SYNOPSIS:

  .. code-block:: bash

    cif2x [-v][-q][--dry-run] -t target input_yaml material.cif
    cif2x [-v][-q][--dry-run] -t target --mp-id ID [--symprec PREC][--api-key-file FILE] input_yaml
    cif2x -h
    cif2x --version

DESCRIPTION:

  This program reads an input parameter file specified by ``input_yaml`` and a crystal data file specified by ``material.cif``, and generates a set of input files for first-principles calculation software. In the current version, the supported software includes Quantum ESPRESSO, VASP, OpenMX, and AkaiKKR, as well as the RESPACK workflow (Quantum ESPRESSO and RESPACK inputs).
  It takes the following command line options.

  - ``-v``, ``--verbose``

    increases verbosity of the runtime messages. When specified multiple times, the program becomes more verbose.
    
  - ``-q``, ``--quiet``

    decreases verbosity of the runtime messages. It cancels the effect of ``-v`` option, and when specified multiple times, the program becomes more quiet.

  - ``-t`` *target*, ``--target`` *target*

    specifies the target first-principles calculation software. The supported software for *target* is listed as follows; the names are case-insensitive:

    - ``QE``, ``espresso``, ``quantum_espresso``: generates input files for Quantum ESPRESSO.

    - ``VASP``: generates input files for VASP.

    - ``OpenMX``: generates input files for OpenMX.

    - ``AkaiKKR``: generates input files for AkaiKKR.

    - ``respack``: generates the RESPACK workflow — the Quantum ESPRESSO inputs (an ``scf`` task, plus optional ``nscf`` and ``bands`` tasks) and the RESPACK control file ``input.in`` (a ``mode: respack`` task). ``structure.use_primitive: true`` and ``use_ibrav: false`` are required. The high-symmetry k-path is the one pymatgen gives for the standardized primitive cell; cif2x converts its coordinates to the cell written to the QE inputs. When they cannot be converted (structure data with magnetic moments whose basis vectors differ from the standard ones), cif2x logs a warning. ``N_wannier`` and the energy windows are user physics supplied in the ``content``/template. The initial guess of the Wannier functions is written in the template right after ``&param_wannier`` or given by ``content.initial_guess``. Run order: ``scf`` → ``qe2respack`` → RESPACK (``calc_wannier`` and the others).

  - ``--dry-run``

    prints the generated input files to standard output instead of writing them to disk. This is useful for previewing the result without creating any files or directories.

  - ``input_yaml``

    specifies an input parameter file in YAML format.

  - ``material.cif``

    specifies crystal structure data file, in CIF (Crystallographic Information Framework) format or another format supported by pymatgen. It is optional when ``--mp-id`` is given.

  - ``--mp-id`` *ID*

    fetches the crystal structure for the Materials Project material id *ID* (for example ``mp-149``) directly, instead of reading ``material.cif``. Provide exactly one of ``material.cif`` or ``--mp-id``. The API key is resolved from ``--api-key-file`` (default ``materials_project.key``), then the ``MP_API_KEY`` environment variable, then the ``PMG_MAPI_KEY`` entry in the pymatgen configuration (``~/.config/.pmgrc.yaml``) -- the same way as ``getcif``.

  - ``--symprec`` *PREC*

    symmetry tolerance applied when writing the fetched structure (default ``0.1``, matching the Materials Project). ``--symprec 0`` disables symmetry refinement. Used only with ``--mp-id``.

  - ``--api-key-file`` *FILE*

    file containing the Materials Project API key (default ``materials_project.key``). The first line that is not blank and does not start with ``#`` is used; the file name is free. The default file may be absent (also when its name is given explicitly), in which case the key is taken from the environment or the pymatgen configuration; any other file given explicitly must exist, otherwise ``cif2x`` stops with an error. Used only with ``--mp-id``.

  .. note::

     ``--mp-id`` reproduces the ``getcif`` then ``cif2x`` flow by writing the fetched structure to a temporary CIF and reading it back; the Materials Project final structure is used (not a conventionalized cell). Because the structure passes through CIF, site properties such as magnetic moments are not carried over, and disordered (partial-occupancy) structures are rejected by the Quantum ESPRESSO generator -- the same limitations as the two-step flow.

  - ``-h``, ``--help``

    displays help and exits.

  - ``--version``

    displays version information.


.. _sec-cif2x-pp-cutoff:

cif2x-pp-cutoff
----------------------------------------------------------------

  Build the cutoff index file from pseudo-potential files

SYNOPSIS:

  .. code-block:: bash

    cif2x-pp-cutoff [-o output_csv] [--use-suggested] [-f list_file] [pp_file ...]
    cif2x-pp-cutoff -h

DESCRIPTION:

  This program reads pseudo-potential files in UPF format (versions 1 and 2) and writes the cutoff values they suggest as a table in CSV format, with the header line ``pseudofile,ecutwfc,ecutrho``. The table is the index file given by ``cutoff_file`` in the ``optional`` section of the input parameter file for Quantum ESPRESSO (see :ref:`sec-cif2x-qe-parameters`); with it, ``cif2x`` does not have to open the pseudo-potential files on every run.

  For each file, the values are taken from the header (the ``wfc_cutoff`` and ``rho_cutoff`` attributes of ``PP_HEADER``, or the "Suggested cutoff for wfc and rho" line of a UPF version 1 file), and what the header does not give is taken from the "Suggested minimum cutoff" lines of ``PP_INFO``. This is the lookup that ``cif2x`` itself applies to a pseudo-potential file. A value of ``0`` in the file means "not specified". The ``pseudofile`` column holds the file name without the directory, the form in which ``cif2x`` looks it up.

  A file that gives no ``ecutwfc`` is left out of the table with a warning; many pseudo-potential files (the norm-conserving ONCV sets, for example) carry no suggested cutoffs, and their rows have to be written by hand. When only ``ecutrho`` is missing, its cell is left blank; ``cif2x`` then omits ``ecutrho`` and ``pw.x`` applies its default.

  It takes the following command line options.

  - ``pp_file`` ...

    specifies the pseudo-potential files.

  - ``-f`` *list_file*, ``--filelist`` *list_file*

    reads the names of the pseudo-potential files from *list_file*, one per line. ``-`` reads them from the standard input. Files given as arguments are processed after those of the list.

  - ``-o`` *output_csv*, ``--output`` *output_csv*

    writes the table to *output_csv*. Without this option, or with ``-``, the table is written to the standard output.

  - ``--use-suggested``

    uses only the "Suggested minimum cutoff" lines of ``PP_INFO``, not the values of the header.

  - ``-h``, ``--help``

    displays help and exits.

  For example, the index of all the pseudo-potential files in ``pseudo/`` is built by:

  .. code-block:: bash

    $ cif2x-pp-cutoff -o cutoff.csv pseudo/*.UPF
