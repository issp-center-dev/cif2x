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


.. _sec-cif2x-sqs:

cif2x-sqs
----------------------------------------------------------------

  Make a special quasirandom structure of a disordered structure

SYNOPSIS:

  .. code-block:: bash

    cif2x-sqs -n N [-o output_cif] [--method METHOD] [--seed N] [--max-steps N] [--search-time MIN] [options] structure_file
    cif2x-sqs -h
    cif2x-sqs --version

DESCRIPTION:

  This program reads structure data with partially occupied (disordered) sites, such as an alloy or a mixed crystal, and writes a special quasirandom structure (SQS): an ordered supercell in which the atoms are placed so that the correlations between nearby sites come close to those of the random occupation. The result is a CIF file that ``cif2x`` reads like any other structure data. With it, input files can be generated for Quantum ESPRESSO, VASP, and OpenMX, which need an ordered structure (see :ref:`sec-cif2x-concepts`).

  The search is done by ``mcsqs`` of the Alloy Theoretic Automated Toolkit (ATAT). ATAT is not installed together with cif2x. Install it separately, and put the directory of its programs in ``PATH``; ``mcsqs``, ``corrdump``, and ``getclus`` are used.

  With ``--method icet`` or ``--method icet-enum``, the search is done by the Python package icet instead, and ATAT is not needed. icet is an optional dependency of cif2x: it is installed by ``python3 -m pip install ".[icet]"`` in the source directory of cif2x, or by ``python3 -m pip install icet``. icet is distributed as source code and is compiled during the installation, which needs a C++ compiler.

  ``mcsqs`` searches by a Monte Carlo method. The search ends when a structure is found whose correlations all match those of the random occupation, when the number of steps of ``--max-steps`` is reached, or at the time limit of ``--search-time``; in the last two cases the best structure found so far is written. Two runs give different structures in general. The same structure is obtained again only when both ``--seed`` and ``--max-steps`` are given, with the same ATAT. Make the structure once, keep the CIF file, and use this file for all the calculations that are to be compared.

  ``icet`` searches by simulated annealing, for the number of steps given by ``--max-steps``, and has no time limit; with ``--seed``, the same structure is obtained again. ``icet-enum`` goes through all the arrangements in all the supercells of the size given by ``-n`` and takes the best one, so that it always gives the same structure. The enumeration is for small cells: it takes less than a second for 16 atoms, and the time grows quickly with the size.

  On completion, one line is written to standard output with the name of the CIF file, the number of atoms, the composition, and the value of the objective function of ``mcsqs`` (the lower, the closer to the random occupation), or ``perfect match``. With icet, the value is that of the objective function of icet and is followed by ``(icet)``; the two programs define the objective function differently, so their values are not to be compared with each other. In the CIF file, the atoms are ordered by species.

  The following points should be noted.

  - Vacancies (sites whose occupancies add up to less than 1) are not supported.

  - The magnetic moments of the structure data are not carried over. The oxidation states are kept with ``mcsqs``; with icet, structure data whose species have oxidation states are not supported.

  - The number of atoms of each species must come out as an integer for the size given by ``-n``. A site shared half and half, for example, needs an even number of cells.

  - With icet, all the sites that share the same species form one sublattice with one composition. Sites that share the same species with different occupancies are therefore not supported; use ``mcsqs`` for them.

  - For AkaiKKR, the structure data with partially occupied sites can be used as they are (coherent potential approximation); an SQS is not needed.

  It takes the following command line options.

  - ``structure_file``

    specifies the structure data with partially occupied sites, in CIF format or another format supported by pymatgen.

  - ``-n`` *N*, ``--scaling`` *N*

    specifies the size of the SQS, and is required. With one integer (``-n 8``), the SQS holds that many cells of the structure data, and the shape of the supercell is chosen by the search. With three integers (``-n 2x2x2``), the cell is repeated that many times along the a, b, and c axes, and the shape is fixed; this form cannot be used with ``icet-enum``.

  - ``-o`` *output_cif*, ``--output`` *output_cif*

    writes the SQS to *output_cif*. The default is ``sqs.cif``.

  - ``--method`` *METHOD*

    specifies the program that searches: ``mcsqs`` (default), ``icet`` (simulated annealing of icet), or ``icet-enum`` (enumeration by icet).

  - ``--seed`` *N*

    specifies the seed of the random numbers. Without this option, the seed is taken from the clock. It cannot be used with ``icet-enum``.

  - ``--max-steps`` *N*

    stops the search after *N* Monte Carlo steps. With ``icet``, the default is 3000 steps for each shape of the supercell. It cannot be used with ``icet-enum``.

  - ``--search-time`` *MIN*

    stops the search after *MIN* minutes (``mcsqs`` only). The default is 1 minute; when ``--max-steps`` is given, there is no time limit unless this option is given as well.

  - ``--instances`` *N*

    runs *N* searches side by side, as separate processes, and takes the best of their results (``mcsqs`` only). With ``--seed``, the searches use the seeds *seed*, *seed* + 1, and so on. The default is 1.

  - ``--clusters`` *SIZE:SHELL,...*

    specifies the clusters whose correlations are matched, as the range for each number of points. The default ``2:3,3:2,4:1`` takes the pairs within shell 3, the triplets within shell 2, and the quadruplets within shell 1. Shell *n* of a site is the set of sites reached in *n* steps between nearest neighbours on the lattice of the partially occupied sites; the clusters are taken up to the longest distance in the shell. The distances are shown with ``-v``.

  - ``--use-primitive``

    reduces the structure data to the primitive cell before the search. The number of cells of ``-n`` then counts primitive cells.

  - ``--tolerance`` *TOL*

    specifies the tolerance used by ``--use-primitive``. The default is 0.01.

  - ``--temperature`` *T*, ``--wr`` *WR*, ``--wn`` *WN*, ``--wd`` *WD*, ``--match-tol`` *TOL*

    are passed to ``mcsqs`` as its options ``-T``, ``-wr``, ``-wn``, ``-wd``, and ``-tol`` (the temperature of the Monte Carlo search, the weights of the objective function, and the tolerance for matching the correlations). The defaults are 1, 1, 1, 0.5, and 0.001. With icet, ``--wr`` and ``--match-tol`` are passed as ``optimality_weight`` and ``tol`` (defaults 1 and 0.00001), and the other three cannot be used.

  - ``--reduction`` *ALGO*

    specifies the lattice reduction applied to the cell of the SQS: ``LLL`` (default), ``niggli``, or ``none``.

  - ``--workdir`` *DIR*

    (``mcsqs`` only) runs ``mcsqs`` in *DIR* and keeps its files there (``rndstr.in``, ``clusters.out``, ``bestsqs.out``, ``bestcorr.out``, and the logs). The directory must be new or empty. Without this option, a temporary directory is used and removed afterwards.

  - ``-v``, ``--verbose``, ``-q``, ``--quiet``

    increase and decrease the verbosity of the runtime messages, as for ``cif2x``.

  - ``-h``, ``--help``

    displays help and exits.

  - ``--version``

    displays version information.

  For example, an SQS of 8 cells (16 atoms) is made from the structure data of ``sample/cif2x/qe/FeRh05Pt05``, in which Rh and Pt each occupy half of one site, and is then given to ``cif2x``:

  .. code-block:: bash

    $ cif2x-sqs -n 8 --seed 1 --max-steps 100000 -o FeRhPt_sqs.cif FeRh0.5Pt0.5.cif
    FeRhPt_sqs.cif: 16 atoms (Fe8 Pt4 Rh4), objective function -4.780762
    $ cif2x -t qe input.yaml FeRhPt_sqs.cif

  With icet, the SQS of the same size is obtained by enumeration as follows:

  .. code-block:: bash

    $ cif2x-sqs --method icet-enum -n 8 -o FeRhPt_sqs.cif FeRh0.5Pt0.5.cif
    FeRhPt_sqs.cif: 16 atoms (Fe8 Pt4 Rh4), objective function -1.271046 (icet)
