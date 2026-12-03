.. _sec-cif2x-tutorial:

Tutorial
================================================================

The procedure to use the input file generator ``cif2x`` for first-principles calculation software consists of preparing an input parameter file, crystal structure data, and pseudo-potential files, and running the program ``cif2x``.
In the current version, the supported software includes Quantum ESPRESSO, VASP, OpenMX, and AkaiKKR, as well as the RESPACK workflow (Quantum ESPRESSO and RESPACK inputs).
In this tutorial, we will explain the steps along a sample for Quantum ESPRESSO in ``docs/tutorial/cif2x``.


Prepare an input parameter file
----------------------------------------------------------------

An input parameter file describes the content of input files for the first-principles calculation software.
An example is presented below. It is a text file in YAML format that contains options to crystal structure data, and contents of the input file used as an input for the first-principle calculation. See :ref:`file format <sec-cif2x-fileformat>` section for the details of specification.

In YAML format, parameters are given in dictionary form as ``keyword: value``, where ``value`` is a scalar such as a number or a string, or a set of values enclosed in ``[ ]`` or listed in itemized form, or a nested dictionary.

.. literalinclude:: ../../../../tutorial/cif2x/input.yaml
   :language: yaml


The input parameter file consists of ``structure``, ``optional``, and ``tasks`` sections.
The ``structure`` section specifies options to the crystal structure data.
The ``optional`` section holds global settings concerning the pseudo-potentials.

The ``tasks`` section describes inputs for the first-principles calculations. In case of generating multiple files for a series of calculations, the ``tasks`` section takes a list of parameter sets.
For each set, the calculation type is specified by the ``mode`` parameter: the ``scf``, ``nscf``, ``relax``, ``vc-relax``, and ``bands`` calculations of ``pw.x`` are supported, and a task of any other mode is written out as it is given (generic output).

The content of the output is given in ``content`` section.
The input files of Quantum ESPRESSO are composed of the parts in namelist format of Fortran90 starting from ``&keyword``, and the blocks called cards that start with keywords such as ``K_POINTS`` and end with blank lines. The ``content`` block holds namelist and cards in a form of nested dictionary.
Basically, the specified items are written to the input files as-is, except for several cases. If a keyword is left blank, its value will be obtained from the crystal structure data or other sources.

Besides, templates of the input files can be used. The content of the file given by the ``template`` keyword is considered as input data along with the entries in ``content`` block. When the entries of the same keywords appear both, those of the input parameter files will be used. Therefore, it is possible to use template files and overwrite some entries by the input parameter file as needed.
In the present example, the file (``scf.in_tmpl``) shown below is read as a template, and the entries on cutoff parameters as well as cards of CELL_PARAMETER, ATOMIC_SPECIES, ATOMIC_POSITIONS, K_POINTS are generated from the crystal structure data and pseudo-potential files. It is noted that the values of ``ecutwfc`` and ``ecutrho`` are overwritten by the empty lines.

.. literalinclude:: ../../../../tutorial/cif2x/scf.in_tmpl
   :language: fortran

	      
Generating input files
----------------------------------------------------------------

The program ``cif2x`` is executed with the input parameter file (``input.yaml``) and crystal structure data (``Co3SnS2_nosym.cif``) as follows.

.. code-block:: bash

  $ cif2x -t QE input.yaml Co3SnS2_nosym.cif

Before running, the following preparation concerning the pseudo-potentials is required.

- **Place the pseudo-potential files (.UPF)**: Put the Quantum ESPRESSO pseudo-potential files (in ``.UPF`` format) used in the calculation into the directory specified by ``optional.pseudo_dir`` in the input parameter file (``./pseudo`` in this example). The pseudo-potential files themselves are not bundled in the repository; obtain the files for the pseudo-potential library you use from sources such as PSlibrary or the official Quantum ESPRESSO pseudo-potential page.

- **Place the index file (CSV)**: Specify the index file that relates the element types to the pseudo-potential names by ``optional.pp_file`` (``./pseudo/pp_psl_pbe_rrkjus.csv`` in this example). The index file for PSlibrary (PBE, RRKJUS) used in this sample is bundled as ``docs/tutorial/cif2x/pseudo/pp_psl_pbe_rrkjus.csv``. When a different pseudo-potential library is used, prepare a similar file accordingly.

Note that ``optional.pseudo_dir`` is the directory in which cif2x looks for ``.UPF`` files to obtain information such as cutoff values, and it is independent of the Quantum ESPRESSO ``control.pseudo_dir`` in the generated input file (the path that ``pw.x`` refers to for pseudo-potentials at run time). The latter is given in the ``namelist`` of ``content``; if left blank, cif2x fills it from ``optional.pseudo_dir`` (``./pseudo`` in this example).

Run ``cif2x`` and a set of input files for Quantum ESPRESSO will be created. The output file is specified by ``output_file`` parameter of the input parameter file, and stored in the directory given by ``output_dir``. In this example, the input file for SCF calculation is created as ``./scf/scf.in``. Its content reads as follows.

.. literalinclude:: ../../../../tutorial/cif2x/scf/scf.in
   :language: fortran
   :force:

One can confirm that the cutoff values ``ecutwfc`` and ``ecutrho`` are obtained from the pseudo-potential files, that ``CELL_PARAMETERS``, ``ATOMIC_POSITIONS`` and the species in ``ATOMIC_SPECIES`` are derived from the crystal structure data, that the pseudo-potential file names in ``ATOMIC_SPECIES`` are taken from the ``optional.pp_file`` mapping, and that ``K_POINTS`` is generated from the ``content.K_POINTS`` setting (``grid: [8,8,8]`` in this example).

Samples for VASP, OpenMX, AkaiKKR, and RESPACK are provided under the ``sample/cif2x/`` directory of the repository.


Specifying parameter sets
----------------------------------------------------------------

In some cases, a series of input files should be generated with varying their parameter values. For example, the convergence is examined by modifying the cutoff values or grid resolution of k points. The input parameter can be given a list or a range of values, and the input files for every combination from the choices of parameter values are generated and stored in separate directories. To specify parameter set, a special syntax ``${...}`` is adopted.

.. code-block:: yaml

   content:
     K_POINTS:
       option: automatic
       grid:   ${ [ [4,4,4], [8,8,8], [12,12,12] ] }

When ``K_POINTS`` is given as above, the input files having the ``grid`` value to be ``[4,4,4]``, ``[8,8,8]``, ``[12,12,12]`` will be generated in the sub-directories,  ``4x4x4/``, ``8x8x8/``, ``12x12x12/``, respectively.

The same ``${...}`` syntax applies to every target, not only Quantum ESPRESSO;
the output sub-directory name is derived from the swept value. As in the example
above, each ``content:`` block below belongs to a ``tasks:`` entry. The swept key
sits wherever the parameter lives in ``content`` — for VASP under ``incar`` (or
``kpoints``/``poscar``/``potcar``); for OpenMX and AkaiKKR the ``content`` keys are
flat.

VASP — cutoff convergence:

.. code-block:: yaml

   content:
     incar:
       ENCUT: ${ [400, 600, 800] }

generates the input files in ``400/``, ``600/``, ``800/``.

OpenMX — energy-cutoff convergence:

.. code-block:: yaml

   content:
     scf.energycutoff: ${ [150, 200, 250] }

generates the input files in ``150/``, ``200/``, ``250/``.

AkaiKKR — Brillouin-zone-quality convergence:

.. code-block:: yaml

   content:
     bzqlty: ${ [12, 16, 20] }

generates the input files in ``12/``, ``16/``, ``20/``.

RESPACK workflow
----------------------------------------------------------------

cif2x can generate the whole set of input files for a workflow that leads to the cRPA package RESPACK: SCF/NSCF calculations with Quantum ESPRESSO, conversion with ``qe2respack``, and the RESPACK run itself. cif2x's role ends with generating the input files; it does not run any calculation. This section walks through the SrVO3 (cubic perovskite) example in the ``docs/tutorial/cif2x/respack`` directory and generates the three input files ``scf/scf.in``, ``nscf/nscf.in``, and ``input.in``.

Input parameter file
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../../tutorial/cif2x/respack/input.yaml
   :language: yaml

The ``tasks`` list holds three tasks: ``scf``, ``nscf``, and ``respack``. The ``scf`` / ``nscf`` tasks use the same format as the Quantum ESPRESSO target (``content.namelist`` plus cards). The RESPACK-specific points are:

- ``structure.use_primitive: true`` and ``use_ibrav: false`` are required: the high-symmetry k-path for RESPACK (pymatgen's ``HighSymmKpath``) assumes the standardized primitive cell.
- The ``nscf`` task sets ``nosym: true`` / ``noinv: true`` in ``system``, because ``qe2respack`` requires a uniform k-mesh that is not folded by symmetry; accordingly ``K_POINTS`` uses ``option: crystal``, which lists every k-point explicitly.
- ``nbnd`` is a physics parameter that reserves enough empty bands for the Wannier construction and the cRPA screening; the user chooses it (60 in this example).

RESPACK template
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The ``respack`` task builds ``input.in`` from the RESPACK namelist template given by ``template`` and from the crystal structure. The template consists of ``&param_*`` namelists only (content outside the namelists is not allowed).

.. literalinclude:: ../../../../tutorial/cif2x/respack/respack.in_tmpl
   :language: fortran

The physics is supplied by the user in the template: ``N_wannier = 3`` (the V t2g manifold), the energy window ``Lower_energy_window`` / ``Upper_energy_window``, the interpolation mesh ``dense``, and the cRPA settings in ``&param_chiqw`` (``flg_cRPA = 1``). cif2x auto-generates the high-symmetry k-path of ``&param_interpolation`` (``N_sym_points`` and the coordinate block) from the crystal structure, and the initial guess of the Wannier functions is fixed to SCDM (``N_initial_guess = 0``).

Preparing the pseudopotentials
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

RESPACK consumes the Kohn-Sham wavefunctions directly, so norm-conserving (ONCV) pseudopotentials are used. This example uses the SG15 ONCV set (PBE, v1.0). cif2x composes pseudopotential file names as ``<element>.<name>.UPF``, so rename the downloaded files accordingly and place them in ``optional.pseudo_dir`` (``./pseudo`` in this example).

.. code-block:: bash

  $ mkdir -p pseudo
  $ cd pseudo
  $ for el in Sr V O; do
  >   curl -LO "http://www.quantum-simulation.org/potentials/sg15_oncv/upf/${el}_ONCV_PBE-1.0.upf"
  >   mv ${el}_ONCV_PBE-1.0.upf ${el}.ONCV_PBE-1.0.UPF
  > done

``optional.pp_file`` (``pp.csv``) maps the elements to these files:

.. literalinclude:: ../../../../tutorial/cif2x/respack/pp.csv

The ONCV UPF headers carry no recommended cutoffs, so this example supplies them via ``optional.cutoff_file`` (``cutoff.csv``): ``ecutwfc`` = 80 Ry and ``ecutrho`` = 320 Ry (indicative values — check convergence for production runs).

.. literalinclude:: ../../../../tutorial/cif2x/respack/cutoff.csv

Generating the input files
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

  $ cif2x -t respack input.yaml SrVO3.cif

The SCF input file is written to ``scf/scf.in``:

.. literalinclude:: ../../../../tutorial/cif2x/respack/scf/scf.in
   :language: fortran
   :force:

In the NSCF input file ``nscf/nscf.in``, ``calculation = 'nscf'`` is set together with ``nosym``, ``noinv``, and ``nbnd``, and ``K_POINTS crystal`` lists all k-points explicitly (the k-point list is omitted here for brevity).

The RESPACK control file is written to ``input.in``. Note the coordinate block of the high-symmetry k-path that cif2x appends right after the terminator (``/``) of the ``&param_interpolation`` namelist:

.. literalinclude:: ../../../../tutorial/cif2x/respack/input.in
   :language: fortran

Next step: running RESPACK
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The downstream calculation runs in the following order (commands only; see the Quantum ESPRESSO and RESPACK documentation for execution and parallelization details):

.. code-block:: bash

  $ pw.x -in scf/scf.in > scf.out                # SCF calculation
  $ pw.x -in nscf/nscf.in > nscf.out             # NSCF calculation
  $ qe2respack.py work/pwscf.save                # convert the QE output for RESPACK
  $ calc_wannier < input.in > log.wannier        # Wannier functions
  $ calc_chiqw < input.in > log.chiqw            # cRPA polarization
  $ calc_w3d < input.in > log.w3d                # effective Coulomb interaction W
  $ calc_j3d < input.in > log.j3d                # effective exchange interaction J
