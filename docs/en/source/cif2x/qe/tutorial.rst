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
