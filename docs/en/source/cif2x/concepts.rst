.. _sec-cif2x-concepts:

Basic concepts
================================================================

This chapter describes how ``cif2x`` assembles an input file, in terms that are common to all targets. For the meaning of the individual parameters, see :ref:`sec-cif2x-fileformat` and the chapter of each target.

What cif2x does
----------------------------------------------------------------

``cif2x`` generates the input files of a first-principles calculation program from three ingredients.

- **Crystal structure data**: the source of what differs from material to material, such as the lattice, the atomic positions, and the species.
- **An input parameter file**: describes, in YAML format, what to generate and how.
- **A template** (optional): a skeleton of the input file in which the calculation conditions are written in advance.

The calculation conditions go into the template and the input parameter file, and ``cif2x`` fills in the material-dependent parts from the crystal structure data. The same input parameter file can therefore be reused for many materials. ``cif2x`` only generates the input files; it does not run any calculation.

.. code-block:: bash

    $ cif2x -t QE input.yaml material.cif

The option ``-t`` gives the program for which the input is generated (the target). The input parameter file is written differently for each target, so one input parameter file serves one target.

Structure of the input parameter file
----------------------------------------------------------------

An input parameter file consists of three sections.

.. code-block:: yaml

    structure:          # how the crystal structure data are handled
      use_ibrav: false

    optional:           # global settings, such as the location of pseudo-potentials
      pp_file: ./pseudo/pp.csv

    tasks:              # the input files to generate
      - mode: scf
        output_file: scf.in
        template: scf.in_tmpl
        content:
          namelist:
            system:
              ecutwfc:

``tasks`` is a list, and each of its entries (a task) corresponds to one input file (for VASP, one set of input files). To generate the inputs of a series of calculations at once, such as an SCF run followed by an NSCF run, list several tasks.

Template and content
----------------------------------------------------------------

What a task writes is determined by two things, the template and ``content``.

- The template (``template``; ``template_dir`` for VASP) is an input file of the target program, in the format of that program.
- ``content`` holds the same kind of information, written in YAML.

``cif2x`` reads the template and lays ``content`` over it. When an item appears in both, the value in ``content`` is used. The template may be omitted, in which case the input is generated from ``content`` alone.

This makes it possible to take an input file at hand as the template and to write only the items to be changed in the input parameter file.

How a value is decided
----------------------------------------------------------------

After the template and ``content`` have been merged, ``cif2x`` treats each item in one of three ways.

1. **Items determined by the structure data**: the lattice, the number of atoms, the atomic positions, and so on. They are replaced by the values obtained from the crystal structure data, whatever is written in the template or ``content``.
2. **Items filled in when left blank**: items whose values can be obtained from the pseudo-potentials and the like, such as the cutoff energies. Left blank, they are filled in by ``cif2x``; given a value, that value is used.
3. **All other items**: written out as given. ``cif2x`` does not interpret them.

In YAML, an item is left blank by writing the key without a value.

.. code-block:: yaml

    content:
      namelist:
        system:
          ecutwfc:              # blank: filled in by cif2x
          ecutrho: 400.0        # given: used as it is
          occupations: smearing # not touched by cif2x

An item that has a value in the template also becomes subject to filling when it is left blank in ``content``, because the blank in ``content`` overrides the value of the template.

Which items belong to the first and the second kind is fixed for each target. A summary follows; see the chapter of each target for the details.

Quantum ESPRESSO (:ref:`sec-cif2x-qe`)
  - Determined by the structure data: ``ibrav`` and the lattice parameters, ``nat``, and ``ntyp`` in ``&system``; the cards ``CELL_PARAMETERS``, ``ATOMIC_SPECIES``, ``ATOMIC_POSITIONS``, and ``K_POINTS``. ``calculation`` in ``&control`` is set to the ``mode`` of the task.
  - Filled in when left blank: ``ecutwfc``, ``ecutrho``, ``nbnd``, and ``pseudo_dir`` in ``&control``.
  - ``ibrav``, ``nat``, ``ntyp``, and the cards above are written only when their keys (the card names) appear in the template or ``content``. All of them are needed to run pw.x, so list them, blank if nothing else.
  - For structure data with magnetic moments, ``nspin`` and ``starting_magnetization`` are generated as well.

VASP (:ref:`sec-cif2x-vasp`)
  - Determined by the structure data: ``POSCAR``. ``POTCAR`` is assembled according to the ``optional`` section.
  - ``INCAR`` is written from the template and ``content`` as they are. For structure data with magnetic moments, ``MAGMOM`` and related tags are added.
  - ``KPOINTS`` is generated from ``kpoints`` in ``content``. Without ``kpoints``, the ``KPOINTS`` file of the template is used as it is. When there is neither, ``cif2x`` stops with an error, unless ``KSPACING`` is set in the INCAR, in which case no ``KPOINTS`` file is written.

OpenMX (:ref:`sec-cif2x-openmx`)
  - Determined by the structure data: ``Species.Number``, ``Definition.of.Atomic.Species``, ``Atoms.Number``, ``Atoms.SpeciesAndCoordinates``, ``Atoms.UnitVectors``, and their unit specifications.
  - ``System.Name`` is taken from the name of the structure file when it is not given.
  - The other keywords are written out as given.

AkaiKKR (:ref:`sec-cif2x-akaikkr`)
  - Determined by the structure data: ``brvtyp``, the lattice parameters, the type information, and the atomic positions.
  - An item that is not given is written as a blank, for which AkaiKKR applies its own default.

RESPACK (:ref:`sec-cif2x-respack`)
  - The Quantum ESPRESSO tasks are treated as described for Quantum ESPRESSO above.
  - In the RESPACK input, the high-symmetry k-path (``N_sym_points`` and the block of coordinates) is generated from the structure data.

Structure data
----------------------------------------------------------------

The crystal structure data are read with pymatgen. Besides CIF, the formats that pymatgen handles, such as POSCAR and xsf, can be used. The structure is then processed in the following order, according to the ``structure`` section.

1. With ``use_primitive: true``, it is reduced to the primitive cell.
2. With ``supercell``, a supercell is built.

In addition, the following cases are handled according to what the structure data contain.

- **Structure data with magnetic moments** (mCIF, for example): the moments are carried into the input of each target (``starting_magnetization`` for Quantum ESPRESSO, ``MAGMOM`` for VASP, and so on). When the input gives no spin setting, a spin-polarized calculation is switched on as well. AkaiKKR does not use the magnetic moments.
- **Molecular structure data** (the XYZ format, for example): data that cannot be read as a periodic structure are treated as an isolated molecule, which is placed in the box given by ``cell_shape`` in the ``structure`` section, with its center of mass at the origin. ``cell_shape`` is required in this case.
- **Structure data with partially occupied (disordered) sites**: not supported for Quantum ESPRESSO, VASP, and OpenMX, for which ``cif2x`` stops with an error. They can be used for AkaiKKR. For the other targets, ``cif2x-sqs`` makes an ordered supercell (a special quasirandom structure) from such data, which ``cif2x`` then reads (:ref:`sec-cif2x-sqs`).
- **Species with oxidation states** (``Na+``, for example): the oxidation state is not used, and the species is treated as the element.

Instead of giving the structure data as a file, the structure can be fetched from the Materials Project by its material id with the ``--mp-id`` option (see :ref:`sec-usage-getcif`).

Output
----------------------------------------------------------------

- The output is written to ``output_file`` under the ``output_dir`` of the task (the current directory when omitted). The directory is created when it does not exist. An existing file of the same name is overwritten. For VASP the file names are fixed, and ``output_file`` is not used.
- With parameter sets (:ref:`sec-cif2x-sweep`), a sub-directory is created for every combination of values, and the output is written there.
- Relative paths in the ``optional`` section and in the tasks are taken from the directory in which ``cif2x`` is run.
- With ``--dry-run``, no file is created and the generated contents are printed to the standard output, each file preceded by a line ``# === path ===``. This is convenient for checking the result while the input parameter file is being written.
- When the input is in error, ``cif2x`` prints a one-line error message and exits (with exit status 1). The main messages are collected in :ref:`sec-troubleshooting`.
- Give ``-v`` to see the progress in more detail, and ``-q`` to suppress the warnings. ``-v`` may be repeated for more detail.
