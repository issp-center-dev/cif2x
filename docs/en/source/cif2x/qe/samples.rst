.. _sec-cif2x-qe-samples:

Samples
================================================================

The samples of the Quantum ESPRESSO target are found in ``sample/cif2x/qe/`` of the repository. Each sample has a directory of its own with the input parameter file ``input.yaml``, the structure data, and reference files of the generated result (``scf.in_ref`` and the like). The files used in the tutorial (:ref:`sec-cif2x-tutorial`) are kept separately, in ``docs/tutorial/cif2x``.

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Sample
     - What it shows
   * - ``NaCl``
     - A crystal structure from a CIF file. With ``use_ibrav: false``, the lattice is written to ``CELL_PARAMETERS``
   * - ``NaCl2``
     - With ``use_ibrav: true``, the lattice is written as ``ibrav`` and the lattice constants. Generates two tasks, ``scf`` and ``nscf``
   * - ``NiO``
     - Magnetic structure data (an mCIF file). ``nspin`` and ``starting_magnetization`` are generated. The valence charge is given in the ``zval`` column of ``pp_file``
   * - ``Co3SnS2``, ``GaAs``, ``Nd2Fe14B``
     - Crystal structures from CIF files
   * - ``Glycine``, ``Methane``, ``Pt63``
     - CIF files of a molecule or a cluster placed in a cubic cell with an edge of 10 angstrom
   * - ``Glycine_xyz``, ``Methane_xyz``, ``Pt63_xyz``
     - Structure data of a molecule or a cluster in XYZ format. ``cell_shape`` of the ``structure`` section gives the size of the cell
   * - ``FeRh05Pt05``
     - Structure data with partially occupied (disordered) sites. The Quantum ESPRESSO target cannot generate input from them and stops with an error; ``cif2x-sqs`` makes an ordered structure from them (:ref:`sec-cif2x-sqs`)

There is also the directory ``pseudo`` with the index files that the samples share. ``pp_psl_pbe_rrkjus.csv`` maps the elements to the pseudo-potentials (``pp_file``), and ``cutoff_psl_pbe_rrkjus.csv`` and ``cutoff_psl_pbe_kjpaw.csv`` give the cutoffs of each pseudo-potential (``cutoff_file``).

To run a sample, run cif2x in its directory.

.. code-block:: bash

    $ cd sample/cif2x/qe/NaCl
    $ cif2x -t QE input.yaml NaCl.cif

The input file ``scf.in`` is written to the directory in which cif2x is run. Compare it with ``scf.in_ref`` to check the result.

Note the following when using the samples.

- The pseudo-potential files (UPF files) are not included. The samples take the cutoffs from ``cutoff_file``, so the input files can be generated without the UPF files. To run the calculation, put the UPF files with the names written in ``ATOMIC_SPECIES`` of the generated input file into the directory of ``pseudo_dir``. ``pp_psl_pbe_rrkjus.csv`` is an example of an index: it names pseudo-potentials of `PSLibrary <https://dalcorso.github.io/pslibrary/>`_ by their versions. For the elements that the samples use, the versions are ones that can be downloaded as they are from the pseudo-potential site of Quantum ESPRESSO (the steps are in :ref:`sec-cif2x-tutorial`). Some rows for other elements name versions whose files are not kept on that site. PSLibrary is a collection of inputs for ld1.x and every version of it is distributed, so the files of such a version can be generated. To use another version, or pseudo-potentials other than those of PSLibrary (SSSP or PseudoDojo, for example), rewrite the index and the cutoff table to match the files you use. cif2x builds the name of a pseudo-potential file as ``<element>.<name in the index>.UPF``, so a file whose name is not of this form has to be renamed to it, or linked under such a name (:ref:`sec-cif2x-qe-parameters`).
- The values of the namelists and the k-point meshes are there to show how cif2x is used. For a real calculation, choose the calculation conditions that suit the system.
