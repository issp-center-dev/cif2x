.. _sec-cif2x-respack-samples:

Samples
================================================================

The sample of the ``respack`` target is found in ``sample/cif2x/respack/`` of the repository.

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Sample
     - What it shows
   * - ``SrVO3``
     - A RESPACK workflow for SrVO\ :sub:`3`. The two tasks ``scf`` and ``respack`` generate the Quantum ESPRESSO input and the RESPACK input. The initial guess of the Wannier functions is given by ``initial_guess`` in ``content``

The directory ``SrVO3`` holds the following files.

- ``input.yaml``: the input parameter file
- ``SrVO3.cif``: the crystal structure data
- ``respack.in_tmpl``: the template of the RESPACK input
- ``pp.csv``, ``cutoff.csv``: the index files of the pseudo-potentials and of the cutoffs
- ``README.md``: a description of the sample

To run the sample, run cif2x in its directory.

.. code-block:: bash

    $ cd sample/cif2x/respack/SrVO3
    $ cif2x -t respack input.yaml SrVO3.cif

``scf.in`` and ``input.in`` are written to the directory in which cif2x is run.

Note the following when using the sample.

- The pseudo-potential files are not included. The cutoffs are taken from ``cutoff.csv``, so the input files can be generated without the pseudo-potential files. A warning that the directory of ``pseudo_dir`` is not found is given in that case, but the files are generated. For how to obtain the pseudo-potentials, see :ref:`sec-cif2x-respack-tutorial`.
- ``docs/tutorial/cif2x/respack``, used in the tutorial (:ref:`sec-cif2x-respack-tutorial`), is an example of the same material. The input parameter file of the tutorial gives ``output_dir`` for each task, and the generated files are kept alongside it.
- The number of Wannier functions, the energy window, and the orbitals of the initial guess are those for the t\ :sub:`2g` orbitals of SrVO\ :sub:`3`. For another material, choose them to suit the system.
- SrVO\ :sub:`3` is a metal, so the ``scf`` task sets the smearing (``occupations``, ``smearing``, ``degauss``).
