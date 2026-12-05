.. _sec-cif2x-openmx-samples:

Samples
================================================================

The samples of the OpenMX target are found in ``sample/cif2x/openmx/`` of the repository. Each sample has a directory of its own with the input parameter file ``input.yaml``, the template ``template.in``, the structure data, and the reference file of the generated result, ``test.dat_ref``.

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Sample
     - What it shows
   * - ``NaCl``
     - A crystal structure from a CIF file. Combines a template with ``content`` (:ref:`sec-cif2x-openmx-tutorial`)
   * - ``Co3SnS2``, ``Nd2Fe14B``
     - Crystal structures from CIF files. They contain elements with two pseudo-potentials (Co, Fe); nothing is chosen, so the hard ones are used
   * - ``Glycine``, ``Methane``, ``Pt63``
     - CIF files of a molecule or a cluster placed in a cubic cell with an edge of 10 angstrom
   * - ``Glycine_xyz``, ``Methane_xyz``, ``Pt63_xyz``
     - Structure data of a molecule or a cluster in XYZ format. With ``cell_shape: auto``, no ``Atoms.UnitVectors`` is written
   * - ``FeRh05Pt05``
     - Structure data with partially occupied (disordered) sites. The OpenMX target cannot generate input from them and stops with an error

To run a sample, run cif2x in its directory.

.. code-block:: bash

    $ cd sample/cif2x/openmx/Methane_xyz
    $ cif2x -t OpenMX input.yaml Methane.xyz

The input file ``test.dat`` is written to the directory in which cif2x is run. Compare it with ``test.dat_ref`` to check the result.

Note the following when using the samples.

- Change ``data_path`` of the ``optional`` section to where the directory ``DFT_DATA19`` is in the environment in which the calculation is run.
- All samples but ``NaCl`` use the same template. Its calculation conditions suit a molecule: ``scf.EigenvalueSolver`` is ``cluster`` and ``scf.Kgrid`` is ``1 1 1``. Change them when using the template for a crystal.
- The values of the keywords in the templates are there to show how cif2x is used. For a real calculation, choose the calculation conditions that suit the system.
