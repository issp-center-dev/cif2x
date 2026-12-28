.. _sec-cif2x-vasp-samples:

Samples
================================================================

The samples of the VASP target are found in ``sample/cif2x/vasp/`` of the repository. Each sample has a directory of its own with the input parameter file ``input.yaml``, the structure data, and reference files of the generated result (the directory ``default_ref``).

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Sample
     - What it shows
   * - ``NaCl``
     - A crystal structure from a CIF file. Combines the ``INCAR`` of a template with ``content`` (:ref:`sec-cif2x-vasp-tutorial`)
   * - ``NiO``
     - Magnetic structure data (an mCIF file). ``MAGMOM`` and ``ISPIN`` are determined from the moments of the structure data
   * - ``Co3SnS2``, ``GaAs``, ``Nd2Fe14B``
     - Crystal structures from CIF files. The ``INCAR`` is generated from ``content`` alone, without a template. The k mesh and the smearing are given in ``content``
   * - ``Glycine``, ``Methane``, ``Pt63``
     - CIF files of a molecule or a cluster placed in a cubic cell. The edge of the cell is 10 angstrom for ``Glycine`` and ``Methane``, and 20 angstrom for ``Pt63``
   * - ``Glycine_xyz``, ``Methane_xyz``, ``Pt63_xyz``
     - Structure data of a molecule or a cluster in XYZ format. ``cell_shape`` of the ``structure`` section gives the size of the cell
   * - ``FeRh05Pt05``
     - Structure data with partially occupied (disordered) sites. The VASP target cannot generate input from them and stops with an error; ``cif2x-sqs`` makes an ordered structure from them (:ref:`sec-cif2x-sqs`)

To run a sample, run cif2x in its directory.

.. code-block:: bash

    $ cd sample/cif2x/vasp/GaAs
    $ cif2x -t VASP input.yaml GaAs_cod.cif

The input files are written to the directory ``default``. Compare them with the files of ``default_ref`` to check the result. The notation of a value (``600`` and ``600.0``, ``accurate`` and ``Accurate``, and the like) and the last digits of a decimal number may differ with the version of pymatgen.

Note the following when using the samples.

- Every sample has ``skip: true`` in ``content.potcar``, so no ``POTCAR`` is generated. To generate the ``POTCAR``, remove this setting, and change ``pseudo_dir`` and the other settings of the ``optional`` section to where the POTCAR files are placed (:ref:`sec-cif2x-vasp-tutorial-potcar`).
- The INCAR tags and the k-point meshes are there to show how cif2x is used. For a real calculation, choose the calculation conditions that suit the system.
- The structure data of ``Co3SnS2`` and ``Nd2Fe14B`` carry no magnetic moments, so the inputs are without spin polarization. With these conditions the electronic steps of ``Nd2Fe14B`` do not converge within the default maximum of VASP (60 steps); the sample is there as an example of generating the input.
