.. _sec-cif2x-akaikkr-samples:

Samples
================================================================

The samples of the AkaiKKR target are found in ``sample/cif2x/akaikkr/`` of the repository. Each sample has a directory of its own with the input parameter file ``input.yaml``, the template ``test.in_tmpl``, the structure data, and the reference file of the generated result, ``test.in_ref``.

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Sample
     - What it shows
   * - ``NaCl``
     - A crystal with a face-centered cubic lattice (``fcc``). Combines a template with ``content`` (:ref:`sec-cif2x-akaikkr-tutorial`)
   * - ``FeRh05Pt05``
     - A disordered alloy. The partially occupied site becomes a type with two components
   * - ``GaAs``
     - A crystal with a face-centered cubic lattice (``fcc``). Gives ``optional.workdir``, which is kept for compatibility (the setting is ignored)
   * - ``Co3SnS2``
     - A crystal with a rhombohedral lattice (``rhb``). One element (Sn) occupies two Wyckoff positions, which become separate types
   * - ``Nd2Fe14B``
     - A crystal with a tetragonal lattice (``st``). A large example with 68 atoms and 9 types

To run a sample, run cif2x in its directory.

.. code-block:: bash

    $ cd sample/cif2x/akaikkr/GaAs
    $ cif2x -t AkaiKKR input.yaml GaAs_cod.cif

The input file ``test.in`` is written to the directory in which cif2x is run. Compare it with ``test.in_ref`` to check the result.

Note the following when using the samples.

- The templates of all samples but ``NaCl`` are based on an input file for bcc Fe. Their calculation conditions suit a magnetic material: ``magtyp`` is ``mag``. Change it to ``nmag`` for a non-magnetic calculation.
- The values of the calculation conditions in the templates are there to show how cif2x is used. For a real calculation, choose the calculation conditions that suit the system.
