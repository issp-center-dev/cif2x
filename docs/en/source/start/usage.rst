Basic usage
===========

``cif2x`` is a tool to generate a set of input files for first-principles calculation software. It takes an input parameter file as a template, and generates parameter items that may vary by materials and calculation conditions from crystallographic data. In the present version, ``cif2x`` supports Quantum ESPRESSO, VASP, OpenMX, and AkaiKKR, and the RESPACK workflow (Quantum ESPRESSO and RESPACK inputs).

#. Prepare input parameter file

    First, you need to create an input parameter file in YAML format that describes contents of the input file to be generated for the first-principles calculation software.

#. Prepare crystal structure files and pseudo-potential files

    The crystal structure data need to be prepared for the target materials. The file format is CIF, POSCAR, xsf, or those supported by pymatgen.

    For Quantum ESPRESSO, the pseudo-potential files and the index file in CSV format need to be placed. Their locations are specified in the input parameter file.

    For VASP, the location of the pseudo-potential files will be specified in a file ``~/.config/.pmgrc.yaml`` or by an environment variable. It may be specified in the input parameter file.

#. Run command

    Run ``cif2x`` command with the input parameter file and the crystal structure data as arguments. To generate input files for Quantum ESPRESSO, the target option ``-t QE`` should be specified. The option turns to ``-t VASP`` for VASP, ``-t OpenMX`` for OpenMX, ``-t AkaiKKR`` for AkaiKKR, and ``-t respack`` for the RESPACK workflow.

    .. code-block:: bash

        $ cif2x -t QE input.yaml material.cif

How ``cif2x`` works is described in :ref:`sec-cif2x-concepts`, and how the input is written for each target in the chapter of that target.

.. _sec-usage-getcif:

Generating from a structure obtained by getcif
----------------------------------------------------------------

This section shows the steps when the crystal structure data are taken from the Materials Project. An API key is needed to use the Materials Project; see :ref:`sec-getcif-tutorial` for how to prepare it.

#. Obtain the structure data by getcif

    Prepare an input parameter file for ``getcif`` that describes the search conditions and the items to retrieve, and run ``getcif``. Include ``structure`` in the items to retrieve (``fields``).

    .. code-block:: bash

        $ getcif query.yaml

    For every material that matches the conditions, a directory named after the material id is created under the directory given by ``output_dir`` (``result`` in this example), and the crystal structure is stored in it as ``structure.cif``.

    .. code-block:: text

        result/
          mp-3163/
            structure.cif
            ...
          mp-4126/
            structure.cif
            ...

#. Generate the input files by cif2x

    Give the ``structure.cif`` obtained to ``cif2x`` as the crystal structure data.

    .. code-block:: bash

        $ cif2x -t QE input.yaml result/mp-3163/structure.cif

    To use one input parameter file for several materials, run ``cif2x`` in the directory of each material, so that the output is collected there. Relative paths are taken from the directory in which ``cif2x`` is run; write the location of the pseudo-potentials and the like in the ``optional`` section as absolute paths.

    .. code-block:: bash

        $ for d in result/mp-*; do
        >   (cd $d && cif2x -t QE ../../input.yaml structure.cif)
        > done

When the material is already known, its material id can be given directly to ``cif2x`` with the ``--mp-id`` option, without using ``getcif``. The API key is handled in the same way as by ``getcif``.

.. code-block:: bash

    $ cif2x -t QE --mp-id mp-3163 input.yaml

See the :ref:`command reference <sec-cif2x-command>` for the details of ``--mp-id`` and the points to note.
