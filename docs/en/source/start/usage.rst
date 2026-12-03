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
