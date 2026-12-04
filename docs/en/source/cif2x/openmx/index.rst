.. _sec-cif2x-openmx:

****************************************************************
OpenMX
****************************************************************

This chapter describes the OpenMX target (``-t OpenMX``). Samples are found in ``sample/cif2x/openmx/`` of the repository.

Parameters for OpenMX
===============================

The entries of ``optional`` section and ``content`` part of the ``tasks`` section specific to OpenMX are explained below.

optional
--------

  ``data_path``

    This parameter specifies the name of directory that holds files for pseudo-atomic orbitals and pseudo-potentials. It corresponds to the ``DATA.PATH`` parameter.

  ``vps_variant``

    Some elements (Fe, Co, Ni, Cu, Zn) have two pseudo-potentials in the OpenMX database: a hard one (``Fe_PBE19H``, more valence electrons) and a soft one (``Fe_PBE19S``). This parameter maps an element to the variant to use, by the suffix ``H`` / ``S`` or by the full name (case-insensitive); the hard one is used when not given.

    .. code-block:: yaml

      optional:
        data_path: ../openmx3.9/DFT_DATA19
        vps_variant:
          Fe: S

tasks
-----

  ``precision``

    This parameter specifies the set of pseudo-atomic orbitals listed in Tables 1 and 2 of Section 10.6 of the OpenMX manual. It is one of ``quick``, ``standard``, or ``precise``. The default value is ``quick``. It is written at the same level as ``output_file`` and ``template``, not inside ``content``:

    .. code-block:: yaml

      tasks:
        - output_file: openmx.dat
          template: template.in
          precision: precise
          content:
            system.name: NaCl

content
--------

The ``content`` part contains OpenMX keywords, written to the output file as they are (a list value is written as a block ``<Key ... Key>``). The following keywords are generated from the crystal structure data and overwrite the values in the template or ``content``: ``Species.Number``, ``Definition.of.Atomic.Species``, ``Atoms.Number``, ``Atoms.SpeciesAndCoordinates.Unit``, ``Atoms.SpeciesAndCoordinates``, ``Atoms.UnitVectors.Unit``, and ``Atoms.UnitVectors``. ``System.Name`` defaults to the base name of the structure file when it is not given.

The numbers of up and down electrons in ``Atoms.SpeciesAndCoordinates`` are half the valence electrons of the pseudo-potential for a non-magnetic structure. For magnetic structure data with collinear moments they are :math:`(N \pm m)/2` with :math:`m` the moment of the atom in Bohr magnetons, and ``scf.SpinPolarization`` is set to ``on`` unless it is given in the template or ``content``. Non-collinear moments are not supported for OpenMX; ``cif2x`` stops with an error and the block has to be written by hand.
