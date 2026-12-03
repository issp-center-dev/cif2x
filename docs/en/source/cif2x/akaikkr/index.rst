.. _sec-cif2x-akaikkr:

****************************************************************
AkaiKKR
****************************************************************

This chapter describes the AkaiKKR target (``-t AkaiKKR``). Samples are found in ``sample/cif2x/akaikkr/`` of the repository.

Parameters for AkaiKKR
===============================

The entries of ``optional`` section and ``content`` part of the ``tasks`` section specific to AkaiKKR are explained below.

optional
--------

  ``workdir``

    Accepted for compatibility with earlier versions and ignored: the structure used to be passed to the converter through a temporary file in this directory, and is now converted in memory.


content
--------

The ``content`` part contains the input parameters of AkaiKKR.
A blank is written to the input file for an unspecified parameter, to which the default value defined in AkaiKKR will be assumed.
The parameter values listed below are replaced by the values obtained from the crystal structure data.

- ``brvtyp``, except when it is set to ``aux`` (or a string that contains ``aux``).

- lattice parameters, ``a``, ``c/a``, ``b/a``, ``alpha``, ``beta``, ``gamma``, ``r1``, ``r2``, ``r3``.

- type information, ``ntyp``, ``type``, ``ncmp``, ``rmt``, ``field``, ``mxl``, ``anclr``, ``conc``.

- element information, ``natm``, ``atmicx``, ``atmtyp``.

For ``rmt`` and ``field``, the values specified in the input parameter file will be used only when they are lists having the same number of elements as ``ntyp``.
