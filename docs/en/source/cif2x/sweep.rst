.. _sec-cif2x-sweep:

Specifying parameter sets
=========================

In some cases, a series of input files should be generated with varying their parameter values. For example, the convergence is examined by modifying the cutoff values or grid resolution of k points. The input parameter can be given a list or a range of values, and the input files for every combination from the choices of parameter values are generated and stored in separate directories. To specify parameter set, a special syntax ``${...}`` is adopted.

.. code-block:: yaml

   content:
     K_POINTS:
       option: automatic
       grid:   ${ [ [4,4,4], [8,8,8], [12,12,12] ] }

When ``K_POINTS`` is given as above, the input files having the ``grid`` value to be ``[4,4,4]``, ``[8,8,8]``, ``[12,12,12]`` will be generated in the sub-directories,  ``4x4x4/``, ``8x8x8/``, ``12x12x12/``, respectively.

The same ``${...}`` syntax applies to every target, not only Quantum ESPRESSO;
the output sub-directory name is derived from the swept value. As in the example
above, each ``content:`` block below belongs to a ``tasks:`` entry. The swept key
sits wherever the parameter lives in ``content`` — for VASP under ``incar`` (or
``kpoints``/``poscar``/``potcar``); for OpenMX and AkaiKKR the ``content`` keys are
flat.

VASP — cutoff convergence:

.. code-block:: yaml

   content:
     incar:
       ENCUT: ${ [400, 600, 800] }

generates the input files in ``400/``, ``600/``, ``800/``.

OpenMX — energy-cutoff convergence:

.. code-block:: yaml

   content:
     scf.energycutoff: ${ [150, 200, 250] }

generates the input files in ``150/``, ``200/``, ``250/``.

AkaiKKR — Brillouin-zone-quality convergence:

.. code-block:: yaml

   content:
     bzqlty: ${ [12, 16, 20] }

generates the input files in ``12/``, ``16/``, ``20/``.

Syntax and rules
----------------

An input parameter may be given a list or range of parameters. In this case, a separate directory is created for every combination of parameters to store the generated input files. A special syntax ``${...}`` is used to specify the parameter set as follows:

- a list: ``${[ A, B, ... ]}``

  a set of parameter values is described as a Python list. Each entry may be a scalar value, or a list of values. Unquoted words are read as strings (``${[ pbe, lda ]}``).

- a range: ``${range(N)}``, ``${range(start, end, step)}``

  a range of parameter is given by the keyword ``range``. The former specifies the values from ``0`` to ``N-1``, and the latter from ``start`` up to but **not including** ``end`` with every ``step``, as Python's ``range`` does. (If ``step`` is omitted, it is assumed to be ``1``.) ``N``, ``start``, ``end``, and ``step`` may be integers or floats; with a float step the values are rounded (to 10 decimals), so ``${range(0.1, 0.4, 0.1)}`` gives exactly ``0.1``, ``0.2``, ``0.3``.

The following rules apply:

- The ``${...}`` expression must be the whole value of the parameter (``ecutwfc: ${range(30, 60, 10)}``). A ``${...}`` inside a longer string (``prefix: run_${[1, 2]}``) is an error.

- Every ``${...}`` in a task is expanded independently, and an input file is generated for every combination. The files of one combination are written to a sub-directory of ``output_dir`` named after the values, joined with ``_`` in the order of appearance; the elements of a list value are joined with ``x`` (for example ``40_8x8x8`` for ``ecutwfc: 40`` and ``grid: [8, 8, 8]``).

- The expansion applies to the ``content`` of Quantum ESPRESSO, VASP, OpenMX, and AkaiKKR tasks. It is not applied to ``mode: respack`` tasks.
