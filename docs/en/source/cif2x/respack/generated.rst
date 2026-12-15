.. _sec-cif2x-respack-generated:

What is determined automatically
================================================================

This page summarizes what cif2x decides for the ``respack`` target and what it writes out as given. For the ideas common to all targets, see :ref:`sec-cif2x-concepts`.

.. list-table::
   :header-rows: 1
   :widths: 45 55

   * - Item
     - How it is determined
   * - The input files of the ``scf``, ``nscf``, and ``bands`` tasks
     - As for the Quantum ESPRESSO target (:ref:`sec-cif2x-qe-generated`).
   * - ``N_sym_points`` of the RESPACK input, and the block of the coordinates of the high-symmetry k points
     - Generated from the crystal structure data.
   * - ``N_initial_guess`` of ``&param_wannier``, and the lines of the initial guess
     - With ``initial_guess`` in ``content``, the lines of the initial guess are generated from the crystal structure data. Lines written in the template are written out as they are. ``N_initial_guess`` is set from the number of lines, and 0 is written when there are none.
   * - ``&param_visualization``
     - Written as an empty block even when it is not given.
   * - The other parameters of the RESPACK input
     - Written out as given in the template and ``content``.

Conditions on the structure data
----------------------------------------------------------------

``use_primitive: true`` and ``use_ibrav: false`` must be given in the ``structure`` section, because the path through the high-symmetry k points is worked out for the primitive cell. Without them, cif2x stops with an error.

Quantum ESPRESSO tasks
----------------------------------------------------------------

The tasks whose ``mode`` is ``scf``, ``nscf``, or ``bands`` are generated in the same way as for the Quantum ESPRESSO target. RESPACK works on the data of the irreducible k points, so the conversion with ``qe2respack`` is done right after the ``scf`` run. Set the number of bands (``nbnd``), which has to include the empty bands used for the Wannier construction and the screening, in the ``scf`` task.

Path through the high-symmetry k points
----------------------------------------------------------------

For the task with ``mode: respack``, cif2x generates ``N_sym_points`` of ``&param_interpolation`` and the block of the coordinates of the high-symmetry k points, which follows that namelist, from the crystal structure data. For ``sample/cif2x/respack/SrVO3``, the output is as follows.

.. code-block:: text

    &param_interpolation
        dense = 8, 8, 8
        n_sym_points = 6, 2
    /
    0.000000 0.000000 0.000000  ! \Gamma
    0.000000 0.500000 0.000000  ! X
    0.500000 0.500000 0.000000  ! M
    0.000000 0.000000 0.000000  ! \Gamma
    0.500000 0.500000 0.500000  ! R
    0.000000 0.500000 0.000000  ! X
    0.500000 0.500000 0.000000  ! M
    0.500000 0.500000 0.500000  ! R

``N_sym_points`` is the number of high-symmetry points in each segment of the path; this example has a segment of six points and a segment of two points. The coordinates of the k points cannot be given in the template or ``content``.

The coordinates of the k points refer to the reciprocal lattice vectors of the cell written to the Quantum ESPRESSO inputs (``CELL_PARAMETERS``). pymatgen gives the path for its standardized primitive cell. The primitive cell obtained with ``use_primitive: true`` may have other basis vectors than the standardized one (body-, face- and base-centred lattices, rhombohedral lattices); cif2x then converts the coordinates to the cell that is written.

Initial guess of the Wannier functions
----------------------------------------------------------------

With ``initial_guess`` in ``content`` of the task with ``mode: respack``, cif2x takes the positions of the atoms of the given element from the crystal structure data, generates the lines of the initial guess, and writes them right after ``&param_wannier``. For ``sample/cif2x/respack/SrVO3`` the output is as follows.

.. code-block:: text

    &param_wannier
        lower_energy_window = 11.0
        n_initial_guess = 3
        n_wannier = 3
        upper_energy_window = 14.2
    /
    dxy 0.5 0.500000 0.500000 0.500000
    dyz 0.5 0.500000 0.500000 0.500000
    dzx 0.5 0.500000 0.500000 0.500000

A line holds the orbital name, the exponent of the Gaussian, and the position of its centre (fractional coordinates). The centres are the positions written to ``ATOMIC_POSITIONS`` of the Quantum ESPRESSO inputs. The lines of the initial guess can also be written in the template, right after ``&param_wannier`` (:ref:`sec-cif2x-respack-initial-guess`).


Items the user decides
----------------------------------------------------------------

The number of Wannier functions (``N_wannier``), the energy window (``Lower_energy_window``, ``Upper_energy_window``), the orbitals and Gaussian exponents of the initial guess, the k mesh of the interpolation (``dense``), and the like are given by the user in the template or ``content``. cif2x does not derive them from the structure data. It only checks the values, and stops with an error when a condition is not met (:ref:`sec-cif2x-filespec-respack`).

Format of the output
----------------------------------------------------------------

- The namelists are written in the order ``&param_chiqw``, ``&param_wannier``, ``&param_interpolation``, ``&param_visualization``, ``&param_calc_int``. ``&param_visualization`` is written even when it is not given. ``&param_chiqw`` and ``&param_calc_int`` are written when they appear in the template or ``content``.
- The lines of the initial guess are written right after ``&param_wannier``, and the list of numbers for ``N_write_wannier`` right after ``&param_visualization``.
- The parameters in a namelist are written with their names in lower case, in alphabetical order.
- A parameter set (``${...}``) is not expanded in the task with ``mode: respack``.

Where the files are written
----------------------------------------------------------------

The input file of each task is written to the directory given as ``output_dir`` of the task, under the name given as ``output_file``. Without ``output_dir``, it is written to the directory in which cif2x is run.
