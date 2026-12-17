.. _sec-cif2x-vasp-generated:

What is determined automatically
================================================================

This page summarizes, file by file, what cif2x decides for the VASP target and what it writes out as given. For the ideas common to all targets, see :ref:`sec-cif2x-concepts`.

.. list-table::
   :header-rows: 1
   :widths: 15 85

   * - File
     - How it is determined
   * - ``POSCAR``
     - Always generated from the crystal structure data.
   * - ``POTCAR``
     - The POTCAR files of the elements are concatenated according to the ``optional`` section.
   * - ``KPOINTS``
     - Generated from ``content.kpoints``. Without it, the ``KPOINTS`` of the template is used as it is.
   * - ``INCAR``
     - The content of the template and of ``content.incar`` is written out. cif2x adds tags only for magnetic structure data.

POSCAR
----------------------------------------------------------------

- The lattice, the elements, and the atomic positions are determined by the crystal structure data. The settings of the ``structure`` section (``use_primitive``, ``supercell``, and ``cell_shape`` for the structure data of a molecule) are applied to the structure before the ``POSCAR`` is generated.
- A ``POSCAR`` in ``template_dir`` is not used.
- With ``fix_species`` in ``content.poscar``, the selective-dynamics flags are added. No other setting changes the content of the ``POSCAR``.
- It cannot be generated from structure data with partially occupied (disordered) sites; cif2x stops with an error.

POTCAR
----------------------------------------------------------------

- One POTCAR file is chosen for each element in the structure, and the files are concatenated in the order of the elements in the ``POSCAR``. The ``optional`` section tells which file is chosen.
- A ``POTCAR`` in ``template_dir`` is not used.
- When the ``POTCAR`` cannot be assembled, cif2x stops with an error. With ``skip: true`` in ``content.potcar``, no ``POTCAR`` is generated.

KPOINTS
----------------------------------------------------------------

The following are tried in this order, and the first one that applies is used.

1. If ``content.kpoints`` is given, the file is generated from it. For a ``type`` such as ``automatic_density``, the number of k points is determined from the crystal structure data. For ``automatic_linemode``, the path through the high-symmetry points is determined from the symmetry of the structure.
2. If ``template_dir`` holds a ``KPOINTS``, it is used as it is.
3. If ``KSPACING`` is set in the INCAR, no ``KPOINTS`` is written. VASP determines the k-point mesh.
4. If none of these applies, cif2x stops with an error.

INCAR
----------------------------------------------------------------

- The ``INCAR`` of the template with ``content.incar`` laid over it is written out. When both have the same tag, the value of ``content.incar`` is used.
- cif2x fills in no tag. Without ``ENCUT``, for example, no ``ENCUT`` is written to the ``INCAR``, and the default of VASP applies. Unlike the cutoffs of Quantum ESPRESSO, the value is not obtained from the pseudo-potentials.
- Magnetic structure data are the exception. When ``MAGMOM`` is not given, it is generated from the moments of the structure data, and ``ISPIN = 2`` (``LNONCOLLINEAR = True`` for non-collinear moments) is added with it. An ``ISPIN`` or ``LNONCOLLINEAR`` that is already given is not changed.
- The output is in the format of pymatgen. The tags are in alphabetical order, logical values are written as ``True`` / ``False``, and the comments of the template are not carried over.

Where the files are written
----------------------------------------------------------------

The four files are written to the directory given as ``output_dir`` of the task. When ``content`` uses a parameter set (:ref:`sec-cif2x-sweep`), a subdirectory is made under ``output_dir`` for each value, and a full set is written into it. With ``encut: ${[400, 500, 600]}``, for example, a set of input files is made in each of ``default/400``, ``default/500``, and ``default/600``.
