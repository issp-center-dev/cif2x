.. _sec-cif2x-qe-bands:

Supported calculation modes
===========================

``QEmode_pw`` generates the structure cards (``CELL_PARAMETERS``,
``ATOMIC_SPECIES``, ``ATOMIC_POSITIONS``, ``K_POINTS``) and sets ``calculation``
from the task ``mode`` for ``scf``, ``nscf``, ``relax``, ``vc-relax``, and
``bands``. The ``&ions`` (for ``relax``/``vc-relax``) and ``&cell`` (for
``vc-relax``) namelists are taken from the template/``content`` as written —
make sure they are present, as ``pw.x`` errors without them.

For example, the input of ``vc-relax``, which relaxes the shape of the cell and the atomic positions, is described as follows.

.. code-block:: yaml

    tasks:
      - mode: vc-relax
        output_file: relax.in
        template: pw.in_tmpl      # holds the &control, &system, &electrons namelists
        content:
          namelist:
            ions:
              ion_dynamics: bfgs
            cell:
              cell_dynamics: bfgs
              press_conv_thr: 0.5
          CELL_PARAMETERS:
          ATOMIC_SPECIES:
          ATOMIC_POSITIONS:
            option: crystal
          K_POINTS:
            option: automatic

In the generated input file, ``calculation`` is ``'vc-relax'``, and ``&ions`` and ``&cell`` are written as given (only the relevant part is shown).

.. code-block:: fortran

    &control
        calculation = 'vc-relax'
    /
    &ions
        ion_dynamics = 'bfgs'
    /
    &cell
        cell_dynamics = 'bfgs'
        press_conv_thr = 0.5
    /

Note that cif2x gives neither an error nor a warning when ``&ions`` or ``&cell`` is forgotten. To fix the atoms of certain species, give ``ignore_species`` of ``ATOMIC_POSITIONS`` (:ref:`sec-cif2x-qe-parameters`).

For ``bands``, set the K_POINTS option to ``crystal_b`` in ``content``; the path
is generated from the crystal symmetry with ``pymatgen``'s high-symmetry k-path.
As for every pw.x task, the ``&control``, ``&system``, and ``&electrons``
namelists must come from a template or from ``content.namelist``, and the
structure cards must be listed in ``content`` to be generated. For example:

.. code-block:: yaml

    structure:
      use_primitive: true
      use_ibrav: false

    tasks:
      - mode: bands
        output_file: bands.in
        template: pw.in_tmpl      # holds the &control, &system, &electrons namelists
        content:
          namelist:
            system:
              nbnd: 16        # set explicitly if conduction bands are wanted
          CELL_PARAMETERS:
          ATOMIC_SPECIES:
          ATOMIC_POSITIONS:
            option: crystal
          K_POINTS:
            option: crystal_b
            line_npoints: 30   # points generated between high-symmetry points

``line_npoints`` defaults to 20. A high-symmetry path may contain breaks
(disjoint segments); the generator marks them with a 0 in the per-line integer
so ``bands.x`` does not interpolate across the gap. To use a custom path, give a
``path`` list of label sequences (labels must exist in the auto-generated
k-path).

Quantum ESPRESSO computes only the occupied (valence) bands by default, so set
``nbnd`` explicitly in ``content.namelist.system`` to include conduction bands in
the band structure.

The high-symmetry coordinates are those pymatgen gives for the **standardized
primitive cell**. For ``bands``, use ``use_primitive: true`` (and ``use_ibrav: false``).
The primitive cell obtained that way may have other basis vectors than the
standardized one (body-, face- and base-centred lattices, rhombohedral lattices);
``cif2x`` then converts the coordinates to the cell of the written ``CELL_PARAMETERS``.
For a conventional cell or a supercell, and for structure data with magnetic moments
whose basis vectors differ, the coordinates cannot be converted: ``cif2x`` logs a
warning ("band path: ... the path may be incorrect") and the sampled path will not
match the written ``CELL_PARAMETERS``.

There is no ``calculation='dos'`` in pw.x. A density-of-states run is the
chain ``scf`` -> ``nscf`` (a dense mesh) -> ``dos`` (a ``dos.x`` input). The
``dos`` task is emitted as-is via ``QEmode_generic``; put the ``&DOS`` namelist
in its template/``content``:

.. code-block:: yaml

    tasks:
      - mode: scf
        output_file: scf.in
        template: pw.in_tmpl      # holds the &control, &system, &electrons namelists
        content:
          CELL_PARAMETERS:
          ATOMIC_SPECIES:
          ATOMIC_POSITIONS:
            option: crystal
          K_POINTS:
            option: automatic
            grid: [8, 8, 8]
      - mode: nscf
        output_file: nscf.in
        template: pw.in_tmpl
        content:
          namelist:
            system:
              occupations: tetrahedra
          CELL_PARAMETERS:
          ATOMIC_SPECIES:
          ATOMIC_POSITIONS:
            option: crystal
          K_POINTS:
            option: automatic
            grid: [16, 16, 16]
      - mode: dos
        template: dos.in_tmpl     # contains the &DOS namelist
        output_file: dos.in

Run the generated inputs in order — ``scf``, then ``nscf``, then ``dos.x`` — and
give all three the same ``prefix`` and ``outdir`` so each step can read the
previous step's saved data.
