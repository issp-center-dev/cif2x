.. _sec-cif2x-qe-parameters:

Parameters for Quantum ESPRESSO
===============================

The entries of ``optional`` section and ``content`` part of the ``tasks`` section specific to Quantum ESPRESSO are explained below.
In the current version, the ``scf``, ``nscf``, ``relax``, ``vc-relax``, and ``bands`` modes of ``pw.x`` are supported.

optional section
------------------

  ``pp_file``

    This parameter specifies the index file in CSV format that relates the element type and the pseudo-potential file. It is required to generate ``ATOMIC_SPECIES``. The first line is a header, and the columns are ``element,pseudopotential[,nexclude,orbitals][,zval]``. The meaning of each column is:

    - ``element``: the element symbol.
    - ``pseudopotential``: the name stem of the pseudo-potential file, i.e. the part of the file name excluding the element symbol and the ``.UPF`` extension. The pseudo-potential file name is assembled as ``{element}.{pseudopotential}.UPF`` (for SOC runs, i.e. noncollinear with spin-orbit coupling, the generated ``ATOMIC_SPECIES`` filename uses the ``rel-`` variant, e.g. ``{element}.rel-{pseudopotential}.UPF``).
    - ``nexclude``: the number of core bands to exclude when counting the number of bands (``nbnd``) for Wannier functions. Needed only when ``nbnd`` is left blank in the namelist.
    - ``orbitals``: the orbitals to be Wannierized, given as a string of the characters ``s``, ``p``, ``d``, ``f``. It is used together with ``nexclude`` to compute a blank ``nbnd``.
    - ``zval`` (or ``z_valence``): the valence charge of the pseudo-potential. Needed only for magnetic structure data, to convert the magnetic moments to ``starting_magnetization``; when the column is absent, the value is read from the UPF file in ``pseudo_dir`` (the ``z_valence`` attribute of UPF v2, or the "Z valence" header line of UPF v1).

    An example line is given as:

    .. code-block::

      element,pseudopotential,nexclude,orbitals,zval
      Fe,pbe-spn-rrkjus_psl.0.2.1,4,spd,16

    This line corresponds to the pseudo-potential file ``Fe.pbe-spn-rrkjus_psl.0.2.1.UPF``.

  ``cutoff_file``

    This parameter specifies the index file in CSV format that relates the pseudo-potential file and the cutoff values. The columns are ``pseudofile,ecutwfc,ecutrho``: the name of the pseudo-potential file, the ``ecutwfc`` value, and the ``ecutrho`` value, respectively. The ``pseudofile`` column holds the bare file name (``Fe.pbe-spn-rrkjus_psl.0.2.1.UPF``), the same name that is written to ``ATOMIC_SPECIES``, without a directory. The command ``cif2x-pp-cutoff``, installed with cif2x, builds this file from UPF files and writes the names in that form (``cif2x-pp-cutoff -o cutoff.csv pseudo/*.UPF``; see :ref:`sec-cif2x-pp-cutoff`).

  ``pseudo_dir``

    This parameter specifies the name of the directory that holds pseudo-potential files. It is used when the cutoff values (or, for magnetic structures, the valence charges) are read from the UPF files.
    It is also copied into the ``pseudo_dir`` parameter of ``&control`` when that parameter is left blank in the template or ``content``; a value given there is kept.


content
--------

  **namelist**

  - The lattice specifications in ``&system`` block will be superseded according to ``use_ibrav`` parameter in the ``structure`` section.

    - ``use_ibrav = false``:
      ``ibrav`` is set to ``0``, and the lattice parameters including ``a``, ``b``, ``c``, ``cosab``, ``cosac``, ``cosbc``, ``celldm`` are removed.

    - ``use_ibrav = true``:
      ``ibrav`` is set to the index of Bravais lattices obtained from the crystal structure data. The Structure data will be reconstructed to match the convention of Quantum ESPRESSO.

  - ``nat`` (the number of atoms) and ``ntyp`` (the number of element types) will be superseded by the values obtained from the crystal structure data. For magnetic structure data, atoms of the same element with different moments count as different types; every type label then carries a running number (``Fe0``, ``Fe1``, ``O0``), including elements with a single moment.

  - For the pw.x modes (``scf``, ``nscf``, ``relax``, ``vc-relax``, ``bands``), ``calculation`` in ``&control`` is set to the task ``mode``, and a blank ``pseudo_dir`` in ``&control`` is filled with ``optional.pseudo_dir`` (both only when the template or ``content`` has a ``&control`` namelist).

  - The cutoff values ``ecutwfc`` and ``ecutrho`` are resolved when they are left blank (``ecutwfc`` also when the key is absent; ``ecutrho`` also when both keys are absent). For each element, the values are looked up first in ``cutoff_file``, then in the UPF file in ``pseudo_dir``: its header (the ``wfc_cutoff`` / ``rho_cutoff`` attributes, or the "Suggested cutoff for wfc and rho" line of a UPF version 1 file) and, for what the header does not give, the "Suggested minimum cutoff" lines; the largest values over the elements are written. Both lookups need ``pp_file``. ``ecutwfc`` must be resolvable, otherwise ``cif2x`` stops with an error asking for ``cutoff_file`` or an explicit value. When ``ecutrho`` cannot be resolved the key is omitted and ``pw.x`` applies its default (``4 * ecutwfc``); a looked-up ``ecutrho`` below that default is raised to it, while an explicit ``ecutrho`` is written as given.

  - ``nbnd``, when left blank, is estimated from the ``nexclude`` and ``orbitals`` columns of ``pp_file`` as ``nexclude + 2 W + E`` with ``W`` the number of orbitals to be Wannierized and ``E`` the integer part of ``W/2`` rounded up to an even number (``E = 4`` for ``W = 9``), i.e. roughly two and a half times ``W`` above the core bands; ``nexclude`` and ``W`` are doubled for noncollinear runs. Give ``nbnd`` explicitly when the columns are not available.

  - ``nspin``, ``noncolin``, and ``lspinorb`` are rewritten consistently: ``nspin = 2`` is written for a collinear spin-polarized run, ``noncolin = .true.`` (and ``lspinorb`` when given) for a noncollinear run, and nothing for a non-magnetic run. When the structure data carry magnetic moments and none of these keys is given, ``nspin = 2`` or ``noncolin`` is chosen from the moments themselves (see ``tol_deg``); ``nspin = 2`` with non-collinear moments is turned into ``noncolin``.

  - For magnetic structure data, ``starting_magnetization(i)`` is written for every atom type ``i`` with a finite moment, as the moment in Bohr magnetons divided by the valence charge of the pseudo-potential (the ``zval`` column of ``pp_file`` or the UPF file; otherwise an error asks for one of them). A value beyond ``±1`` is clipped to ``±1`` with a warning. For a noncollinear run ``angle1(i)`` (polar angle from z) and ``angle2(i)`` (azimuth from x), in degrees, are written as well; with ``use_ibrav`` the moments are rotated together with the cell. A value given in the template or ``content`` for one type (``starting_magnetization(1)``) is kept and the other types are still generated; a bare ``starting_magnetization`` list disables the generation altogether. Nothing is generated when ``nspin: 1`` is given explicitly. An explicit ``noncolin: false`` on non-collinear moments is respected (the moments are projected on the axis of the first finite moment, with a warning).

  **CELL_PARAMETERS**

  - This block will not be generated if ``use_ibrav`` is set to ``true``. Otherwise, the lattice vectors are exported in units of angstrom.

  - The lattice vectors are always obtained from the crystal structure data; they cannot be overridden from the input parameter file.

  **ATOMIC_SPECIES**

  - This block exports a list of atom species, atomic mass, and the file name of the pseudo-potential data.

  - The information of the atoms are obtained from the crystal structure data. The file names of the pseudo-potential data are referred from the CSV-formatted index file specified by ``pp_file`` parameter. ``pp_file`` is required to generate this block.

  **ATOMIC_POSITIONS**

  - This block exports the atomic species and their fractional coordinates. The coordinate type is given by the ``option`` parameter (default: ``crystal``).

  - When ``ignore_species`` is given to specify an atomic species or a list of species, the values of ``if_pos`` for these species will be set to ``0``. It is used for MD or structure relaxations.

  **K_POINTS**

  - This block exports the information of k points. The type of the output is specified by the ``option`` parameter that takes one of the following:

    - ``gamma``: uses :math:`\Gamma` point.

    - ``crystal``: generates a list of k points in mesh pattern. The mesh width is given by the ``grid`` parameter, or derived from the ``vol_density`` or ``k_resolution`` parameters.

    - ``automatic``: generates a mesh of k points. It is given by the ``grid`` parameter, or derived from the ``vol_density`` or ``k_resolution`` parameters. The shift is obtained from the ``kshifts`` parameter.

    - ``crystal_b``: generates a band path from the high-symmetry k-path of the crystal (``HighSymmKpath`` of pymatgen). The number of points between high-symmetry points is given by ``line_npoints`` (default: 20), and a custom path may be given by ``path`` as a list of label sequences. This option is required for the ``bands`` mode. See :ref:`sec-cif2x-qe-bands` for details.

  - The mesh width is determined in the following order:

    - the ``grid`` parameter, specified by a list of :math:`n_x, n_y, n_z`, or a scalar value :math:`n`. For the latter, :math:`n_x = n_y = n_z = n` is assumed.
    - derived from the ``vol_density`` parameter (k points per reciprocal volume, as in pymatgen's ``automatic_density_by_vol``; only the subdivisions are taken from it, the shift comes from ``kshifts``).
    - derived from the ``k_resolution`` parameter, the largest allowed spacing of k points in units of 1/angstrom (default: 0.15): :math:`n_i = \lceil |\mathbf{b}_i| / k_\mathrm{resolution} \rceil` with :math:`\mathbf{b}_i` the reciprocal lattice vectors (including the factor :math:`2\pi`).

  - The ``data`` field is honoured only for the band-path options ``crystal_b`` and ``tpiba_b`` (and for an unrecognized ``option``, which is passed through as written). In these cases, the rows given in ``data`` are written as they are instead of being generated. For the other options, and for the other cards above, the data are always generated from the crystal structure.
