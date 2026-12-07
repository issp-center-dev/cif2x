.. _sec-getcif-params:

================================================================
Parameter List
================================================================

Search conditions (properties)
----------------------------------------------------------------

Table :ref:`getcif-cond-table` summarizes condition terms available in the properties section.

``getcif`` uses the ``mp-api`` library provided by Materials Project as a client for accessing the database via Materials Project API. The table lists the condition terms that ``getcif`` accepts. The terms correspond to the parameters for the ``materials.summary.search`` method of MPRester class in ``mp-api``.
The source of the table is the source code of ``mp-api``: the types and the descriptions are taken and reformatted from the comments of ``materials.summary.search`` in its source file. The table follows mp-api 0.47.0.

The same list (the keywords and the types) is shown by ``getcif -h``. Depending on the version of ``mp-api`` that is installed, the parameters that ``mp-api`` accepts may differ from this table. What can be given to ``getcif`` is what is listed here.

The types of the parameter values denote as follows:

- ``str``: a string
- ``List[str]``: a list of strings
- ``str | List[str]``: a string or a list of strings
- ``int``: an integer
- ``int | List[int]``: an integer or a list of integers
- ``bool``: a boolean value (``true`` or ``false``)
- ``Tuple[float,float]``: a pair of two floating point numbers (as a list)
- ``Tuple[int,int]``: a pair of two integers (as a list)
- ``int | Tuple[int,int]``: an integer, or a pair of two integers (as a list)
- ``CrystalSystem``: a string representing the crystal system, one of the following: Triclinic, Monoclinic, Orthorhombic, Tetragonal, Trigonal, Hexagonal, Cubic
- ``List[HasProps] | List[str]``: a list of strings representing the properties defined in ``emmet.core.summary``. The available terms include:

    absorption,
    bandstructure,
    charge_density,
    chemenv,
    dielectric,
    dos,
    elasticity,
    electronic_structure,
    eos,
    grain_boundaries,
    insertion_electrodes,
    magnetism,
    materials,
    oxi_states,
    phonon,
    piezoelectric,
    provenance,
    substrates,
    surface_properties,
    thermo,
    xas

- ``Ordering``: a string representing the magnetic ordering, one of the following: FM, AFM, FiM, NM

A list of the values is described in an indented style or in a comma-separated bracketed style in YAML notation. It is also available that it is described as a space-separated list.

A ``Tuple`` is used to denote a range of values by ``min`` and ``max``. It is described by a list of two numbers, as well as by a space-separated list as ``min max``.
The following notation is also available:

  ``<= max``
    less than or equal to ``max``

  ``< max``
    less than ``max`` (for a real number, the same as ``<= max``; for an integer, ``<= max-1``)

  ``>= min``
    more than or equal to ``min``

  ``> min``
    more than ``min`` (for a real number, the same as ``>= min``; for an integer, ``>= min+1``)

  ``min ~ max``
    between ``min`` and ``max``


.. _getcif-cond-table:

.. list-table:: Search criteria
    :widths: 30 20 60
    :header-rows: 1

    * - Keyword
      - Type
      - Description
    * - band_gap
      - Tuple[float,float]
      - Minimum and maximum band gap in eV to consider.
    * - chemsys
      - str | List[str]
      - A chemical system or list of chemical systems (e.g., Li-Fe-O, Si-\*, [Si-O, Li-Fe-P]).
    * - crystal_system
      - CrystalSystem
      - Crystal system(s) of the materials.
    * - db_version
      - str
      - Database version to download when no filters are given (full dataset), e.g. "2026.04.13" or "latest". Defaults to the rester's version.
    * - density
      - Tuple[float,float]
      - Minimum and maximum density to consider.
    * - deprecated
      - bool
      - Whether the material is tagged as deprecated.
    * - e_electronic
      - Tuple[float,float]
      - Minimum and maximum electronic dielectric constant to consider.
    * - e_ionic
      - Tuple[float,float]
      - Minimum and maximum ionic dielectric constant to consider.
    * - e_total
      - Tuple[float,float]
      - Minimum and maximum total dielectric constant to consider.
    * - efermi
      - Tuple[float,float]
      - Minimum and maximum fermi energy in eV to consider.
    * - elastic_anisotropy
      - Tuple[float,float]
      - Minimum and maximum value to consider for the elastic anisotropy.
    * - elements
      - List[str]
      - A list of elements.
    * - energy_above_hull
      - Tuple[float,float]
      - Minimum and maximum energy above the hull in eV/atom to consider.
    * - equilibrium_reaction_energy
      - Tuple[float,float]
      - Minimum and maximum equilibrium reaction energy in eV/atom to consider.
    * - exclude_elements
      - List[str]
      - List of elements to exclude.
    * - formation_energy
      - Tuple[float,float]
      - Minimum and maximum formation energy in eV/atom to consider.
    * - formula
      - str | List[str]
      - A formula including anonymized formula or wild cards (e.g., Fe2O3, ABO3, Si\*). A list of chemical formulas can also be passed (e.g., [Fe2O3, ABO3]).
    * - g_reuss
      - Tuple[float,float]
      - Minimum and maximum value in GPa to consider for the Reuss average of the shear modulus.
    * - g_voigt
      - Tuple[float,float]
      - Minimum and maximum value in GPa to consider for the Voigt average of the shear modulus.
    * - g_vrh
      - Tuple[float,float]
      - Minimum and maximum value in GPa to consider for the Voigt-Reuss-Hill average of the shear modulus.
    * - has_props
      - List[HasProps] | List[str]
      - The calculated properties available for the material.
    * - has_reconstructed
      - bool
      - Whether the entry has any reconstructed surfaces.
    * - include_gnome
      - bool
      - Whether to include materials from GNoMe dataset.
    * - is_gap_direct
      - bool
      - Whether the material has a direct band gap.
    * - is_metal
      - bool
      - Whether the material is considered a metal.
    * - is_stable
      - bool
      - Whether the material lies on the convex energy hull.
    * - k_reuss
      - Tuple[float,float]
      - Minimum and maximum value in GPa to consider for the Reuss average of the bulk modulus.
    * - k_voigt
      - Tuple[float,float]
      - Minimum and maximum value in GPa to consider for the Voigt average of the bulk modulus.
    * - k_vrh
      - Tuple[float,float]
      - Minimum and maximum value in GPa to consider for the Voigt-Reuss-Hill average of the bulk modulus.
    * - magnetic_ordering
      - Ordering
      - Magnetic ordering of the material.
    * - material_ids
      - str | List[str]
      - A single Material ID string or list of strings (e.g., mp-149, [mp-149, mp-13]).
    * - n
      - Tuple[float,float]
      - Minimum and maximum refractive index to consider.
    * - num_elements
      - int | Tuple[int,int]
      - Alias for nelements, deprecated. Minimum and maximum number of elements to consider.
    * - num_sites
      - int | Tuple[int,int]
      - Minimum and maximum number of sites to consider.
    * - num_magnetic_sites
      - Tuple[int,int]
      - Minimum and maximum number of magnetic sites to consider.
    * - num_unique_magnetic_sites
      - Tuple[int,int]
      - Minimum and maximum number of unique magnetic sites to consider.
    * - piezoelectric_modulus
      - Tuple[float,float]
      - Minimum and maximum piezoelectric modulus to consider.
    * - poisson_ratio
      - Tuple[float,float]
      - Minimum and maximum value to consider for Poisson's ratio.
    * - possible_species
      - List[str]
      - List of element symbols appended with oxidation states. (e.g. Cr2+,O2-)
    * - shape_factor
      - Tuple[float,float]
      - Minimum and maximum shape factor values to consider.
    * - spacegroup_number
      - int | List[int]
      - Space group number(s) of materials.
    * - spacegroup_symbol
      - str | List[str]
      - Space group symbol(s) of the materials in international short symbol notation.
    * - surface_energy_anisotropy
      - Tuple[float,float]
      - Minimum and maximum surface energy anisotropy values to consider.
    * - theoretical
      - bool
      - Whether the material is theoretical.
    * - total_energy
      - Tuple[float,float]
      - Minimum and maximum corrected total energy in eV/atom to consider.
    * - total_magnetization
      - Tuple[float,float]
      - Minimum and maximum total magnetization values to consider.
    * - total_magnetization_normalized_formula_units
      - Tuple[float,float]
      - Minimum and maximum total magnetization values normalized by formula units to consider.
    * - total_magnetization_normalized_vol
      - Tuple[float,float]
      - Minimum and maximum total magnetization values normalized by volume to consider.
    * - uncorrected_energy
      - Tuple[float,float]
      - Minimum and maximum uncorrected total energy in eV/atom to consider.
    * - volume
      - Tuple[float,float]
      - Minimum and maximum volume to consider.
    * - weighted_surface_energy
      - Tuple[float,float]
      - Minimum and maximum weighted surface energy in J/:math:`m^2` to consider.
    * - weighted_work_function
      - Tuple[float,float]
      - Minimum and maximum weighted work function in eV to consider.

..
.. .. list-table:: Unsupported search criteria for the properties section
..     :widths: 30 20 60
..    :header-rows: 1
..
..    * - Keyword
..      - Type
..      - Description
..    * - num_chunks
..      - int
..      - Maximum number of chunks of data to yield. None will yield all possible.
..    * - chunk_size
..      - int
..      - Number of data entries per chunk.
..    * - all_fields
..      - bool
..      - Whether to return all fields in the document. Defaults to True.
..    * - fields
..      - List[str]
..      - List of fields in SearchDoc to return data for. Default is material_id if all_fields is False.
..    
    
Data to retrieve (fields)
----------------------------------------------------------------

The items available for the ``fields`` section for retrieving from the database are listed below. This is the list of the items that ``getcif`` accepts, and it is also shown by ``getcif -h``. Its source is the list of the fields of the data that ``materials.summary`` of ``mp-api`` returns (``available_fields``), and the list follows mp-api 0.47.0. Depending on the version of ``mp-api`` that is installed, the fields that ``mp-api`` returns may differ from this list.

.. code:: text

    band_gap
    bandstructure
    builder_meta
    bulk_modulus
    cbm
    chemsys
    composition
    composition_reduced
    database_IDs
    decomposes_to
    density
    density_atomic
    deprecated
    deprecation_reasons
    dos
    dos_energy_down
    dos_energy_up
    e_electronic
    e_ij_max
    e_ionic
    e_total
    efermi
    elements
    energy_above_hull
    energy_per_atom
    equilibrium_reaction_energy_per_atom
    formation_energy_per_atom
    formula_anonymous
    formula_pretty
    grain_boundaries
    has_props
    has_reconstructed
    homogeneous_poisson
    is_gap_direct
    is_magnetic
    is_metal
    is_stable
    last_updated
    material_id
    n
    nelements
    nsites
    num_magnetic_sites
    num_unique_magnetic_sites
    ordering
    origins
    phonon_IDs
    possible_species
    prop_origins
    property_name
    shape_factor
    shear_modulus
    structure
    surface_anisotropy
    symmetry
    task_ids
    theoretical
    total_magnetization
    total_magnetization_normalized_formula_units
    total_magnetization_normalized_vol
    types_of_magnetic_species
    uncorrected_energy_per_atom
    universal_anisotropy
    vbm
    volume
    warnings
    weighted_surface_energy
    weighted_surface_energy_EV_PER_ANG2
    weighted_work_function
    xas
