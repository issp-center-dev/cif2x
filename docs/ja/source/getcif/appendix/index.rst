.. _sec-getcif-params:

================================================================
パラメータリスト
================================================================

検索条件 (properties)
----------------------------------------------------------------

properties に指定できる項目と、その項目がどのような値を取るかを以下にまとめます。

Materials Project API のクライアントアプリケーションの一つとして mp-api パッケージが Materials Project から公開されており、getcif はこのライブラリを利用してデータベースへの接続を行います。
以下の表は、getcif が受け付ける検索条件の一覧です。各項目は MPRester クラスの materials.summary.search メソッドのパラメータに対応しています。
表の出典は mp-api のソースコードです。型と説明は、materials.summary.search のソースコードのコメントから転記しました。この表は mp-api 0.47.0 に準拠しています。

同じ一覧 (キーワードと型) は ``getcif -h`` でも表示できます。インストールされている mp-api のバージョンによっては、mp-api が受け付けるパラメータがこの表と異なる場合があります。getcif で指定できるのは、この表に載っている項目です。

値の型の表記は次のとおりです。

- ``str``: 文字列型
- ``List[str]``:  文字列型のリスト
- ``str | List[str]``: 単一の文字列、または、文字列型のリスト
- ``int``: 整数型
- ``int | List[int]``: 単一の整数、または、整数のリスト
- ``bool``: 真偽値 (true または false)
- ``Tuple[float,float]``: 実数値 2つからなる組 (リスト)
- ``Tuple[int,int]``: 整数値 2つからなる組 (リスト)
- ``int | Tuple[int,int]``: 単一の整数、または、整数値 2つからなる組 (リスト)
- ``CrystalSystem``: 結晶のタイプを表す文字列。Triclinic, Monoclinic, Orthorhombic, Tetragonal, Trigonal, Hexagonal, Cubic のいずれか。
- ``List[HasProps] | List[str]``: 特性値のタイプを表す文字列のリスト。特性値は emmet.core.summary に定義されている。以下のいずれかの値を取る。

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

- ``Ordering``: 磁気秩序を表す文字列。FM, AFM, FiM, NM のいずれか。

値のリストは、YAML形式の箇条書きおよび ``[ ... ]`` にカンマ区切りで記述するほか、空白区切りで列挙する記法も可能です。

``Tuple`` で表される型は値の範囲 (min, max) の指定に使われます。値のリストとして記述するほか、空白区切りで ``min max`` のように記述することもできます。また、以下の表記も可能です。

     ``<= max``     : max 以下

     ``< max``      : max より小さい (実数の場合は ``<=`` と同等。整数の場合は ``<= max-1``)

     ``>= min``     : min 以上

     ``> min``      : min より大きい (実数の場合は ``>=`` と同等。整数の場合は ``>= min+1``)

     ``min ~ max``  : min 以上 max 以下

.. _getcif-cond-table:

.. list-table:: 検索条件のキーワード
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


出力項目 (fields)
----------------------------------------------------------------

fields に指定できる項目を以下に列挙します。これは getcif が受け付ける項目の一覧で、 ``getcif -h`` でも表示できます。出典は mp-api の materials.summary が返すデータの項目 (``available_fields``) で、この一覧は mp-api 0.47.0 に準拠しています。インストールされている mp-api のバージョンによっては、mp-api が返す項目がこの一覧と異なる場合があります。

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
