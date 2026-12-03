.. _sec-cif2x-filespec-respack:

RESPACK 向けパラメータ
===============================

``respack`` ターゲットは RESPACK ワークフローの入力一式、すなわち Quantum ESPRESSO の ``scf`` と ``nscf`` (および必要に応じて ``bands``) の入力と、それに続く RESPACK の制御ファイルを生成します。RESPACK の入力に書き出される高対称 k 経路は標準基本格子で定義されるため、 ``structure`` セクションに ``use_primitive: true`` と ``use_ibrav: false`` を指定する必要があります。

tasks
-----

各タスクは ``mode`` で区別します。

- ``scf``, ``nscf``, ``bands``: Quantum ESPRESSO ターゲットと全く同じ方法で生成されます。パラメータは :ref:`sec-cif2x-qe-parameters` の記述に従います (``optional`` の ``pp_file``, ``cutoff_file``, ``pseudo_dir`` と、 ``content`` の ``namelist`` および card)。 ``nscf`` タスクでは ``qe2respack`` が要求する ``nosym: true`` と ``noinv: true`` を ``content.namelist.system`` に指定してください。指定がない場合 cif2x は警告を出力します。

- ``respack``: RESPACK の制御ファイルを生成します。 ``output_file`` と ``template`` が必須です。このタスクではパラメータセット指定 ``${...}`` は展開されません。

template と content (``mode: respack``)
----------------------------------------

テンプレートは namelist のみからなるファイルで、RESPACK の namelist ``&param_chiqw``, ``&param_wannier``, ``&param_interpolation``, ``&param_visualization``, ``&param_calc_int`` だけを含めることができます。これ以外の namelist や、namelist の外側のテキスト (k 点ブロックなど) はエラーになります。k 経路のブロックは cif2x が生成するためです。

``content`` には同じ namelist をマッピングとして記述します。値はテンプレートの値の上に重ねられ、同じキーについては ``content`` の値が優先されます。namelist 名とパラメータ名の大文字小文字は区別しません。

.. code-block:: yaml

  - mode: respack
    output_file: input.in
    template: respack.in_tmpl
    content:
      param_wannier:
        N_wannier: 3
      param_interpolation:
        dense: [8, 8, 8]

以下の条件が検査され、満たさない場合はエラーで停止します。

- ``&param_wannier`` の ``N_wannier`` は正の整数でなければなりません。Wannier 関数の数はユーザが決める物理量で、自動的には導出されません。

- ``&param_wannier`` の ``Lower_energy_window`` と ``Upper_energy_window`` は数値で、 ``Lower_energy_window < Upper_energy_window`` でなければなりません。

- ``&param_wannier`` の ``N_initial_guess`` は ``0`` か省略でなければなりません。初期推定は常に SCDM で、 ``N_initial_guess = 0`` が書き出されます。

- ``&param_interpolation`` の ``dense`` は整数 :math:`n` (:math:`n \times n \times n` として扱われます) または 3 つの整数のリストでなければなりません。

- ``&param_interpolation`` の ``reading_sk_format`` は ``0`` (デフォルト値) でなければなりません。

以下は cif2x が生成して出力に書き込みます: ``&param_interpolation`` の ``N_sym_points`` (経路の各区間に含まれる高対称点の数) と、 ``&param_interpolation`` の直後に続く高対称 k 点座標のブロック (pymatgen の ``HighSymmKpath`` から取得)。namelist は ``&param_chiqw``, ``&param_wannier``, ``&param_interpolation``, ``&param_visualization``, ``&param_calc_int`` の順に出力され、テンプレートまたは ``content`` に現れたものだけが出力されます。

完全な例はリポジトリの ``docs/tutorial/cif2x/respack/`` および ``sample/cif2x/respack/`` にあります。
