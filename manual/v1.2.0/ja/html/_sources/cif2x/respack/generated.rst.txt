.. _sec-cif2x-respack-generated:

自動で決まる項目
================================================================

``respack`` ターゲットで、cif2x が決める項目と、書かれたとおりに出力する項目をまとめます。ターゲットに共通する考え方は :ref:`sec-cif2x-concepts` を参照してください。

.. list-table::
   :header-rows: 1
   :widths: 45 55

   * - 項目
     - 決まり方
   * - ``scf`` 、 ``nscf`` 、 ``bands`` のタスクの入力ファイル
     - Quantum ESPRESSO ターゲットと同じです (:ref:`sec-cif2x-qe-generated`)。
   * - RESPACK の入力の ``N_sym_points`` と、高対称 k 点の座標のブロック
     - 結晶構造データから生成します。
   * - ``&param_wannier`` の ``N_initial_guess`` と、初期推定の行
     - ``content`` の ``initial_guess`` を指定した場合は、初期推定の行を結晶構造データから生成します。テンプレートに書いた場合は、そのまま出力します。 ``N_initial_guess`` は行数から決まり、どちらもなければ 0 が出力されます。
   * - ``&param_visualization``
     - 指定がなくても、空のブロックとして出力します。
   * - RESPACK の入力のそれ以外のパラメータ
     - テンプレートと ``content`` に書かれたとおりに出力します。

構造データの条件
----------------------------------------------------------------

``structure`` セクションに ``use_primitive: true`` と ``use_ibrav: false`` を指定する必要があります。高対称 k 点の経路を、基本格子について求めるためです。指定がない場合は、エラーで停止します。

Quantum ESPRESSO のタスク
----------------------------------------------------------------

``mode`` が ``scf`` 、 ``nscf`` 、 ``bands`` のタスクは、Quantum ESPRESSO ターゲットと同じ方法で生成されます。 RESPACK は既約 k 点のデータを使うので、 ``qe2respack`` による変換は ``scf`` の計算の直後に行います。Wannier 関数の構成と遮蔽の計算に使う空バンドの数 (``nbnd``) は、 ``scf`` タスクに指定してください。

高対称 k 点の経路
----------------------------------------------------------------

``mode: respack`` のタスクでは、 ``&param_interpolation`` の ``N_sym_points`` と、その namelist の直後に置かれる高対称 k 点の座標のブロックを、cif2x が結晶構造データから生成します。 ``sample/cif2x/respack/SrVO3`` の場合、次のように出力されます。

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

``N_sym_points`` は経路の各区間に含まれる高対称点の数で、この例では 6 点の区間と 2 点の区間からなります。k 点の座標は、テンプレートや ``content`` で与えることはできません。

k 点の座標は、Quantum ESPRESSO の入力に書き出すセル (``CELL_PARAMETERS``) の逆格子ベクトルに対するものです。pymatgen は経路を標準の基本格子について与えます。 ``use_primitive: true`` で得られる基本格子は、体心・面心・底心の格子や菱面体格子などで、基本ベクトルの取り方が標準と違うことがあります。その場合、cif2x は座標を出力するセルのものに換算します。

Wannier 関数の初期推定
----------------------------------------------------------------

``mode: respack`` のタスクの ``content`` に ``initial_guess`` を指定すると、cif2x は、指定した元素の原子の位置を結晶構造データから取り、初期推定の行を生成して ``&param_wannier`` の直後に出力します。 ``sample/cif2x/respack/SrVO3`` の場合、次のように出力されます。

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

行の並びは、軌道名、ガウス関数の指数、中心の位置 (分率座標) です。中心の位置は、Quantum ESPRESSO の入力の ``ATOMIC_POSITIONS`` に書かれるものと同じです。初期推定の行は、テンプレートの ``&param_wannier`` の直後に書いて与えることもできます (:ref:`sec-cif2x-respack-initial-guess`)。

利用者が決める項目
----------------------------------------------------------------

Wannier 関数の数 (``N_wannier``)、エネルギー窓 (``Lower_energy_window`` 、 ``Upper_energy_window``)、初期推定の軌道とガウス関数の指数、補間の k メッシュ (``dense``) などは、利用者がテンプレートか ``content`` で与えます。cif2x はこれらの値を構造データから導出しません。値の検査だけを行い、条件を満たさない場合はエラーで停止します (:ref:`sec-cif2x-filespec-respack`)。

出力の書式
----------------------------------------------------------------

- namelist は ``&param_chiqw`` 、 ``&param_wannier`` 、 ``&param_interpolation`` 、 ``&param_visualization`` 、 ``&param_calc_int`` の順に出力されます。 ``&param_visualization`` は、指定がなくても出力されます。 ``&param_chiqw`` と ``&param_calc_int`` は、テンプレートか ``content`` に現れた場合に出力されます。
- 初期推定の行は ``&param_wannier`` の直後に、 ``N_write_wannier`` の番号の一覧は ``&param_visualization`` の直後に出力されます。
- namelist の中のパラメータは、名前を小文字にして、アルファベット順に出力されます。
- ``mode: respack`` のタスクでは、パラメータセット (``${...}``) は展開されません。

出力先
----------------------------------------------------------------

各タスクの入力ファイルは、タスクの ``output_dir`` に指定したディレクトリに、 ``output_file`` の名前で書き出されます。 ``output_dir`` の指定がなければ、cif2x を実行したディレクトリに書き出されます。
