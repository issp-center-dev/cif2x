.. _sec-cif2x-filespec-respack:

RESPACK 向けパラメータ
===============================

``respack`` ターゲットは RESPACK ワークフローの入力一式、すなわち Quantum ESPRESSO の ``scf`` (および必要に応じて ``nscf``, ``bands``) の入力と、それに続く RESPACK の制御ファイルを生成します。RESPACK の入力に書き出す高対称 k 経路は基本格子について求めるため、 ``structure`` セクションに ``use_primitive: true`` と ``use_ibrav: false`` を指定する必要があります。k 経路の座標は、Quantum ESPRESSO の入力に書き出すセルのものです。

tasks
-----

各タスクは ``mode`` で区別します。

- ``scf``, ``nscf``, ``bands``: Quantum ESPRESSO ターゲットと全く同じ方法で生成されます。パラメータは :ref:`sec-cif2x-qe-parameters` の記述に従います (``optional`` の ``pp_file``, ``cutoff_file``, ``pseudo_dir`` と、 ``content`` の ``namelist`` および card)。 RESPACK は既約 k 点のデータを使うので、 ``qe2respack`` による変換は ``scf`` の計算の直後に行います。Wannier 関数の構成と遮蔽の計算に使う空バンドの数 (``nbnd``) は ``scf`` タスクに指定してください。 ``nscf`` や ``bands`` の計算を同じ ``outdir`` で行う場合は、変換のあとに実行します (先に実行すると、変換元のデータが書き換わります)。

- ``respack``: RESPACK の制御ファイルを生成します。 ``output_file`` と ``template`` が必須です。このタスクではパラメータセット指定 ``${...}`` は展開されません。

template と content (``mode: respack``)
----------------------------------------

テンプレートには RESPACK の namelist ``&param_chiqw``, ``&param_wannier``, ``&param_interpolation``, ``&param_visualization``, ``&param_calc_int`` を書きます。これ以外の namelist はエラーになります。namelist の外側に書けるのは、 ``&param_wannier`` の直後に置く Wannier 関数の初期推定の行 (:ref:`sec-cif2x-respack-initial-guess`) と、 ``&param_visualization`` の直後に置く Wannier 関数の番号の一覧だけです。それ以外の場所のテキスト (k 点ブロックなど) はエラーになります。k 経路のブロックは cif2x が生成するためです。

``content`` には同じ namelist をマッピングとして記述します。値はテンプレートの値の上に重ねられ、同じキーについては ``content`` の値が優先されます。namelist 名とパラメータ名の大文字小文字は区別しません。 ``content`` にはこのほかに、初期推定を指定する ``initial_guess`` を書けます。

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

- ``&param_wannier`` の ``Lower_energy_window`` と ``Upper_energy_window`` は数値で、 ``Lower_energy_window < Upper_energy_window`` でなければなりません。バンドを番号で選ぶ場合 (``flg_specify_energywindow = .false.`` かつ ``flg_specify_bandindices = .true.``) は、エネルギー窓の代わりに ``bandindex_min`` と ``bandindex_max`` を正の整数で ``bandindex_min <= bandindex_max`` となるように指定します。この 2 つのフラグは、一方だけを真にします。

- ``&param_wannier`` の ``N_initial_guess`` を書く場合は、初期推定の行数と一致していなければなりません。省略すると行数から決まります ( ``flg_BMAT = 1`` のときは省略できません)。

- ``&param_wannier`` の ``flg_BMAT`` が ``0`` (デフォルト値) のとき、初期推定の行数は ``N_wannier`` と等しくなければなりません。

- ``&param_interpolation`` の ``dense`` を書く場合は、整数 :math:`n` (:math:`n \times n \times n` として扱われます) または 3 つの整数のリストでなければなりません。省略できます (RESPACK は ``0, 0, 0`` として扱います)。

- ``&param_interpolation`` の ``reading_sk_format`` は ``0`` (デフォルト値) でなければなりません。

- ``&param_visualization`` の ``N_write_wannier`` を ``0`` 以外にする場合は、テンプレートの ``&param_visualization`` を閉じる ``/`` の次の行に、書き出す Wannier 関数の番号 (1 から ``N_wannier`` まで) を ``N_write_wannier`` 個書きます。cif2x は個数と値を検査して、そのまま出力します。

このほか、RESPACK (バージョン 20240804) の各 namelist にない変数名があると、cif2x は警告を出します。変数名の綴りを間違えた入力は、RESPACK の各プログラムが読み取りの段階で停止するためです。値はそのまま出力されます。

以下は cif2x が生成して出力に書き込みます: ``&param_interpolation`` の ``N_sym_points`` (経路の各区間に含まれる高対称点の数) と、 ``&param_interpolation`` の直後に続く高対称 k 点座標のブロック (pymatgen の ``HighSymmKpath`` から取得)。namelist は ``&param_chiqw``, ``&param_wannier``, ``&param_interpolation``, ``&param_visualization``, ``&param_calc_int`` の順に出力されます。 ``&param_visualization`` は RESPACK の ``calc_wannier`` が必ず読み取るため、指定がなくても空のブロックとして出力されます。 ``&param_chiqw`` と ``&param_calc_int`` は、テンプレートまたは ``content`` に現れた場合に出力されます。

.. _sec-cif2x-respack-initial-guess:

Wannier 関数の初期推定
----------------------------------------

RESPACK の ``calc_wannier`` は、 ``&param_wannier`` の直後から Wannier 関数の初期推定 (ガウス関数) を ``N_initial_guess`` 行読み取ります。1 行は、軌道名、ガウス関数の指数、中心の位置 (格子ベクトルに対する分率座標) の順です。軌道名は ``s``, ``px``, ``py``, ``pz``, ``dxy``, ``dyz``, ``dz2``, ``dzx``, ``dx2`` のいずれかで、小文字で書きます。初期推定は次のどちらかの方法で与えます。両方を同時に使うとエラーになります。

content に元素と軌道を書く
  ``content`` の ``initial_guess`` に、元素 (``element``)、軌道 (``orbitals``)、ガウス関数の指数 (``exponent``) の組を並べます。cif2x は、結晶構造の中のその元素の原子すべてについて、原子ごとに ``orbitals`` の順で 1 行ずつ生成します。中心の位置は、Quantum ESPRESSO の入力の ``ATOMIC_POSITIONS`` に書かれるものと同じ分率座標です。 ``N_initial_guess`` は生成した行数になります。

  .. code-block:: yaml

    - mode: respack
      output_file: input.in
      template: respack.in_tmpl
      content:
        initial_guess:
          - element: V
            orbitals: [dxy, dyz, dzx]
            exponent: 0.5

  V が (0.5, 0.5, 0.5) にある構造では、 ``&param_wannier`` の直後に次の 3 行が出力されます。

  .. code-block:: text

    dxy 0.5 0.500000 0.500000 0.500000
    dyz 0.5 0.500000 0.500000 0.500000
    dzx 0.5 0.500000 0.500000 0.500000

  組を複数並べると、並べた順に出力されます。軌道が 1 つのときは、 ``orbitals`` を文字列で書けます。この方法は、 ``flg_initial_guess_direc`` と ``flg_BMAT`` がともに ``0`` (デフォルト値) の場合に使えます。

テンプレートに書く
  RESPACK の入力と同じ形で、テンプレートの ``&param_wannier`` を閉じる ``/`` の次の行から初期推定の行を書きます。cif2x は行数と書式を検査して、そのまま出力します。原子のない位置に中心を置く場合、局所座標軸を指定する場合 (``flg_initial_guess_direc`` が ``1`` または ``2``)、 ``flg_BMAT = 1`` として初期推定の行のあとに行列を書く場合は、この方法を使います。

  .. code-block:: fortran

    &param_wannier
    N_wannier = 3
    Lower_energy_window = 11.0
    Upper_energy_window = 14.2
    /
    dxy 0.5 0.5 0.5 0.5
    dyz 0.5 0.5 0.5 0.5
    dzx 0.5 0.5 0.5 0.5

どちらの方法でも初期推定を与えない場合は ``N_initial_guess = 0`` が出力され、cif2x は警告を出します。RESPACK の ``calc_wannier`` はこの入力を受け付けず、 ``wrong input: nigs/=n_occ`` と表示して停止します。

完全な例はリポジトリの ``docs/tutorial/cif2x/respack/`` および ``sample/cif2x/respack/`` にあります。
