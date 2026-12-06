.. _sec-cif2x-fileformat:

入力パラメータファイル
======================

入力パラメータファイルでは、cif2x で第一原理計算入力ファイルを生成するための設定情報を YAML形式で記述します。本ファイルは以下の部分から構成されます。

  1. structureセクション: 結晶構造データの扱いについてのオプションを記述します。

  2. optionalセクション: 擬ポテンシャルファイルの指定や、YAMLの参照機能を利用する場合のシンボル定義を行います。

  3. tasksセクション: 入力ファイルの内容を記述します。

具体例は :ref:`sec-cif2x-tutorial` (Quantum ESPRESSO) を参照してください。ターゲットごとのパラメータは、各ターゲットの章で説明します。

structure
---------

  ``use_ibrav`` (デフォルト値: ``false``)

    結晶構造の入力に Quantum ESPRESSO の ``ibrav`` パラメータを利用します。 ``true`` の場合、格子のとり方を Quantum ESPRESSO の convention に合うように変換します。入力ファイルにはあわせて格子に関するパラメータ ``a``, ``b``, ``c``, ``cosab``, ``cosac``, ``cosbc`` が(必要に応じて)書き出されます。再構成した構造と元の構造との一致は固定の許容度 ``0.01`` で評価され、下記の ``tolerance`` パラメータはこの評価には影響しません。

  ``use_primitive`` (デフォルト値: ``false``)

    ``true`` の場合、入力ファイルを生成する前に結晶構造を基本格子 (primitive cell) に変換します (pymatgen の ``get_primitive_structure`` を使用)。高対称 k 経路が標準基本格子で定義されるため、 ``respack`` ターゲットでは必須、Quantum ESPRESSO の ``bands`` モードでは強く推奨されます。 ``bands`` で指定しない場合は警告を出して処理を続けますが、k 経路が誤っている可能性があります。

  ``tolerance`` (デフォルト値: 0.01)

    ``use_primitive = true`` の場合に、基本格子への変換で用いる許容度を指定します。それ以外の場合は影響しません。

  ``supercell`` (デフォルト値: なし)

    supercell を設定する場合に supercell のサイズを [:math:`n_x`, :math:`n_y`, :math:`n_z`] で指定します。例えば各軸方向に 2倍の supercell を作成する場合は次のように指定します。

    .. code-block:: yaml

      structure:
        supercell: [2, 2, 2]

    NaCl の慣用セル (原子 8 個、一辺 5.62 angstrom) にこの指定をすると、原子 64 個、一辺 11.24 angstrom のセルになります。 ``use_primitive: true`` を併せて指定した場合は、基本格子 (原子 2 個) に変換してからスーパーセルを作るので、原子 16 個のセルになります。Quantum ESPRESSO で k 点メッシュを ``k_resolution`` から決めている場合は、セルが大きくなった分だけメッシュの分割数が小さくなります (この例では :math:`8 \times 8 \times 8` が :math:`4 \times 4 \times 4` になります)。

  ``cell_shape`` (分子構造データの場合は必須)

    結晶構造ではなく孤立分子の構造データ (XYZ ファイルなど) を入力する場合に、分子を配置する箱の大きさを指定します。分子は、重心が箱の原点に来るように置かれます。スカラー値 ``L`` (一辺 ``L`` angstrom の立方体)、リスト ``[Lx, Ly, Lz]`` (各辺の長さ、単位は angstrom)、または ``auto`` を指定します。 ``auto`` の場合は仮に一辺 10 angstrom の立方体が使われ、OpenMX では ``Atoms.UnitVectors`` ブロックを出力せず、セルの決定を OpenMX に任せます。分子構造データに対して ``cell_shape`` を指定しない場合はエラーで停止します。

  ``tol_deg`` (デフォルト値: 5.0)

    結晶構造データが磁気モーメントを持つ場合 (mCIF ファイルなど) に、モーメントが共線 (collinear) かどうかを判定する角度の許容度を度単位で指定します。共線でない場合、Quantum ESPRESSO では ``nspin = 2`` が指定されていても非共線計算に切り替えられます。

optional
--------
第一原理計算プログラムごとに必要な global な設定を行います。記述する内容は各ターゲットの章に記述します。各タスクにも同じキーを持つ ``optional`` ブロックを置くことができ、タスク側の指定が global の指定より優先されます。例えばあるタスクだけ別の ``pseudo_dir`` を使うことができます。値がマッピングの項目 (``vps_variant`` など) は全体を置き換えるのではなくキー単位で統合されます。

tasks
-----
入力ファイルの内容を記述します。複数の入力ファイルに対応するため、 ``tasks`` には各入力ファイルごとのブロックからなるリスト形式をとります。各ブロックに記述する項目は以下のとおりです。

  ``mode`` (Quantum ESPRESSO, RESPACK)

    入力ファイルの計算内容を指定します。
    Quantum ESPRESSO の pw.x 向けには ``scf``, ``nscf``, ``relax``, ``vc-relax``, ``bands`` に対応しており、値は ``&control`` の ``calculation`` パラメータに書き出されます。対応していない mode については、 ``content`` の内容をそのまま出力します。 ``respack`` ターゲットでは、 ``scf``, ``nscf``, ``bands`` のタスクは Quantum ESPRESSO の入力として生成され、 ``respack`` のタスクが RESPACK の入力を生成します (:ref:`sec-cif2x-filespec-respack` 参照)。

  ``output_file`` (Quantum ESPRESSO, OpenMX, AkaiKKR, RESPACK では必須)

    出力ファイル名を指定します。VASP ではファイル名が固定 (``INCAR``, ``KPOINTS``, ``POSCAR``, ``POTCAR``) のため使用しません。

  ``output_dir``

    出力先のディレクトリ名を指定します。デフォルト値はカレントディレクトリです。

  ``content``

    出力内容を指定します。Quantum ESPRESSO の場合は ``namelist`` ブロックに namelist データ (``&system`` や ``&control`` など) を記述し、 ``K_POINTS`` 等の card データを個別のブロックとして記述します。card データはパラメータをとるものがあります。

  ``template`` (Quantum ESPRESSO, OpenMX, AkaiKKR, RESPACK)

  ``template_dir`` (VASP)

    出力内容のテンプレートファイルを指定します。指定がない場合はテンプレートを利用しません。
    このファイルの内容を ``content`` に追加します。同じデータがある場合は後者を優先します。

  ``precision`` (OpenMX)

    擬原子軌道を OpenMXマニュアル 10.6 章の Table 1, 2 にしたがって選択します。 ``quick``, ``standard``, ``precise`` のいずれかの値を取ります。デフォルト値は ``quick`` です。 ``content`` の中ではなく、タスク自体のパラメータとして記述します。

  ``optional``

    global な ``optional`` セクション (上記) をタスク単位で上書きします。キーは同じで、ここに記述した項目はこのタスクに限って global の指定より優先されます。
