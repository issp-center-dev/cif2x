.. _sec-cif2x-qe-parameters:

Quantum ESPRESSO 向けパラメータ
===============================

``optional`` セクションおよび ``tasks`` セクションの ``content`` に記載する内容について、Quantum ESPRESSO 固有の内容を記述します。
現時点では pw.x の ``scf``, ``nscf``, ``relax``, ``vc-relax``, ``bands`` の各モードに対応しています。

optionalセクション
------------------

  ``pp_file``

    元素種と擬ポテンシャルを対応付けるCSV形式のインデックスファイルを指定します。 ``ATOMIC_SPECIES`` の生成に必須です。
    ファイルの 1行目はヘッダで、列は ``element,pseudopotential[,nexclude,orbitals][,zval]`` です。各列の意味は以下のとおりです。

    - ``element``: 元素記号。
    - ``pseudopotential``: 擬ポテンシャルファイル名のうち、元素記号と拡張子 ``.UPF`` を除いた部分(name stem)。擬ポテンシャルファイル名は ``{element}.{pseudopotential}.UPF`` として組み立てられます (スピン軌道相互作用を含む非共線計算では、生成される ``ATOMIC_SPECIES`` のファイル名が ``{element}.rel-{pseudopotential}.UPF`` のように ``rel-`` 付きになります)。
    - ``nexclude``: Wannier 関数によるバンド数の見積り (``nbnd``) で除外する内殻バンド数。namelist の ``nbnd`` を空欄にした場合のみ必要です。
    - ``orbitals``: Wannier 化の対象とする軌道を ``s``, ``p``, ``d``, ``f`` の文字で並べたもの。 ``nexclude`` とともに空欄の ``nbnd`` の計算に用いられます。
    - ``zval`` (または ``z_valence``): 擬ポテンシャルの価電子数。磁性構造データの磁気モーメントを ``starting_magnetization`` に換算する場合のみ必要です。この列がない場合は ``pseudo_dir`` 内の UPF ファイルから読み取ります (UPF v2 では ``z_valence`` 属性、UPF v1 ではヘッダの "Z valence" 行)。

    例:

    .. code-block::

      element,pseudopotential,nexclude,orbitals,zval
      Fe,pbe-spn-rrkjus_psl.0.2.1,4,spd,16

    この行は擬ポテンシャルファイル ``Fe.pbe-spn-rrkjus_psl.0.2.1.UPF`` に対応します。

  ``cutoff_file``

    擬ポテンシャルファイルとカットオフを対応付けるCSV形式のインデックスファイルを指定します。
    列は ``pseudofile,ecutwfc,ecutrho`` で、それぞれ擬ポテンシャルファイル名、 ``ecutwfc`` の値、 ``ecutrho`` の値です。``pseudofile`` 列はディレクトリを含まないファイル名 (``Fe.pbe-spn-rrkjus_psl.0.2.1.UPF``) で、 ``ATOMIC_SPECIES`` に書き出される名前と同じです。このファイルは cif2x と一緒にインストールされるコマンド ``cif2x-pp-cutoff`` で UPF ファイルから作成でき、名前はこの形式で書き出されます (``cif2x-pp-cutoff -o cutoff.csv pseudo/*.UPF`` 。詳細は :ref:`sec-cif2x-pp-cutoff`)。

  ``pseudo_dir``

    擬ポテンシャルファイルを格納するディレクトリ名を指定します。カットオフの値 (磁性構造の場合は価電子数も) を UPF ファイルから取得する場合に使用します。
    また、テンプレートや ``content`` で ``&control`` の ``pseudo_dir`` パラメータが空欄の場合は、この値が転記されます。値が指定されている場合はそのまま残ります。


content
--------

  **namelist**

  - ``structure`` セクションの ``use_ibrav`` パラメータに応じて、 ``&system`` の格子情報の指定が上書きされます。

    - ``use_ibrav = false``:
      ``ibrav`` は 0 にセットされます。また、格子パラメータに関する ``a``, ``b``, ``c``, ``cosab``, ``cosac``, ``cosbc``, ``celldm`` は削除されます。

    - ``use_ibrav = true``:
      ``ibrav`` は結晶構造データから取得された Bravais 格子のインデックスがセットされます。また、Structure データは基本格子のとり方など Quantum ESPRESSO の convention に合わせて再構成されます。

  - ``nat`` (原子数) および ``ntyp`` (元素種の数)は結晶構造データから取得される値で上書きされます。磁性構造データでは、同じ元素でもモーメントが異なる原子は別の種として数えられ、すべての種のラベルに通し番号が付きます (``Fe0``, ``Fe1``, ``O0`` のように、モーメントが 1 種類だけの元素にも付きます)。

  - pw.x のモード (``scf``, ``nscf``, ``relax``, ``vc-relax``, ``bands``) では、 ``&control`` の ``calculation`` がタスクの ``mode`` にセットされ、 ``&control`` の ``pseudo_dir`` が空欄なら ``optional.pseudo_dir`` の値が転記されます (いずれもテンプレートまたは ``content`` に ``&control`` namelist がある場合のみ)。

  - カットオフ ``ecutwfc`` および ``ecutrho`` は、値が空欄の場合 (``ecutwfc`` はキー自体がない場合、 ``ecutrho`` は両方のキーがない場合も) に解決されます。元素ごとに、まず ``cutoff_file``、次に ``pseudo_dir`` 内の UPF ファイルを参照します。UPF ファイルではヘッダ (``wfc_cutoff`` / ``rho_cutoff`` 属性、UPF バージョン 1 では "Suggested cutoff for wfc and rho" の行) を先に見て、ヘッダにない値は "Suggested minimum cutoff" 行から補います。こうして得た値のうち元素全体での最大値を書き出します。どちらの参照にも ``pp_file`` が必要です。 ``ecutwfc`` は必ず解決できなければならず、できない場合は ``cutoff_file`` または明示的な値を求めるエラーで停止します。 ``ecutrho`` が解決できない場合はキーを出力せず、 ``pw.x`` のデフォルト (``4 * ecutwfc``) に任せます。参照して得た ``ecutrho`` がこのデフォルトより小さい場合はデフォルト値まで引き上げられますが、明示的に指定した ``ecutrho`` はそのまま書き出されます。

  - ``nbnd`` が空欄の場合は、 ``pp_file`` の ``nexclude`` と ``orbitals`` 列から ``nexclude + 2 W + E`` として見積もられます。 ``W`` は Wannier 化する軌道の数、 ``E`` は ``W/2`` の整数部分を偶数に切り上げた値 (``W = 9`` なら ``E = 4``) で、内殻バンドの上におよそ 2.5 W のバンドを取ることになります。非共線計算では ``nexclude`` と ``W`` が 2 倍になります。これらの列がない場合は ``nbnd`` を明示的に指定してください。

  - ``nspin``, ``noncolin``, ``lspinorb`` は整合するように書き直されます。共線スピン分極計算では ``nspin = 2``、非共線計算では ``noncolin = .true.`` (指定があれば ``lspinorb`` も)、非磁性計算では何も出力されません。結晶構造データが磁気モーメントを持ち、これらのキーがいずれも指定されていない場合は、モーメント自体から ``nspin = 2`` または ``noncolin`` を選びます (``tol_deg`` 参照)。モーメントが非共線なのに ``nspin = 2`` が指定されている場合は ``noncolin`` に切り替えられます。

  - 磁性構造データでは、有限のモーメントを持つ各原子種 ``i`` について ``starting_magnetization(i)`` が書き出されます。値はボーア磁子単位のモーメントを擬ポテンシャルの価電子数 (``pp_file`` の ``zval`` 列、または UPF ファイル。どちらもなければいずれかを求めるエラーになります) で割ったものです。 ``±1`` を超える値は警告付きで ``±1`` に丸められます。非共線計算では ``angle1(i)`` (z 軸からの極角) と ``angle2(i)`` (x 軸からの方位角) も度単位で書き出されます。 ``use_ibrav`` の場合、モーメントはセルとともに回転されます。テンプレートや ``content`` で特定の種に指定した値 (``starting_magnetization(1)``) は保持され、他の種は生成されます。添字なしの ``starting_magnetization`` リストを指定した場合は生成全体が行われません。 ``nspin: 1`` を明示した場合は何も生成されません。非共線モーメントに対して ``noncolin: false`` を明示した場合はその指定が優先され、モーメントは最初の有限モーメントの軸に射影されます (警告が出力されます)。

  **CELL_PARAMETERS**

  - ``structure`` セクションの ``use_ibrav`` パラメータが true の場合は出力されません。false の場合は格子ベクトルが出力されます。単位は angstrom です。

  - 格子ベクトルの情報は常に結晶構造データから取得されます。入力パラメータファイルから上書きすることはできません。

  **ATOMIC_SPECIES**

  - 原子種・原子量・擬ポテンシャルファイル名のリストを出力します。

  - 原子種の情報は結晶構造データから取得されます。擬ポテンシャルのファイル名は ``pp_file`` で指定するCSV形式のインデックスファイルを参照します。このブロックの生成には ``pp_file`` の指定が必須です。

  **ATOMIC_POSITIONS**

  - 原子種と原子座標(fractional coordinate)のリストを出力します。座標の種類は ``option`` パラメータで指定します (デフォルト値: ``crystal``)。

  - ``ignore_species`` に原子種または原子種のリストを指定した場合、その原子種については ``if_pos`` の値が 0 にセットされます。MDや構造最適化の際に使われます。

  **K_POINTS**

  - k点の情報を出力します。 ``option`` に出力タイプを指定します。

    - ``gamma``: :math:`\Gamma` 点を用います。

    - ``crystal``: メッシュ状の k点のリストを出力します。メッシュの指定は ``grid`` パラメータまたは ``vol_density`` や ``k_resolution`` から導出される値が用いられます。

    - ``automatic``: k点のメッシュを指定します。メッシュの指定は ``grid`` パラメータまたは ``vol_density`` や ``k_resolution`` から導出される値が用いられます。 シフトの指定は ``kshifts`` パラメータを参照します。

    - ``crystal_b``: 結晶の高対称 k 経路 (pymatgen の ``HighSymmKpath``) からバンド計算用の経路を生成します。高対称点間の点数は ``line_npoints`` (デフォルト値: 20)、独自の経路はラベル列のリスト ``path`` で指定します。 ``bands`` モードではこのオプションが必須です。詳細は :ref:`sec-cif2x-qe-bands` を参照してください。

  - メッシュの指定は以下の順序で決定されます。

    - ``grid`` パラメータの指定。grid の値は :math:`n_x, n_y, n_z` の配列またはスカラー値 :math:`n` です。後者の場合は :math:`n_x = n_y = n_z = n` と仮定します。
    - ``vol_density`` パラメータから自動導出 (逆格子体積あたりの k 点数。pymatgen の ``automatic_density_by_vol`` と同じ。分割数のみを使い、シフトは ``kshifts`` で指定します)。
    - ``k_resolution`` パラメータから自動導出。 ``k_resolution`` は k 点間隔の上限 (単位は 1/angstrom、デフォルト値 0.15) で、逆格子ベクトル :math:`\mathbf{b}_i` (因子 :math:`2\pi` を含む) から :math:`n_i = \lceil |\mathbf{b}_i| / k_\mathrm{resolution} \rceil` と決まります。

  - ``data`` フィールドが参照されるのは、バンド経路のオプション ``crystal_b`` と ``tpiba_b`` (および未知の ``option`` を指定した場合で、この場合は記述どおりに出力されます) に限られます。これらの場合は ``data`` に記述した行がそのまま出力され、生成は行われません。それ以外のオプションおよび上記の他の card では、データは常に結晶構造から生成されます。
