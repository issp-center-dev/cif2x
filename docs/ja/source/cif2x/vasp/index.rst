.. _sec-cif2x-vasp:

****************************************************************
VASP
****************************************************************

この章では VASP ターゲット (``-t VASP``) について説明します。サンプルはリポジトリの ``sample/cif2x/vasp/`` にあります。

VASP 向けパラメータ
===============================

``optional`` セクションおよび ``tasks`` セクションの ``content`` に記載する内容について、VASP 固有の内容を記述します。

optional
--------

``optional`` セクションでは POTCAR ファイルの取得元を指定します。方法は 2 つあり、 ``pp_file`` が指定されている場合は 1 の方法が使われます。

1. POTCAR ファイルのインデックスファイル (``pp_file`` と ``pseudo_dir``)

  ``pp_file``

    ヘッダ行と ``element,pseudopotential`` の 2 列からなる CSV ファイルで、元素記号とその POTCAR ファイル (素のファイルまたは ``.gz``) のパスを対応付けます。相対パスは ``pseudo_dir`` が指定されていればそこからの相対パスです。構造に含まれるすべての元素の行が必要です。例:

    .. code-block::

      element,pseudopotential
      Na,Na_pv/POTCAR
      Cl,Cl/POTCAR

  ``pseudo_dir``

    ``pp_file`` 内のパスの基準となるディレクトリです。

2. pymatgen の流儀 (``pseudo_functional`` と ``pseudo_map``)

  ``pp_file`` がない場合は pymatgen と同じ方法で POTCAR ファイルを探します。すなわち ``PMG_VASP_PSP_DIR``/*functional*/POTCAR. *symbol* (.gz) または ``PMG_VASP_PSP_DIR``/*functional*/ *symbol* /POTCAR で、 ``PMG_VASP_PSP_DIR`` は設定ファイル ``~/.config/.pmgrc.yaml`` に記載するか同名の環境変数で指定し、 *functional* は ``POT_GGA_PAW_PBE`` や ``POT_LDA_PAW`` などのディレクトリ名です。この方法では ``PMG_VASP_PSP_DIR`` の設定が必須です。

  ``pseudo_functional``

    汎関数を指定します。 *functional* ディレクトリとの対応は pymatgen 内のテーブルで決まります (``PBE`` → ``POT_GGA_PAW_PBE``, ``LDA`` → ``POT_LDA_PAW`` など)。省略時は pymatgen のデフォルトが使われます。

  ``pseudo_map``

    ``element,symbol`` の 2 列からなる CSV ファイルで、元素に使用する POTCAR のシンボル (例: ``Na,Na_pv``) を対応付けます。記載のない元素は元素記号そのままのシンボルを使います。

POTCAR を組み立てられない場合 (``pp_file`` や ``pseudo_map`` が読めない、またはその内容に不備がある、 ``pp_file`` に元素の行がない、POTCAR ファイルが読めない、または 1 元素分の POTCAR ファイルでない、 ``PMG_VASP_PSP_DIR`` が未設定、pymatgen が汎関数とシンボルに対応する POTCAR を見つけられない) は、POTCAR を欠いた入力一式が意図せず書き出されないよう、cif2x はエラーで停止します。計算ノード側で POTCAR を付加する場合など、意図的に POTCAR を省くには ``content`` の ``potcar`` に ``skip: true`` を指定します (下記参照)。

tasks
-----

テンプレートファイルは、 ``template_dir`` で指定するディレクトリ内に ``INCAR``, ``KPOINTS`` の名前で配置します。ファイルがない項目は無視されます。 ``POSCAR`` は常に結晶構造から、 ``POTCAR`` は ``optional`` の設定から生成されるため、 ``template_dir`` 内のこれらの名前のファイルは使用されません。

content
-------

  **incar**

  - INCAR ファイルに記述するパラメータを列挙します。キーの大文字小文字は区別しません。

  - 磁性構造データ (mCIF ファイルなど) の場合は、モーメントから ``MAGMOM`` が生成されます。共線モーメントでは ``POSCAR`` の原子順に 1 原子あたり 1 つの値 (あわせて ``ISPIN = 2``)、非共線モーメントでは 1 原子あたり 3 つの値 (あわせて ``LNONCOLLINEAR = .TRUE.``) です。ここで ``MAGMOM`` を指定した場合はその値がそのまま使われ、 ``ISPIN`` / ``LNONCOLLINEAR`` の指定も変更されません。ここで ``LNONCOLLINEAR`` または ``LSORBIT`` を真に指定した場合は、VASP の仕様に合わせて、共線モーメントでも 1 原子あたり 3 つの値を出力します。

  **kpoints**

  - ``KPOINTS`` はここに記述したパラメータから生成します。 ``kpoints`` を指定しない (または空欄にした) 場合は、 ``template_dir`` の ``KPOINTS`` ファイルをそのまま使います。どちらもない場合、INCAR に ``KSPACING`` が指定されていれば ``KPOINTS`` ファイルを出力しません (VASP が k 点メッシュを決めるため)。それ以外の場合はエラーで停止します。

  - ``type``

    KPOINTS の指定方法を記述します。デフォルト値は ``gamma_automatic`` です。以下の値に対応しています。タイプによりパラメータが指定可能なものがあり、以下のパラメータ名は ``kpoints`` の下に記述するキー名です (大文字小文字は区別しません)。各方式の意味は pymatgen.io.vasp のマニュアルを参照してください。

    - ``automatic``

      parameter: ``grid`` (整数 1 つ、分割の長さ。デフォルト値: 1)

    - ``gamma_automatic``

      parameter: ``kpoints`` (リスト :math:`[n_x, n_y, n_z]` 。デフォルト値: ``[1, 1, 1]``), ``shift`` (デフォルト値: ``[0, 0, 0]``)

    - ``monkhorst_automatic``

      parameter: ``kpoints`` (リスト :math:`[n_x, n_y, n_z]` 。デフォルト値: ``[2, 2, 2]``), ``shift`` (デフォルト値: ``[0, 0, 0]``)

    - ``automatic_density``

      parameter: ``grid_density`` (逆格子原子あたりの k 点数。デフォルト値: 0.1), ``force_gamma`` (デフォルト値: ``false``)

    - ``automatic_gamma_density``

      parameter: ``grid_density`` (デフォルト値: 0.1)

    - ``automatic_density_by_vol``

      parameter: ``grid_density`` (逆格子体積あたりの k 点数。デフォルト値: 1), ``force_gamma`` (デフォルト値: ``false``)

    - ``automatic_density_by_lengths``

      parameter: ``length_density`` (3 つの長さのリスト。デフォルト値: ``[10.0, 10.0, 10.0]``), ``force_gamma`` (デフォルト値: ``false``)

    - ``automatic_linemode``

      parameter: ``division`` (デフォルト値: 1), ``path_type`` (HighSymmKpath の path_type に対応)

    例えば :math:`6 \times 6 \times 6` の :math:`\Gamma` 中心メッシュは次のように記述します。

    .. code-block:: yaml

      kpoints:
        type: gamma_automatic
        kpoints: [6, 6, 6]

  **poscar**

  - ``POSCAR`` は結晶構造から生成されます。 ``fix_species`` に元素記号またはそのリストを指定すると、該当する元素の原子の selective dynamics フラグが ``F F F``、それ以外が ``T T T`` になります。空のリストを指定すると、構造データが持つ ``selective_dynamics`` 属性が取り除かれます。

  - 構造データの中で同じ元素の原子が連続していない場合 (元素の並びが ``Na Cl Na Cl`` の POSCAR 形式のファイルなど)、 ``POSCAR`` にはその元素の組が複数回現れ、 ``POTCAR`` もそれに合わせて連結されます。VASP は組ごとに別の元素種として扱うので、元素種ごとに値を並べる INCAR のタグ (``LDAUL`` 、 ``LDAUU`` など) には組の数だけ値が必要です。この場合、cif2x は警告を出力します。CIF ファイルや XYZ ファイルから読み込んだ構造データは元素ごとにまとまるので、このようにはなりません。

  **potcar**

  - ``skip: true`` を指定すると生成する一式から ``POTCAR`` を省きます (上記 ``optional`` セクション参照)。他のパラメータはありません。
