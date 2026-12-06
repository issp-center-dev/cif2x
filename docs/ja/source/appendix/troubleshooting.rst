.. _sec-troubleshooting:

トラブルシューティング
======================

cif2x
-----

cif2x 実行時に起こりやすいエラーと対処法を以下にまとめます。

cif2x は入力ファイルを生成する前に、ターゲット名と ``input.yaml`` を検証します。ターゲット名や入力が不正な場合は、エラーメッセージを1行出力して終了コード ``1`` で終了します (Python のトレースバックは表示されません)。

- **unsupported target '...'**

  ``-t``/``--target`` の値が ``quantum_espresso`` (``qe``, ``espresso``)、 ``vasp``、 ``openmx``、 ``akaikkr``、 ``respack`` のいずれでもない場合に出力されます。メッセージに有効な選択肢が列挙されます。

- **task N: 'mode' is required for target '...'**

  Quantum ESPRESSO または RESPACK 向けの実行で、 ``tasks`` の各要素に ``mode`` が指定されていない場合に出力されます。各 task に ``mode`` (``scf``, ``nscf`` など) を指定してください。

- **task N: 'output_file' is required for target '...'**

  出力ファイル名が必要な task に ``output_file`` が指定されていない場合に出力されます。各 task に出力ファイル名を ``output_file`` で指定してください (``quantum_espresso``、 ``openmx``、 ``akaikkr``、 ``respack`` で必須です)。

- **task N: unknown key '...' for target '...'**

  task に未知のキー (例: ``output_fil`` のようなタイプミス) が含まれる場合に出力されます。メッセージにそのターゲットで許可されるキーが列挙されます。なお、自由記述ブロック (``content``、 ``optional``、 ``structure``) のキーは検証対象外です。

- **input file not found: ...** / **failed to parse input file '...'**

  入力パラメータファイルが見つからない、または YAML として読めません。ファイル名と、インデントや括弧の対応などの YAML の書式を確認してください。

- **structure file not found: ...** / **cannot read '...' as a crystal structure nor as a molecule**

  結晶構造データのファイルが見つからない、または読み込めません。ファイル名と、ファイルの形式を確認してください。形式は拡張子やファイル名から判定されるので、CIF ファイルは ``.cif`` 、POSCAR 形式のファイルは ``POSCAR`` を含む名前にするなど、pymatgen が判定できる名前にします。

- **structure.cell_shape is required for molecular structure data** / **unknown structure.cell_shape '...'**

  XYZ 形式などの分子の構造データを与えたのに、 ``structure`` セクションに ``cell_shape`` が指定されていない、または値が正しくありません。一辺の長さ、3 辺の長さのリスト ``[Lx, Ly, Lz]`` 、または ``auto`` を指定してください。

- **provide either a CIF file or --mp-id, not both.** / **provide a CIF file or --mp-id.**

  結晶構造データは、ファイルか ``--mp-id`` のどちらか一方で与えます。両方を指定した場合と、どちらも指定しなかった場合に出力されます。

- **material '...' not found in the Materials Project.** / **failed to fetch '...' from the Materials Project: ...**

  ``--mp-id`` に指定した material ID の物質が見つからない、または Materials Project からの取得に失敗しました。material ID (``mp-3163`` のような形式) と、ネットワークの接続、API キーの設定を確認してください。API キーの設定方法は getcif と同じです (下記の「APIキーが見つからない」を参照)。

- **pp_file / cutoff_file / pseudo_dir not specified または not found の警告**

  ``optional`` セクションでこれらのパラメータが指定されていない、または指定したパスが存在しない場合に警告が出力されます (処理は継続します)。擬ポテンシャルのインデックスファイル (``pp_file``)、カットオフのインデックスファイル (``cutoff_file``)、擬ポテンシャル格納ディレクトリ (``pseudo_dir``) のパスが正しいか確認してください。 ``pp_file`` は ``ATOMIC_SPECIES`` を生成する場合や ``nbnd`` を空欄にした場合に必須で、未指定のままだと **ATOMIC_SPECIES: optional.pp_file ... is required** または **nbnd is left blank but ...** のエラーで停止します。

- **cutoff information (ecutwfc) not found for element '...'**

  ``ecutwfc`` を空欄 (または未記載) にしたが、その元素について解決できなかった場合に出力されます。 ``pp_file`` が指定されていないか、 ``cutoff_file`` にその擬ポテンシャルファイルの行がなく、 ``pseudo_dir`` 内の ``.UPF`` ファイルにもカットオフ情報がない状態です。 ``cutoff_file`` に行を追加する、 ``.UPF`` ファイルを配置する、または ``content.namelist.system.ecutwfc`` を明示的に指定してください。 ``ecutrho`` が解決できない場合はエラーにならず、キーを省いて ``pw.x`` のデフォルト (``4 * ecutwfc``) に任せます。

- **cannot determine the valence charge of '...'**

  結晶構造データが磁気モーメントを持ち ``starting_magnetization(i)`` を生成する際に、擬ポテンシャルの価電子数が分からない場合に出力されます。 ``pp_file`` に ``zval`` 列を追加する、 ``pseudo_dir`` に ``.UPF`` ファイルを配置する、または ``content.namelist.system`` で ``starting_magnetization(i)`` を明示的に指定してください。

- **POTCAR: ...** (VASP)

  POTCAR を組み立てられなかった場合に出力されます。 ``pp_file`` や ``pseudo_map`` が読めない、またはその内容に不備がある (列がない、同じ元素の行が複数ある、値が空)、 ``pp_file`` に元素の行がない、POTCAR ファイルが読めない、POTCAR ファイルとして正しくない、または複数の元素の POTCAR が入っている、 ``pp_file`` も ``PMG_VASP_PSP_DIR`` も設定されていない、pymatgen が汎関数とシンボルに対応する POTCAR を見つけられない、のいずれかです。 ``optional`` セクションを修正するか (:ref:`sec-cif2x-vasp` を参照)、意図的に POTCAR を省く場合は ``content.potcar.skip: true`` を指定してください。

- **KPOINTS: no k-point setting is given** (VASP)

  ``content`` の ``kpoints`` も ``template_dir`` の ``KPOINTS`` ファイルもなく、INCAR に ``KSPACING`` の指定もない場合に出力されます。 ``content`` に ``kpoints`` を追加する (例: ``type: gamma_automatic`` と ``kpoints: [6, 6, 6]``) か、 ``template_dir`` に ``KPOINTS`` ファイルを置くか、INCAR に ``KSPACING`` を指定して k 点メッシュを VASP に任せてください。

- **kpoints: unknown type '...'** (VASP)

  ``content.kpoints`` の ``type`` に、対応していない値が指定されています。指定できる値はメッセージに列挙されます (:ref:`sec-cif2x-vasp-parameters` を参照)。

- **template_dir not found: ...** (VASP)

  タスクの ``template_dir`` に指定したディレクトリがありません。パスは cif2x を実行したディレクトリからの相対パスとして扱われます。

- **cannot read template file ...** (Quantum ESPRESSO, OpenMX, AkaiKKR)

  タスクの ``template`` に指定したファイルを読めません。パスは cif2x を実行したディレクトリからの相対パスとして扱われます。

- **precision must be one of quick, standard, precise** (OpenMX)

  タスクの ``precision`` に、対応していない値が指定されています。 ``quick`` 、 ``standard`` 、 ``precise`` のいずれかを指定してください。

- **OpenMX: element '...' is not in the built-in pseudo-atomic orbital table** (OpenMX)

  構造データに、cif2x に組み込まれた擬原子軌道と擬ポテンシャルの表にない元素が含まれています。この元素を含む構造データからは、OpenMX の入力ファイルを生成できません。

- **OpenMX: no pseudopotential variant '...' for ...** (OpenMX)

  ``optional`` セクションの ``vps_variant`` に、その元素にない擬ポテンシャルの版が指定されています。指定できる名前はメッセージに列挙されます (:ref:`sec-cif2x-openmx-parameters` を参照)。

- **the structure data carry non-collinear magnetic moments** (OpenMX)

  非共線の磁気モーメントを持つ構造データが与えられました。OpenMX ターゲットが電子数の初期値を生成できるのは、共線のモーメントの場合だけです。非共線の計算では、モーメントを持たない構造データから入力ファイルを生成し、 ``Atoms.SpeciesAndCoordinates`` を手で書き換えてください。

- **template file ...: ...** (OpenMX, AkaiKKR)

  テンプレートの書式に誤りがあります。メッセージにはテンプレートのファイル名と、誤りの内容が示されます。OpenMX では、値のないキーワードの行、閉じていないブロック、別の名前で閉じたブロックが該当し、行番号も示されます。AkaiKKR では、原子位置までの項目がそろう前にファイルが終わっている場合 (どの項目を読もうとしていたかが示されます) と、option ブロックが閉じていない場合が該当します。

- **AkaiKKR: 'go' is not given** (AkaiKKR)

  ``go`` がテンプレートにも ``content`` にも指定されていません。どちらかに ``go`` を指定してください (例: ``go: go``)。

- **akaikkr: ...** (AkaiKKR)

  結晶構造データを AkaiKKR の入力に変換できなかった場合に出力されます。標準化した慣用セルを作れない (the conventional standard cell could not be built)、慣用セルの形が Bravais 格子の種類と合わない (does not have the shape of the ... lattice)、得られたサイトの数が標準的なプリミティブセルと一致しない (the KKR cell has ... sites)、構造に未知の元素が含まれる (unknown element)、のいずれかです。構造データの格子定数、原子座標、占有率を確認してください (:ref:`sec-cif2x-akaikkr-generated` を参照)。

- **target 'respack' requires structure.use_primitive: true and use_ibrav: false** (RESPACK)

  ``respack`` ターゲットでは、 ``structure`` セクションに ``use_primitive: true`` と ``use_ibrav: false`` を指定する必要があります。高対称 k 点の経路が、標準化した基本格子に対して定義されるためです。

- **respack: ...** / **respack template: ...** / **respack content: ...** (RESPACK)

  RESPACK の入力のテンプレートまたは ``content`` に誤りがあります。テンプレートに ``&param_*`` 以外の namelist や namelist の外側の内容がある、 ``N_wannier`` が正の整数でない、エネルギー窓の指定がない、または下限が上限以上である、 ``dense`` が整数 3 つでない、などの場合に出力されます。条件は :ref:`sec-cif2x-filespec-respack` を参照してください。

- **the structure has partially occupied (disordered) sites**

  Quantum ESPRESSO、VASP、OpenMX の入力生成には規則構造が必要です。合金は規則配置のスーパーセルモデルにするか、コヒーレントポテンシャル近似で不規則サイトを扱える ``akaikkr`` ターゲットを使用してください。

- **parameter set: ...**

  パラメータセットの指定 (``${...}``) に誤りがあります。 ``${...}`` の中身がリストでも ``range(...)`` でもない (cannot parse)、 ``${...}`` が値の一部として書かれている (must be the whole value of a parameter)、 ``range()`` の引数の数や値が正しくない、のいずれかです。書式は :ref:`sec-cif2x-sweep` を参照してください。

- **file error: ...**

  ファイルの読み書きに失敗しました。出力先のディレクトリを作れない (同じ名前のファイルがある、書き込み権限がない)、ディスクの空きがない、などの場合に出力されます。メッセージに示されたパスを確認してください。

getcif
------

getcif 実行時に起こりやすい問題と対処法を以下にまとめます。

- **検索結果が 0件になる**

  検索条件が厳しすぎると、条件に合致する物質が存在せず結果が 0件になることがあります。 ``properties`` の条件を緩める、または ``--dry-run`` オプションで実際に送られる検索条件を確認した上で、条件を見直してください。

- **APIキーが見つからない**

  APIキーが取得できない場合、Materials Project への接続に失敗します。getcif はまず ``database`` セクションの ``api_key_file`` (デフォルト ``materials_project.key``) で指定されたファイルを読み込みます。ファイルが存在する場合はそれが優先され、空行でもコメント行でもない最初の行が使われます。デフォルトのファイルが見つからない (またはファイルにキーがない) 場合はキーの解決を ``MPRester`` に委譲し、環境変数 ``MP_API_KEY`` や pymatgen の設定ファイル ``~/.config/.pmgrc.yaml`` の ``PMG_MAPI_KEY`` が参照されます。明示的に指定したファイルが存在しない場合はエラーになります。いずれかの方法で有効なAPIキーが設定されているか確認してください (:ref:`sec-getcif-tutorial` の「APIキーを取得する」を参照)。

- **fields check failed / unknown query key**

  ``fields`` に存在しない出力項目名を指定すると ``unknown field name`` に続いて ``fields check failed`` のエラーが発生します。同様に、 ``properties`` に未知の検索条件キーを指定すると ``unknown query key`` のエラーが発生します。:ref:`sec-getcif-params` の出力項目一覧および検索条件のキーワード表を参照し、項目名のスペルを確認してください。
