.. _sec-troubleshooting:

トラブルシューティング
======================

うまくいかないときの調べ方と、cif2x と getcif が表示するメッセージの意味、対処法をまとめます。メッセージが表示された場合は、そのメッセージを見出しにした項目を探してください。エラーは出ないのに生成された入力ファイルが期待と違う場合は、「結果が期待と違うとき」を参照してください。

.. _sec-troubleshooting-howto:

調べ方
------

**メッセージの形**

cif2x のメッセージは、標準エラー出力に次の形で表示されます。

.. code-block:: text

    ERROR:cif2x:task 1: 'mode' is required for target 'quantum_espresso'.
    WARNING:cif2x.struct2qe:pseudo_dir not specified

- ``ERROR`` で始まる行はエラーです。入力ファイルを生成せずに、終了ステータス 1 で終了します。
- ``WARNING`` で始まる行は警告です。処理は続き、入力ファイルは生成されます。無視してよい警告と、生成された入力ファイルを確かめたほうがよい警告があります。
- 2 番目の欄 (``cif2x`` 、 ``cif2x.struct2qe`` など) は、メッセージを出したプログラムの部分の名前です。このページの見出しには、3 番目の欄 (メッセージの本文) を使っています。 ``...`` は、ファイル名や値など、場合によって変わる部分です。

入力に誤りがある場合、cif2x は 1 行のエラーメッセージを表示して終了します。Python のトレースバック (``Traceback (most recent call last):`` で始まる複数行の表示) が出た場合は、cif2x が想定していない入力か、cif2x の不具合です。このページに該当する項目がなければ、実行したコマンド、入力パラメータファイル、表示された内容を添えて、 `GitHub リポジトリ <https://github.com/issp-center-dev/cif2x>`_ の Issues に報告してください。

**ファイルを書かずに結果を見る**

``--dry-run`` を付けると、入力ファイルを書き出さずに、生成される内容を標準出力に表示します。入力パラメータファイルを直しながら結果を確かめるときに使います。メッセージは標準エラー出力に出るので、次のようにすると生成される内容だけをファイルに取り出せます。

.. code-block:: bash

    $ cif2x -t qe --dry-run input.yaml NaCl.cif > out.txt

**詳しいメッセージを表示する**

``-v`` を付けると、構造データをどのように読み込んだかが表示されます。結晶と分子のどちらとして読んだか、磁気モーメントがあったか、原子と原子種の一覧、どのタスクを処理しているか、などです。原子の数や原子種が期待と違うときの手がかりになります。

.. code-block:: text

    $ cif2x -v -t qe --dry-run input.yaml NaCl.cif > out.txt
    INFO:Cif2Struct:init: cif_file=NaCl.cif, params={'use_ibrav': False, 'tolerance': 0.05}
    INFO:Cif2Struct:init: structure data
    INFO:Cif2Struct:init: magnetic moment not found
    INFO:Cif2Struct:set_atom_info: atoms:
    [Species Na+, Species Na+, Species Na+, Species Na+, Species Cl-, Species Cl-, Species Cl-, Species Cl-]
    INFO:Cif2Struct:set_atom_info: atom_types, elem_names, atom_names:
    [Species Na+, 'Na', 'Na']
    [Species Cl-, 'Cl', 'Cl']
    INFO:cif2x:start task 1

``-vv`` のように重ねると、さらに詳しくなります。Quantum ESPRESSO ターゲットでは、読み込んだテンプレートと ``content`` の内容、元素ごとのカットオフをどこから取ったか、カードごとの生成結果が表示されます。cif2x が使っているライブラリのメッセージも混ざって表示されます。

``-q`` を付けると、警告が表示されなくなります。 ``-qq`` のように重ねるとエラーメッセージも表示されなくなるので、成否は終了ステータスで判断します。

.. _sec-troubleshooting-install:

インストール
------------

インストールの手順は :ref:`sec-install` を参照してください。ここでは、 ``python3 -m pip install .`` を実行したときに表示されるエラーと、インストール後の問題を挙げます。

- **error: externally-managed-environment**

  その Python が、仮想環境の外へのパッケージのインストールを受け付けない設定になっています。Homebrew の Python や、最近の Debian / Ubuntu の Python で表示されます。エラーの本文にあるとおり、仮想環境を作ってその中にインストールしてください (:ref:`sec-install` の手順は、仮想環境を使う形になっています)。本文には ``--break-system-packages`` を付ける方法も示されますが、OS やパッケージ管理ツールが使っている Python の環境を壊すおそれがあるので、使わないでください。

- **ERROR: Package 'htp-tools-cif2x' requires a different Python: ... not in '<4.0,>=3.11'**

  Python のバージョンが 3.11 より古いので、インストールできません。メッセージに、使われた Python のバージョンが示されます。 ``python3 --version`` で確かめてください。macOS に標準で入っている ``/usr/bin/python3`` は 3.9 です。3.11 以上の Python を用意し、その Python で仮想環境を作ってください (たとえば ``python3.12 -m venv ~/cif2x-env``)。仮想環境の中の ``python3`` は、仮想環境を作るときに使った Python になります。

- **ERROR: Could not find a version that satisfies the requirement poetry-core>=1.0.0 (from versions: none)**

  パッケージの配布元 (PyPI) に接続できていません。cif2x のインストールでは、依存するパッケージのほかに、ビルドに使う poetry-core も取得するので、ソースコードが手元にあっても、接続が必要です。直前に ``Retrying ... after connection broken`` という警告が繰り返し表示されます。ネットワークの接続と、プロキシの設定 (環境変数 ``https_proxy`` など) を確かめてください。外部に接続できない計算機では、 :ref:`sec-install-offline` の方法を使います。

- **command not found: cif2x** (シェルによっては **cif2x: command not found**)

  インストールはできていますが、仮想環境が有効になっていません。仮想環境は、新しいシェルを開くたびに有効にする必要があります。

  .. code-block:: bash

      $ source ~/cif2x-env/bin/activate

  有効にせずに、 ``~/cif2x-env/bin/cif2x`` のようにパスを付けて実行することもできます。ジョブスクリプトの中では、このどちらかを書いてください。

- **インストールに時間がかかる、ディスクの容量が足りない**

  依存するパッケージは約 70 個あり、仮想環境の大きさは 800 MB ほどになります。その 3 分の 1 あまりは、getcif と ``cif2x --mp-id`` が使う mp-api と、それが必要とするパッケージです。ホームディレクトリの容量に制限がある計算機では、仮想環境を容量に余裕のある場所に作ってください。

cif2x
-----

cif2x は入力ファイルを生成する前に、ターゲット名と ``input.yaml`` を検証します。ターゲット名や入力が不正な場合は、エラーメッセージを1行出力して終了コード ``1`` で終了します (Python のトレースバックは表示されません)。

以下では、エラーと警告を、入力パラメータファイル、構造データ、ターゲットごとに分けて挙げます。

入力パラメータファイル
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **unsupported target '...'**

  ``-t``/``--target`` の値が ``quantum_espresso`` (``qe``, ``espresso``)、 ``vasp``、 ``openmx``、 ``akaikkr``、 ``respack`` のいずれでもない場合に出力されます。メッセージに有効な選択肢が列挙されます。

- **input file not found: ...** / **failed to parse input file '...'**

  入力パラメータファイルが見つからない、または YAML として読めません。ファイル名と、インデントや括弧の対応などの YAML の書式を確認してください。

- **input file is empty.** / **input file must be a mapping at the top level.**

  入力パラメータファイルの中身がない (空、またはコメントだけ)、または最上位が ``キー: 値`` の形になっていません。最上位には ``structure`` 、 ``optional`` 、 ``tasks`` の各セクションを書きます (:ref:`sec-cif2x-fileformat` を参照)。

- **unknown top-level key '...'**

  最上位に、 ``structure`` 、 ``optional`` 、 ``tasks`` 以外のキーが書かれています。 ``task`` のような綴りの誤りや、タスクの中に書くべきキー (``mode`` や ``content`` など) のインデントが外れている場合に出力されます。

- **'tasks' is required but missing.** / **'tasks' must be a list.** / **'tasks' is empty; nothing to generate.**

  ``tasks`` セクションがない (キーだけで中身がない場合を含む)、リストになっていない、またはタスクが 1 つもありません。 ``tasks`` には、各タスクを ``-`` で始まるリストの項目として書きます。タスクが 1 つだけの場合も、先頭の ``-`` が必要です。

  .. code-block:: yaml

      tasks:
        - mode: scf
          output_file: scf.in

- **'...' must be a mapping.** / **task N: each task must be a mapping.** / **task N: '...' must be a mapping.**

  ``structure`` 、 ``optional`` 、各タスク、タスクの ``content`` や ``optional`` が、 ``キー: 値`` の並びになっていません。値を直接書いている場合 (``structure: primitive`` など) や、インデントがずれている場合に出力されます。

- **task N: '...' must be a string.**

  タスクの ``mode`` 、 ``output_file`` 、 ``output_dir`` 、 ``template`` 、 ``template_dir`` のいずれかに、文字列でない値が書かれています。数字だけの名前にする場合は、 ``output_dir: "001"`` のように引用符で囲んでください。

- **task N: 'mode' is required for target '...'**

  Quantum ESPRESSO または RESPACK 向けの実行で、 ``tasks`` の各要素に ``mode`` が指定されていない場合に出力されます。各 task に ``mode`` (``scf``, ``nscf`` など) を指定してください。

- **task N: 'output_file' is required for target '...'**

  出力ファイル名が必要な task に ``output_file`` が指定されていない場合に出力されます。各 task に出力ファイル名を ``output_file`` で指定してください (``quantum_espresso``、 ``openmx``、 ``akaikkr``、 ``respack`` で必須です)。

- **task N: unknown key '...' for target '...'**

  task に未知のキー (例: ``output_fil`` のようなタイプミス) が含まれる場合に出力されます。メッセージにそのターゲットで許可されるキーが列挙されます。なお、自由記述ブロック (``content``、 ``optional``、 ``structure``) のキーは検証対象外です。

構造データ
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **structure file not found: ...** / **cannot read '...' as a crystal structure nor as a molecule**

  結晶構造データのファイルが見つからない、または読み込めません。ファイル名と、ファイルの形式を確認してください。形式は拡張子やファイル名から判定されるので、CIF ファイルは ``.cif`` 、POSCAR 形式のファイルは ``POSCAR`` を含む名前にするなど、pymatgen が判定できる名前にします。

- **structure.cell_shape is required for molecular structure data** / **unknown structure.cell_shape '...'**

  XYZ 形式などの分子の構造データを与えたのに、 ``structure`` セクションに ``cell_shape`` が指定されていない、または値が正しくありません。一辺の長さ、3 辺の長さのリスト ``[Lx, Ly, Lz]`` 、または ``auto`` を指定してください。

- **provide either a CIF file or --mp-id, not both.** / **provide a CIF file or --mp-id.**

  結晶構造データは、ファイルか ``--mp-id`` のどちらか一方で与えます。両方を指定した場合と、どちらも指定しなかった場合に出力されます。

- **material '...' not found in the Materials Project.** / **failed to fetch '...' from the Materials Project: ...**

  ``--mp-id`` に指定した material ID の物質が見つからない、または Materials Project からの取得に失敗しました。material ID (``mp-3163`` のような形式) と、ネットワークの接続、API キーの設定を確認してください。API キーの設定方法は getcif と同じです (下記の「APIキーが見つからない」を参照)。

- **the structure has partially occupied (disordered) sites**

  Quantum ESPRESSO、VASP、OpenMX の入力生成には規則構造が必要です。合金は規則配置のスーパーセルモデルにするか、コヒーレントポテンシャル近似で不規則サイトを扱える ``akaikkr`` ターゲットを使用してください。スーパーセルモデル (Special Quasirandom Structure) は、 ``cif2x-sqs`` で構造データから作成できます (:ref:`sec-cif2x-sqs`)。

Quantum ESPRESSO
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

擬ポテンシャルとカットオフ、namelist、k 点とバンド計算、 ``use_ibrav`` 、テンプレートの順に挙げます。警告は次の節にまとめています。

- **ATOMIC_SPECIES: optional.pp_file ... is required but not specified or not found.**

  ``ATOMIC_SPECIES`` を生成しようとしましたが、 ``optional`` セクションの ``pp_file`` が指定されていないか、指定したファイルがありません。直前に **pp_file not specified** または **pp_file ... not found** の警告が表示されます。 ``pp_file`` に、元素と擬ポテンシャルを対応付ける CSV ファイルを指定してください (:ref:`sec-cif2x-qe-parameters` を参照)。パスは cif2x を実行したディレクトリからの相対パスとして扱われます。

- **optional.pp_file has no row for element '...'; add one to generate ATOMIC_SPECIES.**

  ``pp_file`` に、構造データに含まれる元素の行がありません。その元素の行を追加してください。このエラーは、 ``ATOMIC_SPECIES`` を生成する場合のほか、カットオフを求めるために擬ポテンシャルのファイル名が必要な場合にも出力されます。

- **cutoff information (ecutwfc) not found for element '...'**

  ``ecutwfc`` を空欄 (または未記載) にしたが、その元素について解決できなかった場合に出力されます。 ``pp_file`` が指定されていないか、 ``cutoff_file`` にその擬ポテンシャルファイルの行がなく、 ``pseudo_dir`` 内の ``.UPF`` ファイルにもカットオフ情報がない状態です。 ``cutoff_file`` に行を追加する、 ``.UPF`` ファイルを配置する、または ``content.namelist.system.ecutwfc`` を明示的に指定してください。 ``ecutrho`` が解決できない場合はエラーにならず、キーを省いて ``pw.x`` のデフォルト (``4 * ecutwfc``) に任せます。

  このメッセージは ``cutoff_file`` を挙げていますが、 ``pp_file`` や ``cutoff_file`` のパスが誤っている場合にも出力されます。直前に **... not found** の警告が出ていないかを確かめてください。入力パラメータファイルとは別のディレクトリで cif2x を実行すると、相対パスで書いたファイルが見つからず、この形になります。

- **content.namelist.system.ecutwfc must be numeric, got ...** / **content.namelist.system.ecutrho must be numeric, got ...**

  ``ecutwfc`` または ``ecutrho`` に、数値として読めない値が書かれています。数値を書くか、空欄にして cif2x に求めさせてください。

- **cannot determine the valence charge of '...'**

  結晶構造データが磁気モーメントを持ち ``starting_magnetization(i)`` を生成する際に、擬ポテンシャルの価電子数が分からない場合に出力されます。 ``pp_file`` に ``zval`` 列を追加する、 ``pseudo_dir`` に ``.UPF`` ファイルを配置する、または ``content.namelist.system`` で ``starting_magnetization(i)`` を明示的に指定してください。

- **pw.x input requires a &system namelist; ...**

  ``mode`` が ``scf`` 、 ``nscf`` 、 ``relax`` 、 ``vc-relax`` 、 ``bands`` のタスクで、テンプレートにも ``content`` の ``namelist`` にも ``&system`` がありません。 ``content.namelist.system`` を書くか、 ``&system`` を含むテンプレートを指定してください。``system:`` とキーだけを書いて中身がない場合や、テンプレートの namelist が ``/`` で閉じられていない場合 (namelist として読み取られません) も、このエラーになります。

- **content.namelist... must be a mapping ..., got ...** / **content.... must be a mapping (for example 'option: ...') or left blank, got ...**

  ``content`` の namelist またはカードが、 ``キー: 値`` の並びになっていません。 ``K_POINTS: automatic`` のように値を直接書いた場合に出力されます。カードのパラメータは、次のように 1 段下げて書きます。パラメータが要らないカードは、 ``CELL_PARAMETERS:`` のように空欄にします。

  .. code-block:: yaml

      K_POINTS:
        option: automatic

- **content.namelist.system.nspin is left blank; ...**

  ``nspin`` が空欄です。 ``nspin`` は空欄にしても補われません。 ``1`` か ``2`` を書くか、キーを削除してください。キーを削除すると、磁性構造データの場合は cif2x がモーメントから決めます。

- **nbnd is left blank but ...**

  ``nbnd`` を空欄にしましたが、バンド数を見積もるための情報が足りません。メッセージの後半で、何が足りないかが分かります。

  - **optional.pp_file ... is not available**: ``pp_file`` が指定されていないか、ファイルがありません。
  - **pp_file lacks the column(s) ...**: ``pp_file`` に ``nexclude`` 列または ``orbitals`` 列がありません。
  - **pp_file has no row for element(s) ...**: ``pp_file`` にその元素の行がありません。

  ``pp_file`` を整えるか、 ``nbnd`` に値を書いてください。見積もりの方法は :ref:`sec-cif2x-qe-parameters` を参照してください。

- **K_POINTS: invalid grid ...**

  ``K_POINTS`` の ``grid`` の値が正しくありません。1 以上の整数 3 つのリスト (``[8, 8, 8]``) か、整数 1 つ (``8`` 。3 方向とも同じ分割数になります) を指定してください。

- **K_POINTS: k_resolution must be a positive number (1/angstrom), got ...**

  ``K_POINTS`` の ``k_resolution`` が、正の数ではありません。キーだけを書いて値を空欄にした場合も、このエラーになります。既定値 (0.15) を使う場合は、キーを書かないでください。

- **K_POINTS: vol_density must be a number ..., got ...**

  ``K_POINTS`` の ``vol_density`` が数値ではありません。キーだけを書いて値を空欄にした場合も、このエラーになります。 ``vol_density`` を使わない場合は、キーを書かないでください。

- **K_POINTS: kshifts must be a list of three values, each 0 or 1, got ...**

  ``K_POINTS`` の ``kshifts`` (メッシュのシフト) は、 ``[1, 1, 1]`` のように、0 か 1 の値 3 つのリストで指定します。

- **mode 'bands' requires a band-path K_POINTS option such as 'crystal_b' (got option '...').**

  ``mode: bands`` のタスクでは、 ``K_POINTS`` の ``option`` にバンド経路を指定する必要があります。 ``option`` を書かなかった場合は ``automatic`` として扱われるので、このエラーになります。 ``option: crystal_b`` を指定してください (:ref:`sec-cif2x-qe-bands` を参照)。

- **K_POINTS: no high-symmetry path could be determined for this structure; ...**

  その構造に対して、高対称点の経路を求められませんでした。経路は pymatgen が格子の種類ごとに持っている表から選ばれますが、構造によっては該当する経路がありません。たとえば、対称性のない直方体のセル (箱の中に置いた分子など) は、pymatgen のバージョンによって、経路がある場合とない場合があります。 ``K_POINTS`` の ``data`` に k 点の行を書いてください。書いた行はそのまま出力されます。

- **K_POINTS option 'tpiba_b' is not generated automatically; ...**

  cif2x が経路を生成できるのは ``crystal_b`` だけです。 ``tpiba_b`` を使う場合は、 ``K_POINTS`` の ``data`` に k 点の行を書いてください。書いた行はそのまま出力されます。

- **K_POINTS 'line_npoints' must be a positive integer (got ...).**

  ``line_npoints`` (高対称点の間の点数) に、1 以上の整数を指定してください。

- **K_POINTS 'path' must be a list of label sequences ..., not a flat list of labels.**

  ``path`` は、ひと続きの経路ごとにラベルを並べたリストの、さらにリストとして書きます。経路が 1 本だけの場合も、括弧を二重にします。

  .. code-block:: yaml

      K_POINTS:
        option: crystal_b
        path: [['\Gamma', 'X', 'W'], ['L', '\Gamma']]

- **unknown high-symmetry label '...'. Available: ...**

  ``path`` に、その構造の高対称点にないラベルが書かれています。使えるラベルはメッセージに列挙されます。 :math:`\Gamma` 点のラベルは ``\Gamma`` です (``G`` や ``Gamma`` ではありません)。YAML では、 ``'\Gamma'`` のように一重引用符で囲んで書きます。

- **use_ibrav: ...**

  ``structure`` セクションで ``use_ibrav: true`` を指定しましたが、構造を Quantum ESPRESSO の ``ibrav`` の形式に変換できませんでした。空間群に対応していない (space group ... is not supported)、変換にともなって磁気モーメントの向きを移せない (the lattice transformation is not a rotation)、変換後の構造が元の構造と一致しない (does not match the original structure)、のいずれかです。 ``use_ibrav: false`` を指定して、格子ベクトルを ``CELL_PARAMETERS`` に出力してください。

- **template file ...: QE template: ...**

  Quantum ESPRESSO のテンプレートを読み取れません。同じ名前の namelist が 2 回書かれている (namelist &... appears more than once)、または namelist の書式に誤りがある (cannot parse namelists) 場合に出力されます。後者は、文字列の引用符が閉じていない場合などに出力されます。テンプレートの引用符の対応を確認してください。

  namelist の書式の誤りの多くは、エラーになりません。「結果が期待と違うとき」の「テンプレートに書いた内容が出力に現れない」を参照してください。

Quantum ESPRESSO の警告
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

警告が表示されても、入力ファイルは生成されます。それぞれの項目の末尾に、無視してよいか、生成された入力ファイルを確かめたほうがよいかを記します。

- **pp_file / cutoff_file / pseudo_dir not specified または not found の警告**

  ``optional`` セクションでこれらのパラメータが指定されていない、または指定したパスが存在しない場合に警告が出力されます (処理は継続します)。擬ポテンシャルのインデックスファイル (``pp_file``)、カットオフのインデックスファイル (``cutoff_file``)、擬ポテンシャル格納ディレクトリ (``pseudo_dir``) のパスが正しいか確認してください。 ``pp_file`` は ``ATOMIC_SPECIES`` を生成する場合や ``nbnd`` を空欄にした場合に必須で、未指定のままだと **ATOMIC_SPECIES: optional.pp_file ... is required** または **nbnd is left blank but ...** のエラーで停止します。

  使っていないパラメータについての警告は、無視してかまいません。たとえば、カットオフを ``cutoff_file`` から取得していて UPF ファイルを置いていない場合の **pseudo_dir ... not found** や、 ``ecutwfc`` と ``ecutrho`` に値を書いている場合の **cutoff_file not specified** です。

- **<UPF ファイルのパス>: [Errno 2] No such file or directory: ...**

  カットオフまたは価電子数を UPF ファイルから読み取ろうとしましたが、 ``pseudo_dir`` にそのファイルがありません。 ``cutoff_file`` にその擬ポテンシャルの行がない場合や、行はあっても ``ecutrho`` の欄が空の場合に、UPF ファイルを読みに行きます。 ``ecutwfc`` を求められなければ、続けて **cutoff information (ecutwfc) not found** のエラーになります。入力ファイルが生成された場合は、 ``ecutwfc`` と ``ecutrho`` が出力されているかを確かめてください。 ``ecutrho`` が出力されていなければ、pw.x の既定値 (``ecutwfc`` の 4 倍) が使われます。

- **unparseable cutoff value ...; treated as unspecified**

  ``cutoff_file`` の ``ecutwfc`` 列または ``ecutrho`` 列、あるいは ``pp_file`` の ``zval`` 列に、数値として読めない値があります。その値は指定がないものとして扱われ、UPF ファイルを調べます。CSV ファイルを確かめてください。

- **ecutrho not suggested for element(s) ...; covered by the 4*ecutwfc floor**

  ``ecutrho`` の値を持つ元素と持たない元素があります。出力される ``ecutrho`` は、値を持つ元素の中での最大値と ``ecutwfc`` の 4 倍の、大きいほうです。値を持たない元素にも pw.x の既定値と同じかそれ以上の値が使われるので、多くの場合は無視してかまいません。

- **overwrite calculation to ...**

  テンプレートまたは ``content`` の ``&control`` に ``calculation`` が書かれていて、その値がタスクの ``mode`` の値で置き換えられました。 ``calculation`` は常に ``mode`` の値になります。書かれていた値が ``mode`` と同じ場合にも表示されます。無視してかまいません。表示させたくなければ、テンプレートから ``calculation`` の行を除いてください。

- **... is empty; skipped** / **namelist section &... is empty; skipped**

  値が空欄のキー、または中身のない namelist が、出力から除かれました。メッセージの先頭に、namelist とキーの名前が ``system.degauss`` の形で示されます。空欄にして cif2x に補わせることができるのは、 ``ecutwfc`` や ``nbnd`` などの決まった項目だけです (:ref:`sec-cif2x-qe-generated` を参照)。それ以外のキーは、値を書くか、キーごと削除してください。 ``&electrons`` のように、中身がなくても pw.x に必要な namelist が除かれていないかを確かめてください。

- **card ... is empty; skipped**

  空欄のカード (``CELL_PARAMETERS:`` など) が、出力から除かれました。カードを cif2x が生成するのは、 ``mode`` が ``scf`` 、 ``nscf`` 、 ``relax`` 、 ``vc-relax`` 、 ``bands`` のタスクだけです。それ以外の ``mode`` では、 ``content`` に書いた内容がそのまま出力されるので、空欄のカードには書くものがありません。pw.x の入力を生成するつもりでこの警告が出た場合は、 ``mode`` の綴りを確かめてください (「結果が期待と違うとき」の「構造に関する項目がまったく出力されない」を参照)。

- **nspin = 2 given but the magnetic moments are not collinear; switching to noncolin.**

  ``nspin: 2`` を指定しましたが、構造データの磁気モーメントが共線ではないので、非共線の計算 (``noncolin = .true.``) に切り替えられました。出力には ``nspin`` は書かれません。共線の計算にする場合は、 ``nspin`` の代わりに ``noncolin: false`` を指定します (次の項目)。モーメントがほぼ共線なのにこの警告が出る場合は、 ``structure`` セクションの ``tol_deg`` (共線と見なす角度の許容度、既定値 5 度) を調整します。

- **noncolin: false given but the magnetic moments are not collinear; ...**

  非共線のモーメントを持つ構造データに ``noncolin: false`` を指定したので、共線の計算 (``nspin = 2``) として出力されました。モーメントは、最初の有限のモーメントの軸に射影されます。生成された ``starting_magnetization`` が意図に合うかを確かめてください。

- **starting_magnetization(i): moment ... muB exceeds the valence charge ... of ...; clipped to ±1**

  構造データのモーメントが擬ポテンシャルの価電子数より大きいので、 ``starting_magnetization`` を ±1 に切り詰めました。構造データのモーメントの単位 (ボーア磁子) と、 ``pp_file`` の ``zval`` 列の値を確かめてください。

- **generate_k_points: passing through unrecognized option '...'**

  ``K_POINTS`` の ``option`` が、cif2x が k 点を生成できる値 (``automatic`` 、 ``crystal`` 、 ``gamma`` 、 ``crystal_b``) ではありません。この場合、k 点は生成されず、 ``data`` に書いた行がそのまま出力されます。 ``data`` がなければ、見出しの行だけが出力されます。 ``tpiba`` のように意図して指定した場合は、 ``data`` を書いていれば無視してかまいません。 ``automatc`` のような綴りの誤りでもこの警告になるので、 ``option`` の値を確かめてください。

- **band path: The input structure does not match the expected standard primitive! The path may be incorrect. Use at your own risk.**

  バンド経路 (``option: crystal_b``) を生成するときに、pymatgen が出す警告です。 ``respack`` ターゲットでも表示されます。高対称点の座標は、pymatgen が定める標準の基本格子に対して決められています。与えた構造が標準の基本格子と向きだけ違う場合、cif2x は座標をそのまま使います。基本ベクトルの取り方が違う基本格子の場合は、座標を出力するセルのものに換算します。この警告が表示されるのは、そのどちらでもない場合で、出力された経路は ``CELL_PARAMETERS`` の格子に対して正しいとは限りません。

  - 慣用セルを与えている場合は、 ``structure`` セクションに ``use_primitive: true`` を指定してください。 ``sample/cif2x/qe/NaCl`` の ``NaCl.cif`` (慣用セル) では、この指定で警告が出なくなります。
  - スーパーセルでは、この警告は避けられません。経路は元の基本格子に対するものになります。
  - 磁気モーメントを持つ構造データでは、磁気的な単位胞が非磁性の基本格子より大きい場合と、基本格子の基本ベクトルの取り方が標準と違う場合に、警告が表示されます。経路は磁気モーメントを無視した構造に対して求められ、座標の換算も行われないためです。
  - ``use_primitive: true`` を指定しても警告が残る場合 (磁気モーメントを持つ構造データなど) は、pymatgen の標準の基本格子 (``SpacegroupAnalyzer`` の ``get_primitive_standard_structure(international_monoclinic=False)`` で得られます) を構造データとして与えてください。

  標準の基本格子と向きだけが違うセルには、警告は表示されません。CIF ファイルは格子ベクトルの向きを持たないので、読み込んだセルの向きは pymatgen の標準と一致しないことがありますが、辺の長さと角度、原子の配置が一致していれば、経路はそのまま使えます。このとき ``-v`` を付けると、 **band path: the cell is the standard primitive cell in another orientation** と表示されます。 基本ベクトルの取り方が違う基本格子 (体心・面心・底心の格子や菱面体格子などで、 ``use_primitive: true`` を指定したときに得られます) にも、警告は表示されません。このときは **band path: the cell is a primitive cell with other basis vectors than the standard one; the path is converted to this cell** と表示されます。

- **band path: 'magmom' entry found in site properties but will be ignored for the Setyawan and Curtarolo convention.**

  磁性構造データでバンド経路を生成するときに、pymatgen が出す警告です。高対称点の経路は、磁気モーメントを無視した結晶構造から求められます。磁気的な単位胞が非磁性の基本格子と同じであれば、無視してかまいません。異なる場合は、上の **band path: The input structure does not match ...** の警告もあわせて表示されます。

VASP
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **POTCAR: ...** (VASP)

  POTCAR を組み立てられなかった場合に出力されます。 ``pp_file`` や ``pseudo_map`` が読めない、またはその内容に不備がある (列がない、同じ元素の行が複数ある、値が空)、 ``pp_file`` に元素の行がない、POTCAR ファイルが読めない、POTCAR ファイルとして正しくない、または複数の元素の POTCAR が入っている、 ``pp_file`` も ``PMG_VASP_PSP_DIR`` も設定されていない、pymatgen が汎関数とシンボルに対応する POTCAR を見つけられない、のいずれかです。 ``optional`` セクションを修正するか (:ref:`sec-cif2x-vasp` を参照)、意図的に POTCAR を省く場合は ``content.potcar.skip: true`` を指定してください。

- **KPOINTS: no k-point setting is given** (VASP)

  ``content`` の ``kpoints`` も ``template_dir`` の ``KPOINTS`` ファイルもなく、INCAR に ``KSPACING`` の指定もない場合に出力されます。 ``content`` に ``kpoints`` を追加する (例: ``type: gamma_automatic`` と ``kpoints: [6, 6, 6]``) か、 ``template_dir`` に ``KPOINTS`` ファイルを置くか、INCAR に ``KSPACING`` を指定して k 点メッシュを VASP に任せてください。

- **kpoints: unknown type '...'** (VASP)

  ``content.kpoints`` の ``type`` に、対応していない値が指定されています。指定できる値はメッセージに列挙されます (:ref:`sec-cif2x-vasp-parameters` を参照)。

- **template_dir not found: ...** (VASP)

  タスクの ``template_dir`` に指定したディレクトリがありません。パスは cif2x を実行したディレクトリからの相対パスとして扱われます。

次の 3 つは警告です。入力ファイルは生成されます。

- **POSCAR: the species line is '...': an element is in more than one group, ...** (VASP)

  構造データの中で、同じ元素の原子が続けて並んでいません (``Na Cl Na Cl`` のような並びの POSCAR 形式のファイルなど)。VASP は元素の組ごとに別の種として数えるので、 ``POTCAR`` にも同じ元素が組の数だけ繰り返して書かれます。 ``MAGMOM`` や ``LDAUU`` のように種ごとに値を並べる INCAR のタグには、組ごとに値を書く必要があります。意図した並びでなければ、構造データの原子を元素ごとにまとめてください。CIF ファイルから読んだ構造は元素ごとにまとまるので、この警告は出ません (:ref:`sec-cif2x-vasp-generated`)。

- **MAGMOM vectors are written in cartesian coordinates of the POSCAR cell, but SAXIS is set: ...** (VASP)

  非共線の磁気モーメントを持つ構造データから ``MAGMOM`` を生成しましたが、INCAR に ``SAXIS`` が指定されています。cif2x は ``MAGMOM`` を ``POSCAR`` のセルのデカルト座標で書きますが、VASP は ``SAXIS`` を基準にした向きとして解釈します。生成された ``MAGMOM`` の向きが意図に合うかを確かめるか、 ``content`` の ``incar`` に ``MAGMOM`` を書いてください (書いた値はそのまま使われます)。

- **selective_dynamics is set: ...** (VASP)

  構造データが、原子ごとの固定のフラグを持っています (``Selective dynamics`` の行がある POSCAR 形式のファイルなど)。フラグは ``POSCAR`` にそのまま出力されます。意図どおりかを確かめてください。 ``content.poscar`` の ``fix_species`` を指定した場合は、構造データのフラグは使われず、 ``fix_species`` から決めたフラグに置き換えられます (このとき警告は出ません)。

OpenMX
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **precision must be one of quick, standard, precise** (OpenMX)

  タスクの ``precision`` に、対応していない値が指定されています。 ``quick`` 、 ``standard`` 、 ``precise`` のいずれかを指定してください。

- **OpenMX: element '...' is not in the built-in pseudo-atomic orbital table** (OpenMX)

  構造データに、cif2x に組み込まれた擬原子軌道と擬ポテンシャルの表にない元素が含まれています。この元素を含む構造データからは、OpenMX の入力ファイルを生成できません。

- **OpenMX: no pseudopotential variant '...' for ...** (OpenMX)

  ``optional`` セクションの ``vps_variant`` に、その元素にない擬ポテンシャルの版が指定されています。指定できる名前はメッセージに列挙されます (:ref:`sec-cif2x-openmx-parameters` を参照)。

- **the structure data carry non-collinear magnetic moments** (OpenMX)

  非共線の磁気モーメントを持つ構造データが与えられました。OpenMX ターゲットが電子数の初期値を生成できるのは、共線のモーメントの場合だけです。非共線の計算では、モーメントを持たない構造データから入力ファイルを生成し、 ``Atoms.SpeciesAndCoordinates`` を手で書き換えてください。

- **optional.vps_variant must be a mapping of element to variant (for example {Fe: S}).** (OpenMX)

  ``optional`` セクションの ``vps_variant`` は、元素と擬ポテンシャルの版の対応として書きます。 ``vps_variant: S`` のように値を直接書いた場合に出力されます。

  .. code-block:: yaml

      optional:
        vps_variant:
          Fe: S

- **atom N (...): moment ... muB exceeds the ... valence electrons of its pseudopotential.** (OpenMX)

  構造データの磁気モーメントが、その元素の擬ポテンシャルの価電子数より大きいので、up スピンと down スピンの電子数の初期値を作れません。構造データのモーメントの値と単位 (ボーア磁子) を確かめてください。

- **OpenMX: the keyword '...' has no value; it is not written to the input file.** (OpenMX)

  警告です。 ``content`` で値を空欄にしたキーワードは、入力ファイルに出力されません (テンプレートに同じキーワードがあっても、出力されなくなります)。OpenMX ターゲットには、空欄にすると値が補われるキーワードはありません。値を書くか、キーワードごと削除してください。

AkaiKKR
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **AkaiKKR: 'go' is not given** (AkaiKKR)

  ``go`` がテンプレートにも ``content`` にも指定されていません。どちらかに ``go`` を指定してください (例: ``go: go``)。

- **akaikkr: ...** (AkaiKKR)

  結晶構造データを AkaiKKR の入力に変換できなかった場合に出力されます。標準化した慣用セルを作れない (the conventional standard cell could not be built)、慣用セルの形が Bravais 格子の種類と合わない (does not have the shape of the ... lattice)、得られたサイトの数が標準的なプリミティブセルと一致しない (the KKR cell has ... sites)、構造に未知の元素が含まれる (unknown element)、のいずれかです。構造データの格子定数、原子座標、占有率を確認してください (:ref:`sec-cif2x-akaikkr-generated` を参照)。

- **AkaiKKR: '...' in content ..., but the structure has ... types; it is not used.** (AkaiKKR)

  警告です。 ``content`` の ``rmt`` または ``field`` が、タイプの数と同じ長さのリストになっていないので、使われませんでした (リストの長さが違う場合は has ... values 、リストでない場合は is not a list と表示されます)。出力には既定値の 0.0 が書かれます。タイプの数と並び順を ``--dry-run`` の出力で確かめて、タイプごとに 1 つずつ値を並べてください (:ref:`sec-cif2x-akaikkr-generated`)。

RESPACK
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **target 'respack' requires structure.use_primitive: true and use_ibrav: false** (RESPACK)

  ``respack`` ターゲットでは、 ``structure`` セクションに ``use_primitive: true`` と ``use_ibrav: false`` を指定する必要があります。高対称 k 点の経路を、基本格子について求めるためです。

- **respack: ...** / **respack template: ...** / **respack content: ...** (RESPACK)

  RESPACK の入力のテンプレートまたは ``content`` に誤りがあります。次のような場合に出力されます。条件は :ref:`sec-cif2x-filespec-respack` を参照してください。

  - テンプレートに ``&param_*`` 以外の namelist がある。namelist の外側の内容が、 ``&param_wannier`` の直後 (初期推定) と ``&param_visualization`` の直後 (``N_write_wannier`` の番号の一覧) 以外の場所にある。
  - ``N_wannier`` が正の整数でない。エネルギー窓の指定がない、または下限が上限以上である。バンドを番号で選ぶ指定 (``flg_specify_bandindices``) で、 ``bandindex_min`` と ``bandindex_max`` が正しくない。
  - 初期推定の行数が ``N_initial_guess`` や ``N_wannier`` と合わない。軌道名が ``s`` 、 ``px`` 、 ``py`` 、 ``pz`` 、 ``dxy`` 、 ``dyz`` 、 ``dz2`` 、 ``dzx`` 、 ``dx2`` のどれでもない。行の項目の数が合わない。初期推定を、テンプレートと ``content`` の ``initial_guess`` の両方で与えている。
  - ``content`` の ``initial_guess`` の書き方が正しくない (``element`` 、 ``orbitals`` 、 ``exponent`` の 3 つのキーが要ります)。指定した元素が構造にない。
  - ``dense`` が整数 3 つでない。 ``N_write_wannier`` と、番号の一覧の個数や値が合わない。

  構造に対して高対称点の経路を求められない場合 (no high-symmetry path could be determined) も、この形のエラーになります。

- **task N: unsupported mode '...' for target 'respack' (use scf, nscf, bands, or respack).** (RESPACK)

  ``respack`` ターゲットのタスクの ``mode`` に指定できるのは、 ``scf`` 、 ``nscf`` 、 ``bands`` (Quantum ESPRESSO の入力) と ``respack`` (RESPACK の入力) だけです。Quantum ESPRESSO ターゲットと違い、それ以外の ``mode`` (``dos`` など) は受け付けません。

- **respack task: 'template' is required.** / **respack template not found: ...** / **failed to parse RESPACK template '...': ...** (RESPACK)

  ``mode: respack`` のタスクには、RESPACK の入力のテンプレートが必要です。タスクに ``template`` が指定されていない、指定したファイルがない、または namelist として読み取れない場合に出力されます。パスは cif2x を実行したディレクトリからの相対パスとして扱われます。読み取れない場合は、引用符の対応と、各 namelist が ``/`` で閉じているかを確認してください。

- **respack: no initial guess is given, so N_initial_guess = 0 is written. ...** (RESPACK)

  警告です。Wannier 関数の初期推定が、テンプレートにも ``content`` の ``initial_guess`` にもありません。入力は ``N_initial_guess = 0`` として出力されますが、RESPACK の ``calc_wannier`` はこの入力を受け付けません。初期推定を与えてください (:ref:`sec-cif2x-respack-initial-guess`)。

- **respack: &... has '...', which RESPACK (20240804) does not have in that namelist; ...** (RESPACK)

  警告です。テンプレートまたは ``content`` に、RESPACK (バージョン 20240804) のその namelist にない変数名があります。値はそのまま出力されますが、RESPACK のプログラムは、知らない変数名のある namelist を読み取るところで停止します。変数名の綴りを確かめてください。

- **calc_wannier が wrong input: nigs/=n_occ で停止する** (RESPACK)

  RESPACK の ``calc_wannier`` のメッセージです。 ``N_initial_guess`` が ``N_wannier`` と一致していません。cif2x の出力では、初期推定を与えなかった場合 (``N_initial_guess = 0``) にこうなります。このとき cif2x は上の警告を出しています。初期推定を与えてください (:ref:`sec-cif2x-respack-initial-guess`)。

テンプレート、パラメータセット、出力
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **cannot read template file ...** (Quantum ESPRESSO, OpenMX, AkaiKKR)

  タスクの ``template`` に指定したファイルを読めません。パスは cif2x を実行したディレクトリからの相対パスとして扱われます。

- **template file ...: ...** (OpenMX, AkaiKKR)

  テンプレートの書式に誤りがあります。メッセージにはテンプレートのファイル名と、誤りの内容が示されます。OpenMX では、値のないキーワードの行、閉じていないブロック、別の名前で閉じたブロックが該当し、行番号も示されます。AkaiKKR では、原子位置までの項目がそろう前にファイルが終わっている場合 (どの項目を読もうとしていたかが示されます) と、option ブロックが閉じていない場合が該当します。Quantum ESPRESSO の場合は、上の **template file ...: QE template: ...** を参照してください。

- **parameter set: ...**

  パラメータセットの指定 (``${...}``) に誤りがあります。 ``${...}`` の中身がリストでも ``range(...)`` でもない (cannot parse)、 ``${...}`` が値の一部として書かれている (must be the whole value of a parameter)、 ``range()`` の引数の数や値が正しくない、のいずれかです。書式は :ref:`sec-cif2x-sweep` を参照してください。

- **file error: ...**

  ファイルの読み書きに失敗しました。出力先のディレクトリを作れない (同じ名前のファイルがある、書き込み権限がない)、ディスクの空きがない、などの場合に出力されます。メッセージに示されたパスを確認してください。

.. _sec-troubleshooting-symptoms:

結果が期待と違うとき
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

エラーは出ないのに、生成された入力ファイルが期待と違う場合の原因を、症状ごとに挙げます。くわしい説明は、それぞれの項目に示した参照先にあります。 ``--dry-run`` と ``-v`` (:ref:`sec-troubleshooting-howto`) を使うと、確かめやすくなります。

- **相対パスで指定したファイルが見つからない**

  ``optional`` セクションやタスクに書いた相対パス (``pp_file`` 、 ``pseudo_dir`` 、 ``template`` など) は、入力パラメータファイルのある場所ではなく、cif2x を実行したディレクトリを基準に解釈されます。入力パラメータファイルのあるディレクトリで実行するか、絶対パスで書いてください。

- **CELL_PARAMETERS などのカードや、ibrav 、nat 、ntyp が出力されない** (Quantum ESPRESSO)

  これらは、テンプレートか ``content`` にキー (カード名) が書かれている場合に限って出力されます。値は空欄でかまわないので、キーを書いてください (:ref:`sec-cif2x-qe-generated` の「書いたキーだけが出力される」)。 ``&control`` の ``calculation`` も、 ``&control`` が書かれていなければ出力されません。 ``relax`` や ``vc-relax`` に必要な ``&ions`` と ``&cell`` も同様で、書かれていなければ出力されず、警告も出ません (:ref:`sec-cif2x-qe-bands`)。

- **構造に関する項目がまったく出力されない** (Quantum ESPRESSO)

  ``mode`` の値が ``scf`` 、 ``nscf`` 、 ``relax`` 、 ``vc-relax`` 、 ``bands`` のどれでもないタスクは、pw.x 以外のプログラムの入力として扱われ、 ``content`` とテンプレートの内容がそのまま出力されます。 ``mode: scff`` のような綴りの誤りはエラーにならず、 ``calculation`` も、構造から決まる項目も、カットオフも出力されません。空欄にしたキーとカードについて、 **... is empty; skipped** と **card ... is empty; skipped** の警告が並んで表示されるので、それを手がかりに ``mode`` の値を確かめてください。

- **テンプレートや content に書いた値が、別の値になる** (Quantum ESPRESSO)

  ``ibrav`` と格子定数、 ``nat`` 、 ``ntyp`` 、 ``calculation`` 、カード ``CELL_PARAMETERS`` 、 ``ATOMIC_SPECIES`` 、 ``ATOMIC_POSITIONS`` 、 ``K_POINTS`` の内容は、書かれていても、cif2x が構造データとタスクの指定から求めた値で置き換えられます。たとえば、テンプレートの ``K_POINTS`` に書いたメッシュは使われません。メッシュは ``content`` の ``K_POINTS`` の ``grid`` で指定します (:ref:`sec-cif2x-qe-generated`)。

- **テンプレートに書いた内容が出力に現れない** (Quantum ESPRESSO)

  テンプレートの namelist の書式に誤りがあっても、多くの場合はエラーにならず、読み取れた部分だけが使われます。たとえば ``=`` を書き忘れた行 (``prefix 'pwscf'``) は、何も表示されずに無視されます。 ``--dry-run`` の出力をテンプレートと見比べてください。 ``content`` に同じキーがある場合は、 ``content`` の値が使われます。

- **カットオフが期待した値と違う** (Quantum ESPRESSO)

  空欄にした ``ecutwfc`` と ``ecutrho`` には、元素ごとの値のうち最大のものが出力されます。元素ごとの値は、 ``cutoff_file`` に行があればその値が使われ、UPF ファイルの値より優先されます。求めた ``ecutrho`` が ``ecutwfc`` の 4 倍より小さい場合は、4 倍の値に引き上げられます。値を書いた場合は、その値がそのまま出力されます (:ref:`sec-cif2x-qe-generated` の「空欄にすると補われる項目」)。

- **k 点メッシュが期待と違う** (Quantum ESPRESSO)

  メッシュは、 ``grid`` 、 ``vol_density`` 、 ``k_resolution`` の順に、最初に指定されているもので決まります。どれもなければ ``k_resolution`` の既定値 (0.15) が使われます。 ``vol_density`` と ``k_resolution`` から決まるメッシュはセルの大きさによって変わるので、 ``use_primitive`` や ``supercell`` を変えると分割数も変わります。 ``sample/cif2x/qe/NaCl`` では、慣用セルで :math:`8 \times 8 \times 8` 、基本格子で :math:`13 \times 13 \times 13` 、 :math:`2 \times 2 \times 2` のスーパーセルで :math:`4 \times 4 \times 4` になります (:ref:`sec-cif2x-qe-parameters` の K_POINTS)。

- **原子の数が構造データのファイルと違う**

  ``structure`` セクションの ``use_primitive: true`` は基本格子に変換し、 ``supercell`` はセルを拡大します。Quantum ESPRESSO の ``use_ibrav: true`` も、基本格子に変換します。AkaiKKR ターゲットでは、これらの指定によらず、常に対称性の解析から求めた標準のセルが使われます (:ref:`sec-cif2x-fileformat` 、 :ref:`sec-cif2x-akaikkr-generated`)。 ``-v`` を付けると、cif2x が扱っている原子の一覧が表示されます。

- **原子種の名前に番号が付く、原子種の数が元素の数より多い** (Quantum ESPRESSO)

  磁気モーメントを持つ構造データでは、同じ元素でもモーメントの異なる原子は別の原子種になり、 ``Fe0`` 、 ``Fe1`` のように番号が付きます (:ref:`sec-cif2x-qe-generated` の「磁性構造データ」)。OpenMX ターゲットでは、モーメントが異なっても同じ元素は 1 つの元素種にまとめられます (:ref:`sec-cif2x-openmx-generated`)。

- **スピン分極の設定が期待と違う**

  スピン分極に関する項目を cif2x が生成するのは、構造データが磁気モーメントを持つ場合だけです。

  - Quantum ESPRESSO: モーメントを持たない構造データに ``nspin: 2`` を指定すると、 ``nspin = 2`` は出力されますが、 ``starting_magnetization`` は生成されません。 ``content`` に書いてください。磁性構造データに ``nspin: 1`` を指定すると、スピンに関する項目は生成されません (:ref:`sec-cif2x-qe-parameters`)。
  - VASP: ``MAGMOM`` や ``ISPIN`` が指定されていれば、その値が使われます (:ref:`sec-cif2x-vasp-generated`)。
  - OpenMX: テンプレートに ``scf.SpinPolarization off`` と書いてあると、磁性構造データを与えても ``off`` のままになります。テンプレートからこの行を除くか、 ``content`` で ``on`` を指定してください (:ref:`sec-cif2x-openmx-generated` の「スピン分極」)。

- **ENCUT や scf.energycutoff が出力されない** (VASP, OpenMX)

  擬ポテンシャルからカットオフを求めるのは、Quantum ESPRESSO ターゲットだけです。VASP と OpenMX では、テンプレートにも ``content`` にも書かれていない項目は出力されず、それぞれのプログラムの既定値が使われます (:ref:`sec-cif2x-vasp-generated` 、 :ref:`sec-cif2x-openmx-generated`)。

- **POTCAR が生成されない** (VASP)

  ``content.potcar`` に ``skip: true`` が指定されています。 ``sample/cif2x/vasp`` のサンプルは、POTCAR ファイルがなくても実行できるように、この指定をしています。POTCAR を生成するには、この指定を除き、 ``optional`` セクションで POTCAR の場所を指定します (:ref:`sec-cif2x-vasp-tutorial-potcar`)。

- **rmt や field に指定した値が反映されない** (AkaiKKR)

  ``content`` の ``rmt`` と ``field`` は、タイプの数と同じ長さのリストで指定します。長さが合わないと使われず、警告 **AkaiKKR: '...' in content ..., but the structure has ... types; it is not used.** が表示されます。タイプの数と並び順は ``--dry-run`` の出力で確かめられます (:ref:`sec-cif2x-akaikkr-generated`)。

- **${...} が展開されない** (RESPACK)

  パラメータセットは、 ``mode: respack`` のタスクには適用されません (:ref:`sec-cif2x-sweep`)。

.. _sec-troubleshooting-pymatgen:

pymatgen が出す警告
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

構造データや POTCAR の読み込みには pymatgen を使っているので、pymatgen の警告が表示されることがあります。cif2x のメッセージと違って、次のように、ファイル名と行番号、警告の種類に続けて本文が表示され、次の行にプログラムの該当行が示されます。

.. code-block:: text

    .../site-packages/pymatgen/io/cif.py:1817: UserWarning: Issues encountered while parsing CIF: 4 fractional coordinates rounded to ideal values to avoid issues with finite precision.
      return parser.parse_structures(primitive=primitive)[0]

処理は続き、入力ファイルは生成されます。よく表示されるものを挙げます。 ``Issues encountered while parsing CIF:`` に続く部分が、CIF ファイルを読むときに pymatgen が行った処置です。

- **... fractional coordinates rounded to ideal values to avoid issues with finite precision.**

  CIF ファイルの分率座標のうち、 ``0.3333`` や ``0.6667`` のように 1/3 や 2/3 を途中で打ち切った値が、正確な値に直されました。六方晶や三方晶の構造でよく表示されます。生成された入力の座標は ``0.333333`` のようになります。無視してかまいません。

- **Skipping relative stoichiometry check because CIF does not contain formula keys.**

  CIF ファイルに組成式の項目 (``_chemical_formula_sum`` など) がないので、読み込んだ構造の組成との照合を省いた、という通知です。 ``sample/cif2x/qe/FeRh05Pt05`` などで表示されます。無視してかまいません。

- **No _symmetry_equiv_pos_as_xyz type key found. Spacegroup from _symmetry_space_group_name_H-M used.**

  CIF ファイルに対称操作の一覧がないので、空間群の記号から対称操作を求めた、という通知です。原子の数が期待どおりかを、 ``-v`` の出力または生成された入力で確かめてください。

- **No magnetic symmetry detected, using primitive symmetry.**

  磁気モーメントを持つ CIF ファイル (mCIF) に、磁気空間群の対称操作が書かれていません。ファイルに書かれた原子とモーメントが、そのまま使われます。pymatgen で書き出した mCIF ファイルで表示されます。原子とモーメントが期待どおりかを、 ``-v`` の出力で確かめてください。

- **POTCAR data with symbol ... is not known to pymatgen. Your POTCAR may be corrupted or pymatgen's POTCAR database is incomplete.** (VASP)

  読み込んだ POTCAR ファイルの内容が、pymatgen が持っている POTCAR の一覧と一致しません。POTCAR ファイルが壊れている場合のほか、pymatgen の一覧にない版の POTCAR を使っている場合にも表示されます。 ``POTCAR`` は生成されます。POTCAR ファイルの入手元と版を確かめ、問題がなければ無視してかまいません。

.. _sec-troubleshooting-pp-cutoff:

cif2x-pp-cutoff
---------------

``cif2x-pp-cutoff`` (:ref:`sec-cif2x-pp-cutoff`) のメッセージは、 ``<ファイル名>: <内容>`` の形で標準エラー出力に表示されます。 ``ERROR`` や ``WARNING`` は付きません。読み取れなかったファイルは表から除かれ、残りのファイルの処理は続きます。一部のファイルを読み取れなくても、終了ステータスは 0 です。表の行数と、表示されたメッセージを確かめてください。

- **...: unknown pseudopotential file format**

  UPF 形式 (バージョン 1 または 2) のファイルではありません。このファイルは表に含まれません。

- **...: [Errno 2] No such file or directory: ...**

  指定したファイルがありません。ディレクトリを指定した場合は ``[Errno 21] Is a directory`` と表示されます。ファイル名を確かめてください。 ``pseudo/*.UPF`` のように指定するときは、拡張子の大文字と小文字 (``.UPF`` と ``.upf``) にも注意してください。

  擬ポテンシャルファイルの場合は、そのファイルを飛ばして処理を続けます。 ``-f`` に指定したリストのファイルを読めない場合と、 ``-o`` に指定したファイルに書き出せない場合は、同じ形のメッセージを表示し、表を出力せずに終了ステータス 1 で終了します。

- **...: cutoff info not found in header**

  UPF ファイルのヘッダに、 ``ecutwfc`` と ``ecutrho`` の推奨値の両方、または片方がありません。ない値は、 ``PP_INFO`` の "Suggested minimum cutoff" の行から補われます。補えた場合は、表に行が出力されます。

- **...: wfc_cutoff not found**

  ヘッダにも ``PP_INFO`` にも ``ecutwfc`` の推奨値がありません。このファイルは表に含まれません。推奨値を持たない擬ポテンシャルファイルは多く (ノルム保存型の ONCV など)、その場合は、配布元が示している値を使って表の行を手で書いてください。

- **...: rho_cutoff not found; leaving the CSV cell blank**

  ``ecutrho`` の推奨値がありません。表の行は出力され、 ``ecutrho`` の欄は空になります。この行を使うと、cif2x は ``ecutrho`` を出力せず、pw.x の既定値 (``ecutwfc`` の 4 倍) に任せます。ウルトラソフト型や PAW の擬ポテンシャルでは既定値では足りないことがあるので、値を手で書き足してください。

.. _sec-troubleshooting-sqs:

cif2x-sqs
---------

``cif2x-sqs`` (:ref:`sec-cif2x-sqs`) のメッセージは、cif2x と同じ形 (``ERROR:cif2x-sqs:...``) で表示されます。エラーの場合の終了ステータスは 1 で、CIF ファイルは出力されません。 ``usage:`` で始まるメッセージは、必要なオプションがないこと、またはオプションに受け付けない値が指定されたことを、オプションの名前とともに示します。この場合の終了ステータスは 2 です。 ``--workdir`` を指定すると、 ``mcsqs`` の出力の全体が、そのディレクトリの ``clusters.log`` と ``search1.log`` (探索ごとに 1 つ) に残ります。

- **... not found: the programs of ATAT (mcsqs, corrdump and getclus) must be in PATH.**

  表示された ATAT のプログラムが見つかりません。ATAT は cif2x と一緒にはインストールされません。ATAT をインストールし、 ``mcsqs`` のあるディレクトリを ``PATH`` に加えてください。 ``corrdump`` と ``getclus`` は ``mcsqs`` が呼び出すプログラムで、同じディレクトリにあります。ATAT がない場合は、icet で探索することもできます (``--method icet`` または ``--method icet-enum``)。

- **the structure has no partially occupied site; ...**

  構造データが規則構造で、配置を決めるサイトがありません。このデータは、そのまま cif2x に指定できます。

- **site N (...) has a total occupancy of ...; vacancies are not supported.**

  サイトの占有率の合計が 1 になっていません。空孔には対応していません。丸めのために合計がずれている場合 (``0.33`` が 3 つなど) は、占有率の桁数を増やして書いてください。0.001 までのずれは受け付けます。

- **the sites shared by ... are equivalent apart from their occupancies, which differ; ...**

  構造が部分的に規則化しています。占有率のほかに違いのない 2 つのサイトで、占有率が違っています (例えば L1\ :sub:`0` のセルの 2 つのサイトが Fe0.75Pt0.25 と Fe0.25Pt0.75 である場合)。 ``mcsqs`` でも icet でもこの構造の SQS は作れないので、対応していません。

- **cannot read '...' as a crystal structure: ...**

  ファイルを結晶の構造データとして読めません。コロンのあとに、pymatgen が示した理由が表示されます。部分占有サイトを持つ磁気構造データ (mCIF) は、この形で報告されます (``Disordered magnetic structures not currently supported``)。ファイルがない場合は ``structure file not found: ...`` と表示されます。

- **the output file '...' is the structure file itself; ...** / **the output file '...' cannot be written: ...**

  ``-o`` に指定したファイルが、読み込む構造データ自身です。または、そのディレクトリがないか、書き込めません。探索の結果を失わないように、探索の前に確かめています。 ``-o`` に別の名前を指定してください。

- **--tolerance cannot be used without --use-primitive.**

  ``--tolerance`` は基本格子への変換で使う許容度で、 ``--use-primitive`` がなければ意味を持ちません。 ``--use-primitive`` を加えるか、 ``--tolerance`` を外してください。

- **unknown clusters ...: give size:shell pairs separated by commas, ...**

  ``--clusters`` の値が ``2:3,3:2,4:1`` の形になっていません。点の数は 2 から 6 で、それぞれ 1 回だけ指定できます。シェルは 1 以上です。

- **the clusters (...) do not include the pairs: ...**

  ``--clusters`` に指定した一覧はデフォルトの一覧を置き換えますが、その中にペアの項目がありません。ペアがないと、同じ元素が並んだ配置が完全な一致として報告されます。 ``2:3`` のような項目を加えてください。

- **no cluster of N points lies within ... angstrom: the entry ... of the clusters has no effect.** (警告)

  部分占有サイトが作る格子には、その項目の範囲の中に、その点の数のクラスターがありません。この項目は探索に入りません。CIF ファイルは出力されます。この大きさのクラスターを合わせたい場合は、範囲を広げてください (コロンのあとの数を大きくします)。

- **no partially occupied site has another one within ... angstrom, ...**

  部分占有サイトどうしが離れすぎていて、ペアが 1 つも見つかりません。このような構造には、SQS で合わせる相関がありません。

- **the composition does not fit a cell of this size: ...**

  ``-n`` に指定した大きさのスーパーセルでは、等価なサイトの組の中で、表示された元素の原子数が整数になりません。大きさを変えてください。2 つの元素が半分ずつ占めるサイトでは、SQS に含まれるそのサイトの数を偶数にします。ファイルの占有率の丸めが粗く、近い原子数がない場合 (多くのサイトで 3 分の 1 を ``0.33`` と書いた場合など) は、桁数を増やして書いてください。

- **work directory '...' exists and is not empty; ...**

  ``--workdir`` に指定したディレクトリにファイルがあります。以前の実行のファイルを結果と取り違えるおそれがあるので、探索を始めません。新しいディレクトリか、空のディレクトリを指定してください。

- **mcsqs could not generate the clusters: ...**

  ``mcsqs`` がクラスターの一覧を出力しませんでした。コロンのあとに、 ``mcsqs`` の出力の末尾が表示されます。

- **mcsqs stopped with an error: ...**

  ``mcsqs`` がエラーで終了しました。コロンのあとに、 ``mcsqs`` の出力の末尾が表示されます。理由は、ふつう最後の語 (``Aborting.``) の前にあります。

- **mcsqs found no structure within the search time of ... min; ...** / **mcsqs wrote no structure: ...**

  構造が得られないまま探索が終わりました。 ``--search-time`` の時間を延ばすか、 ``--max-steps`` のステップ数を増やしてください。大きなセルでは、最初の構造が出力されるまでに時間がかかります。

- **the structure found ...**

  探索が返した構造が、構造データと合っていません。原子数が指定と違う、原子が構造データのサイトの上にない、または等価なサイトの組に占有率どおりの原子が入っていない (``the structure found does not keep the occupancies: ...``) のいずれかです。CIF ファイルは出力されません。 ``mcsqs`` では、 ``--match-tol`` が大きすぎて、違う組成が一致と判定された場合に起こります。小さい値を使ってください。icet では、非等価なサイトを同じ元素の組が占めている場合に起こります。icet はそれらの組成を全体で固定し、サイトごとには固定しません。 ``mcsqs`` を使うか、大きさを変えてください。

- **icet not found: ...**

  ``--method icet`` または ``--method icet-enum`` を指定しましたが、Python パッケージの icet がインストールされていません。icet は cif2x のオプションの依存パッケージです。 :ref:`sec-cif2x-sqs` の説明に従ってインストールしてください。

- **... cannot be used with the method '...'.**

  表示されたオプションに対応する機能が icet にありません。 ``icet`` と ``icet-enum`` では ``--instances`` 、 ``--temperature`` 、 ``--wn`` 、 ``--wd`` 、 ``--workdir`` を使えません。 ``icet-enum`` では、さらに ``--search-time`` 、 ``--seed`` 、 ``--max-steps`` と、整数 3 つによる大きさの指定 (``-n 2x2x2``) を使えません。これらを外すか、 ``mcsqs`` を使ってください。

- **species with oxidation states (...) are not supported with icet; ...**

  構造データに酸化数つきの元素があります。酸化数を保つ ``mcsqs`` を使うか、構造データから酸化数を除いてください。

- **the sites shared by ... have different occupancies, which icet cannot express ...** / **... is on two kinds of partially occupied sites (...), which icet cannot express; ...**

  icet は、同じ元素の組が占めるサイトの全体を、1 つの組成を持つ 1 つの副格子として扱います。元素の原子数は全体で固定し、サイトの種類ごとには固定しません。同じ元素の組で占有率が違うサイトと、2 種類の部分占有サイトにまたがる元素は、この形で表せません。このような構造データには ``mcsqs`` を使ってください。

- **icet goes through all the supercell shapes of ... primitive cells and has no time limit unless --search-time is given; ...** (警告)

  icet の焼きなまし法は、その大きさのスーパーセルのすべての形について実行され、形の数は大きさとともに急に増えます。警告のあとも探索は続き、非常に長くかかることがあります。 ``--search-time`` で時間の制限を指定するか、形を固定する (``-n 2x2x2``) か、 ``mcsqs`` を使ってください。この大きさでは、あとの 2 つのほうが速く済みます。

- **finding the supercell shapes was stopped at half of the time limit: ...** (警告)

  ``--search-time`` を指定した実行で、icet が、時間の半分のうちにその大きさのスーパーセルの形をすべては見つけられませんでした。焼きなまし法は、そこまでに見つかった形で行います。より良い形が含まれていない可能性があります。時間を延ばすか、形を固定してください (``-n 2x2x2``)。

- **the time limit of ... min allows ... of the ... steps of the annealing; ...** (警告)

  ``--search-time`` の時間に収まるように、icet の焼きなまし法を、 ``--max-steps`` の指定 (デフォルトは形 1 つにつき 3000) より少ないステップ数で実行しました。CIF ファイルは出力されます。ステップ数は計算機の速さで決まるので、同じ種でも同じ構造になるとは限りません。形 1 つあたりのステップ数がわずかしか残らない場合、得られる構造の質は良くありません。時間を延ばすか、大きさを小さくしてください。

- **the time limit cannot be applied with this version of icet; ...** (警告)

  インストールされている icet に、cif2x が焼きなまし法を自前の手順で実行するために使う関数がありません。探索は、表示されたステップ数で、時間の制限なしに icet にまとめて任せます。この場合、中断しても構造は出力されません。

- **icet stopped with an error: ...**

  icet がエラーで終了しました。コロンのあとに、icet のメッセージが表示されます。

- **the search was stopped by the time limit of ... min; ...** (警告)

  ``mcsqs`` を制限時間 (``--search-time`` も ``--max-steps`` も指定しなければ 1 分) で止め、それまでに見つかった最良の構造を出力しました。探索を長くすると、より良い構造が得られることがあります。 ``--search-time`` を延ばすか ``--max-steps`` を指定して探索を繰り返し、目的関数の値を比べてください。

- **the search was interrupted; the best structure found so far is taken.** (警告) / **the run was interrupted; no structure is written.**

  キーボードから実行を中断しました (Ctrl-C)。 ``mcsqs`` の探索の途中と、 ``icet`` の焼きなまし法の途中であれば、それまでに見つかった最良の構造を出力します。それ以外 (icet がスーパーセルの形を探している途中や、配置を列挙している途中など) では何も出力せず、終了ステータスは 130 です。

- **a seed is given without max_steps: ...** (警告)

  ``--seed`` を指定し、 ``--max-steps`` を指定していません。この場合、探索は制限時間で止まり、止まるステップが実行のたびに変わるので、同じ種でも同じ構造になるとは限りません。同じ構造をもう一度得るには、 ``--max-steps`` も指定してください。CIF ファイルは出力されます。

- **the magnetic moments of the structure are not carried over to the special quasirandom structure.** (警告)

  構造データに磁気モーメントがありますが、探索では保持されません。CIF ファイルは、磁気モーメントなしで出力されます。

getcif
------

getcif 実行時に起こりやすい問題と対処法を以下にまとめます。getcif のメッセージも、cif2x と同じ形 (``ERROR:getcif:...``) で表示されます。エラーの場合の終了ステータスは 1 です。 ``--dry-run`` を付けると、Materials Project に問い合わせずに、入力パラメータファイルの検査だけを行えます。

- **input file is empty**

  入力パラメータファイルの中身がありません (空、またはコメントだけ)。ファイルがない場合は ``[Errno 2] No such file or directory: ...`` 、YAML として読めない場合は ``while parsing ...`` で始まる YAML の読み取りエラーが、行と桁の位置とともに表示されます。

- **input file must be a mapping at the top level** / **'...' must be a mapping**

  入力パラメータファイルの最上位、または ``database`` 、 ``option`` 、 ``properties`` の各セクションが、 ``キー: 値`` の並びになっていません。 ``properties`` の検索条件を ``-`` で始まるリストとして書いた場合などに出力されます。検索条件は、次のようにキーワードと値の組で書きます (:ref:`sec-getcif-fileformat`)。

  .. code-block:: yaml

      properties:
        band_gap: [1.0, 3.0]
        is_stable: true

- **検索結果が 0件になる**

  検索条件が厳しすぎると、条件に合致する物質が存在せず結果が 0件になることがあります。 ``properties`` の条件を緩める、または ``--dry-run`` オプションで実際に送られる検索条件を確認した上で、条件を見直してください。

- **APIキーが見つからない**

  APIキーが取得できない場合、Materials Project への接続に失敗します。getcif はまず ``database`` セクションの ``api_key_file`` (デフォルト ``materials_project.key``) で指定されたファイルを読み込みます。ファイルが存在する場合はそれが優先され、空行でもコメント行でもない最初の行が使われます。デフォルトのファイルが見つからない (またはファイルにキーがない) 場合はキーの解決を ``MPRester`` に委譲し、環境変数 ``MP_API_KEY`` や pymatgen の設定ファイル ``~/.config/.pmgrc.yaml`` の ``PMG_MAPI_KEY`` が参照されます。明示的に指定したファイルが存在しない場合はエラーになります。いずれかの方法で有効なAPIキーが設定されているか確認してください (:ref:`sec-getcif-tutorial` の「APIキーを取得する」を参照)。

- **unknown field name ...** / **fields check failed** / **unknown query key ...** / **properties check failed**

  ``fields`` に存在しない出力項目名を指定すると ``unknown field name`` に続いて ``fields check failed`` のエラーが発生します。同様に、 ``properties`` に未知の検索条件キーを指定すると ``unknown query key`` のエラーが発生します。:ref:`sec-getcif-params` の出力項目一覧および検索条件のキーワード表を参照し、項目名のスペルを確認してください。

- **invalid value for ...: ... (...)**

  ``properties`` の検索条件の値が、そのキーワードの型に合いません。メッセージには、キーワード、書かれていた値、理由が示され、続けて ``properties check failed`` と表示されます。主な理由は次のとおりです。

  - **a range takes two values, [min, max]**: 範囲をとるキーワード (``band_gap`` など) に、値 2 つのリスト以外が指定されています。
  - **illegal string: ...**: 範囲を文字列で書いたときの書式が正しくありません (``'1 2 3'`` など)。 ``'1 ~ 3'`` のように書くか、リスト ``[1, 3]`` で指定してください。
  - **could not convert string to float: ...** / **invalid literal for int() with base 10: ...**: 数値をとるキーワードに、数値として読めない値が指定されています。
  - **unknown ... '...'; choose from ...**: 決まった名前から選ぶキーワード (``crystal_system`` 、 ``has_props`` など) に、一覧にない名前が指定されています。指定できる名前がメッセージに列挙されます。
  - **a string or a list of strings is expected** / **an integer or a list of integers is expected**: 文字列または整数 (あるいはそのリスト) をとるキーワードに、別の種類の値が指定されています。

  キーワードごとの型は :ref:`sec-getcif-params` の表を参照してください。

- **invalid fields parameter**

  ``fields`` の値が、文字列でもリストでもありません。 ``fields`` には、出力項目の名前を空白か改行で区切って並べた文字列、または名前のリストを指定します。

- **API key file not found: ...**

  ``database`` セクションの ``api_key_file`` に指定したファイルがありません。既定のファイル (``materials_project.key``) はなくてもエラーになりませんが、別の名前を明示した場合は、そのファイルが必要です。

- **API key file ... holds no key**

  警告です。API キーのファイルはありますが、空行とコメント行しかありません。この場合、API キーは環境変数 ``MP_API_KEY`` または pymatgen の設定ファイルから探されます (上の「APIキーが見つからない」を参照)。そちらに有効なキーがなければ、問い合わせは失敗します。
