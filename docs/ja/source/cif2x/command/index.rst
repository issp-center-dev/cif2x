.. _sec-cif2x-command:

コマンドリファレンス
================================================================

cif2x
----------------------------------------------------------------

  第一原理計算のための入力ファイルを生成する

書式:

  .. code-block:: bash

    cif2x [-v][-q][--dry-run] -t target input_yaml material.cif
    cif2x [-v][-q][--dry-run] -t target --mp-id ID [--symprec PREC][--api-key-file FILE] input_yaml
    cif2x -h
    cif2x --version

説明:

  input_yaml に指定した入力パラメータファイルと material.cif に指定した結晶構造データを読み込み、第一原理計算プログラム用の入力ファイルを生成します。現在は Quantum ESPRESSO, VASP, OpenMX, AkaiKKR に対応しているほか、RESPACK ワークフロー (Quantum ESPRESSO と RESPACK の入力) を生成できます。
  以下のオプションを受け付けます。

  - ``-v``, ``--verbose``

    実行時に表示されるメッセージを冗長にします。複数回指定すると冗長度が上がります。
    
  - ``-q``, ``--quiet``

    実行時に表示されるメッセージの冗長度を下げます。 ``-v`` の効果を打ち消します。複数回の指定が可能です。

  - ``-t`` *target*, ``--target`` *target*

    対象となる第一原理計算プログラムを指定します。 *target* として指定可能な値は以下のとおりです。大文字小文字は区別しません。

    - ``QE``, ``espresso``, ``quantum_espresso``: Quantum ESPRESSO向け入力ファイルを生成します。

    - ``VASP``: VASP向け入力ファイルを生成します。

    - ``OpenMX``: OpenMX向け入力ファイルを生成します。

    - ``AkaiKKR``: AkaiKKR向け入力ファイルを生成します。

    - ``respack``: RESPACK ワークフロー一式を生成します。Quantum ESPRESSO 入力(``scf`` タスク、および任意で ``nscf``、``bands`` タスク)と RESPACK 制御ファイル ``input.in``(``mode: respack`` タスク)を出力します。``structure.use_primitive: true`` と ``use_ibrav: false`` の指定が必要です。高対称 k 経路は pymatgen が標準プリミティブセルについて与えるもので、cif2x は QE の入力に書き出すセルの座標に換算して出力します。換算できない場合(磁気モーメントを持つ構造データで、基本ベクトルの取り方が標準と違う場合)は警告を出力します。``N_wannier`` とエネルギー窓は ``content``/テンプレートで与える物理量です。Wannier 関数の初期推定は、テンプレートの ``&param_wannier`` の直後に書くか、``content.initial_guess`` で与えます。実行順序: ``scf`` → ``qe2respack`` → RESPACK(``calc_wannier`` など)。

  - ``--dry-run``

    生成される入力ファイルをディスクに書き込まず、標準出力に表示します。ファイルやディレクトリを作成せずに生成結果を確認したい場合に便利です。

  - ``input_yaml``

    入力パラメータファイルを指定します。形式は YAML format です。

  - ``material.cif``

    結晶構造データファイルを指定します。形式は CIF の他、pymatgen で扱える形式のファイルを指定できます。``--mp-id`` を指定する場合は省略可能です。

  - ``--mp-id`` *ID*

    ``material.cif`` を読む代わりに、Materials Project の物質 ID *ID* (例: ``mp-149``)の結晶構造を直接取得します。``material.cif`` と ``--mp-id`` はいずれか一方のみを指定してください。API キーは ``--api-key-file``(既定 ``materials_project.key``)、続いて環境変数 ``MP_API_KEY``、pymatgen 設定ファイル(``~/.config/.pmgrc.yaml``)の ``PMG_MAPI_KEY`` の順に、``getcif`` と同じ方法で解決されます。

  - ``--symprec`` *PREC*

    取得した構造を書き出す際の対称性の許容誤差(symprec、既定 ``0.1``、Materials Project に準拠)。``--symprec 0`` で対称性の精密化を無効化します。``--mp-id`` 指定時のみ有効です。

  - ``--api-key-file`` *FILE*

    Materials Project の API キーを格納したファイル(既定 ``materials_project.key``)。空行でも ``#`` で始まる行でもない最初の行が使われます。ファイル名は自由です。既定のファイルは存在しなくてもよく (既定の名前を明示的に指定した場合も同様)、その場合は環境変数または pymatgen の設定からキーを取得します。それ以外のファイルを明示的に指定して存在しない場合はエラーで停止します。``--mp-id`` 指定時のみ有効です。

  .. note::

     ``--mp-id`` は、取得した構造を一時 CIF に書き出して読み直すことで「``getcif`` のあと ``cif2x``」の流れを再現します。Materials Project の最終構造をそのまま使用します(標準セル〔慣用セル〕への変換はしません)。CIF を経由するため、磁気モーメントなどのサイト特性は引き継がれず、無秩序(部分占有)構造は Quantum ESPRESSO 生成で拒否されます。これらは2段階の流れと同じ制限です。

  - ``-h``, ``--help``

    ヘルプを表示します。

  - ``--version``

    バージョン情報を表示します。


.. _sec-cif2x-pp-cutoff:

cif2x-pp-cutoff
----------------------------------------------------------------

  擬ポテンシャルファイルからカットオフのインデックスファイルを作成する

書式:

  .. code-block:: bash

    cif2x-pp-cutoff [-o output_csv] [--use-suggested] [-f list_file] [pp_file ...]
    cif2x-pp-cutoff -h

説明:

  UPF 形式 (バージョン 1 および 2) の擬ポテンシャルファイルを読み込み、ファイルに記載された推奨カットオフ値を CSV 形式の表として出力します。先頭行はヘッダ ``pseudofile,ecutwfc,ecutrho`` です。この表は、Quantum ESPRESSO 向け入力パラメータファイルの ``optional`` セクションの ``cutoff_file`` に指定するインデックスファイルです (:ref:`sec-cif2x-qe-parameters` を参照)。これを指定しておくと、cif2x は実行のたびに擬ポテンシャルファイルを開く必要がなくなります。

  各ファイルについて、まずヘッダ (``PP_HEADER`` の ``wfc_cutoff`` / ``rho_cutoff`` 属性、UPF バージョン 1 では "Suggested cutoff for wfc and rho" の行) を見て、ヘッダにない値は ``PP_INFO`` の "Suggested minimum cutoff" 行から補います。これは cif2x 自身が擬ポテンシャルファイルに対して行う参照と同じです。ファイル中の値 ``0`` は「指定なし」として扱います。 ``pseudofile`` 列にはディレクトリを含まないファイル名が入ります。cif2x はこの名前で表を参照します。

  ``ecutwfc`` が得られないファイルは、警告を出して表から除きます。推奨カットオフを持たない擬ポテンシャルファイルは多く (ノルム保存型の ONCV など)、その場合は行を手で記述する必要があります。 ``ecutrho`` だけが得られない場合はセルを空欄にします。このとき cif2x は ``ecutrho`` を出力せず、 ``pw.x`` のデフォルトに任せます。

  以下のオプションを受け付けます。

  - ``pp_file`` ...

    擬ポテンシャルファイルを指定します。

  - ``-f`` *list_file*, ``--filelist`` *list_file*

    擬ポテンシャルファイルの名前を *list_file* から 1 行に 1 つずつ読み込みます。 ``-`` を指定すると標準入力から読み込みます。引数に指定したファイルは、リストのファイルの後に処理されます。

  - ``-o`` *output_csv*, ``--output`` *output_csv*

    表を *output_csv* に書き出します。指定しない場合、または ``-`` を指定した場合は標準出力に書き出します。

  - ``--use-suggested``

    ヘッダの値を使わず、 ``PP_INFO`` の "Suggested minimum cutoff" 行だけを使います。

  - ``-h``, ``--help``

    ヘルプを表示します。

  例えば、 ``pseudo/`` にあるすべての擬ポテンシャルファイルのインデックスは次のように作成します。

  .. code-block:: bash

    $ cif2x-pp-cutoff -o cutoff.csv pseudo/*.UPF


.. _sec-cif2x-sqs:

cif2x-sqs
----------------------------------------------------------------

  不規則構造から Special Quasirandom Structure を作成する

書式:

  .. code-block:: bash

    cif2x-sqs -n N [-o output_cif] [--method METHOD] [--seed N] [--max-steps N] [--search-time MIN] [options] structure_file
    cif2x-sqs -h
    cif2x-sqs --version

説明:

  合金や混晶のように部分占有 (不規則) サイトを持つ構造データを読み込み、Special Quasirandom Structure (SQS) を出力します。SQS は規則配置のスーパーセルで、近くのサイトの間の相関がランダムな占有の場合に近くなるように原子を配置したものです。結果は CIF ファイルで、cif2x はほかの構造データと同じように読み込めます。これを使うと、規則構造を必要とする Quantum ESPRESSO、VASP、OpenMX の入力ファイルを生成できます (:ref:`sec-cif2x-concepts` を参照)。

  探索には Alloy Theoretic Automated Toolkit (ATAT) の ``mcsqs`` を使います。ATAT は cif2x と一緒にはインストールされません。別途インストールし、プログラムのあるディレクトリを ``PATH`` に加えてください。 ``mcsqs`` 、 ``corrdump`` 、 ``getclus`` を使います。

  ``--method icet`` または ``--method icet-enum`` を指定すると、代わりに Python パッケージの icet で探索します。この場合、ATAT は必要ありません。icet は cif2x のオプションの依存パッケージで、cif2x のソースのディレクトリで ``python3 -m pip install ".[icet]"`` を実行するか、 ``python3 -m pip install icet`` でインストールします。icet はソースコードで配布されていて、インストールのときにコンパイルされるので、C++ コンパイラが必要です。

  ``mcsqs`` はモンテカルロ法で探索します。探索は、すべての相関がランダムな占有の場合と一致する構造が見つかったとき、 ``--max-steps`` のステップ数に達したとき、または ``--search-time`` の制限時間になったときに終わります。あとの 2 つの場合は、それまでに見つかった最良の構造を出力します。一般に、実行のたびに違う構造が得られます。同じ構造がもう一度得られるのは、 ``--seed`` と ``--max-steps`` の両方を指定し、同じ ATAT を使った場合だけです。構造は 1 度作って CIF ファイルを保存し、比較する計算のすべてにそのファイルを使ってください。

  ``icet`` は、焼きなまし法で ``--max-steps`` のステップ数だけ探索します。時間の制限はありません。 ``--seed`` を指定すると、同じ構造がもう一度得られます。 ``icet-enum`` は、 ``-n`` で指定した大きさのすべてのスーパーセルについて、すべての配置を調べて最良のものを採用するので、いつも同じ構造が得られます。列挙は小さなセル向けです。16 原子では 1 秒もかかりませんが、大きさとともに時間が急に増えます。

  終了時に、CIF ファイルの名前、原子数、組成と、 ``mcsqs`` の目的関数の値 (小さいほどランダムな占有に近い) または ``perfect match`` を、標準出力に 1 行で表示します。icet の場合は icet の目的関数の値を表示し、そのあとに ``(icet)`` と付けます。目的関数の定義は 2 つのプログラムで違うので、値を互いに比べることはできません。CIF ファイルでは、原子は元素ごとにまとめて並びます。

  次の点に注意してください。

  - 空孔 (占有率の合計が 1 に満たないサイト) には対応していません。

  - 構造データの磁気モーメントは引き継がれません。酸化数は、 ``mcsqs`` では保たれます。icet では、酸化数つきの元素を持つ構造データには対応していません。

  - ``-n`` に指定した大きさで、各元素の原子数が整数になる必要があります。例えば 2 つの元素が半分ずつ占めるサイトでは、セルの数を偶数にします。

  - icet では、同じ元素の組が占めるサイトの全体が 1 つの副格子になり、副格子ごとに 1 つの組成を持ちます。このため、同じ元素の組で占有率が違うサイトには対応していません。その場合は ``mcsqs`` を使ってください。

  - AkaiKKR では、部分占有サイトを持つ構造データをそのまま使えます (コヒーレントポテンシャル近似)。SQS は必要ありません。

  以下のオプションを受け付けます。

  - ``structure_file``

    部分占有サイトを持つ構造データを指定します。CIF 形式のほか、pymatgen が対応している形式を使えます。

  - ``-n`` *N*, ``--scaling`` *N*

    SQS の大きさを指定します。必須です。整数を 1 つ指定すると (``-n 8``)、SQS は構造データのセルをその個数だけ含み、スーパーセルの形は探索の中で選ばれます。整数を 3 つ指定すると (``-n 2x2x2``)、セルを a、b、c 軸の方向にその回数だけ繰り返し、形は固定されます。この形式は ``icet-enum`` では使えません。

  - ``-o`` *output_cif*, ``--output`` *output_cif*

    SQS を *output_cif* に書き出します。デフォルトは ``sqs.cif`` です。

  - ``--method`` *METHOD*

    探索を行うプログラムを指定します。 ``mcsqs`` (デフォルト)、 ``icet`` (icet の焼きなまし法)、 ``icet-enum`` (icet による列挙) のいずれかです。

  - ``--seed`` *N*

    乱数の種を指定します。指定しない場合は、時計から種を取ります。 ``icet-enum`` では使えません。

  - ``--max-steps`` *N*

    モンテカルロ法の *N* ステップで探索を止めます。 ``icet`` でのデフォルトは、スーパーセルの形 1 つにつき 3000 ステップです。 ``icet-enum`` では使えません。

  - ``--search-time`` *MIN*

    *MIN* 分で探索を止めます (``mcsqs`` のみ)。デフォルトは 1 分です。 ``--max-steps`` を指定した場合は、このオプションも指定しない限り、時間の制限はありません。

  - ``--instances`` *N*

    *N* 個の探索を別々のプロセスで並行して実行し、その結果のうち最良のものを採用します (``mcsqs`` のみ)。 ``--seed`` を指定した場合、各探索は *seed* 、 *seed* + 1 、… を種に使います。デフォルトは 1 です。

  - ``--clusters`` *SIZE:SHELL,...*

    相関を合わせるクラスターを、点の数ごとの範囲で指定します。デフォルトの ``2:3,3:2,4:1`` では、ペアをシェル 3 まで、3 点のクラスターをシェル 2 まで、4 点のクラスターをシェル 1 まで取ります。あるサイトのシェル *n* は、部分占有サイトが作る格子の上で、最近接のサイトへの移動を *n* 回行って届くサイトの集まりです。クラスターは、そのシェルの中で最も長い距離までを取ります。この距離は ``-v`` で表示されます。

  - ``--use-primitive``

    探索の前に、構造データを基本単位胞に変換します。このとき、 ``-n`` のセルの数は基本単位胞の数になります。

  - ``--tolerance`` *TOL*

    ``--use-primitive`` で使う許容誤差を指定します。デフォルトは 0.01 です。

  - ``--temperature`` *T*, ``--wr`` *WR*, ``--wn`` *WN*, ``--wd`` *WD*, ``--match-tol`` *TOL*

    ``mcsqs`` のオプション ``-T`` 、 ``-wr`` 、 ``-wn`` 、 ``-wd`` 、 ``-tol`` として渡します (モンテカルロ法の温度、目的関数の重み、相関の一致を判定する許容誤差)。デフォルトは順に 1、1、1、0.5、0.001 です。icet では、 ``--wr`` と ``--match-tol`` を ``optimality_weight`` と ``tol`` として渡します (デフォルトは 1 と 0.00001)。ほかの 3 つは使えません。

  - ``--reduction`` *ALGO*

    SQS のセルに適用する格子の簡約を指定します。 ``LLL`` (デフォルト)、 ``niggli`` 、 ``none`` のいずれかです。

  - ``--workdir`` *DIR*

    (``mcsqs`` のみ) ``mcsqs`` を *DIR* で実行し、そのファイル (``rndstr.in`` 、 ``clusters.out`` 、 ``bestsqs.out`` 、 ``bestcorr.out`` とログ) を残します。新しいディレクトリか、空のディレクトリを指定してください。指定しない場合は一時ディレクトリを使い、終了後に削除します。

  - ``-v``, ``--verbose``, ``-q``, ``--quiet``

    cif2x と同じく、実行時の出力を冗長にする、または抑えます。

  - ``-h``, ``--help``

    ヘルプを表示します。

  - ``--version``

    バージョン情報を表示します。

  例えば、1 つのサイトを Rh と Pt が半分ずつ占める ``sample/cif2x/qe/FeRh05Pt05`` の構造データから、8 セル (16 原子) の SQS を作成して cif2x に渡すには、次のようにします。

  .. code-block:: bash

    $ cif2x-sqs -n 8 --seed 1 --max-steps 100000 -o FeRhPt_sqs.cif FeRh0.5Pt0.5.cif
    FeRhPt_sqs.cif: 16 atoms (Fe8 Pt4 Rh4), objective function -4.780762
    $ cif2x -t qe input.yaml FeRhPt_sqs.cif

  icet を使う場合、同じ大きさの SQS は、列挙によって次のように得られます。

  .. code-block:: bash

    $ cif2x-sqs --method icet-enum -n 8 -o FeRhPt_sqs.cif FeRh0.5Pt0.5.cif
    FeRhPt_sqs.cif: 16 atoms (Fe8 Pt4 Rh4), objective function -1.271046 (icet)
