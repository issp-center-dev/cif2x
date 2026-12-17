.. _sec-cif2x-tutorial:

チュートリアル
================================================================

第一原理計算入力ファイル生成ツール cif2x を使うには、入力パラメータファイルと結晶構造データおよび擬ポテンシャルファイルを用意した後、プログラム cif2x を実行します。現在は Quantum ESPRESSO, VASP, OpenMX, AkaiKKR の入力ファイル生成と、RESPACK ワークフロー (Quantum ESPRESSO と RESPACK の入力) の生成に対応しています。以下では、 ``docs/tutorial/cif2x`` ディレクトリにある Quantum ESPRESSO 向けサンプルを例にチュートリアルを実施します。

入力パラメータファイルを作成する
----------------------------------------------------------------

入力パラメータファイルには、第一原理計算プログラムに与える入力ファイルの内容を記述します。

以下に入力パラメータファイルのサンプルを記載します。このファイルは YAML形式のテキストファイルで、結晶構造データに対するオプションの指定や、出力する第一原理計算入力ファイルの内容を記述します。仕様の詳細については :ref:`ファイルフォーマット <sec-cif2x-fileformat>` の章を参照してください。

YAMLフォーマットでは、 ``keyword: value`` の辞書形式でパラメータを記述します。 ``value`` には数値や文字列などのスカラー値や、複数の値を ``[ ]`` または箇条書きの形式で列挙するリスト型、または辞書型を入れ子にすることができます。

.. literalinclude:: ../../../../tutorial/cif2x/input.yaml
   :language: yaml


入力パラメータファイルは ``structure``, ``optional``, ``tasks`` のブロックから構成されます。
``structure`` は結晶構造データに関するオプションを指定します。
``optional`` は擬ポテンシャルに関する global な設定などを行います。

``tasks`` は出力する第一原理計算入力ファイルの内容を指定します。一連の計算に対応して複数のファイルを生成できるよう、tasks は配列の値を取ります。
各出力について、計算内容は ``mode`` パラメータで指定します。pw.x の ``scf``, ``nscf``, ``relax``, ``vc-relax``, ``bands`` に対応するほか、それ以外のモードを指定すると内容をそのまま書き出します (一般的な出力)。
ファイルは ``output_dir`` および ``output_file`` で指定するファイルに書き出されます。

出力内容は ``content`` に記載します。
Quantum ESPRESSO の入力ファイルは、 ``&keyword`` で始まる Fortran90 の namelist 形式と、 ``K_POINTS`` などのキーワードで始まり空行で分割される cards と呼ばれるブロックからなります。 ``content`` には namelist と cards を入れ子の辞書形式で指定します。
いくつかの例外を除いて、指定された内容が基本的にはそのまま入力ファイルに書き出されます。値が空欄のキーワードは、結晶構造データなどから求めた値が代入されます。

また、template として入力ファイルの雛形を指定することもできます。 ``template`` に指定したファイルの内容と ``content`` のデータを合わせたものを入力データとして扱います。同じキーワードのデータが存在する場合は ``content`` の指定が優先されます。従って、既存の入力ファイルを元に必要な箇所を入力パラメータファイルで上書きする使い方が可能です。上記の例では次のファイル(``scf.in_tmpl``)を template として取り込み、カットオフと CELL_PARAMETER, ATOMIC_SPECIES, ATOMIC_POSITIONS, K_POINT の箇所を結晶構造等から決めます。 ``ecutwfc`` と ``ecutrho`` が空欄で上書きされていることに留意してください。

.. literalinclude:: ../../../../tutorial/cif2x/scf.in_tmpl
   :language: fortran

	      
第一原理計算入力ファイルを生成する
----------------------------------------------------------------

入力パラメータファイル(input.yaml)と結晶構造データ(Co3SnS2_nosym.cif)を入力として cif2x を実行します。

.. code-block:: bash

  $ cif2x -t QE input.yaml Co3SnS2_nosym.cif

実行にあたり、擬ポテンシャルに関する以下の準備が必要です。

- **擬ポテンシャルファイル (.UPF) の配置**: 計算に用いる Quantum ESPRESSO の擬ポテンシャルファイル (``.UPF`` 形式) を、入力パラメータファイルの ``optional.pseudo_dir`` で指定したディレクトリ (この例では ``./pseudo``) に配置します。擬ポテンシャルファイル自体はリポジトリには含まれていません。この例で使う 3 つのファイル (PSlibrary の PBE、RRKJUS) は、Quantum ESPRESSO の擬ポテンシャルの配布ページから次のようにダウンロードできます。

  .. code-block:: bash

    $ cd pseudo
    $ for f in Co.pbe-spn-rrkjus_psl.0.3.1.UPF Sn.pbe-dn-rrkjus_psl.0.2.UPF S.pbe-n-rrkjus_psl.0.1.UPF; do
    >   curl -LO "https://pseudopotentials.quantum-espresso.org/upf_files/${f}"
    > done
    $ cd ..

  擬ポテンシャルファイルを置かずに実行すると、カットオフを取得できず、 ``cutoff information (ecutwfc) not found`` というエラーで停止します。

- **インデックスファイル (CSV) の配置**: 元素種と擬ポテンシャル名を対応付けるインデックスファイルを ``optional.pp_file`` (この例では ``./pseudo/pp_psl_pbe_rrkjus.csv``) に指定します。このサンプルで用いる PSlibrary (PBE, RRKJUS) 用のインデックスファイルは ``docs/tutorial/cif2x/pseudo/pp_psl_pbe_rrkjus.csv`` として同梱されています。別の擬ポテンシャルライブラリを使う場合は、これにならって作成してください。

なお、 ``optional.pseudo_dir`` は cif2x が ``.UPF`` ファイルを探してカットオフ等の情報を取得するためのディレクトリで、生成される入力ファイル内の Quantum ESPRESSO の ``control.pseudo_dir`` (計算実行時に pw.x が擬ポテンシャルを参照するパス) とは独立です。後者は ``content`` の ``namelist`` で指定し、空欄にしておくと cif2x が ``optional.pseudo_dir`` の値で補完します (この例では ``./pseudo`` が書き込まれます)。

``cif2x`` を実行すると Quantum ESPRESSO用の入力ファイルが生成され出力されます。出力先は入力パラメータファイル内のパラメータで指定するディレクトリ(``output_dir``)およびファイル(``output_file``)です。この例では ``./scf/scf.in`` に SCF計算用の入力ファイルが書き出されます。生成されたファイルの内容は次のようになります。

.. literalinclude:: ../../../../tutorial/cif2x/scf/scf.in
   :language: fortran
   :force:

カットオフ ``ecutwfc``, ``ecutrho`` の値が擬ポテンシャルファイルから取得され、 ``CELL_PARAMETERS``, ``ATOMIC_POSITIONS`` および ``ATOMIC_SPECIES`` の元素種が結晶構造データから決まり、 ``ATOMIC_SPECIES`` の擬ポテンシャルファイル名が ``optional.pp_file`` の対応付けから決まり、 ``K_POINTS`` が ``content.K_POINTS`` の設定(この例では ``grid: [8,8,8]``)から生成されていることが確認できます。

実行時には ``cutoff_file not specified`` と ``overwrite calculation to scf`` という警告が表示されます。前者はカットオフの表 (次項) を指定していないことを、後者はテンプレートに書かれた ``calculation`` をタスクの ``mode`` で置き換えたことを知らせるもので、この例ではどちらも問題ありません。

カットオフの表を作る
----------------------------------------------------------------

擬ポテンシャルファイルを置いたら、cif2x と一緒にインストールされるコマンド ``cif2x-pp-cutoff`` で、擬ポテンシャルごとのカットオフをまとめた CSV ファイルを作っておくことができます。

.. code-block:: bash

  $ cif2x-pp-cutoff -o pseudo/cutoff.csv pseudo/*.UPF

この例の 3 つのファイルからは、次の表ができます。

.. literalinclude:: ../../../../tutorial/cif2x/pseudo/cutoff.csv
   :language: text

このファイルを ``optional`` セクションの ``cutoff_file`` に指定すると、cif2x はカットオフをこの表から取得します。

.. code-block:: yaml

  optional:
    pseudo_dir: ./pseudo
    pp_file: ./pseudo/pp_psl_pbe_rrkjus.csv
    cutoff_file: ./pseudo/cutoff.csv

生成される入力ファイルは、表を指定しない場合と同じです。表があれば擬ポテンシャルファイルを開く必要がないので、擬ポテンシャルファイルを置いていない環境でも入力ファイルを生成できます。 ``cif2x-pp-cutoff`` のオプションは :ref:`sec-cif2x-pp-cutoff` を参照してください。

VASP, OpenMX, AkaiKKR, RESPACK 向けのサンプルは、リポジトリの ``sample/cif2x/`` ディレクトリ以下に用意されています。
