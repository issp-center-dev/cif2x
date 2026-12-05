.. _sec-cif2x-openmx-tutorial:

チュートリアル
================================================================

NaCl を例に、OpenMX の入力ファイルを生成する手順を説明します。使用するファイルは ``sample/cif2x/openmx/NaCl`` にあります。

OpenMX ターゲットでは、1 つのタスクから 1 つの入力ファイルが生成されます。その内容は次のように決まります。

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - 入力ファイルの内容
     - 出どころ
   * - 計算条件のキーワード
     - テンプレートと、入力パラメータファイルの ``content``
   * - 元素種の定義 (擬原子軌道と擬ポテンシャル)
     - cif2x に組み込まれた表。タスクの ``precision`` で基底を選びます
   * - 原子の位置とセル
     - 結晶構造データ
   * - ``DATA.PATH``
     - ``optional`` セクションの ``data_path``

準備
----------------------------------------------------------------

次のものを用意します。

- **結晶構造データ**: この例では ``NaCl.cif`` です。
- **入力パラメータファイル**: この例では ``input.yaml`` です。
- **テンプレート** (省略可): 計算条件を書いた OpenMX の入力ファイルです。この例では ``template.in`` です。

擬原子軌道と擬ポテンシャルのファイル (OpenMX の ``DFT_DATA19`` ディレクトリ) は、入力ファイルの生成には必要ありません。cif2x はこれらのファイルを読まず、使用する擬原子軌道と擬ポテンシャルの名前だけを入力ファイルに書き込みます。ファイルは、計算を実行するときに OpenMX が ``DATA.PATH`` のディレクトリから読み込みます。

入力パラメータファイル
----------------------------------------------------------------

.. literalinclude:: ../../../../../sample/cif2x/openmx/NaCl/input.yaml
   :language: yaml

``structure`` セクションには、結晶構造データの扱い方を書きます。この例では何も指定していないので、 ``NaCl.cif`` に書かれたセル (原子 8 個の慣用セル) がそのまま使われます。

``optional`` セクションの ``data_path`` には、擬原子軌道と擬ポテンシャルのファイルを置いたディレクトリを書きます。この値は、入力ファイルの ``DATA.PATH`` にそのまま書き出されます。計算を実行する環境に合わせて書き換えてください。

``tasks`` セクションには、生成する入力ファイルの内容を書きます。

- ``output_file``: 出力するファイルの名前です。
- ``template``: テンプレートのファイルです。
- ``precision``: 擬原子軌道の基底の大きさを ``quick`` 、 ``standard`` 、 ``precise`` から選びます。 ``content`` の中ではなく、 ``output_file`` と同じ階層に書きます。
- ``content``: OpenMX のキーワードと値です。テンプレートに同じキーワードがあれば、ここに書いた値が優先されます。キーワードの大文字と小文字は区別しません。値をリストで書くと、空白で区切って 1 行に出力されます。

テンプレート
----------------------------------------------------------------

``template`` に指定したファイル ``template.in`` は、次のとおりです。

.. literalinclude:: ../../../../../sample/cif2x/openmx/NaCl/template.in
   :language: text

テンプレートは OpenMX の入力ファイルの書式で書きます。 ``#`` から行末まではコメントとして読み飛ばされます。計算条件のうち、物質や計算ごとに変えない部分をテンプレートに書いておき、変える部分を ``content`` で上書きする使い方ができます。この例では ``scf.energycutoff`` と ``scf.Kgrid`` を ``content`` で上書きしています。元素種や原子の位置は cif2x が結晶構造データから生成するので、テンプレートに書く必要はありません。

入力ファイルを生成する
----------------------------------------------------------------

入力パラメータファイルと結晶構造データを指定して cif2x を実行します。

.. code-block:: bash

    $ cd sample/cif2x/openmx/NaCl
    $ cif2x -t OpenMX input.yaml NaCl.cif

``output_file`` に指定した ``test.dat`` が、実行したディレクトリに書き出されます。別のディレクトリに出力するには、タスクに ``output_dir`` を指定します。生成されるファイルは次のようになります。

.. literalinclude:: ../../../../../sample/cif2x/openmx/NaCl/test.dat_ref
   :language: text

このファイルは次のように組み立てられています。

- テンプレートのキーワードが、テンプレートに書かれた順に出力されます。 ``scf.energycutoff`` と ``scf.Kgrid`` は ``content`` の値に置き換わっています。テンプレートのコメントは出力されません。
- 小数は小数点以下 6 桁の表記になります (``300.0`` は ``300.000000`` 、 ``1.0e-6`` は ``1.000000e-06``)。整数と文字列はそのまま出力されます。
- ``DATA.PATH`` は ``optional`` セクションの ``data_path`` 、 ``System.Name`` は ``content`` の指定です。
- ``Species.Number`` と ``Definition.of.Atomic.Species`` には、構造に含まれる元素と、その擬原子軌道、擬ポテンシャルの名前が書かれます。
- ``Atoms.Number`` と ``Atoms.SpeciesAndCoordinates`` には、原子の位置がデカルト座標 (angstrom 単位) で書かれます。各行の末尾の 2 つの数は up スピンと down スピンの電子数の初期値で、擬ポテンシャルの価電子数を半分ずつに分けた値です。
- ``Atoms.UnitVectors`` には、セルの格子ベクトルが書かれます。

ファイルを書き出さずに内容だけを確かめるには ``--dry-run`` を付けます。

.. code-block:: bash

    $ cif2x -t OpenMX --dry-run input.yaml NaCl.cif

基底の大きさを選ぶ
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

擬原子軌道の基底は、タスクの ``precision`` で選びます。cif2x には、OpenMX のマニュアルが元素ごとに推奨する 3 段階の基底が組み込まれています。NaCl の場合、 ``Definition.of.Atomic.Species`` に書かれる基底は次のようになります。

.. list-table::
   :header-rows: 1
   :widths: 25 35 40

   * - ``precision``
     - Na
     - Cl
   * - ``quick``
     - ``Na9.0-s3p2``
     - ``Cl7.0-s2p2d1``
   * - ``standard``
     - ``Na9.0-s3p2d1``
     - ``Cl7.0-s2p2d1f1``
   * - ``precise``
     - ``Na9.0-s3p2d2``
     - ``Cl7.0-s3p2d2f1``

``precision`` を指定しない場合は ``quick`` が使われます。

分子の構造データを使う
----------------------------------------------------------------

XYZ 形式などの分子の構造データを与える場合は、 ``structure`` セクションに ``cell_shape`` を指定します。 ``sample/cif2x/openmx/Methane_xyz`` は、メタン分子の例です。

.. literalinclude:: ../../../../../sample/cif2x/openmx/Methane_xyz/input.yaml
   :language: yaml

.. code-block:: bash

    $ cd sample/cif2x/openmx/Methane_xyz
    $ cif2x -t OpenMX input.yaml Methane.xyz

``cell_shape: auto`` を指定すると、生成される入力ファイルに ``Atoms.UnitVectors`` は書かれず、セルの決定は OpenMX に任されます。元素種と原子の位置の部分は次のようになります。

.. code-block:: text

    Species.Number                 2
    <Definition.of.Atomic.Species
    H  H7.0-s2p2d1  H_PBE19
    C  C6.0-s3p2d2  C_PBE19
    Definition.of.Atomic.Species>
    Atoms.Number                   5
    Atoms.SpeciesAndCoordinates.Unit Ang
    <Atoms.SpeciesAndCoordinates
    1  H  -0.889980  -0.629310  0.000000  0.500000  0.500000
    2  H  0.000000  0.629310  -0.889980  0.500000  0.500000
    3  H  0.000000  0.629310  0.889980  0.500000  0.500000
    4  H  0.889980  -0.629310  0.000000  0.500000  0.500000
    5  C  0.000000  0.000000  0.000000  2.000000  2.000000
    Atoms.SpeciesAndCoordinates>

原子は元素ごとにまとめて並べられるので、構造データのファイルに書かれた順とは異なることがあります (この例のファイルでは C が先頭です)。

セルの大きさを自分で決める場合は、 ``cell_shape`` に一辺の長さ、または 3 辺の長さのリストを angstrom 単位で指定します。この場合は、その大きさのセルが ``Atoms.UnitVectors`` に書かれます。

.. code-block:: yaml

    structure:
      cell_shape: 12

なお、分子の計算では、テンプレートの計算条件も分子向けにします。このサンプルのテンプレートでは、 ``scf.EigenvalueSolver`` を ``cluster`` にしています。

次に読むところ
----------------------------------------------------------------

- 指定できるパラメータの一覧: :ref:`sec-cif2x-openmx-parameters`
- cif2x が決める項目のまとめ: :ref:`sec-cif2x-openmx-generated`
- カットオフなどを変えた入力をまとめて生成する方法: :ref:`sec-cif2x-sweep`
- エラーメッセージの意味と対処: :ref:`sec-troubleshooting`
