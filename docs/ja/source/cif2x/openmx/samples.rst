.. _sec-cif2x-openmx-samples:

サンプル
================================================================

OpenMX ターゲットのサンプルは、リポジトリの ``sample/cif2x/openmx/`` にあります。サンプルごとにディレクトリがあり、入力パラメータファイル ``input.yaml`` 、テンプレート ``template.in`` 、構造データ、および生成結果の参照用ファイル ``test.dat_ref`` が入っています。

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - サンプル
     - 内容
   * - ``NaCl``
     - CIF ファイルの結晶構造。テンプレートと ``content`` を組み合わせる例 (:ref:`sec-cif2x-openmx-tutorial`)
   * - ``Co3SnS2`` 、 ``Nd2Fe14B``
     - CIF ファイルの結晶構造。擬ポテンシャルが 2 種類ある元素 (Co、Fe) を含み、指定がないので hard 版が使われる例。結晶向けのテンプレートを使い、k 点を ``content`` で与える
   * - ``Glycine`` 、 ``Methane`` 、 ``Pt63``
     - 分子やクラスターを立方体のセルに置いた CIF ファイル。セルの一辺は ``Glycine`` と ``Methane`` が 10 angstrom、 ``Pt63`` が 18 angstrom
   * - ``Glycine_xyz`` 、 ``Methane_xyz`` 、 ``Pt63_xyz``
     - XYZ 形式の分子やクラスターの構造データ。 ``cell_shape: auto`` を指定し、 ``Atoms.UnitVectors`` を出力しない例
   * - ``FeRh05Pt05``
     - 部分占有 (不規則) サイトを持つ構造データ。OpenMX ターゲットでは生成できず、エラーで停止する例。 ``cif2x-sqs`` で規則構造を作成できる (:ref:`sec-cif2x-sqs`)

サンプルを実行するには、そのディレクトリで cif2x を実行します。

.. code-block:: bash

    $ cd sample/cif2x/openmx/Methane_xyz
    $ cif2x -t OpenMX input.yaml Methane.xyz

入力ファイル ``test.dat`` が、実行したディレクトリに書き出されます。 ``test.dat_ref`` と比べると、生成結果を確かめられます。

サンプルを使うときは、次の点に注意してください。

- ``optional`` セクションの ``data_path`` は、計算を実行する環境の ``DFT_DATA19`` ディレクトリの場所に合わせて書き換えます。
- ``NaCl`` 、 ``Co3SnS2`` 、 ``Nd2Fe14B`` 以外のサンプルは、同じテンプレートを使っています。このテンプレートの計算条件は小さな分子向けで、 ``scf.EigenvalueSolver`` が ``cluster`` 、 ``scf.Kgrid`` が ``1 1 1`` です。結晶の計算に使う場合は、これらを変更してください。
- ``Pt63`` と ``Pt63_xyz`` は金属のクラスターで、分子向けの条件のままでは SCF が収束しません。 ``input.yaml`` の ``content`` で、電子温度、SCF の回数の上限、混合のパラメータを与えています。値は、OpenMX に付属する Pt63 の入力例のものです。
- ``Co3SnS2`` と ``Nd2Fe14B`` は、結晶向けのテンプレート (``scf.EigenvalueSolver`` が ``band``) を使い、 ``scf.Kgrid`` を ``input.yaml`` の ``content`` で与えています。どちらも構造データが磁気モーメントを持たないので、スピン分極なしの入力になります。 ``Nd2Fe14B`` は SCF の収束に 250 回ほどかかるので、 ``content`` で ``scf.maxIter`` を 300 にしています (OpenMX 4.0 では、128 プロセスで約 50 分かかりました)。
- テンプレートのキーワードの値は、cif2x の使い方を示すためのものです。実際の計算では、対象に合わせて計算条件を決めてください。
