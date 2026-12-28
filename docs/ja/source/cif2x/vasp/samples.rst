.. _sec-cif2x-vasp-samples:

サンプル
================================================================

VASP ターゲットのサンプルは、リポジトリの ``sample/cif2x/vasp/`` にあります。サンプルごとにディレクトリがあり、入力パラメータファイル ``input.yaml`` 、構造データ、および生成結果の参照用ファイル (``default_ref`` ディレクトリ) が入っています。

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - サンプル
     - 内容
   * - ``NaCl``
     - CIF ファイルの結晶構造。テンプレートの ``INCAR`` と ``content`` を組み合わせる例 (:ref:`sec-cif2x-vasp-tutorial`)
   * - ``NiO``
     - 磁性構造データ (mCIF ファイル)。構造データのモーメントから ``MAGMOM`` と ``ISPIN`` が決まる例
   * - ``Co3SnS2`` 、 ``GaAs`` 、 ``Nd2Fe14B``
     - CIF ファイルの結晶構造。テンプレートを使わず、 ``content`` だけから ``INCAR`` を生成する例。k 点のメッシュとスメアリングを ``content`` で与える
   * - ``Glycine`` 、 ``Methane`` 、 ``Pt63``
     - 分子やクラスターを立方体のセルに置いた CIF ファイル。セルの一辺は ``Glycine`` と ``Methane`` が 10 angstrom、 ``Pt63`` が 20 angstrom
   * - ``Glycine_xyz`` 、 ``Methane_xyz`` 、 ``Pt63_xyz``
     - XYZ 形式の分子やクラスターの構造データ。 ``structure`` セクションの ``cell_shape`` でセルの大きさを指定する例
   * - ``FeRh05Pt05``
     - 部分占有 (不規則) サイトを持つ構造データ。VASP ターゲットでは生成できず、エラーで停止する例。 ``cif2x-sqs`` で規則構造を作成できる (:ref:`sec-cif2x-sqs`)

サンプルを実行するには、そのディレクトリで cif2x を実行します。

.. code-block:: bash

    $ cd sample/cif2x/vasp/GaAs
    $ cif2x -t VASP input.yaml GaAs_cod.cif

入力ファイルは ``default`` ディレクトリに書き出されます。 ``default_ref`` のファイルと比べると、生成結果を確かめられます。値の表記 (``600`` と ``600.0`` 、 ``accurate`` と ``Accurate`` など) や小数の末尾の桁は、pymatgen のバージョンによって異なることがあります。

サンプルを使うときは、次の点に注意してください。

- どのサンプルも ``content.potcar`` に ``skip: true`` を指定してあり、 ``POTCAR`` は生成されません。 ``POTCAR`` を生成するには、この指定を削除し、 ``optional`` セクションの ``pseudo_dir`` などを POTCAR ファイルの場所に合わせて書き換えます (:ref:`sec-cif2x-vasp-tutorial-potcar`)。
- ``INCAR`` のタグや k 点メッシュの値は、cif2x の使い方を示すためのものです。実際の計算では、対象に合わせて計算条件を決めてください。
- ``Co3SnS2`` と ``Nd2Fe14B`` は、構造データが磁気モーメントを持たないので、スピン分極なしの入力になります。 ``Nd2Fe14B`` は、この条件では電子状態の計算が VASP の既定の上限 (60 ステップ) までに収束しません。入力を生成する例として置いています。
