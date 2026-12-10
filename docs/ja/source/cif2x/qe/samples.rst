.. _sec-cif2x-qe-samples:

サンプル
================================================================

Quantum ESPRESSO ターゲットのサンプルは、リポジトリの ``sample/cif2x/qe/`` にあります。サンプルごとにディレクトリがあり、入力パラメータファイル ``input.yaml`` 、構造データ、および生成結果の参照用ファイル (``scf.in_ref`` など) が入っています。チュートリアル (:ref:`sec-cif2x-tutorial`) で使うファイルは、これとは別に ``docs/tutorial/cif2x`` にあります。

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - サンプル
     - 内容
   * - ``NaCl``
     - CIF ファイルの結晶構造。 ``use_ibrav: false`` で、格子を ``CELL_PARAMETERS`` に出力する例
   * - ``NaCl2``
     - ``use_ibrav: true`` で、格子を ``ibrav`` と格子定数で出力する例。 ``scf`` と ``nscf`` の 2 つのタスクを生成します
   * - ``NiO``
     - 磁性構造データ (mCIF ファイル)。 ``nspin`` と ``starting_magnetization`` が生成される例。価電子数は ``pp_file`` の ``zval`` 列で与えています
   * - ``Co3SnS2`` 、 ``GaAs`` 、 ``Nd2Fe14B``
     - CIF ファイルの結晶構造
   * - ``Glycine`` 、 ``Methane`` 、 ``Pt63``
     - 分子やクラスターを一辺 10 angstrom の立方体のセルに置いた CIF ファイル
   * - ``Glycine_xyz`` 、 ``Methane_xyz`` 、 ``Pt63_xyz``
     - XYZ 形式の分子やクラスターの構造データ。 ``structure`` セクションの ``cell_shape`` でセルの大きさを指定する例
   * - ``FeRh05Pt05``
     - 部分占有 (不規則) サイトを持つ構造データ。Quantum ESPRESSO ターゲットでは生成できず、エラーで停止する例

このほかに ``pseudo`` ディレクトリがあり、サンプルが共通に使うインデックスファイルが入っています。 ``pp_psl_pbe_rrkjus.csv`` は元素と擬ポテンシャルの対応 (``pp_file``)、 ``cutoff_psl_pbe_rrkjus.csv`` と ``cutoff_psl_pbe_kjpaw.csv`` は擬ポテンシャルごとのカットオフ (``cutoff_file``) です。

サンプルを実行するには、そのディレクトリで cif2x を実行します。

.. code-block:: bash

    $ cd sample/cif2x/qe/NaCl
    $ cif2x -t QE input.yaml NaCl.cif

入力ファイル ``scf.in`` が、実行したディレクトリに書き出されます。 ``scf.in_ref`` と比べると、生成結果を確かめられます。

サンプルを使うときは、次の点に注意してください。

- 擬ポテンシャルのファイル (UPF ファイル) は含まれていません。サンプルはカットオフを ``cutoff_file`` から取得するので、UPF ファイルがなくても入力ファイルを生成できます。計算を実行するときは、生成された入力ファイルの ``ATOMIC_SPECIES`` に書かれた名前の UPF ファイルを、 ``pseudo_dir`` のディレクトリに置いてください。 サンプルが使っている元素の擬ポテンシャルは、Quantum ESPRESSO の擬ポテンシャルの配布サイトから取得できます (取得の手順は :ref:`sec-cif2x-tutorial` にあります)。 ``pp_psl_pbe_rrkjus.csv`` は対応表の例で、それ以外の元素の行には、配布サイトにない版を指しているものがあります。その場合は、行を手元にある版の名前に書き換えてください。
- namelist の値や k 点メッシュは、cif2x の使い方を示すためのものです。実際の計算では、対象に合わせて計算条件を決めてください。
