.. _sec-cif2x-respack-samples:

サンプル
================================================================

``respack`` ターゲットのサンプルは、リポジトリの ``sample/cif2x/respack/`` にあります。

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - サンプル
     - 内容
   * - ``SrVO3``
     - SrVO\ :sub:`3` の RESPACK ワークフロー。 ``scf`` と ``respack`` の 2 つのタスクから、Quantum ESPRESSO の入力と RESPACK の入力を生成する例。Wannier 関数の初期推定を ``content`` の ``initial_guess`` で与える

``SrVO3`` のディレクトリには、次のファイルが入っています。

- ``input.yaml``: 入力パラメータファイル
- ``SrVO3.cif``: 結晶構造データ
- ``respack.in_tmpl``: RESPACK の入力のテンプレート
- ``pp.csv`` 、 ``cutoff.csv``: 擬ポテンシャルの対応とカットオフのインデックスファイル
- ``README.md``: サンプルの説明

サンプルを実行するには、そのディレクトリで cif2x を実行します。

.. code-block:: bash

    $ cd sample/cif2x/respack/SrVO3
    $ cif2x -t respack input.yaml SrVO3.cif

``scf.in`` と ``input.in`` が、実行したディレクトリに書き出されます。

サンプルを使うときは、次の点に注意してください。

- 擬ポテンシャルのファイルは含まれていません。カットオフは ``cutoff.csv`` から取得するので、擬ポテンシャルのファイルがなくても入力ファイルを生成できます。このとき ``pseudo_dir`` のディレクトリがないという警告が表示されますが、生成は行われます。擬ポテンシャルの入手方法は :ref:`sec-cif2x-respack-tutorial` を参照してください。
- チュートリアル (:ref:`sec-cif2x-respack-tutorial`) で使う ``docs/tutorial/cif2x/respack`` は、このサンプルと同じ物質の例です。チュートリアルの入力パラメータファイルは、タスクごとに ``output_dir`` を指定しており、生成結果のファイルも一緒に置いてあります。
- Wannier 関数の数、エネルギー窓、初期推定の軌道の値は、SrVO\ :sub:`3` の t\ :sub:`2g` 軌道に対するものです。ほかの物質では、対象に合わせて決めてください。
- SrVO\ :sub:`3` は金属なので、 ``scf`` タスクにスメアリングの指定 (``occupations`` 、 ``smearing`` 、 ``degauss``) を入れています。
