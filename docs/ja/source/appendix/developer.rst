.. _sec-developer:

拡張ガイド
==========

Quantum ESPRESSO の mode を追加する
----------------------------------------------------------------

Quantum ESPRESSO の計算モードへの対応を追加するには、 ``src/cif2x/qe/calc_mode.py`` の ``create_modeproc()`` 関数に mode と変換クラスの対応付けを記述します。

.. code-block:: python

  def create_modeproc(mode, qe):
      if mode in ["scf", "nscf", "relax", "vc-relax", "bands"]:
          modeproc = QEmode_pw(qe)
      else:
          modeproc = QEmode_generic(qe)
      return modeproc
	

modeごとの変換機能は ``QEmode_base`` の派生クラスとしてまとめられています。
このクラスは
``update_namelist()`` で namelist ブロックの更新と、
``update_cards()`` で cards ブロックのデータ生成を行います。
現在は pw.x の scf、nscf、relax、vc-relax、bands に対応する ``QEmode_pw`` クラスと、変換せずそのまま出力する ``QEmode_generic`` クラスが用意されています。

.. code-block:: python

  class QEmode_base:
      def __init__(self, qe):
      def update_namelist(self, content):
      def update_cards(self, content):


namelist については、空欄の値を結晶構造データ等から生成して代入するほか、格子パラメータなど Structure から決まる値や、他のパラメータとの整合性をとる必要のある値を強制的にセットする場合があります。処理内容はモードごとに個別に対応します。

cards ブロックについては、card の種類ごとに関数を用意し、card名と関数の対応付けを ``card_table`` 変数に列挙します。
基底クラスの ``update_cards()`` では、card名から対応する関数を取得して実行し、card の情報を更新します。もちろん、全く独自に ``update_cards()`` 関数を作成することもできます。

.. code-block:: python

    self.card_table = {
        'CELL_PARAMETERS': generate_cell_parameters,
        'ATOMIC_SPECIES': generate_atomic_species,
        'ATOMIC_POSITIONS': generate_atomic_positions,
        'K_POINTS': generate_k_points,
    }

cardごとの関数は ``src/cif2x/qe/cards.py`` にまとめられており、関数名は ``generate_{card名}`` としています。この関数は card ブロックのパラメータを引数に取り、card名、option、dataフィールドからなる辞書データを返します。

getcif のパラメータの一覧を更新する
----------------------------------------------------------------

getcif が受け付ける検索条件と出力項目は、 ``src/getcif/main.py`` の ``QueryMaterialsProject`` クラスに、 ``query_table`` (検索条件のキーワードと型) と ``available_fields`` (出力項目) として定義されています。 ``getcif -h`` はこの内容を表示します。ユーザーガイドの :ref:`sec-getcif-params` には、同じ一覧を説明つきで載せています。一覧の出典は mp-api のソースコードです。

一覧は次のように保守します。

- **ユーザーガイドと getcif の一致**: ``tests/test_getcif_tables.py`` が、ユーザーガイド (日本語と英語) の表と ``query_table`` 、 ``available_fields`` が一致することを確かめます。一致しない場合、テストは失敗します。一覧を変更するときは、 ``src/getcif/main.py`` と、両方の言語のユーザーガイドを一緒に修正してください。
- **mp-api との差**: 同じテストが、インストールされている mp-api の ``materials.summary.search`` のパラメータおよび返されるデータの項目と、getcif の一覧を比べます。差があってもテストは失敗せず、警告として表示されます。getcif は検索条件の値を型ごとに変換するので、mp-api に項目が増えても、そのままでは使えないためです。
- **リリース前の確認**: リリースの前に、次のように差を確認し、取り込むかどうかを決めます。環境変数 ``GETCIF_STRICT_MP_API`` を設定すると、差がある場合にテストが失敗し、内容が表示されます。

  .. code-block:: bash

    $ GETCIF_STRICT_MP_API=1 python3 -m pytest tests/test_getcif_tables.py

検索条件を追加するときは、 ``query_table`` に型を追加するだけでなく、その型の値を変換する処理が ``_find_properties()`` にあることを確かめてください。一覧が準拠する mp-api のバージョンは ``table_version`` に記録してあり、 ``getcif -h`` とユーザーガイドの表の説明にも同じバージョンを記しています。一覧を更新したら、これらも合わせて更新します (ユーザーガイドの記載はテストが確かめます)。

ディレクトリ構成
----------------

::

   .
   |-- CHANGELOG.md
   |-- LICENSE
   |-- README.md
   |-- pyproject.toml
   |-- docs/
   |   |-- en/
   |   |-- ja/
   |   |-- tutorial/
   |-- sample/
   |   |-- cif2x/
   |   |-- getcif/
   |-- src/
   |   |-- cif2x/
   |   |   |-- __init__.py
   |   |   |-- main.py
   |   |   |-- input_validator.py
   |   |   |-- cif2struct.py
   |   |   |-- mp_source.py
   |   |   |-- utils.py
   |   |   |-- pp_cutoff.py
   |   |   |-- sqs.py
   |   |   |-- struct2qe.py
   |   |   |-- qe/
   |   |   |   |-- __init__.py
   |   |   |   |-- calc_mode.py
   |   |   |   |-- cards.py
   |   |   |   |-- content.py
   |   |   |   |-- qeutil.py
   |   |   |   |-- tools.py
   |   |   |   |-- upf.py
   |   |   |-- struct2vasp.py
   |   |   |-- struct2openmx.py
   |   |   |-- openmx/
   |   |   |   |-- vps_table.py
   |   |   |-- struct2akaikkr.py
   |   |   |-- akaikkr/
   |   |   |   |-- cif2kkr.py
   |   |   |   |-- make_input.py
   |   |   |   |-- read_input.py
   |   |   |-- struct2respack.py
   |   |-- getcif/
   |       |-- __init__.py
   |       |-- main.py
   |       |-- mp.py
   |-- tests/
