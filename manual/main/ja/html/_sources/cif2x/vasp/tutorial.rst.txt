.. _sec-cif2x-vasp-tutorial:

チュートリアル
================================================================

NaCl を例に、VASP の入力ファイル一式を生成する手順を説明します。使用するファイルは ``sample/cif2x/vasp/NaCl`` にあります。

VASP ターゲットでは、1 つのタスクから次の 4 つのファイルが生成されます。

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - ファイル
     - 内容の出どころ
   * - ``INCAR``
     - テンプレートの ``INCAR`` と、入力パラメータファイルの ``content.incar``
   * - ``KPOINTS``
     - 入力パラメータファイルの ``content.kpoints`` 。指定がなければテンプレートの ``KPOINTS``
   * - ``POSCAR``
     - 結晶構造データ
   * - ``POTCAR``
     - 元素ごとの POTCAR ファイル。取得元を ``optional`` セクションで指定します

準備
----------------------------------------------------------------

次のものを用意します。

- **結晶構造データ**: この例では ``NaCl.cif`` です。
- **入力パラメータファイル**: この例では ``input.yaml`` です。
- **テンプレート** (省略可): 計算条件を書いた ``INCAR`` を置いたディレクトリです。この例では ``base_input`` です。
- **POTCAR ファイル**: VASP とともに配布されるもので、cif2x やサンプルには含まれていません。

このサンプルは、POTCAR ファイルがなくても試せるように、 ``POTCAR`` の生成を省く設定になっています。 ``POTCAR`` を含めて生成する方法は :ref:`sec-cif2x-vasp-tutorial-potcar` で説明します。

入力パラメータファイル
----------------------------------------------------------------

.. literalinclude:: ../../../../../sample/cif2x/vasp/NaCl/input.yaml
   :language: yaml

``structure`` セクションには、結晶構造データの扱い方を書きます。この例では何も指定していないので、 ``NaCl.cif`` に書かれたセル (原子 8 個の慣用セル) がそのまま使われます。

``optional`` セクションには、POTCAR ファイルの取得元を書きます。

``tasks`` セクションには、生成する入力ファイルの内容を書きます。VASP では出力のファイル名が決まっているので、出力先はディレクトリ (``output_dir``) で指定します。 ``template_dir`` はテンプレートを置いたディレクトリです。

``content`` には、ファイルごとのブロックを書きます。

- ``incar``: INCAR のタグと値です。テンプレートの ``INCAR`` に同じタグがあれば、ここに書いた値が優先されます。タグ名の大文字と小文字は区別しません。
- ``kpoints``: k 点の指定です。この例では :math:`\Gamma` 点を中心とする :math:`6 \times 6 \times 6` のメッシュです。
- ``potcar``: ``skip: true`` を指定すると ``POTCAR`` を生成しません。

テンプレート
----------------------------------------------------------------

``template_dir`` に指定したディレクトリ ``base_input`` には、次の ``INCAR`` を置いてあります。

.. literalinclude:: ../../../../../sample/cif2x/vasp/NaCl/base_input/INCAR
   :language: text

計算条件のうち、物質や計算ごとに変えない部分をテンプレートに書いておき、変える部分を ``content`` で上書きする使い方ができます。この例では ``ENCUT`` と ``PREC`` を ``content.incar`` で上書きしています。テンプレートを使わず、すべてのタグを ``content.incar`` に書いても構いません。

入力ファイルを生成する
----------------------------------------------------------------

入力パラメータファイルと結晶構造データを指定して cif2x を実行します。

.. code-block:: bash

    $ cd sample/cif2x/vasp/NaCl
    $ cif2x -t VASP input.yaml NaCl.cif

``output_dir`` に指定したディレクトリ ``default`` に、 ``INCAR`` 、 ``KPOINTS`` 、 ``POSCAR`` が書き出されます。

``INCAR`` は次のようになります。

.. literalinclude:: ../../../../../sample/cif2x/vasp/NaCl/default_ref/INCAR
   :language: text

テンプレートの内容に ``content.incar`` の指定が重ねられ、 ``ENCUT`` と ``PREC`` が置き換わっています。出力は pymatgen の書式になるので、テンプレートとは見た目が変わります。タグはアルファベット順に並び、論理値は ``True`` / ``False`` と書かれます。 ``600`` が ``600.0`` になるなど、値の表記も変わることがあります。テンプレートに書いたコメントは出力されません。

``KPOINTS`` は ``content.kpoints`` の指定から生成されます。

.. literalinclude:: ../../../../../sample/cif2x/vasp/NaCl/default_ref/KPOINTS
   :language: text

``POSCAR`` は結晶構造データから生成されます。

.. literalinclude:: ../../../../../sample/cif2x/vasp/NaCl/default_ref/POSCAR
   :language: text

各行の末尾の ``Na+`` や ``Cl-`` は、結晶構造データに書かれた元素種 (この CIF ファイルでは酸化数つき) を pymatgen が注記として付けたものです。

ファイルを書き出さずに内容だけを確かめるには ``--dry-run`` を付けます。生成される内容が、ファイルごとに ``# === default/INCAR ===`` のような見出しを付けて標準出力に表示されます。

.. code-block:: bash

    $ cif2x -t VASP --dry-run input.yaml NaCl.cif

基本格子を使う
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``structure`` セクションに ``use_primitive: true`` を指定すると、構造を基本格子に変換してから入力ファイルを生成します。

.. code-block:: yaml

    structure:
      use_primitive: true

NaCl の場合、 ``POSCAR`` は原子 2 個のセルになります。

.. code-block:: text

    Na1 Cl1
    1.0
      -2.8100000000000001   -2.8100000000000001    0.0000000000000000
      -2.8100000000000001    0.0000000000000000   -2.8100000000000001
       0.0000000000000002   -2.8100000000000001   -2.8100000000000001
    Cl Na
    1 1
    direct
       0.4999999999999999    0.5000000000000000    0.5000000000000000 Cl-
       0.0000000000000000    0.0000000000000000    0.0000000000000000 Na+

この例のように、変換によって元素の並び順が変わることがあります。 ``POTCAR`` は ``POSCAR`` の元素の並びに合わせて生成されるので、順序を気にする必要はありません。 ``structure`` セクションのほかのパラメータ (スーパーセルなど) は :ref:`sec-cif2x-fileformat` を参照してください。

.. _sec-cif2x-vasp-tutorial-potcar:

POTCAR を生成する
----------------------------------------------------------------

``POTCAR`` を含めて生成するには、 ``content`` の ``potcar`` ブロック (``skip: true``) を削除し、POTCAR ファイルの取得元を ``optional`` セクションに指定します。指定の方法は 2 つあります。

インデックスファイルで指定する
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

元素と POTCAR ファイルの対応を CSV ファイルに書き、 ``pp_file`` に指定します。ファイルのパスは ``pseudo_dir`` からの相対パスで書きます。

.. code-block:: text

    element,pseudopotential
    Na,PBE/Na/POTCAR
    Cl,PBE/Cl/POTCAR

.. code-block:: yaml

    optional:
      pp_file: ../list_PBE.csv
      pseudo_dir: /path/to/potcar

この例では、Na の POTCAR ファイルとして ``/path/to/potcar/PBE/Na/POTCAR`` が使われます。 ``pseudo_dir`` は、POTCAR ファイルを置いた場所に合わせて書き換えてください。 ``sample/cif2x/vasp/list_PBE.csv`` は、各元素を ``PBE/<元素記号>/POTCAR`` に対応させたインデックスファイルです。 ``Na_pv`` のような別の種類の POTCAR を使う場合は、その元素の行のパスを書き換えます。

pymatgen の設定を使う
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``pp_file`` を指定しない場合は、pymatgen の設定に従って POTCAR ファイルを探します。POTCAR ファイルを pymatgen の形式で配置したディレクトリを、設定ファイル ``~/.config/.pmgrc.yaml`` に ``PMG_VASP_PSP_DIR`` として書いておくか、同じ名前の環境変数で指定します。

.. code-block:: yaml

    PMG_VASP_PSP_DIR: /path/to/pymatgen_psp

入力パラメータファイルには、汎関数と、必要であれば元素ごとの POTCAR の種類を指定します。NaCl のサンプルの ``optional`` セクションは、この方法で書かれています。

.. code-block:: yaml

    optional:
      pseudo_functional: PBE
      pseudo_map: ../element_map_PBE.csv

この例では、 ``/path/to/pymatgen_psp/POT_GGA_PAW_PBE/POTCAR.Na`` などが使われます。 ``pseudo_map`` は元素と POTCAR の種類の対応を書いた CSV ファイルで、たとえば ``Na,Na_pv`` という行があれば ``POTCAR.Na_pv`` が使われます。行のない元素には、元素記号と同じ名前の POTCAR が使われます。

どちらの方法でも、元素ごとの POTCAR ファイルが ``POSCAR`` の元素の並び順に連結され、 ``POTCAR`` として書き出されます。POTCAR ファイルが見つからないなど ``POTCAR`` を組み立てられない場合は、エラーで停止します。パラメータの詳細は :ref:`sec-cif2x-vasp-parameters` を参照してください。

磁性構造データを使う
----------------------------------------------------------------

磁気モーメントを持つ構造データ (mCIF ファイルなど) を与えると、モーメントが ``INCAR`` に反映されます。 ``sample/cif2x/vasp/NiO`` は、反強磁性 NiO の例です。入力パラメータファイルの書き方は NaCl の場合と変わりません。

.. code-block:: bash

    $ cd sample/cif2x/vasp/NiO
    $ cif2x -t VASP input.yaml NiO_afm.mcif

生成される ``INCAR`` には、入力パラメータファイルにもテンプレートにも書かれていない次の 2 行が加わります。

.. code-block:: text

    ISPIN = 2
    MAGMOM = 1*1.9 1*-1.9 2*0.0

``MAGMOM`` の値は ``POSCAR`` の原子の順 (この例では Ni、Ni、O、O) に並びます。構造データのモーメントではなく自分で決めた値を使う場合は、 ``content.incar`` に ``MAGMOM`` を書きます。その場合、cif2x は ``MAGMOM`` も ``ISPIN`` も変更しません。非共線のモーメントの扱いは :ref:`sec-cif2x-vasp-parameters` を参照してください。

次に読むところ
----------------------------------------------------------------

- 指定できるパラメータの一覧: :ref:`sec-cif2x-vasp-parameters`
- cif2x が決める項目のまとめ: :ref:`sec-cif2x-vasp-generated`
- カットオフや k 点メッシュを変えた入力をまとめて生成する方法: :ref:`sec-cif2x-sweep`
- エラーメッセージの意味と対処: :ref:`sec-troubleshooting`
