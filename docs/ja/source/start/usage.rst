基本的な使用方法
================

cif2xは第一原理計算プログラムのための入力ファイルを生成するツールです。入力パラメータを雛形として、物質の種類や計算条件によって変わる箇所を結晶構造データなどから構成します。現在は Quantum ESPRESSO, VASP, OpenMX, および AkaiKKR の入力ファイル形式に対応しているほか、RESPACK ワークフロー (Quantum ESPRESSO と RESPACK の入力) を生成できます。

#. 入力パラメータファイルの作成

    cif2xを使用するには、まず、生成する入力ファイルの内容を記述したパラメータファイルをYAML形式で作成します。詳細については :ref:`sec-cif2x-fileformat` を参照してください。

#. 結晶構造ファイルと擬ポテンシャルファイルの配置

    対象となる物質の結晶構造を記述したファイルを用意します。ファイル形式は CIF または pymatgen が扱える POSCAR や xsf 形式に対応しています。

    Quantum ESPRESSO の場合、利用する擬ポテンシャルファイルと、CSV形式のインデックスファイルを配置します。擬ポテンシャルファイルの配置先などは入力パラメータファイル内に指定します。

    VASP の場合、擬ポテンシャルファイルの格納場所を ``~/.config/.pmgrc.yaml`` ファイルに記述するか環境変数にセットします。入力パラメータファイル内で指定することもできます。

#. コマンドの実行

    作成した入力パラメータファイルおよび結晶構造データファイルを入力としてcif2xプログラムを実行します。Quantum ESPRESSO用の入力ファイルを生成する場合はターゲットオプションに ``-t QE`` を指定します。VASPの場合は ``-t VASP``, OpenMX の場合は ``-t OpenMX``, AkaiKKR の場合は ``-t akaikkr``, RESPACK ワークフローの場合は ``-t respack`` を指定します。

    .. code-block:: bash

        $ cif2x -t QE input.yaml material.cif

cif2x の仕組みは :ref:`sec-cif2x-concepts` で、ターゲットごとの書き方は各ターゲットの章で説明します。

.. _sec-usage-getcif:

getcif で取得した構造から生成する
----------------------------------------------------------------

結晶構造データを Materials Project から取得して使う場合の流れを示します。Materials Project の利用には API キーが必要です。準備の方法は :ref:`sec-getcif-tutorial` を参照してください。

#. getcif で構造データを取得する

    検索条件と取得する項目を記述した getcif 用の入力パラメータファイルを用意し、getcif を実行します。取得する項目 (``fields``) には ``structure`` を含めます。

    .. code-block:: bash

        $ getcif query.yaml

    条件に合った物質ごとに、 ``output_dir`` に指定したディレクトリ (ここでは ``result`` とします) の下に material ID の名前のディレクトリが作られ、結晶構造が ``structure.cif`` として保存されます。

    .. code-block:: text

        result/
          mp-3163/
            structure.cif
            ...
          mp-4126/
            structure.cif
            ...

#. cif2x で入力ファイルを生成する

    取得した ``structure.cif`` を結晶構造データとして cif2x に与えます。

    .. code-block:: bash

        $ cif2x -t QE input.yaml result/mp-3163/structure.cif

    複数の物質に同じ入力パラメータファイルを使う場合は、物質ごとのディレクトリで実行すると、出力がそのディレクトリにまとまります。相対パスは実行時のカレントディレクトリを基準に解釈されるので、 ``optional`` セクションの擬ポテンシャルの場所などは絶対パスで書いておきます。

    .. code-block:: bash

        $ for d in result/mp-*; do
        >   (cd $d && cif2x -t QE ../../input.yaml structure.cif)
        > done

取得する物質が決まっている場合は、getcif を使わずに、cif2x の ``--mp-id`` オプションで material ID を直接指定することもできます。API キーの扱いは getcif と同じです。

.. code-block:: bash

    $ cif2x -t QE --mp-id mp-3163 input.yaml

``--mp-id`` の詳細と注意点は :ref:`コマンドリファレンス <sec-cif2x-command>` を参照してください。
