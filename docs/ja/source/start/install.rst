.. _sec-install:

インストール
============

**必要なライブラリ・環境**

  HTP-tools に含まれる第一原理計算入力ファイル生成ツール cif2x および CIFデータ取得ツール getcif を利用するには、以下のプログラムとライブラリが必要です。
  (これらは ``pyproject.toml`` に記載されており、インストール時に自動的に導入されます。)

  - Python 3.11 以上
  - numpy モジュール
  - pandas モジュール
  - pymatgen モジュール
  - f90nml モジュール
  - mp_api モジュール
  - ruamel.yaml モジュール

  本バージョンは Python 3.11〜3.14、pymatgen 2026.10、f90nml 1.5、mp-api 0.47 で動作を確認しています。

  getcif の検索条件と出力項目の一覧は、mp-api 0.47.0 に準拠しています (:ref:`sec-getcif-params`)。mp-api は 0.47.0 から Python 3.12 以上を必要とするので、Python 3.11 では mp-api 0.46 系が導入されます。その場合、mp-api 0.47.0 で加わった検索条件や出力項目は、mp-api が受け付けないことがあります。

  AkaiKKR 向けの構造変換は cif2x に含まれています (`AkaiKKRPythonUtil <https://github.com/AkaiKKRteam/AkaiKKRPythonUtil>`_ から移植、Apache License 2.0)。AkaiKKRPythonUtil パッケージのインストールは不要になりました。

**ソースコード配布サイト**

  - `GitHubリポジトリ <https://github.com/issp-center-dev/cif2x>`_

**ダウンロード方法**

  gitを利用できる場合は、以下のコマンドでcif2xをダウンロードできます。

  .. code-block:: bash

    $ git clone https://github.com/issp-center-dev/cif2x.git

**インストール方法**

  cif2x は、専用の仮想環境に入れることを勧めます。Homebrew の Python や最近の Debian / Ubuntu の Python は、仮想環境の外への ``pip install`` を受け付けません。また、cif2x が必要とする pymatgen や numpy の版が、ほかのツールが使っている版と入れ替わることも避けられます。

  cif2xをダウンロード後、以下のコマンドを実行してインストールします。cif2xが利用するライブラリも必要に応じてインストールされます。

  .. code-block:: bash

     $ cd ./cif2x
     $ python3 -m venv ~/cif2x-env
     $ source ~/cif2x-env/bin/activate
     $ python3 -m pip install .

  2 行目で仮想環境を作り (``~/cif2x-env`` は任意の場所でかまいません)、3 行目で有効にしています。インストールにはネットワークへの接続が必要で、依存するパッケージが約 70 個導入されます。仮想環境の大きさは 800 MB ほどになります。

  実行プログラム ``cif2x``, ``getcif``, ``cif2x-pp-cutoff``, ``cif2x-sqs`` がインストールされます。 ``cif2x-sqs`` の実行には、別途インストールする ATAT、またはオプションの Python パッケージ icet も必要です (:ref:`sec-cif2x-sqs`)。次のようにバージョンが表示されれば、インストールできています。

  .. code-block:: bash

     $ cif2x --version
     cif2x version 1.2.0

  仮想環境は、新しいシェルを開くたびに有効にします。有効にしていないシェルでは、 ``cif2x`` コマンドが見つかりません。

  .. code-block:: bash

     $ source ~/cif2x-env/bin/activate

  インストールがうまくいかない場合は、 :ref:`sec-troubleshooting-install` を参照してください。

.. _sec-install-offline:

外部に接続できない計算機へのインストール
----------------------------------------------------------------

インストール先の計算機が外部のネットワークに接続できない場合は、接続できる計算機で必要なファイルをまとめて取得し、持ち込みます。取得するファイルは Python のバージョンと OS、CPU の種類ごとに異なるので、取得に使う計算機は、インストール先と同じ OS、同じ種類の CPU、同じバージョンの Python (3.12 と 3.14 のような違いも不可) のものを用意してください。

接続できる計算機で、cif2x のソースコードを取得し、cif2x と依存するパッケージの wheel ファイルを 1 つのディレクトリに集めます。

.. code-block:: bash

    $ git clone https://github.com/issp-center-dev/cif2x.git
    $ cd ./cif2x
    $ python3 -m pip wheel -w ../wheels .

``../wheels`` に、cif2x の wheel ファイル (``htp_tools_cif2x-1.2.0-py3-none-any.whl``) と、依存するパッケージの wheel ファイルが作られます。全部で約 70 個、200 MB ほどです。このディレクトリをインストール先の計算機にコピーし、そこから導入します。

.. code-block:: bash

    $ python3 -m venv ~/cif2x-env
    $ source ~/cif2x-env/bin/activate
    $ python3 -m pip install --no-index --find-links wheels HTP-tools-cif2x

``--no-index`` は、パッケージをネットワークから探さないようにする指定です。 ``--find-links`` に、コピーしたディレクトリを指定します。この方法では、インストール先に cif2x のソースコードを置く必要はありません。

なお、getcif と ``cif2x --mp-id`` は、実行のたびに Materials Project に問い合わせるので、外部に接続できない計算機では使えません。それ以外の cif2x の機能は、接続なしで使えます。

更新とアンインストール
----------------------------------------------------------------

- ソースコードを更新した場合 (``git pull`` など) は、仮想環境を有効にして ``python3 -m pip install .`` をもう一度実行します。インストールされるのはその時点のソースコードの写しなので、実行し直すまで、更新は反映されません。
- 以前のバージョンから更新する場合は、新しい仮想環境を作って入れ直すのが確実です。バージョン 1.2.0 で依存するパッケージが減ったので、古い環境には使われなくなったパッケージが残ります。
- アンインストールは、次のコマンドで行います。パッケージの名前は ``HTP-tools-cif2x`` です。仮想環境ごと不要であれば、仮想環境のディレクトリ (``~/cif2x-env``) を削除するだけでかまいません。

  .. code-block:: bash

      $ python3 -m pip uninstall HTP-tools-cif2x

動作環境
----------------------------------------------------------------

以下の環境で動作することを確認しています。

- Ubuntu Linux + Python 3.11〜3.14 (テストスイートをこの環境で実行しています)
- macOS + Python 3.14
