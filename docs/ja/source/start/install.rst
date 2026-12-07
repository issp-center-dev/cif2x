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

  cif2xをダウンロード後、以下のコマンドを実行してインストールします。cif2xが利用するライブラリも必要に応じてインストールされます。

  .. code-block:: bash

     $ cd ./cif2x
     $ python3 -m pip install .

  実行プログラム ``cif2x``, ``getcif``, ``cif2x-pp-cutoff`` がインストールされます。

動作環境
----------------------------------------------------------------

以下の環境で動作することを確認しています。

- Ubuntu Linux + Python 3.11〜3.14 (テストスイートをこの環境で実行しています)
- macOS + Python 3.14
