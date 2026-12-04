.. _sec-cif2x-openmx:

****************************************************************
OpenMX
****************************************************************

この章では OpenMX ターゲット (``-t OpenMX``) について説明します。サンプルはリポジトリの ``sample/cif2x/openmx/`` にあります。

OpenMX 向けパラメータ
===============================

``optional`` セクションおよび ``tasks`` セクションの ``content`` に記載する内容について、OpenMX 固有の内容を記述します。

optional
--------

  ``data_path``

    擬原子軌道および擬ポテンシャルのファイルを格納するディレクトリを指定します。入力ファイルの ``DATA.PATH`` パラメータに対応します。

  ``vps_variant``

    一部の元素 (Fe, Co, Ni, Cu, Zn) には OpenMX のデータベースに 2 種類の擬ポテンシャル、hard 版 (``Fe_PBE19H``、価電子数が多い) と soft 版 (``Fe_PBE19S``) があります。このパラメータで元素ごとに使用する版を、接尾辞 ``H`` / ``S`` または完全な名前で指定します (大文字小文字は区別しません)。指定がない場合は hard 版が使われます。

    .. code-block:: yaml

      optional:
        data_path: ../openmx3.9/DFT_DATA19
        vps_variant:
          Fe: S

tasks
-----

  ``precision``

    擬原子軌道を OpenMXマニュアル 10.6 章の Table 1, 2 にしたがって選択します。 ``quick``, ``standard``, ``precise`` のいずれかの値を取ります。デフォルト値は ``quick`` です。 ``content`` の中ではなく、 ``output_file`` や ``template`` と同じ階層に記述します。

    .. code-block:: yaml

      tasks:
        - output_file: openmx.dat
          template: template.in
          precision: precise
          content:
            system.name: NaCl

content
--------

``content`` には OpenMX のキーワードを記述し、そのまま出力ファイルに書き出されます (リスト値は ``<Key ... Key>`` のブロック形式で出力されます)。以下のキーワードは結晶構造データから生成され、テンプレートや ``content`` の値を上書きします: ``Species.Number``, ``Definition.of.Atomic.Species``, ``Atoms.Number``, ``Atoms.SpeciesAndCoordinates.Unit``, ``Atoms.SpeciesAndCoordinates``, ``Atoms.UnitVectors.Unit``, ``Atoms.UnitVectors`` 。 ``System.Name`` が指定されていない場合は構造ファイルのベース名が使われます。

``Atoms.SpeciesAndCoordinates`` の up / down 電子数は、非磁性構造では擬ポテンシャルの価電子数の半分ずつです。共線モーメントを持つ磁性構造データでは、原子のモーメント :math:`m` (ボーア磁子単位) から :math:`(N \pm m)/2` となり、テンプレートや ``content`` で指定がなければ ``scf.SpinPolarization`` が ``on`` にセットされます。非共線モーメントは OpenMX では未対応で、cif2x はエラーで停止します。この場合はブロックを手で記述してください。
