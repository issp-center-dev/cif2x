.. _sec-cif2x-qe-bands:

対応する計算モード
==================

``QEmode_pw`` は ``scf``、``nscf``、``relax``、``vc-relax``、``bands`` について
構造カード(``CELL_PARAMETERS``、``ATOMIC_SPECIES``、``ATOMIC_POSITIONS``、
``K_POINTS``)を生成し、``calculation`` をタスクの ``mode`` から設定します。
``&ions``(``relax``/``vc-relax``)・``&cell``(``vc-relax``)ネームリストは
テンプレート/``content`` の記述をそのまま使用します。これらが無いと ``pw.x``
はエラーになるため、必ず記述してください。

たとえば、セルの形と原子位置を緩和する ``vc-relax`` の入力は、次のように記述します。

.. code-block:: yaml

    tasks:
      - mode: vc-relax
        output_file: relax.in
        template: pw.in_tmpl      # &control, &system, &electrons ネームリストを含む
        content:
          namelist:
            ions:
              ion_dynamics: bfgs
            cell:
              cell_dynamics: bfgs
              press_conv_thr: 0.5
          CELL_PARAMETERS:
          ATOMIC_SPECIES:
          ATOMIC_POSITIONS:
            option: crystal
          K_POINTS:
            option: automatic

生成される入力ファイルでは、 ``calculation`` が ``'vc-relax'`` になり、 ``&ions`` と ``&cell`` が記述したとおりに出力されます (関係する部分だけを示します)。

.. code-block:: fortran

    &control
        calculation = 'vc-relax'
    /
    &ions
        ion_dynamics = 'bfgs'
    /
    &cell
        cell_dynamics = 'bfgs'
        press_conv_thr = 0.5
    /

``&ions`` や ``&cell`` を書き忘れても cif2x はエラーや警告を出さないので、注意してください。特定の原子種を固定するには、 ``ATOMIC_POSITIONS`` の ``ignore_species`` を指定します (:ref:`sec-cif2x-qe-parameters`)。

``bands`` では ``content`` の K_POINTS オプションに ``crystal_b`` を指定します。
経路は結晶対称性から ``pymatgen`` の高対称 k 経路を用いて生成されます。
他の pw.x タスクと同様に、 ``&control``, ``&system``, ``&electrons`` の各ネームリストは
テンプレートまたは ``content.namelist`` で与え、生成したい構造カードは ``content`` に
列挙する必要があります。例:

.. code-block:: yaml

    structure:
      use_primitive: true
      use_ibrav: false

    tasks:
      - mode: bands
        output_file: bands.in
        template: pw.in_tmpl      # &control, &system, &electrons ネームリストを含む
        content:
          namelist:
            system:
              nbnd: 16        # 伝導帯が必要な場合は明示的に指定
          CELL_PARAMETERS:
          ATOMIC_SPECIES:
          ATOMIC_POSITIONS:
            option: crystal
          K_POINTS:
            option: crystal_b
            line_npoints: 30   # 高対称点間に生成する点数

``line_npoints`` の既定値は 20 です。高対称経路に不連続(分断された区間)が
含まれる場合、各区間終端の整数を 0 にすることで ``bands.x`` が区間をまたいで
補間しないようにします。独自経路を使う場合は ``path`` にラベル列のリストを
与えます(ラベルは自動生成された k 経路に含まれる必要があります)。

Quantum ESPRESSO は既定で占有(価電子)バンドのみを計算するため、伝導帯を
バンド構造に含めるには ``content.namelist.system`` で ``nbnd`` を明示的に指定してください。

高対称点の座標は、pymatgen が**標準プリミティブセル**について与えるものです。
``bands`` では ``use_primitive: true``(かつ ``use_ibrav: false``)を指定してください。
このとき得られるプリミティブセルは、体心・面心・底心の格子や菱面体格子などで、
基本ベクトルの取り方が標準プリミティブセルと違うことがあります。その場合 ``cif2x`` は、
座標を出力される ``CELL_PARAMETERS`` のセルのものに換算します。
慣用セルやスーパーセルの場合と、磁気モーメントを持つ構造データで基本ベクトルの
取り方が違う場合は換算できません。``cif2x`` は
警告(「band path: ... the path may be incorrect」)を出力し、サンプリングされる
経路は出力される ``CELL_PARAMETERS`` と一致しません。

pw.x に ``calculation='dos'`` はありません。状態密度計算は
``scf`` -> ``nscf``(密なメッシュ)-> ``dos``(``dos.x`` 入力)の連鎖です。
``dos`` タスクは ``QEmode_generic`` でそのまま出力されるため、``&DOS``
ネームリストはテンプレート/``content`` に記述します:

.. code-block:: yaml

    tasks:
      - mode: scf
        output_file: scf.in
        template: pw.in_tmpl      # &control, &system, &electrons ネームリストを含む
        content:
          CELL_PARAMETERS:
          ATOMIC_SPECIES:
          ATOMIC_POSITIONS:
            option: crystal
          K_POINTS:
            option: automatic
            grid: [8, 8, 8]
      - mode: nscf
        output_file: nscf.in
        template: pw.in_tmpl
        content:
          namelist:
            system:
              occupations: tetrahedra
          CELL_PARAMETERS:
          ATOMIC_SPECIES:
          ATOMIC_POSITIONS:
            option: crystal
          K_POINTS:
            option: automatic
            grid: [16, 16, 16]
      - mode: dos
        template: dos.in_tmpl     # &DOS ネームリストを含む
        output_file: dos.in

生成した入力は ``scf`` → ``nscf`` → ``dos.x`` の順に実行し、各ステップが前の
ステップの保存データを読めるよう、3つすべてで同じ ``prefix`` と ``outdir`` を
指定してください。
