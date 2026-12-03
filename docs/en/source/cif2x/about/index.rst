****************************************************************
Introduction
****************************************************************

What is cif2x?
----------------------------------------------------------------

In recent years, the use of machine learning for predicting material properties and designing substances (known as materials informatics) has gained considerable attention.
The accuracy of machine learning depends heavily on the preparation of appropriate training data.
Therefore, the development of tools and environments for the rapid generation of training data is expected to contribute significantly to the advancement of research in materials informatics.

Cif2x is a tool that generates input files for first-principles calculations from cif files.
It constructs parts that vary depending on the type of material and computational conditions from crystal structure data, using input parameters as a template.
It is capable of generating multiple input files tailored to specific computational conditions.
Currently, it supports `VASP <https://www.vasp.at>`_, `Quantum ESPRESSO <https://www.quantum-espresso.org>`_, `OpenMX <http://www.openmx-square.org>`_, and `AkaiKKR <http://kkr.issp.u-tokyo.ac.jp>`_, and it generates the Quantum ESPRESSO and `RESPACK <https://sites.google.com/view/kazuma7k6r>`_ inputs of a RESPACK workflow.
The crystal structure is read from a file, or fetched directly from the Materials Project by its material id (``--mp-id``); the generated files can be previewed without writing them (``--dry-run``).

As an accompanying program, getcif retrieves crystal structure data and other properties of materials from databases. It currently supports the Materials Project: the database can be searched by composition, symmetry, or physical properties such as the band gap, and the matching data are downloaded.

License
----------------------------------------------------------------

The distribution of the program package and the source codes for cif2x follow GNU General Public License version 3 (GPL v3) or later.

Contributors
----------------------------------------------------------------

This software was developed by the following contributors.

   -  Developers

      -  Kazuyoshi Yoshimi (The Institute for Solid State Physics, The University of Tokyo)

      -  Tatsumi Aoyama (The Institute for Solid State Physics, The University of Tokyo)

      -  Yuichi Motoyama (The Institute for Solid State Physics, The University of Tokyo)

      -  Masahiro Fukuda (The Institute for Solid State Physics, The University of Tokyo)

      -  Kota Ido (The Institute for Solid State Physics, The University of Tokyo)

      -  Tetsuya Fukushima (The National Institute of Advanced Industrial Science and Technology (AIST))

      -  Shusuke Kasamatsu (Yamagata University)

      -  Takashi Koretsune (Tohoku University)

   -  Project Coordinator

      -  Taisuke Ozaki (The Institute for Solid State Physics, The University of Tokyo)

Release history
----------------------------------------------------------------

  ver.1.2.0
    In development (not yet released)

  ver.1.1.0
    Released on 2024/09/14

  ver.1.0.1
    Released on 2024/03/31

  ver.1.0.0
    Released on 2024/03/19

  ver.1.0-alpha
    Released on 2023/12/28

Copyright
----------------------------------------------------------------

.. only:: html

  |copy| *2023- The University of Tokyo. All rights reserved.*

  .. |copy| unicode:: 0xA9 .. copyright sign

.. only:: latex

  :math:`\copyright` *2023- The University of Tokyo. All rights reserved.*


This software was developed with the support of "Project for advancement of software usability in materials science" of The Institute for Solid State Physics, The University of Tokyo.

Operating environment
----------------------------------------------------------------

This tool was tested on the following platforms:

- Ubuntu Linux with Python 3.11 to 3.14 (the test suite is run on these)
- macOS with Python 3.14

