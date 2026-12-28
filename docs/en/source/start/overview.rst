Introduction
============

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

The license, the contributors, and the release history are given in :ref:`sec-about`.
