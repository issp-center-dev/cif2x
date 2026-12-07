Installation
============

**Prerequisite**

  The input file generator ``cif2x`` and the crystallographic data retrieval tool ``getcif`` included in HTP-tools require the following programs and libraries.
  (They are listed in ``pyproject.toml`` and installed automatically.)

  - Python 3.11 or later
  - numpy module
  - pandas module
  - pymatgen module
  - f90nml module
  - mp_api module
  - ruamel.yaml module

  This version was checked with Python 3.11 to 3.14, pymatgen 2026.10, f90nml 1.5, and mp-api 0.47.

  The lists of search conditions and fields of ``getcif`` follow mp-api 0.47.0 (:ref:`sec-getcif-params`). mp-api needs Python 3.12 or later from 0.47.0 on, so with Python 3.11 an mp-api of the 0.46 series is installed. In that case, mp-api may not accept the search conditions and fields that are new in mp-api 0.47.0.

  The AkaiKKR structure converter is included (adapted from `AkaiKKRPythonUtil <https://github.com/AkaiKKRteam/AkaiKKRPythonUtil>`_, Apache License 2.0); the AkaiKKRPythonUtil package is no longer needed.

**Official pages**

  - `GitHub repository <https://github.com/issp-center-dev/cif2x>`_

**Downloads**

  cif2x can be downloaded by the following command with git:

  .. code-block:: bash

     $ git clone https://github.com/issp-center-dev/cif2x.git

**Installation**

  Once the source files are obtained, you can install cif2x by running the following command. The required libraries will also be installed automatically at the same time. 

  .. code-block:: bash

     $ cd ./cif2x
     $ python3 -m pip install .

  The executable files ``cif2x``, ``getcif``, and ``cif2x-pp-cutoff`` will be installed.
  You may need to add ``--user`` option next to ``install`` keyword above in case you are not allowed to install packages system-wide.

Operating environment
----------------------------------------------------------------

This tool was tested on the following platforms:

- Ubuntu Linux with Python 3.11 to 3.14 (the test suite is run on these)
- macOS with Python 3.14
