.. _sec-install:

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

  We recommend installing cif2x into a virtual environment of its own. The Python of Homebrew and that of recent Debian / Ubuntu refuse ``pip install`` outside a virtual environment. A separate environment also keeps the versions of pymatgen and numpy that cif2x needs from replacing those that other tools use.

  Once the source files are obtained, you can install cif2x by running the following commands. The required libraries will also be installed automatically at the same time.

  .. code-block:: bash

     $ cd ./cif2x
     $ python3 -m venv ~/cif2x-env
     $ source ~/cif2x-env/bin/activate
     $ python3 -m pip install .

  The second line makes the virtual environment (``~/cif2x-env`` may be any place), and the third activates it. The installation needs a network connection and brings in about 70 packages that cif2x depends on. The virtual environment takes about 800 MB.

  The executable files ``cif2x``, ``getcif``, ``cif2x-pp-cutoff``, and ``cif2x-sqs`` will be installed. ``cif2x-sqs`` also needs ATAT, which is installed separately, or the optional Python package icet (:ref:`sec-cif2x-sqs`). The installation has worked when the version is shown as follows.

  .. code-block:: bash

     $ cif2x --version
     cif2x version 1.2.0

  Activate the virtual environment in every new shell. In a shell where it is not active, the ``cif2x`` command is not found.

  .. code-block:: bash

     $ source ~/cif2x-env/bin/activate

  If the installation does not work, see :ref:`sec-troubleshooting-install`.

.. _sec-install-offline:

Installing on a computer without access to the outside
----------------------------------------------------------------

When the computer on which cif2x is to be installed cannot reach the outside network, fetch the files that are needed on a computer that can, and carry them over. The files differ with the version of Python, the operating system, and the type of CPU, so the computer used for fetching must have the same operating system, the same type of CPU, and the same version of Python as the destination (3.12 and 3.14, say, do not go together).

On the computer with a connection, get the source code of cif2x, and collect the wheel files of cif2x and of the packages it depends on in one directory.

.. code-block:: bash

    $ git clone https://github.com/issp-center-dev/cif2x.git
    $ cd ./cif2x
    $ python3 -m pip wheel -w ../wheels .

This makes the wheel file of cif2x (``htp_tools_cif2x-1.2.0-py3-none-any.whl``) and those of the packages it depends on in ``../wheels``: about 70 files, about 200 MB in all. Copy the directory to the destination, and install from it there.

.. code-block:: bash

    $ python3 -m venv ~/cif2x-env
    $ source ~/cif2x-env/bin/activate
    $ python3 -m pip install --no-index --find-links wheels HTP-tools-cif2x

``--no-index`` keeps pip from looking for packages on the network, and ``--find-links`` names the directory that was copied. With this method, the source code of cif2x need not be on the destination.

Note that getcif and ``cif2x --mp-id`` query the Materials Project every time they are run, so they cannot be used on a computer without access to the outside. The other functions of cif2x work without a connection.

Updating and uninstalling
----------------------------------------------------------------

- After the source code has been updated (by ``git pull``, for example), activate the virtual environment and run ``python3 -m pip install .`` again. What is installed is a copy of the source code as it was at that time, so an update has no effect until the command is run again.
- To update from an earlier version, the safe way is to make a new virtual environment and install into it. Version 1.2.0 depends on fewer packages, and an old environment keeps the packages that are no longer used.
- To uninstall, run the following command. The name of the package is ``HTP-tools-cif2x``. If the whole virtual environment is no longer needed, removing its directory (``~/cif2x-env``) is enough.

  .. code-block:: bash

      $ python3 -m pip uninstall HTP-tools-cif2x

Operating environment
----------------------------------------------------------------

This tool was tested on the following platforms:

- Ubuntu Linux with Python 3.11 to 3.14 (the test suite is run on these)
- macOS with Python 3.14
