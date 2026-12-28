.. _sec-developer:

Extension guide
===============

Adding modes of Quantum ESPRESSO
----------------------------------------------------------------

In order to add supports to modes of Quantum ESPRESSO, the mapping between the modes and the transformation classes should be added to ``create_modeproc()`` function in ``src/cif2x/qe/calc_mode.py``.

.. code-block:: python

  def create_modeproc(mode, qe):
      if mode in ["scf", "nscf", "relax", "vc-relax", "bands"]:
          modeproc = QEmode_pw(qe)
      else:
          modeproc = QEmode_generic(qe)
      return modeproc
	

The transformation functionality for each mode is provided as a derived class of ``QEmode_base`` class. This class implements methods ``update_namelist()`` for updating the namelist block, and ``update_cards()`` for generating data of card blocks.
In the current version, two classes are provided: ``QEmode_pw`` class for scf, nscf, relax, vc-relax, and bands calculations of pw.x, and ``QEmode_generic`` class for generating output as-is.

.. code-block:: python

  class QEmode_base:
      def __init__(self, qe):
      def update_namelist(self, content):
      def update_cards(self, content):


For the namelist, the transformation class generates values for blank entries from crystal structure data and other sources. It may also force to set values such as the lattice parameters that are determined from the crystal structure data, or those that must be specified consistently with other parameters. The functions are provided for each mode separately.

For card blocks, a function is provided for each card, and the mapping between the card type and the function is given in the ``card_table`` variable.
The method ``update_cards()`` in the base class picks up and runs the function associated to the card, and updates the content of the card. Of course, a new ``update_cards()`` function may be defined.

.. code-block:: python

    self.card_table = {
        'CELL_PARAMETERS': generate_cell_parameters,
        'ATOMIC_SPECIES': generate_atomic_species,
        'ATOMIC_POSITIONS': generate_atomic_positions,
        'K_POINTS': generate_k_points,
    }

The functions for cards are gathered in ``src/cif2x/qe/cards.py`` with the function names as ``generate_{card name}``. These functions takes parameters for card blocks as argument, and returns a dictionary containing the card name, the options, and the data field.

Updating the lists of getcif parameters
----------------------------------------------------------------

The search conditions and the fields that getcif accepts are defined in the class ``QueryMaterialsProject`` of ``src/getcif/main.py``, as ``query_table`` (the keywords of the search conditions and their types) and ``available_fields`` (the fields). ``getcif -h`` prints them. The user guide carries the same lists, with descriptions, in :ref:`sec-getcif-params`. The source of the lists is the source code of mp-api.

The lists are maintained as follows.

- **The user guide and getcif agree**: ``tests/test_getcif_tables.py`` checks that the tables of the user guide (English and Japanese) are identical to ``query_table`` and ``available_fields``. The test fails when they are not. When a list is changed, change ``src/getcif/main.py`` and the user guide in both languages together.
- **Differences from mp-api**: the same test compares the lists of getcif with the parameters of ``materials.summary.search`` and the fields of the returned data in the installed mp-api. A difference does not fail the test; it is shown as a warning. getcif converts the values of the search conditions by type, so a parameter that is new in mp-api cannot be used as it is.
- **Check before a release**: before a release, look at the differences as follows and decide whether to take them over. With the environment variable ``GETCIF_STRICT_MP_API`` set, the test fails when there is a difference, and shows it.

  .. code-block:: bash

    $ GETCIF_STRICT_MP_API=1 python3 -m pytest tests/test_getcif_tables.py

When a search condition is added, do not only add its type to ``query_table``; make sure that ``_find_properties()`` has the conversion for values of that type. The version of mp-api that the lists follow is recorded in ``table_version``, and the same version is stated by ``getcif -h`` and in the descriptions of the tables in the user guide. Update these together with the lists (the test checks the statement in the user guide).

Directory structure
-------------------

::

   .
   |-- CHANGELOG.md
   |-- LICENSE
   |-- README.md
   |-- pyproject.toml
   |-- docs/
   |   |-- en/
   |   |-- ja/
   |   |-- tutorial/
   |-- sample/
   |   |-- cif2x/
   |   |-- getcif/
   |-- src/
   |   |-- cif2x/
   |   |   |-- __init__.py
   |   |   |-- main.py
   |   |   |-- input_validator.py
   |   |   |-- cif2struct.py
   |   |   |-- mp_source.py
   |   |   |-- utils.py
   |   |   |-- pp_cutoff.py
   |   |   |-- sqs.py
   |   |   |-- struct2qe.py
   |   |   |-- qe/
   |   |   |   |-- __init__.py
   |   |   |   |-- calc_mode.py
   |   |   |   |-- cards.py
   |   |   |   |-- content.py
   |   |   |   |-- qeutil.py
   |   |   |   |-- tools.py
   |   |   |   |-- upf.py
   |   |   |-- struct2vasp.py
   |   |   |-- struct2openmx.py
   |   |   |-- openmx/
   |   |   |   |-- vps_table.py
   |   |   |-- struct2akaikkr.py
   |   |   |-- akaikkr/
   |   |   |   |-- cif2kkr.py
   |   |   |   |-- make_input.py
   |   |   |   |-- read_input.py
   |   |   |-- struct2respack.py
   |   |-- getcif/
   |       |-- __init__.py
   |       |-- main.py
   |       |-- mp.py
   |-- tests/
