"""The search conditions of getcif are converted by type to what mp-api takes,
and a value that cannot be converted is an input error, not a traceback.

The tables follow mp-api 0.47.0: single values where mp-api takes a single
value or several, and the parameters and fields that are new in that version.
"""

import sys

import pytest

pytest.importorskip("pymatgen.core")
pytest.importorskip("emmet.core")

import getcif.main as getcif_main
from getcif.main import QueryMaterialsProject


def _props(properties):
    """The search conditions as getcif hands them to mp-api."""
    query = QueryMaterialsProject({"database": {}, "option": {}})
    return query._find_properties(dict(properties))


def _fields(fields):
    query = QueryMaterialsProject({"database": {}, "option": {}})
    return query._find_fields(fields)


# --- one value or several ---------------------------------------------------

@pytest.mark.parametrize("value, expected", [
    ("Si-O", "Si-O"),
    ("Si-O Li-Fe-P", ["Si-O", "Li-Fe-P"]),
    (["Si-O", "Li-Fe-P"], ["Si-O", "Li-Fe-P"]),      # a YAML list used to be a traceback
])
def test_string_or_list_of_strings(value, expected):
    assert _props({"chemsys": value})["chemsys"] == expected


@pytest.mark.parametrize("key, value, expected", [
    ("material_ids", "mp-149", "mp-149"),
    ("material_ids", ["mp-149", "mp-13"], ["mp-149", "mp-13"]),
    ("material_ids", "mp-149 mp-13", ["mp-149", "mp-13"]),
    ("spacegroup_symbol", "Pm-3m", "Pm-3m"),
    ("spacegroup_symbol", ["Pm-3m", "Fm-3m"], ["Pm-3m", "Fm-3m"]),
])
def test_keys_that_take_one_string_or_several_since_mp_api_0_47(key, value, expected):
    assert _props({key: value})[key] == expected


@pytest.mark.parametrize("value, expected", [
    (221, 221),
    ([221, 225], [221, 225]),
    ("221 225", [221, 225]),
    ("221", 221),
])
def test_spacegroup_number_takes_one_number_or_several(value, expected):
    assert _props({"spacegroup_number": value})["spacegroup_number"] == expected


@pytest.mark.parametrize("key", ["num_elements", "num_sites"])
@pytest.mark.parametrize("value, expected", [
    (3, 3),
    ("3", 3),
    ([2, 4], (2, 4)),
    ("2 4", (2, 4)),
    ("2 ~ 4", (2, 4)),
    ("<= 4", (None, 4)),
    ("> 2", (3, None)),
])
def test_count_takes_one_number_or_a_range(key, value, expected):
    assert _props({key: value})[key] == expected


def test_has_props_names_become_the_enum_of_mp_api():
    from emmet.core.summary import HasProps
    for given in (["dos", "Magnetism"], "dos magnetism"):
        converted = _props({"has_props": given})["has_props"]
        assert all(isinstance(c, HasProps) for c in converted)
        assert [c.value for c in converted] == ["dos", "magnetism"]


@pytest.mark.parametrize("value, system", [
    ("Cubic", "Cubic"), ("cubic", "Cubic"), ("Hexagonal", "Hexagonal"), ("triclinic", "Triclinic"),
])
def test_crystal_system_is_given_by_its_name_as_in_the_user_guide(value, system):
    # emmet-core names the enum members tri, mono, ... and gives them the
    # values Triclinic, ...; a lookup by member name made "Cubic" a KeyError.
    # Compared by value, so that the test does not depend on the member names
    # of the installed emmet-core.
    from emmet.core.symmetry import CrystalSystem
    converted = _props({"crystal_system": value})["crystal_system"]
    assert isinstance(converted, CrystalSystem) and converted.value == system


@pytest.mark.parametrize("value", ["FM", "AFM", "FiM", "NM"])
def test_magnetic_ordering_is_given_by_its_name(value):
    from pymatgen.analysis.magnetism import Ordering
    assert _props({"magnetic_ordering": value})["magnetic_ordering"] is Ordering[value]


# --- parameters and fields that are new in mp-api 0.47.0 --------------------

def test_new_search_conditions_are_accepted():
    props = _props({"db_version": "latest", "include_gnome": False})
    assert props == {"db_version": "latest", "include_gnome": False}


def test_new_fields_are_accepted():
    assert _fields("structure phonon_IDs prop_origins")[:3] == ["structure", "phonon_IDs", "prop_origins"]


def test_field_that_mp_api_no_longer_has_is_rejected():
    with pytest.raises(ValueError, match="fields check failed"):
        _fields("structure es_source_calc_id")


# --- values that cannot be converted ----------------------------------------

@pytest.mark.parametrize("properties", [
    {"has_props": ["dos", "nosuch"]},          # used to be a KeyError traceback
    {"spacegroup_number": "two hundred"},
    {"num_elements": "a few"},
    {"num_elements": [2, 3, 4]},
    {"crystal_system": "Squarish"},
    {"magnetic_ordering": "sideways"},
    {"band_gap": "wide"},
    {"chemsys": 12},
], ids=lambda p: next(iter(p)))
def test_value_that_cannot_be_converted_is_input_error(properties, caplog):
    key = next(iter(properties))
    with caplog.at_level("ERROR"):
        with pytest.raises(ValueError, match="properties check failed"):
            _props(properties)
    assert key in caplog.text


def test_unknown_key_is_still_reported(caplog):
    with caplog.at_level("ERROR"):
        with pytest.raises(ValueError, match="properties check failed"):
            _props({"band_gapp": "< 1.0"})
    assert "unknown query key band_gapp" in caplog.text


# --- the command line -------------------------------------------------------

def _dry_run(tmp_path, monkeypatch, capsys, properties_yaml):
    (tmp_path / "input.yaml").write_text(
        "database:\n  target: Materials Project\n"
        f"properties:\n{properties_yaml}"
        "fields: |\n  structure\n")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, "argv", ["getcif", "--dry-run", "input.yaml"])
    getcif_main.main()
    return capsys.readouterr().out


def test_dry_run_prints_the_converted_query(tmp_path, monkeypatch, capsys):
    out = _dry_run(tmp_path, monkeypatch, capsys,
                   "  chemsys: [Si-O, Li-Fe-P]\n  num_elements: 3\n  include_gnome: false\n")
    assert "'chemsys': ['Si-O', 'Li-Fe-P']" in out
    assert "'num_elements': 3" in out and "'include_gnome': False" in out


def test_bad_value_ends_the_command_with_status_1(tmp_path, monkeypatch, capsys, caplog):
    with caplog.at_level("ERROR"):
        with pytest.raises(SystemExit) as excinfo:
            _dry_run(tmp_path, monkeypatch, capsys, "  has_props: [dos, nosuch]\n")
    assert excinfo.value.code == 1
    assert "has_props" in caplog.text


# --- what the tables follow --------------------------------------------------

def test_help_names_the_mp_api_version_of_the_tables(capsys):
    QueryMaterialsProject.show_info()
    assert f"mp-api {QueryMaterialsProject.table_version}" in capsys.readouterr().out
