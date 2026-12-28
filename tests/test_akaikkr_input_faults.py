"""Faults of an AkaiKKR template or of the items given for it are one-line
input errors, and a list of rmt / field values that cannot be used is
reported instead of being dropped without a word.
"""

import pytest

pytest.importorskip("pymatgen.core")

from pymatgen.core import Lattice, Structure
from pymatgen.io.cif import CifWriter

from cif2x.akaikkr.read_input import parse_readin, read_input_file
from cif2x.cif2struct import Cif2Struct
from cif2x.input_validator import InputValidationError
from cif2x.struct2akaikkr import Struct2AkaiKKR

# a complete template: one type, one atom, as a placeholder for the structure
TEMPLATE = """\
#--- go potentialfile
go pot.dat
#--- brvtyp a c/a b/a alpha beta gamma
fcc 10.0 1.0 1.0 90.0 90.0 90.0
#--- edelt ewidth reltyp sdftyp magtyp record
0.001 1.0 sra mjw nmag init
#--- outtyp bzqlty maxitr pmix
update 6 200 0.02
#--- ntyp
1
#--- type ncmp
  dummy 1
#- rmt field mxl
0.0 0.0 2
#- anclr conc
0 100.0
#--- natm
1
#--- atmicx atmtyp
0.0a 0.0b 0.0c dummy
"""


def _template(tmp_path, text):
    p = tmp_path / "test.in_tmpl"
    p.write_text(text)
    return p


def _nacl(tmp_path):
    # rock salt: the conversion gives the fcc lattice and the types Na_4a_0, Cl2_4b_4
    s = Structure.from_spacegroup("Fm-3m", Lattice.cubic(5.62), ["Na", "Cl"],
                                  [[0, 0, 0], [0.5, 0.5, 0.5]])
    p = tmp_path / "NaCl.cif"
    CifWriter(s).write_file(str(p))
    return Cif2Struct(str(p), {})


def _card(tmp_path, capsys, info):
    """The input file generated for NaCl, as text."""
    kkr = Struct2AkaiKKR(info, _nacl(tmp_path))
    kkr.write_input("test.in", str(tmp_path), dry_run=True)
    return capsys.readouterr().out


def _lines(text, n):
    return "\n".join(text.splitlines()[:n]) + "\n"


# --- a complete template still reads ---------------------------------------

def test_complete_template_is_read(tmp_path):
    params = read_input_file(str(_template(tmp_path, TEMPLATE)))
    assert params["go"] == "go" and params["potentialfile"] == "pot.dat"
    assert params["brvtyp"] == "fcc" and params["a"] == 10.0
    assert params["magtyp"] == "nmag" and params["maxitr"] == 200
    assert params["ntyp"] == 1 and params["type"] == ["dummy"]
    assert params["natm"] == 1 and params["atmicx"] == [["0.0a", "0.0b", "0.0c", "dummy"]]


def test_blank_items_between_commas_are_kept_as_blanks():
    # ", ," stands for an item left to the default of AkaiKKR; it is not the
    # end of the input
    tokens = ["go", "pot.dat", "fcc", "10.0", "", "", "", "", "",
              "0.001", "1.0", "sra", "mjw", "nmag", "init", "update", "6", "200", "0.02",
              "1", "dummy", "1", "0.0", "0.0", "2", "0", "100.0",
              "1", "0.0a", "0.0b", "0.0c", "dummy"]
    params, rest = parse_readin(tokens)
    assert params["c/a"] is None and params["gamma"] is None
    assert params["natm"] == 1 and rest == []


# --- a template that ends early --------------------------------------------

@pytest.mark.parametrize("nlines, item", [
    (6, "outtyp"),      # ends after the line of edelt ... record
    (10, "type"),       # ends after ntyp
    (18, "atmicx"),     # ends after natm
], ids=["after record", "after ntyp", "after natm"])
def test_truncated_template_is_input_error(tmp_path, nlines, item):
    tmpl = _template(tmp_path, _lines(TEMPLATE, nlines))
    with pytest.raises(InputValidationError,
                       match=rf"template file .*test\.in_tmpl: .*ends.*'{item}'"):
        read_input_file(str(tmpl))


def test_empty_template_is_input_error(tmp_path):
    tmpl = _template(tmp_path, "# nothing but a comment\n")
    with pytest.raises(InputValidationError, match=r"test\.in_tmpl: .*ends"):
        read_input_file(str(tmpl))


def test_template_with_a_count_that_is_not_a_number_is_input_error(tmp_path):
    # a missing item shifts the rest, and a word lands where ntyp is expected
    text = TEMPLATE.replace("update 6 200 0.02\n", "update 6 200\n")
    with pytest.raises(InputValidationError, match=r"test\.in_tmpl: .*'ntyp'.*integer"):
        read_input_file(str(_template(tmp_path, text)))


def test_truncated_template_reaches_the_user_through_the_generator(tmp_path):
    tmpl = _template(tmp_path, _lines(TEMPLATE, 6))
    with pytest.raises(InputValidationError, match="ends"):
        Struct2AkaiKKR({"template": str(tmpl)}, _nacl(tmp_path))


# --- option blocks ---------------------------------------------------------

@pytest.mark.parametrize("tail, message", [
    ("begin_option\n ewidth_fine = 0.5\n", "option block.*end_option"),
    ("begin_option\n begin_list\n 1 2\nend_option\n", "sub-block.*end_list"),
    ("begin_option\nend_option\nbegin_option\nend_option\n", "more than one option block"),
], ids=["unterminated block", "unterminated sub-block", "two blocks"])
def test_faulty_option_block_is_input_error(tmp_path, tail, message):
    tmpl = _template(tmp_path, TEMPLATE + tail)
    with pytest.raises(InputValidationError, match=rf"template file .*test\.in_tmpl: .*{message}"):
        read_input_file(str(tmpl))


def test_faulty_option_block_reaches_the_user_through_the_generator(tmp_path):
    tmpl = _template(tmp_path, TEMPLATE + "begin_option\n ewidth_fine = 0.5\n")
    with pytest.raises(InputValidationError, match="end_option"):
        Struct2AkaiKKR({"template": str(tmpl)}, _nacl(tmp_path))


# --- go --------------------------------------------------------------------

def test_missing_go_is_input_error(tmp_path):
    with pytest.raises(InputValidationError, match="'go'.*template.*content"):
        Struct2AkaiKKR({"content": {"potentialfile": "pot.dat"}}, _nacl(tmp_path))


def test_blank_go_in_content_is_input_error(tmp_path):
    tmpl = _template(tmp_path, TEMPLATE)
    with pytest.raises(InputValidationError, match="'go'"):
        Struct2AkaiKKR({"template": str(tmpl), "content": {"go": None}}, _nacl(tmp_path))


def test_go_in_content_is_enough_without_a_template(tmp_path, capsys):
    card = _card(tmp_path, capsys, {"content": {"go": "go", "potentialfile": "pot.dat"}})
    assert "go  pot.dat" in card and "fcc" in card and "Na_4a_0" in card


# --- rmt and field ---------------------------------------------------------

def test_rmt_and_field_per_type_are_used(tmp_path, capsys, caplog):
    with caplog.at_level("WARNING"):
        card = _card(tmp_path, capsys, {"content": {"go": "go", "rmt": [1.1, 1.2],
                                                    "field": [0.5, 0.0]}})
    assert "Na_4a_0  1  1.1  0.5  2" in card and "Cl2_4b_4  1  1.2  0.0  2" in card
    assert caplog.text == ""


@pytest.mark.parametrize("value, said", [
    ([1.1], "1 value"),
    ([1.1, 1.2, 1.3], "3 values"),
    (1.1, "not a list"),
], ids=["too short", "too long", "scalar"])
def test_unusable_rmt_is_reported_and_not_used(tmp_path, capsys, caplog, value, said):
    with caplog.at_level("WARNING"):
        card = _card(tmp_path, capsys, {"content": {"go": "go", "rmt": value}})
    assert "Na_4a_0  1  0.0  0.0  2" in card
    assert "rmt" in caplog.text and said in caplog.text and "2 types" in caplog.text
    assert "field" not in caplog.text


def test_placeholder_values_of_a_template_give_no_warning(tmp_path, capsys, caplog):
    # the template has one type, the structure two; that is the normal case
    tmpl = _template(tmp_path, TEMPLATE)
    with caplog.at_level("WARNING"):
        card = _card(tmp_path, capsys, {"template": str(tmpl)})
    assert "Na_4a_0  1  0.0  0.0  2" in card
    assert caplog.text == ""
