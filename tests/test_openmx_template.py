"""Faults of an OpenMX template are one-line input errors that name the file
and the line, a keyword left blank is reported once, and the message for an
element that is not in the built-in table does not promise a way around it.
"""

import pytest

pytest.importorskip("pymatgen.core")

from pymatgen.core import Lattice, Structure
from pymatgen.io.cif import CifWriter

from cif2x.cif2struct import Cif2Struct
from cif2x.input_validator import InputValidationError
from cif2x.struct2openmx import Content, Struct2OpenMX, _lookup_vps_table


def _template(tmp_path, text):
    p = tmp_path / "template.in"
    p.write_text(text)
    return p


def _nacl(tmp_path):
    s = Structure(Lattice.cubic(5.62), ["Na", "Cl"], [[0, 0, 0], [0.5, 0.5, 0.5]])
    p = tmp_path / "NaCl.cif"
    CifWriter(s).write_file(str(p))
    return Cif2Struct(str(p), {})


# --- reading a template ----------------------------------------------------

def test_template_is_read_with_comments_blocks_and_lists(tmp_path):
    content = Content.from_file(_template(tmp_path, """\
#
# a comment line
#
scf.XcType                 GGA-PBE     # trailing comment
scf.Kgrid                  4 4 4
scf.energycutoff           150
scf.criterion              1.0e-6

<Band.kpath
  15  0.0 0.0 0.0  0.5 0.0 0.0  g X    # a row
Band.kpath>
"""))
    assert content["scf.XcType"] == "GGA-PBE"
    assert content["scf.Kgrid"] == [4, 4, 4]
    assert content["scf.energycutoff"] == 150
    assert content["scf.criterion"] == pytest.approx(1.0e-6)
    assert content["Band.kpath"] == [[15, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, "g", "X"]]


def test_block_may_be_closed_in_another_case(tmp_path):
    # OpenMX keywords are case-insensitive
    content = Content.from_file(_template(tmp_path, "<Band.kpath\n1 2 3\nband.KPATH>\n"))
    assert content["Band.kpath"] == [[1, 2, 3]]


def test_keyword_without_value_is_input_error(tmp_path):
    tmpl = _template(tmp_path, "scf.XcType GGA-PBE\n\nscf.restart\n")
    with pytest.raises(InputValidationError, match=r"template\.in, line 3: .*'scf\.restart'.*no value"):
        Content.from_file(tmpl)


def test_block_closed_by_another_name_is_input_error(tmp_path):
    tmpl = _template(tmp_path, "<Band.kpath\n1 2 3\nBand.kpoint>\n")
    with pytest.raises(InputValidationError,
                       match=r"template\.in, line 3: .*'<Band\.kpath' .*'Band\.kpoint>'"):
        Content.from_file(tmpl)


def test_block_that_is_not_closed_is_input_error(tmp_path):
    # it used to be dropped without a word
    tmpl = _template(tmp_path, "scf.XcType GGA-PBE\n<Band.kpath\n1 2 3\n")
    with pytest.raises(InputValidationError,
                       match=r"template\.in: .*'<Band\.kpath' .*line 2.* not closed"):
        Content.from_file(tmpl)


def test_block_without_a_name_is_input_error(tmp_path):
    tmpl = _template(tmp_path, "<\n1 2 3\n>\n")
    with pytest.raises(InputValidationError, match=r"template\.in, line 1: .*name"):
        Content.from_file(tmpl)


def test_template_fault_reaches_the_user_through_the_generator(tmp_path):
    tmpl = _template(tmp_path, "scf.restart\n")
    with pytest.raises(InputValidationError, match="no value"):
        Struct2OpenMX({"template": str(tmpl)}, _nacl(tmp_path))


# --- a keyword left blank in content ---------------------------------------

def test_blank_keyword_is_reported_once_and_not_written(tmp_path, caplog, capsys):
    with caplog.at_level("WARNING"):
        mx = Struct2OpenMX({"content": {"scf.energycutoff": None, "scf.XcType": "GGA-PBE"}},
                           _nacl(tmp_path))
        mx.write_input("out.dat", str(tmp_path), dry_run=True)
    out = capsys.readouterr().out
    assert "scf.XcType" in out and "scf.energycutoff" not in out
    assert caplog.text.count("scf.energycutoff") == 1


def test_blank_keyword_is_reported_once_for_a_parameter_set(tmp_path, caplog, capsys):
    with caplog.at_level("WARNING"):
        mx = Struct2OpenMX({"content": {"scf.energycutoff": None,
                                        "scf.maxIter": "${[40, 80, 120]}"}},
                           _nacl(tmp_path))
        mx.write_input("out.dat", str(tmp_path), dry_run=True)
    capsys.readouterr()
    assert len(mx.contents) == 3
    assert caplog.text.count("scf.energycutoff") == 1


def test_blank_keyword_that_cif2x_generates_is_written_without_warning(tmp_path, caplog, capsys):
    # leaving a structure keyword blank, as one does for Quantum ESPRESSO,
    # is harmless: the value is generated all the same
    with caplog.at_level("WARNING"):
        mx = Struct2OpenMX({"content": {"Atoms.Number": None}}, _nacl(tmp_path))
        mx.write_input("out.dat", str(tmp_path), dry_run=True)
    assert "Atoms.Number" in capsys.readouterr().out
    assert "Atoms.Number" not in caplog.text


# --- an element that is not in the built-in table --------------------------

def test_unknown_element_message_offers_no_workaround_that_does_not_work():
    with pytest.raises(InputValidationError) as excinfo:
        _lookup_vps_table("Og")
    message = str(excinfo.value)
    assert "'Og'" in message and "built-in pseudo-atomic orbital table" in message
    # the species block is always generated from the table, so writing
    # Definition.of.Atomic.Species by hand does not get past this error
    assert "by hand" not in message
