"""Faults in the input of getcif, cif2x-pp-cutoff and the RESPACK template
end in a one-line error and exit status 1, not in a traceback."""

import sys

import pytest

import getcif.main as getcif_main
from cif2x import pp_cutoff
from cif2x.input_validator import InputValidationError
from cif2x.qe.qeutil import read_namelists


# --- getcif ------------------------------------------------------------------

def _getcif(tmp_path, monkeypatch, text):
    (tmp_path / "input.yaml").write_text(text)
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("MP_API_KEY", raising=False)
    monkeypatch.setattr(sys, "argv", ["getcif", "--dry-run", "input.yaml"])
    getcif_main.main()


@pytest.mark.parametrize("text, message", [
    ("- a\n- b\n", "input file must be a mapping at the top level"),
    ("just a word\n", "input file must be a mapping at the top level"),
    ("properties:\n  - band_gap\nfields: structure\n", "'properties' must be a mapping"),
    ("option: 3\nfields: structure\n", "'option' must be a mapping"),
    ("database: abc\nfields: structure\n", "'database' must be a mapping"),
])
def test_getcif_input_of_the_wrong_shape_is_a_one_line_error(tmp_path, monkeypatch, caplog,
                                                             text, message):
    with caplog.at_level("ERROR"):
        with pytest.raises(SystemExit) as excinfo:
            _getcif(tmp_path, monkeypatch, text)
    assert excinfo.value.code == 1
    assert message in caplog.text


def test_getcif_sections_left_blank_count_as_empty(tmp_path, monkeypatch, capsys):
    _getcif(tmp_path, monkeypatch, "database:\noption:\nproperties:\nfields: structure\n")
    assert "'fields': ['structure', 'material_id', 'formula_pretty']" in capsys.readouterr().out


@pytest.mark.parametrize("text, summary", [
    ("properties:\n  band_gapp: [1, 3]\nfields: structure\n", "properties check failed"),
    ("properties:\n  band_gap: [1, 3]\nfields: structure bandgap\n", "fields check failed"),
])
def test_getcif_says_once_that_a_check_failed(tmp_path, monkeypatch, caplog, text, summary):
    with caplog.at_level("ERROR"):
        with pytest.raises(SystemExit):
            _getcif(tmp_path, monkeypatch, text)
    assert caplog.text.count(summary) == 1


# --- cif2x-pp-cutoff ---------------------------------------------------------

def _pp_cutoff(monkeypatch, *args):
    monkeypatch.setattr(sys, "argv", ["cif2x-pp-cutoff", *args])
    pp_cutoff.main()


def test_pp_cutoff_list_file_that_cannot_be_read(tmp_path, monkeypatch, caplog):
    with caplog.at_level("ERROR"):
        with pytest.raises(SystemExit) as excinfo:
            _pp_cutoff(monkeypatch, "-f", str(tmp_path / "nolist.txt"))
    assert excinfo.value.code == 1
    assert "nolist.txt" in caplog.text and "No such file" in caplog.text


def test_pp_cutoff_output_that_cannot_be_written(tmp_path, monkeypatch, caplog):
    with caplog.at_level("ERROR"):
        with pytest.raises(SystemExit) as excinfo:
            _pp_cutoff(monkeypatch, "-o", str(tmp_path / "nodir" / "cutoff.csv"))
    assert excinfo.value.code == 1
    assert "cutoff.csv" in caplog.text


# --- templates read with f90nml ----------------------------------------------

UNCLOSED = "&param_wannier\n N_wannier = 3\n flg = 'a\n/\n"


def test_read_namelists_gives_a_reason_and_prints_nothing(capsys):
    with pytest.raises(ValueError, match="check for a quote that is not closed"):
        read_namelists(UNCLOSED)
    assert capsys.readouterr().out == ""
    assert read_namelists("&a\n x = 1\n/\n")["a"]["x"] == 1


def test_respack_template_with_an_unclosed_quote(tmp_path, capsys):
    from cif2x.struct2respack import Struct2RESPACK
    template = tmp_path / "respack.in_tmpl"
    template.write_text(UNCLOSED)
    generator = Struct2RESPACK.__new__(Struct2RESPACK)
    generator.params = {"template": str(template)}
    with pytest.raises(InputValidationError) as e:
        generator._build()
    assert "failed to parse RESPACK template" in str(e.value)
    assert str(e.value).endswith("check for a quote that is not closed")
    assert capsys.readouterr().out == ""
