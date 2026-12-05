"""The POTCAR of a VASP input set matches the species line of its POSCAR, and
a file that is not a POTCAR is an input error, not a traceback.

No POTCAR files ship with cif2x (they are licensed with VASP), so the tests
use a minimal stand-in that pymatgen can parse.
"""

from pathlib import Path

import pytest

pytest.importorskip("pymatgen.core")

import cif2x.struct2vasp as sv
from cif2x.cif2struct import Cif2Struct
from cif2x.input_validator import InputValidationError

# pymatgen warns that the stand-in POTCARs match no known VASP POTCAR; other
# warnings stay visible
pytestmark = pytest.mark.filterwarnings("ignore:POTCAR data with symbol")

SAMPLES = Path(__file__).resolve().parent.parent / "sample" / "cif2x" / "vasp"

# atoms of one element are not contiguous: the species line of the POSCAR
# that pymatgen writes is "Na Cl Na Cl", four groups of one atom each
POSCAR_INTERLEAVED = """\
NaCl with interleaved species
1.0
5.62 0.0 0.0
0.0 5.62 0.0
0.0 0.0 5.62
Na Cl Na Cl
1 1 1 1
direct
0.0 0.0 0.0
0.5 0.5 0.5
0.5 0.5 0.0
0.0 0.0 0.5
"""

POSCAR_GROUPED = """\
NaCl with grouped species
1.0
5.62 0.0 0.0
0.0 5.62 0.0
0.0 0.0 5.62
Na Cl
2 2
direct
0.0 0.0 0.0
0.5 0.5 0.0
0.5 0.5 0.5
0.0 0.0 0.5
"""


def _potcar_text(symbol):
    return f"""\
  PAW_PBE {symbol} 01Jan2000
   1.00000000000000
 parameters from PSCTR are:
   VRHFIN ={symbol}: stand-in
   LEXCH  = PE
   EATOM  =   100.0000 eV,   7.3499 Ry

   TITEL  = PAW_PBE {symbol} 01Jan2000
   LULTRA =        F    use ultrasoft PP ?
   IUNSCR =        1    unscreen: 0-lin 1-nonlin 2-no
   RPACOR =    1.000    partial core radius
   POMASS =   10.000; ZVAL   =    1.000    mass and valenz
   RCORE  =    2.000    outmost cutoff radius
   ENMAX  =  200.000; ENMIN  =  100.000 eV
END of PSCTR-controll parameters
 local part
 1.0
End of Dataset
"""


def _pp_file(tmp_path, symbols):
    """An index file and one stand-in POTCAR per symbol under tmp_path/pot."""
    rows = ["element,pseudopotential"]
    for sym in symbols:
        d = tmp_path / "pot" / sym
        d.mkdir(parents=True)
        (d / "POTCAR").write_text(_potcar_text(sym))
        rows.append(f"{sym},{sym}/POTCAR")
    pp = tmp_path / "pp.csv"
    pp.write_text("\n".join(rows) + "\n")
    return {"pp_file": str(pp), "pseudo_dir": str(tmp_path / "pot")}


def _vasp_input(structure_file, optional, params=None, incar=None):
    struct = Cif2Struct(str(structure_file), params or {})
    content = {"kpoints": {"type": "gamma_automatic"}}
    if incar is not None:
        content["incar"] = incar
    vsp = sv.Struct2Vasp({"optional": optional, "content": content}, struct)
    return sv.build_vaspinput(vsp, vsp.contents[0][1])


def _pymatgen_psp(tmp_path, monkeypatch, symbols):
    psp = tmp_path / "psp" / "POT_GGA_PAW_PBE"
    psp.mkdir(parents=True)
    for sym in symbols:
        (psp / f"POTCAR.{sym}").write_text(_potcar_text(sym))
    monkeypatch.setitem(sv.SETTINGS, "PMG_VASP_PSP_DIR", str(tmp_path / "psp"))
    # a developer's own directory names for the functionals must not leak in
    monkeypatch.delitem(sv.SETTINGS, "PMG_VASP_PSP_SUB_DIRS", raising=False)


def _symbols(vaspinput):
    return [p.symbol for p in vaspinput["POTCAR"]]


def test_potcar_follows_poscar_groups_for_interleaved_species(tmp_path):
    src = tmp_path / "POSCAR"
    src.write_text(POSCAR_INTERLEAVED)
    vi = _vasp_input(src, _pp_file(tmp_path, ["Na", "Cl"]))
    assert vi["POSCAR"].site_symbols == ["Na", "Cl", "Na", "Cl"]
    assert _symbols(vi) == ["Na", "Cl", "Na", "Cl"]


def test_potcar_follows_poscar_groups_with_pymatgen_settings(tmp_path, monkeypatch):
    src = tmp_path / "POSCAR"
    src.write_text(POSCAR_INTERLEAVED)
    _pymatgen_psp(tmp_path, monkeypatch, ["Na", "Cl"])
    vi = _vasp_input(src, {"pseudo_functional": "PBE"})
    assert _symbols(vi) == vi["POSCAR"].site_symbols == ["Na", "Cl", "Na", "Cl"]


def test_potcar_has_one_entry_per_element_for_grouped_species(tmp_path):
    src = tmp_path / "POSCAR"
    src.write_text(POSCAR_GROUPED)
    vi = _vasp_input(src, _pp_file(tmp_path, ["Na", "Cl"]))
    assert _symbols(vi) == vi["POSCAR"].site_symbols == ["Na", "Cl"]


def test_potcar_order_follows_primitive_cell(tmp_path):
    # use_primitive reorders the NaCl sample to "Cl Na"
    vi = _vasp_input(SAMPLES / "NaCl" / "NaCl.cif", _pp_file(tmp_path, ["Na", "Cl"]),
                     params={"use_primitive": True})
    assert _symbols(vi) == vi["POSCAR"].site_symbols
    assert sorted(_symbols(vi)) == ["Cl", "Na"]


def test_potcar_is_per_element_for_magnetic_structure(tmp_path):
    # the two Ni of antiferromagnetic NiO are distinct magnetic types but one
    # element, and one POSCAR group
    vi = _vasp_input(SAMPLES / "NiO" / "NiO_afm.mcif", _pp_file(tmp_path, ["Ni", "O"]))
    assert _symbols(vi) == vi["POSCAR"].site_symbols == ["Ni", "O"]


def test_file_that_is_not_a_potcar_is_input_error(tmp_path):
    src = tmp_path / "POSCAR"
    src.write_text(POSCAR_GROUPED)
    optional = _pp_file(tmp_path, ["Na", "Cl"])
    (tmp_path / "pot" / "Cl" / "POTCAR").write_text("this is not a POTCAR\n")
    with pytest.raises(InputValidationError, match="'Cl'.*not a valid POTCAR"):
        _vasp_input(src, optional)


# --- faults in the files named by the optional section ---------------------

def _grouped(tmp_path):
    src = tmp_path / "POSCAR"
    src.write_text(POSCAR_GROUPED)
    return src


def test_file_with_two_datasets_is_input_error(tmp_path):
    # a file that holds the POTCARs of several elements would be written out
    # whole for one POSCAR group
    optional = _pp_file(tmp_path, ["Na", "Cl"])
    (tmp_path / "pot" / "Na" / "POTCAR").write_text(_potcar_text("Na") + _potcar_text("Cl"))
    with pytest.raises(InputValidationError, match="'Na'.*2 POTCAR data sets"):
        _vasp_input(_grouped(tmp_path), optional)


@pytest.mark.parametrize("rows, message", [
    ("element,pseudopotential\nNa,Na/POTCAR\nNa,Na/POTCAR\nCl,Cl/POTCAR\n", "more than once.*Na"),
    ("element,symbol\nNa,Na/POTCAR\nCl,Cl/POTCAR\n", "no 'pseudopotential' column"),
    ("element,pseudopotential\nNa,\nCl,Cl/POTCAR\n", "no entry for 'Na'"),
], ids=["repeated element", "wrong column name", "empty path"])
def test_faulty_pp_file_is_input_error(tmp_path, rows, message):
    optional = _pp_file(tmp_path, ["Na", "Cl"])
    Path(optional["pp_file"]).write_text(rows)
    with pytest.raises(InputValidationError, match=f"pp_file.*{message}"):
        _vasp_input(_grouped(tmp_path), optional)


def test_pseudo_map_selects_the_potcar_variant(tmp_path, monkeypatch):
    _pymatgen_psp(tmp_path, monkeypatch, ["Na", "Na_pv", "Cl"])
    pmap = tmp_path / "map.csv"
    pmap.write_text("element,symbol\nNa,Na_pv\n")
    src = tmp_path / "POSCAR"
    src.write_text(POSCAR_INTERLEAVED)
    vi = _vasp_input(src, {"pseudo_functional": "PBE", "pseudo_map": str(pmap)})
    assert _symbols(vi) == ["Na_pv", "Cl", "Na_pv", "Cl"]


def test_unreadable_pseudo_map_is_input_error(tmp_path, monkeypatch):
    # it used to be a warning, and the plain "Na" POTCAR was used silently
    # where the user had asked for another variant
    _pymatgen_psp(tmp_path, monkeypatch, ["Na", "Na_pv", "Cl"])
    with pytest.raises(InputValidationError, match="cannot read optional.pseudo_map"):
        _vasp_input(_grouped(tmp_path), {"pseudo_functional": "PBE",
                                         "pseudo_map": str(tmp_path / "no_such_map.csv")})


@pytest.mark.parametrize("rows, message", [
    ("element,name\nNa,Na_pv\n", "no 'symbol' column"),
    ("element,symbol\nNa,Na_pv\nNa,Na_sv\n", "more than once.*Na"),
    ("element,symbol\nNa,\n", "no entry for 'Na'"),
], ids=["wrong column name", "repeated element", "empty symbol"])
def test_faulty_pseudo_map_is_input_error(tmp_path, monkeypatch, rows, message):
    _pymatgen_psp(tmp_path, monkeypatch, ["Na", "Na_pv", "Cl"])
    pmap = tmp_path / "map.csv"
    pmap.write_text(rows)
    with pytest.raises(InputValidationError, match=f"pseudo_map.*{message}"):
        _vasp_input(_grouped(tmp_path), {"pseudo_functional": "PBE", "pseudo_map": str(pmap)})


# --- an element in more than one POSCAR group ------------------------------

def test_repeated_species_groups_are_reported(tmp_path, caplog):
    src = tmp_path / "POSCAR"
    src.write_text(POSCAR_INTERLEAVED)
    with caplog.at_level("WARNING"):
        _vasp_input(src, _pp_file(tmp_path, ["Na", "Cl"]),
                    incar={"LDAUL": [2, -1], "ENCUT": 400})
    assert "Na Cl Na Cl" in caplog.text
    assert "LDAUL" in caplog.text and "ENCUT" not in caplog.text


def test_grouped_species_give_no_such_warning(tmp_path, caplog):
    with caplog.at_level("WARNING"):
        _vasp_input(_grouped(tmp_path), _pp_file(tmp_path, ["Na", "Cl"]),
                    incar={"LDAUL": [2, -1]})
    assert "more than one group" not in caplog.text
