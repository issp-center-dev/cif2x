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

# pymatgen warns that the stand-in POTCARs match no known VASP POTCAR
pytestmark = pytest.mark.filterwarnings("ignore")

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


def _vasp_input(structure_file, optional, params=None):
    struct = Cif2Struct(str(structure_file), params or {})
    vsp = sv.Struct2Vasp({"optional": optional,
                          "content": {"kpoints": {"type": "gamma_automatic"}}}, struct)
    return sv.build_vaspinput(vsp, vsp.contents[0][1])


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
    psp = tmp_path / "psp" / "POT_GGA_PAW_PBE"
    psp.mkdir(parents=True)
    for sym in ("Na", "Cl"):
        (psp / f"POTCAR.{sym}").write_text(_potcar_text(sym))
    monkeypatch.setitem(sv.SETTINGS, "PMG_VASP_PSP_DIR", str(tmp_path / "psp"))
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
