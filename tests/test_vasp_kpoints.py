import pytest

pytest.importorskip("pymatgen")

import cif2x.struct2vasp as sv


class _FakeStruct:
    structure = object()


class _FakeVsp:
    struct = _FakeStruct()


def test_generate_kpoints_linemode_does_not_raise(monkeypatch):
    # the automatic_linemode branch had an undefined `division` in a log line,
    # which raised NameError whenever that branch ran
    monkeypatch.setattr(sv, "HighSymmKpath", lambda *a, **k: "IBZ")
    monkeypatch.setattr(sv.Kpoints, "automatic_linemode",
                        staticmethod(lambda div, ibz: f"kpt(div={div}, ibz={ibz})"))

    result = sv.generate_kpoints(_FakeVsp(), {"TYPE": "automatic_linemode", "DIVISION": 20})
    assert result == "kpt(div=20, ibz=IBZ)"


def test_generate_kpoints_linemode_forwards_path_type_and_division(monkeypatch):
    seen = {}

    def fake_highsymm(structure, path_type=None):
        seen["path_type"] = path_type
        return "IBZ"

    monkeypatch.setattr(sv, "HighSymmKpath", fake_highsymm)
    monkeypatch.setattr(sv.Kpoints, "automatic_linemode",
                        staticmethod(lambda div, ibz: {"div": div, "ibz": ibz}))

    result = sv.generate_kpoints(_FakeVsp(), {
        "TYPE": "automatic_linemode", "DIVISION": 20, "PATH_TYPE": "hinuma",
    })
    assert seen["path_type"] == "hinuma"
    assert result == {"div": 20, "ibz": "IBZ"}


# --- where KPOINTS comes from, and what happens when nothing says ------------
#
# content.kpoints, else the KPOINTS file of template_dir. With neither the
# input set used to carry a broken KPOINTS object that ended in a traceback
# when it was written; now KSPACING in the INCAR means "no KPOINTS file", and
# anything else is a one-line error.

def _nacl(tmp_path):
    from pymatgen.core import Lattice, Structure
    from pymatgen.io.cif import CifWriter
    path = tmp_path / "NaCl.cif"
    CifWriter(Structure(Lattice.cubic(5.62), ["Na", "Cl"], [[0, 0, 0], [0.5, 0.5, 0.5]])).write_file(str(path))
    return path


def _vasp(tmp_path, content, template_dir=None):
    from cif2x.cif2struct import Cif2Struct
    info = {"content": dict(content, potcar={"skip": True})}
    if template_dir is not None:
        info["template_dir"] = str(template_dir)
    return sv.Struct2Vasp(info, Cif2Struct(str(_nacl(tmp_path)), {}))


def _build(vsp):
    return sv.build_vaspinput(vsp, vsp.contents[0][1])


@pytest.mark.parametrize("content", [
    {"incar": {"encut": 500}},                      # no kpoints key
    {"incar": {"encut": 500}, "kpoints": None},     # a bare "kpoints:" in YAML
    {},                                             # nothing at all
])
def test_no_kpoints_setting_is_a_one_line_error(tmp_path, content):
    from cif2x.input_validator import InputValidationError
    vsp = _vasp(tmp_path, content)
    with pytest.raises(InputValidationError, match="KPOINTS: no k-point setting"):
        _build(vsp)


def test_no_kpoints_setting_writes_nothing(tmp_path):
    from cif2x.input_validator import InputValidationError
    vsp = _vasp(tmp_path, {"incar": {"encut": 500}})
    out = tmp_path / "out"
    with pytest.raises(InputValidationError):
        vsp.write_input(None, str(out))
    # the INCAR used to be written before the failure
    assert not out.exists() or not any(out.rglob("*"))


def test_kspacing_in_incar_means_no_kpoints_file(tmp_path):
    vsp = _vasp(tmp_path, {"incar": {"encut": 500, "kspacing": 0.3}})
    assert _build(vsp)["KPOINTS"] is None
    out = tmp_path / "out"
    vsp.write_input(None, str(out))
    assert sorted(p.name for p in out.iterdir()) == ["INCAR", "POSCAR"]
    assert "KSPACING" in (out / "INCAR").read_text()


def test_kspacing_from_template_incar_counts(tmp_path):
    tdir = tmp_path / "tmpl"
    tdir.mkdir()
    (tdir / "INCAR").write_text("ENCUT = 500\nKSPACING = 0.25\n")
    vsp = _vasp(tmp_path, {}, template_dir=tdir)
    assert _build(vsp)["KPOINTS"] is None


def test_kspacing_dry_run_prints_no_kpoints(tmp_path, capsys):
    vsp = _vasp(tmp_path, {"incar": {"kspacing": 0.3}})
    vsp.write_input(None, str(tmp_path / "out"), dry_run=True)
    out = capsys.readouterr().out
    assert "INCAR" in out and "POSCAR" in out and "KPOINTS" not in out


def test_content_kpoints_wins_over_kspacing_and_template(tmp_path):
    tdir = tmp_path / "tmpl"
    tdir.mkdir()
    (tdir / "KPOINTS").write_text("template\n0\nGamma\n2 2 2\n0 0 0\n")
    vsp = _vasp(tmp_path, {"incar": {"kspacing": 0.3},
                           "kpoints": {"type": "gamma_automatic", "kpoints": [6, 6, 6]}},
                template_dir=tdir)
    kpoints = _build(vsp)["KPOINTS"]
    assert list(kpoints.kpts[0]) == [6, 6, 6]


def test_template_kpoints_is_used_when_content_has_none(tmp_path):
    tdir = tmp_path / "tmpl"
    tdir.mkdir()
    (tdir / "KPOINTS").write_text("template\n0\nGamma\n4 4 4\n0 0 0\n")
    for content in ({}, {"kpoints": None}):
        kpoints = _build(_vasp(tmp_path, content, template_dir=tdir))["KPOINTS"]
        assert list(kpoints.kpts[0]) == [4, 4, 4]


def test_empty_kpoints_mapping_generates_the_documented_default(tmp_path):
    # "kpoints: {}" is an explicit request: type gamma_automatic, 1x1x1
    kpoints = _build(_vasp(tmp_path, {"kpoints": {}}))["KPOINTS"]
    assert list(kpoints.kpts[0]) == [1, 1, 1]
    assert kpoints.style.name == "Gamma"


def test_cli_without_kpoints_exits_1_without_traceback(tmp_path, monkeypatch, caplog):
    import sys
    import cif2x.main as main_mod
    yf = tmp_path / "input.yaml"
    yf.write_text("tasks:\n  - output_dir: out\n    content:\n      incar:\n        encut: 500\n      potcar:\n        skip: true\n")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, "argv", ["cif2x", "-t", "vasp", str(yf), str(_nacl(tmp_path))])
    with pytest.raises(SystemExit) as excinfo:
        main_mod.main()
    assert excinfo.value.code == 1
    assert "KPOINTS: no k-point setting" in caplog.text
    assert not (tmp_path / "out").exists() or not any((tmp_path / "out").rglob("*"))
