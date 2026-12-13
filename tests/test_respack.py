
import logging

import pytest

pytest.importorskip("pymatgen")
pytest.importorskip("f90nml")

import f90nml
from pymatgen.core import Lattice, Structure

from cif2x.input_validator import InputValidationError
from cif2x.struct2respack import Struct2RESPACK


class _Struct:
    def __init__(self, structure):
        self.structure = structure


def _cubic():
    return Structure(Lattice.cubic(3.8), ["Cu"], [[0, 0, 0]])


_TEMPLATE = """&param_chiqw
Ecut_for_eps = 5.0
flg_cRPA = 1
/
&param_wannier
N_wannier = 3
Lower_energy_window = 11.0
Upper_energy_window = 14.2
/
&param_interpolation
dense = 8, 8, 8
/
&param_calc_int
/
"""


def _write(tmp_path, text=_TEMPLATE):
    p = tmp_path / "respack.in_tmpl"
    p.write_text(text)
    return str(p)


def _render(tmp_path, structure=None, content=None, template=None):
    params = {"template": template or _write(tmp_path), "content": content or {}}
    gen = Struct2RESPACK(params, _Struct(structure or _cubic()))
    return gen.render()


def test_render_passes_through_n_wannier_and_windows(tmp_path):
    out = _render(tmp_path)
    nml = f90nml.reads(out)
    assert nml["param_wannier"]["n_wannier"] == 3
    assert nml["param_wannier"]["lower_energy_window"] == 11.0
    assert nml["param_wannier"]["upper_energy_window"] == 14.2


def test_without_initial_guess_writes_zero_and_warns(tmp_path, caplog):
    with caplog.at_level(logging.WARNING):
        out = _render(tmp_path)
    nml = f90nml.reads(out)
    assert nml["param_wannier"]["n_initial_guess"] == 0
    assert "dxy" not in out
    # calc_wannier of RESPACK stops on such an input, so the user is told
    assert [r for r in caplog.records if "no initial guess" in r.message]


def test_render_kpath_matches_highsymmkpath_segments(tmp_path):
    from pymatgen.symmetry.bandstructure import HighSymmKpath
    s = _cubic()
    out = _render(tmp_path, structure=s)
    nml = f90nml.reads(out)
    kpath = HighSymmKpath(s).kpath
    seg_lengths = [len(seg) for seg in kpath["path"]]
    nsp = nml["param_interpolation"]["n_sym_points"]
    nsp = [nsp] if isinstance(nsp, int) else list(nsp)
    assert nsp == seg_lengths
    after = out.split("&param_interpolation", 1)[1]
    coord_lines = [ln for ln in after.splitlines()
                   if ln.strip() and not ln.strip().startswith(("/", "&"))
                   and "=" not in ln]
    assert len(coord_lines) == sum(seg_lengths)


def test_missing_n_wannier_rejected(tmp_path):
    t = _TEMPLATE.replace("N_wannier = 3\n", "")
    with pytest.raises(InputValidationError, match="N_wannier"):
        _render(tmp_path, template=_write(tmp_path, t))


def test_nonzero_n_initial_guess_rejected(tmp_path):
    t = _TEMPLATE.replace("N_wannier = 3", "N_wannier = 3\nN_initial_guess = 3")
    with pytest.raises(InputValidationError, match="N_initial_guess"):
        _render(tmp_path, template=_write(tmp_path, t))


def test_window_order_rejected(tmp_path):
    t = _TEMPLATE.replace("Upper_energy_window = 14.2", "Upper_energy_window = 9.0")
    with pytest.raises(InputValidationError, match="window"):
        _render(tmp_path, template=_write(tmp_path, t))


def test_non_param_namelist_rejected(tmp_path):
    t = _TEMPLATE + "&system\nnoncolin = .true.\n/\n"
    with pytest.raises(InputValidationError, match="namelist"):
        _render(tmp_path, template=_write(tmp_path, t))


def test_trailing_content_rejected(tmp_path):
    t = _TEMPLATE + "garbage line not in a namelist\n"
    with pytest.raises(InputValidationError, match="namelist-only|outside"):
        _render(tmp_path, template=_write(tmp_path, t))


def test_trailing_content_after_close_line_rejected(tmp_path):
    # Non-blank text after the terminating '/' on the close line is outside
    # the namelist; f90nml silently drops it, so the validator must reject it.
    t = _TEMPLATE.rstrip("\n") + "  trailing junk\n"
    with pytest.raises(InputValidationError, match="namelist-only|outside"):
        _render(tmp_path, template=_write(tmp_path, t))


def test_trailing_content_after_inline_close_rejected(tmp_path):
    # Same-line '&name ... / junk': the '/' terminates the namelist and the
    # trailing 'junk' is outside content that must be rejected, not dropped.
    t = ("&param_wannier N_wannier=3 Lower_energy_window=11.0 "
         "Upper_energy_window=14.2 / junk\n"
         "&param_interpolation\ndense = 8, 8, 8\n/\n")
    with pytest.raises(InputValidationError, match="namelist-only|outside"):
        _render(tmp_path, template=_write(tmp_path, t))


def test_quoted_slash_value_not_rejected(tmp_path):
    # A '/' inside a quoted value (e.g. a path) must NOT be treated as the
    # namelist terminator — this template is valid and must render.
    t = _TEMPLATE.replace(
        "&param_calc_int\n/\n",
        "&param_calc_int\nfile_name = './dir/out.dat'\n/\n")
    out = _render(tmp_path, template=_write(tmp_path, t))
    assert "&param_wannier" in out


def test_bad_dense_rejected(tmp_path):
    t = _TEMPLATE.replace("dense = 8, 8, 8", "dense = 8, 8")
    with pytest.raises(InputValidationError, match="dense"):
        _render(tmp_path, template=_write(tmp_path, t))


def test_reading_sk_format_nonzero_rejected(tmp_path):
    t = _TEMPLATE.replace("dense = 8, 8, 8", "dense = 8, 8, 8\nreading_sk_format = 1")
    with pytest.raises(InputValidationError, match="reading_sk_format"):
        _render(tmp_path, template=_write(tmp_path, t))


def test_template_not_found_rejected(tmp_path):
    with pytest.raises(InputValidationError, match="not found"):
        Struct2RESPACK({"template": str(tmp_path / "nope.in_tmpl"), "content": {}},
                       _Struct(_cubic()))


@pytest.mark.parametrize("bad", [0, -1])
def test_n_wannier_nonpositive_rejected(tmp_path, bad):
    t = _TEMPLATE.replace("N_wannier = 3", "N_wannier = {}".format(bad))
    with pytest.raises(InputValidationError, match="N_wannier"):
        _render(tmp_path, template=_write(tmp_path, t))


def test_missing_windows_rejected(tmp_path):
    t = (_TEMPLATE
         .replace("Lower_energy_window = 11.0\n", "")
         .replace("Upper_energy_window = 14.2\n", ""))
    with pytest.raises(InputValidationError, match="window|Lower|Upper"):
        _render(tmp_path, template=_write(tmp_path, t))


def test_template_unparseable_rejected(tmp_path):
    # Unterminated namelist (no closing '/') makes f90nml.reads raise; the
    # generator must wrap it as a user-facing InputValidationError.
    t = "&param_wannier\nN_wannier = 3\n"
    with pytest.raises(InputValidationError, match="parse|failed"):
        _render(tmp_path, template=_write(tmp_path, t))


def test_content_unknown_namelist_rejected(tmp_path):
    with pytest.raises(InputValidationError, match="unexpected namelist"):
        _render(tmp_path, content={"param_bogus": {"x": 1}})


def test_content_non_mapping_namelist_rejected(tmp_path):
    with pytest.raises(InputValidationError, match="mapping"):
        _render(tmp_path, content={"param_wannier": "oops"})


def test_bool_window_rejected(tmp_path):
    t = _TEMPLATE.replace("Lower_energy_window = 11.0", "Lower_energy_window = .false.")
    with pytest.raises(InputValidationError, match="window|Lower"):
        _render(tmp_path, template=_write(tmp_path, t))


def test_bool_dense_rejected(tmp_path):
    t = _TEMPLATE.replace("dense = 8, 8, 8", "dense = .true.")
    with pytest.raises(InputValidationError, match="dense"):
        _render(tmp_path, template=_write(tmp_path, t))


def test_non_integer_reading_sk_format_rejected(tmp_path):
    t = _TEMPLATE.replace("dense = 8, 8, 8", "dense = 8, 8, 8\nreading_sk_format = 'x'")
    with pytest.raises(InputValidationError, match="reading_sk_format"):
        _render(tmp_path, template=_write(tmp_path, t))


def test_write_input_dry_run(tmp_path, capsys):
    params = {"template": _write(tmp_path), "content": {}}
    gen = Struct2RESPACK(params, _Struct(_cubic()))
    gen.write_input("input.in", str(tmp_path), dry_run=True)
    out = capsys.readouterr().out
    assert "input.in" in out and "&param_wannier" in out
    assert not (tmp_path / "input.in").exists()
    gen.write_input("input.in", str(tmp_path), dry_run=False)
    assert (tmp_path / "input.in").exists()


def test_bool_reading_sk_format_rejected(tmp_path):
    t = _TEMPLATE.replace("dense = 8, 8, 8", "dense = 8, 8, 8\nreading_sk_format = .true.")
    with pytest.raises(InputValidationError, match="reading_sk_format"):
        _render(tmp_path, template=_write(tmp_path, t))


def test_nonintegral_reading_sk_format_rejected(tmp_path):
    t = _TEMPLATE.replace("dense = 8, 8, 8", "dense = 8, 8, 8\nreading_sk_format = 0.5")
    with pytest.raises(InputValidationError, match="reading_sk_format"):
        _render(tmp_path, template=_write(tmp_path, t))


# --- initial guess written in the template, after &param_wannier -------------

_GUESS = "dxy 0.5 0.5 0.5 0.5\ndyz 0.5 0.5 0.5 0.5\ndzx 0.5 0.5 0.5 0.5\n"


def _with_guess(lines=_GUESS, extra=""):
    """_TEMPLATE with keys added to &param_wannier and lines after its '/'."""
    return _TEMPLATE.replace(
        "Upper_energy_window = 14.2\n/\n",
        "Upper_energy_window = 14.2\n" + extra + "/\n" + lines)


def _wannier_block(out):
    """The lines between the '/' of &param_wannier and the next namelist."""
    tail = out.split("&param_wannier", 1)[1].split("/\n", 1)[1]
    return tail.split("&", 1)[0].splitlines()


def test_template_guess_is_passed_through(tmp_path, caplog):
    with caplog.at_level(logging.WARNING):
        out = _render(tmp_path, template=_write(tmp_path, _with_guess()))
    assert _wannier_block(out) == _GUESS.splitlines()
    # the number of lines is counted when N_initial_guess is left out
    assert f90nml.reads(out)["param_wannier"]["n_initial_guess"] == 3
    assert not caplog.records


def test_template_guess_with_n_initial_guess_and_comments(tmp_path):
    # as in the samples of RESPACK: a comment after '/', Fortran exponents
    t = _TEMPLATE.replace(
        "Upper_energy_window = 14.2\n/\n",
        "Upper_energy_window = 14.2\nN_initial_guess = 3/  ! number of Gaussians\n"
        "dxy 0.50D0 0.500D0 0.500D0 0.500D0  ! t2g\n"
        "dyz 0.50D0 0.500D0 0.500D0 0.500D0\n"
        "\n"
        "dzx 0.50D0 0.500D0 0.500D0 0.500D0\n")
    out = _render(tmp_path, template=_write(tmp_path, t))
    assert _wannier_block(out) == [
        "dxy 0.50D0 0.500D0 0.500D0 0.500D0",
        "dyz 0.50D0 0.500D0 0.500D0 0.500D0",
        "dzx 0.50D0 0.500D0 0.500D0 0.500D0",
    ]


def test_template_guess_count_mismatch_rejected(tmp_path):
    t = _with_guess(extra="N_initial_guess = 2\n")
    with pytest.raises(InputValidationError, match="N_initial_guess = 2 needs 2"):
        _render(tmp_path, template=_write(tmp_path, t))


def test_template_guess_must_match_n_wannier(tmp_path):
    # what calc_wannier reports as 'wrong input: nigs/=n_occ'
    t = _with_guess(lines="dxy 0.5 0.5 0.5 0.5\ndyz 0.5 0.5 0.5 0.5\n")
    with pytest.raises(InputValidationError, match="2 line.*N_wannier = 3"):
        _render(tmp_path, template=_write(tmp_path, t))


@pytest.mark.parametrize("line, message", [
    ("Dxy 0.5 0.5 0.5 0.5", "unknown orbital 'Dxy'"),
    ("fxyz 0.5 0.5 0.5 0.5", "unknown orbital 'fxyz'"),
    ("dzx 0.5 0.5 0.5", "followed by 4 numbers"),
    ("dzx 0.5 0.5 0.5 0.5 0.5", "followed by 4 numbers"),
    ("dzx 0.5 0.5 0.5 half", "followed by 4 numbers"),
])
def test_template_guess_bad_line_rejected(tmp_path, line, message):
    t = _with_guess(lines="dxy 0.5 0.5 0.5 0.5\ndyz 0.5 0.5 0.5 0.5\n" + line + "\n")
    with pytest.raises(InputValidationError, match=message):
        _render(tmp_path, template=_write(tmp_path, t))


def test_template_guess_with_local_axes(tmp_path):
    axes = " 1 0 0 0 1 0 0 0 1"
    lines = "".join(f"{o} 0.5 0.5 0.5 0.5{axes}\n" for o in ("dxy", "dyz", "dzx"))
    t = _with_guess(lines=lines, extra="flg_initial_guess_direc = 1\n")
    out = _render(tmp_path, template=_write(tmp_path, t))
    assert len(_wannier_block(out)) == 3
    # without the axes the lines are too short for this setting
    t = _with_guess(extra="flg_initial_guess_direc = 1\n")
    with pytest.raises(InputValidationError, match="followed by 13 numbers"):
        _render(tmp_path, template=_write(tmp_path, t))


def test_template_guess_with_bmat(tmp_path):
    # flg_BMAT = 1: N_initial_guess rows of N_wannier numbers follow the guess,
    # and the number of Gaussians need not be N_wannier
    lines = _GUESS + "dz2 0.5 0.5 0.5 0.5\n" + "1.0 0.0 0.0\n" * 4
    t = _with_guess(lines=lines, extra="flg_BMAT = 1\nN_initial_guess = 4\n")
    out = _render(tmp_path, template=_write(tmp_path, t))
    assert len(_wannier_block(out)) == 8

    bad = _GUESS + "dz2 0.5 0.5 0.5 0.5\n" + "1.0 0.0\n" * 4
    t = _with_guess(lines=bad, extra="flg_BMAT = 1\nN_initial_guess = 4\n")
    with pytest.raises(InputValidationError, match="BMAT row.*3 numbers"):
        _render(tmp_path, template=_write(tmp_path, t))

    t = _with_guess(lines=lines, extra="flg_BMAT = 1\n")
    with pytest.raises(InputValidationError, match="required with flg_BMAT = 1"):
        _render(tmp_path, template=_write(tmp_path, t))


def test_content_after_other_namelists_still_rejected(tmp_path):
    # the k-coords block of a RESPACK input belongs to cif2x, not the template
    t = _TEMPLATE.replace("dense = 8, 8, 8\n/\n",
                          "dense = 8, 8, 8\n/\n0.0 0.0 0.0\n0.5 0.0 0.0\n")
    with pytest.raises(InputValidationError, match="only after &param_wannier"):
        _render(tmp_path, template=_write(tmp_path, t))


# --- initial guess generated from content.initial_guess ----------------------

def _two_cu():
    # two Cu sites and one O, to see the order of the generated lines
    return Structure(Lattice.cubic(4.0), ["Cu", "O", "Cu"],
                     [[0, 0, 0], [0.5, 0.5, 0.5], [0.5, 0.5, 0]])


def test_content_guess_generated_from_positions(tmp_path, caplog):
    t = _TEMPLATE.replace("N_wannier = 3", "N_wannier = 4")
    content = {"initial_guess": [
        {"element": "Cu", "orbitals": ["dx2", "dz2"], "exponent": 0.6}]}
    with caplog.at_level(logging.WARNING):
        out = _render(tmp_path, structure=_two_cu(), content=content,
                      template=_write(tmp_path, t))
    # every orbital on the first Cu site, then on the second
    assert _wannier_block(out) == [
        "dx2 0.6 0.000000 0.000000 0.000000",
        "dz2 0.6 0.000000 0.000000 0.000000",
        "dx2 0.6 0.500000 0.500000 0.000000",
        "dz2 0.6 0.500000 0.500000 0.000000",
    ]
    assert f90nml.reads(out)["param_wannier"]["n_initial_guess"] == 4
    assert not caplog.records


def test_content_guess_several_entries_and_single_orbital(tmp_path):
    t = _TEMPLATE.replace("N_wannier = 3", "N_wannier = 5")
    content = {
        "initial_guess": [
            {"element": "O", "orbitals": ["px", "py", "pz"], "exponent": 1},
            {"element": "Cu", "orbitals": "dx2", "exponent": 0.6},
        ],
        "param_wannier": {"N_initial_guess": 5},
    }
    out = _render(tmp_path, structure=_two_cu(), content=content,
                  template=_write(tmp_path, t))
    block = _wannier_block(out)
    assert block[:3] == [f"{o} 1.0 0.500000 0.500000 0.500000" for o in ("px", "py", "pz")]
    assert block[3:] == ["dx2 0.6 0.000000 0.000000 0.000000",
                         "dx2 0.6 0.500000 0.500000 0.000000"]


def test_content_guess_must_match_n_wannier(tmp_path):
    # N_wannier = 3, but two Cu sites with two orbitals each give four lines
    content = {"initial_guess": [
        {"element": "Cu", "orbitals": ["dx2", "dz2"], "exponent": 0.6}]}
    with pytest.raises(InputValidationError, match="4 line.*N_wannier = 3"):
        _render(tmp_path, structure=_two_cu(), content=content)


def test_content_guess_n_initial_guess_mismatch_rejected(tmp_path):
    content = {
        "initial_guess": [
            {"element": "Cu", "orbitals": ["dxy", "dyz", "dzx"], "exponent": 0.5}],
        "param_wannier": {"N_initial_guess": 2},
    }
    with pytest.raises(InputValidationError, match="3 initial-guess.*N_initial_guess = 2"):
        _render(tmp_path, content=content)


@pytest.mark.parametrize("entry, message", [
    ({"element": "V", "orbitals": ["dxy"], "exponent": 0.5}, "element 'V' is not in the structure"),
    ({"element": "Cu", "orbitals": ["dxy", "t2g"], "exponent": 0.5}, "'orbitals' must be taken from"),
    ({"element": "Cu", "orbitals": [], "exponent": 0.5}, "'orbitals' must be taken from"),
    ({"element": "Cu", "orbitals": ["dxy"], "exponent": 0}, "'exponent' must be a positive number"),
    ({"element": "Cu", "orbitals": ["dxy"], "exponent": True}, "'exponent' must be a positive number"),
    ({"element": "Cu", "orbitals": ["dxy"]}, "missing 'exponent'"),
    ({"element": "Cu", "orbitals": ["dxy"], "exponent": 0.5, "position": [0, 0, 0]},
     "unknown key 'position'"),
    ("Cu dxy 0.5", "must be a mapping"),
])
def test_content_guess_bad_entry_rejected(tmp_path, entry, message):
    with pytest.raises(InputValidationError, match=message):
        _render(tmp_path, content={"initial_guess": [entry]})


@pytest.mark.parametrize("spec", [[], "V", 3])
def test_content_guess_not_a_list_rejected(tmp_path, spec):
    with pytest.raises(InputValidationError, match="'initial_guess' must be a list"):
        _render(tmp_path, content={"initial_guess": spec})


def test_guess_given_twice_rejected(tmp_path):
    content = {"initial_guess": [
        {"element": "Cu", "orbitals": ["dxy", "dyz", "dzx"], "exponent": 0.5}]}
    with pytest.raises(InputValidationError, match="given twice"):
        _render(tmp_path, content=content, template=_write(tmp_path, _with_guess()))


def test_content_guess_needs_default_flags(tmp_path):
    content = {
        "initial_guess": [
            {"element": "Cu", "orbitals": ["dxy", "dyz", "dzx"], "exponent": 0.5}],
        "param_wannier": {"flg_BMAT": 1},
    }
    with pytest.raises(InputValidationError, match="Write the initial guess in the template"):
        _render(tmp_path, content=content)


@pytest.mark.parametrize("key, value", [
    ("flg_initial_guess_direc", 3), ("flg_BMAT", 2), ("reading_bmat_format", True)])
def test_bad_wannier_flag_rejected(tmp_path, key, value):
    with pytest.raises(InputValidationError, match=key):
        _render(tmp_path, content={"param_wannier": {key: value}})


@pytest.mark.parametrize("value", [-1, 1.5, True, "three"])
def test_bad_n_initial_guess_rejected(tmp_path, value):
    with pytest.raises(InputValidationError, match="non-negative integer"):
        _render(tmp_path, content={"param_wannier": {"N_initial_guess": value}})


# --- &param_visualization ----------------------------------------------------

def test_param_visualization_always_written(tmp_path):
    # calc_wannier reads the block even when nothing is set in it
    out = _render(tmp_path)
    assert "&param_visualization\n/\n" in out
    assert out.index("&param_interpolation") < out.index("&param_visualization") \
        < out.index("&param_calc_int")


def test_param_visualization_from_template_kept(tmp_path):
    t = _TEMPLATE.replace("&param_calc_int",
                          "&param_visualization\nflg_vis_wannier = 1\n/\n&param_calc_int")
    out = _render(tmp_path, template=_write(tmp_path, t))
    assert out.count("&param_visualization") == 1
    assert f90nml.reads(out)["param_visualization"]["flg_vis_wannier"] == 1


# --- k-path of a cell that is not the standardized primitive cell ------------

def test_kpath_of_body_centred_cell_is_written_for_the_cell_in_use(tmp_path, caplog):
    # La2CuO4, a sample of RESPACK: use_primitive gives a cell with other
    # basis vectors than the standardized one, for which pymatgen's path holds
    from cif2x.qe.cards import high_symmetry_kpath

    conv = Structure.from_spacegroup(
        "I4/mmm", Lattice.tetragonal(3.78, 13.2), ["La", "Cu", "O", "O"],
        [[0, 0, 0.361], [0, 0, 0], [0, 0.5, 0], [0, 0, 0.182]])
    cell = conv.get_primitive_structure(tolerance=0.01)
    with caplog.at_level(logging.WARNING):
        out = _render(tmp_path, structure=cell, template=_write(tmp_path, _with_guess()))
    assert not [r for r in caplog.records if "band path" in r.message]

    kpath = high_symmetry_kpath(cell)
    rows = [line for line in out.splitlines() if "  ! " in line]
    assert len(rows) == sum(len(seg) for seg in kpath["path"])
    x = kpath["kpoints"]["X"]
    assert "{:.6f} {:.6f} {:.6f}  ! X".format(*x) in rows


# --- dense may be left out ----------------------------------------------------

def test_dense_may_be_left_out(tmp_path):
    # RESPACK takes 0, 0, 0 then; two of its own samples do not set it
    t = _TEMPLATE.replace("dense = 8, 8, 8\n", "")
    out = _render(tmp_path, template=_write(tmp_path, t))
    interp = f90nml.reads(out)["param_interpolation"]
    assert "dense" not in interp
    assert "n_sym_points" in interp


def test_dense_single_integer_is_expanded(tmp_path):
    out = _render(tmp_path, content={"param_interpolation": {"dense": 4}})
    assert f90nml.reads(out)["param_interpolation"]["dense"] == [4, 4, 4]


# --- bands chosen by index instead of an energy window -----------------------

_BY_INDEX = _TEMPLATE.replace(
    "Lower_energy_window = 11.0\nUpper_energy_window = 14.2\n",
    "flg_specify_energywindow = .false.\nflg_specify_bandindices = .true.\n"
    "bandindex_min = 21\nbandindex_max = 23\n")


def test_band_indices_instead_of_energy_window(tmp_path):
    out = _render(tmp_path, template=_write(tmp_path, _BY_INDEX))
    wann = f90nml.reads(out)["param_wannier"]
    assert wann["flg_specify_bandindices"] is True
    assert (wann["bandindex_min"], wann["bandindex_max"]) == (21, 23)
    assert "lower_energy_window" not in wann


@pytest.mark.parametrize("old, new", [
    ("bandindex_min = 21\n", ""),
    ("bandindex_min = 21", "bandindex_min = 24"),
    ("bandindex_min = 21", "bandindex_min = 0"),
    ("bandindex_max = 23", "bandindex_max = 23.5"),
])
def test_bad_band_indices_rejected(tmp_path, old, new):
    t = _BY_INDEX.replace(old, new)
    with pytest.raises(InputValidationError, match="bandindex_min"):
        _render(tmp_path, template=_write(tmp_path, t))


@pytest.mark.parametrize("flags", [
    "flg_specify_bandindices = .true.\n",                                   # both true
    "flg_specify_energywindow = .false.\n",                                 # both false
])
def test_window_and_index_flags_must_differ(tmp_path, flags):
    t = _TEMPLATE.replace("N_wannier = 3\n", "N_wannier = 3\n" + flags)
    with pytest.raises(InputValidationError, match="one of 'flg_specify_energywindow'"):
        _render(tmp_path, template=_write(tmp_path, t))


def test_selection_flag_must_be_logical(tmp_path):
    with pytest.raises(InputValidationError, match="flg_specify_bandindices.*true or false"):
        _render(tmp_path, content={"param_wannier": {"flg_specify_bandindices": 1}})


# --- the list of Wannier functions after &param_visualization ----------------

def _with_write_list(lines, n="N_write_wannier = 2\n"):
    return _TEMPLATE.replace(
        "&param_calc_int",
        "&param_visualization\nflg_vis_wannier = 1\n" + n + "/\n" + lines + "&param_calc_int")


def test_write_list_is_passed_through(tmp_path):
    out = _render(tmp_path, template=_write(tmp_path, _with_write_list("1 3  ! which ones\n")))
    tail = out.split("&param_visualization", 1)[1].split("/\n", 1)[1]
    assert tail.split("&", 1)[0].splitlines() == ["1 3"]
    assert f90nml.reads(out)["param_visualization"]["n_write_wannier"] == 2


@pytest.mark.parametrize("lines, n", [
    ("", "N_write_wannier = 2\n"),          # the list is missing
    ("1\n", "N_write_wannier = 2\n"),       # too short
    ("1 2 3\n", "N_write_wannier = 2\n"),   # too long
    ("1 4\n", "N_write_wannier = 2\n"),     # there are three Wannier functions
    ("1 x\n", "N_write_wannier = 2\n"),
])
def test_bad_write_list_rejected(tmp_path, lines, n):
    with pytest.raises(InputValidationError, match="N_write_wannier = 2 needs 2"):
        _render(tmp_path, template=_write(tmp_path, _with_write_list(lines, n)))


def test_write_list_without_n_write_wannier_rejected(tmp_path):
    with pytest.raises(InputValidationError, match="N_write_wannier is not set"):
        _render(tmp_path, template=_write(tmp_path, _with_write_list("1 3\n", n="")))


def test_bad_n_write_wannier_rejected(tmp_path):
    with pytest.raises(InputValidationError, match="N_write_wannier.*non-negative integer"):
        _render(tmp_path, content={"param_visualization": {"N_write_wannier": -1}})


# --- names RESPACK does not know ----------------------------------------------

def test_unknown_name_in_a_namelist_warns(tmp_path, caplog):
    # a misspelt name is written as it is and stops the Fortran read
    t = _with_guess().replace("Ecut_for_eps = 5.0", "Ecut_for_esp = 5.0")
    with caplog.at_level(logging.WARNING):
        out = _render(tmp_path, content={"param_wannier": {"N_wanier": 3}},
                      template=_write(tmp_path, t))
    assert "ecut_for_esp" in out
    messages = [r.getMessage() for r in caplog.records]
    assert any("&param_chiqw has 'ecut_for_esp'" in m for m in messages)
    assert any("&param_wannier has 'n_wanier'" in m for m in messages)


def test_known_names_give_no_warning(tmp_path, caplog):
    # every variable of the namelists, in the spelling of the RESPACK manual
    content = {
        "param_chiqw": {"Num_freq_grid": 70, "MPI_num_qcomm": 1, "flg_calc_type": 0},
        "param_wannier": {"icell": 1, "EPS_SPREAD": 1.0e-4, "set_inner_window": False,
                          "flg_fermisurface": 0, "calc_k": [0.0, 0.0, 0.0]},
        "param_interpolation": {"Ndiv": 40},
        "param_visualization": {"flg_vis_wannier": 0, "ix_vis_min": -1},
        "param_calc_int": {"calc_ifreq": 1, "ix_intJ_min": 0, "iz_intJ_max": 0},
    }
    with caplog.at_level(logging.WARNING):
        _render(tmp_path, content=content, template=_write(tmp_path, _with_guess()))
    assert not caplog.records
