"""Faults in a Quantum ESPRESSO task end in a one-line error, not a traceback,
and two cases that used to go wrong silently: magnetically distinct sites
merged by the primitive-cell reduction, and the band-path warning for a
standard cell that is merely turned."""

import numpy as np
import pytest

pytest.importorskip("pymatgen.core")

from pymatgen.core import Lattice, Structure
from pymatgen.io.cif import CifWriter

from cif2x.cif2struct import Cif2Struct, primitive_structure
from cif2x.input_validator import InputValidationError, validate_input
from cif2x.qe.cards import _is_rotated_copy, generate_k_points, high_symmetry_kpath
from cif2x.qe.qeutil import parse_namelists
from cif2x.struct2qe import Struct2QE


def _nacl(tmp_path, params=None):
    s = Structure(Lattice.cubic(5.62), ["Na", "Cl"], [[0, 0, 0], [0.5, 0.5, 0.5]])
    p = tmp_path / "NaCl.cif"
    CifWriter(s).write_file(str(p))
    return Cif2Struct(str(p), params or {})


def _render(tmp_path, mode="scf", namelist=None, **cards):
    if namelist is None:
        namelist = {"system": {"ecutwfc": 30, "ecutrho": 120}}
    pp = tmp_path / "pp.csv"
    pp.write_text("element,pseudopotential\nNa,x\nCl,y\n")
    content = {"namelist": namelist}
    content.update(cards)
    qe = Struct2QE({"mode": mode, "optional": {"pp_file": str(pp)}, "content": content},
                   _nacl(tmp_path))
    return qe.contents[0][1].render()


class _FakeStruct:
    def __init__(self, structure):
        self.structure = structure


class _FakeQE:
    def __init__(self, structure, mode="scf"):
        self.mode = mode
        self.struct = _FakeStruct(structure)


def _fcc_primitive():
    from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
    conv = Structure.from_spacegroup("Fm-3m", Lattice.cubic(5.62), ["Na", "Cl"],
                                     [[0, 0, 0], [0.5, 0.5, 0.5]])
    return SpacegroupAnalyzer(conv).get_primitive_standard_structure(
        international_monoclinic=False)


def _turned(structure):
    """The same cell as a CIF file gives it: lengths and angles, no orientation."""
    return Structure(Lattice.from_parameters(*structure.lattice.parameters),
                     structure.species, structure.frac_coords)


# --- cards and namelists left blank or given as a scalar -------------------

def test_blank_card_in_a_mode_without_generators_is_skipped(tmp_path, caplog):
    # "CELL_PARAMETERS:" under a mode that is not a pw.x one (dos, or a slip
    # such as "scff") used to end in a TypeError when the input was written
    with caplog.at_level("WARNING", logger="cif2x.qe.content"):
        text = _render(tmp_path, mode="scff", CELL_PARAMETERS=None)
    assert "CELL_PARAMETERS" not in text
    assert any("card CELL_PARAMETERS is empty; skipped" in r.getMessage()
               for r in caplog.records)


@pytest.mark.parametrize("mode", ["scf", "dos"])
@pytest.mark.parametrize("card", ["K_POINTS", "ATOMIC_POSITIONS"])
def test_card_given_as_a_scalar_is_an_input_error(tmp_path, mode, card):
    with pytest.raises(InputValidationError, match=f"content.{card} must be a mapping"):
        _render(tmp_path, mode=mode, **{card: "automatic"})


def test_blank_system_is_reported_as_a_missing_namelist(tmp_path):
    with pytest.raises(InputValidationError, match="requires a &system namelist"):
        _render(tmp_path, namelist={"system": None})


def test_blank_system_in_another_mode_is_skipped(tmp_path, caplog):
    with caplog.at_level("WARNING", logger="cif2x.qe.content"):
        text = _render(tmp_path, mode="dos", namelist={"dos": {"prefix": "x"}, "system": None})
    assert "&dos" in text and "&system" not in text


def test_blank_control_gets_the_calculation(tmp_path):
    text = _render(tmp_path, namelist={"control": None,
                                       "system": {"ecutwfc": 30, "ecutrho": 120}})
    assert "calculation = 'scf'" in text


@pytest.mark.parametrize("namelist, where", [
    ("abc", "content.namelist must be a mapping"),
    ({"control": "abc", "system": {"ecutwfc": 30}}, "content.namelist.control must be a mapping"),
    ({"system": [1, 2]}, "content.namelist.system must be a mapping"),
])
def test_namelist_that_is_not_a_mapping_is_an_input_error(tmp_path, namelist, where):
    with pytest.raises(InputValidationError, match=where):
        _render(tmp_path, namelist=namelist)


@pytest.mark.parametrize("key", ["mode", "template"])
def test_task_keys_that_name_things_must_be_strings(key):
    task = {"mode": "scf", "output_file": "scf.in"}
    task[key] = 1
    with pytest.raises(InputValidationError, match=f"'{key}' must be a string"):
        validate_input({"tasks": [task]}, "quantum_espresso")


# --- K_POINTS --------------------------------------------------------------

@pytest.mark.parametrize("params, message", [
    ({"grid": "abc"}, "invalid grid"),
    ({"grid": [4, 4, "x"]}, "invalid grid"),
    ({"grid": [0, 4, 4]}, "invalid grid"),
    ({"grid": 2.5}, "invalid grid"),
    ({"grid": []}, "invalid grid"),
    ({"grid": {"a": 1}}, "invalid grid"),
    ({"vol_density": "abc"}, "vol_density must be a number"),
    ({"vol_density": None}, "vol_density must be a number"),
    ({"kshifts": "abc"}, "kshifts must be a list of three"),
    ({"kshifts": [1, 1]}, "kshifts must be a list of three"),
    ({"kshifts": [0, 0, 2]}, "kshifts must be a list of three"),
])
def test_k_points_values_of_the_wrong_kind_are_input_errors(params, message):
    qe = _FakeQE(Structure(Lattice.cubic(3.8), ["Cu"], [[0, 0, 0]]))
    with pytest.raises(InputValidationError, match=message):
        generate_k_points(qe, dict(option="automatic", **params))


@pytest.mark.parametrize("grid, expected", [
    (4, [4, 4, 4]), ("4", [4, 4, 4]), (4.0, [4, 4, 4]),
    ([6], [6, 6, 6]), ([4, 4], [4, 4, 1]), ([2, 3, 4], [2, 3, 4]),
])
def test_k_points_grid_forms_that_are_accepted(grid, expected):
    qe = _FakeQE(Structure(Lattice.cubic(3.8), ["Cu"], [[0, 0, 0]]))
    card = generate_k_points(qe, {"option": "automatic", "grid": grid, "kshifts": [1, 1, 1]})
    assert card["data"] == [expected + [1, 1, 1]]


@pytest.mark.parametrize("params, message", [
    ({"line_npoints": "abc"}, "line_npoints"),
    ({"line_npoints": 2.5}, "line_npoints"),
    ({"path": 5}, "list of label sequences"),
    ({"path": "GX"}, "list of label sequences"),
    ({"path": [["\\Gamma", "X"], 5]}, "list of label sequences"),
])
def test_band_path_values_of_the_wrong_kind_are_input_errors(params, message):
    qe = _FakeQE(Structure(Lattice.cubic(3.8), ["Cu"], [[0, 0, 0]]), mode="bands")
    with pytest.raises(InputValidationError, match=message):
        generate_k_points(qe, dict(option="crystal_b", **params))


# --- cutoffs given by the user ---------------------------------------------

@pytest.mark.parametrize("system", [
    {"ecutwfc": "abc", "ecutrho": 200},     # used to be written as 'abc'
    {"ecutwfc": 30, "ecutrho": "abc"},
    {"ecutwfc": [30, 40], "ecutrho": 200},
])
def test_cutoff_that_is_not_a_number_is_an_input_error(tmp_path, system):
    with pytest.raises(InputValidationError, match="must be numeric"):
        _render(tmp_path, namelist={"system": system})


def test_cutoff_given_as_a_numeric_string_is_written_as_a_number(tmp_path):
    text = _render(tmp_path, namelist={"system": {"ecutwfc": "40", "ecutrho": "160"}})
    assert "ecutwfc = 40.0" in text and "ecutrho = 160.0" in text
    assert "'40'" not in text


def test_cutoff_given_as_a_number_is_written_unchanged(tmp_path):
    text = _render(tmp_path, namelist={"system": {"ecutwfc": 50, "ecutrho": 100}})
    assert "ecutwfc = 50\n" in text and "ecutrho = 100\n" in text


# --- primitive cell of magnetic structure data -----------------------------

def _bcc_fe(magmoms):
    return Structure(Lattice.cubic(2.87), ["Fe", "Fe"], [[0, 0, 0], [0.5, 0.5, 0.5]],
                     site_properties={"magmom": magmoms})


@pytest.mark.parametrize("magmoms, nsites", [
    ([[0, 0, 2.2], [0, 0, 2.2]], 1),        # ferromagnet: one site
    ([[0, 0, 2.2], [0, 0, -2.2]], 2),       # collinear antiferromagnet
    ([[2, 0, 0], [0, 2, 0]], 2),            # equal size, different direction
])
def test_primitive_cell_keeps_magnetically_distinct_sites(magmoms, nsites):
    prim = primitive_structure(_bcc_fe(magmoms), 0.01)
    assert len(prim) == nsites
    assert set(prim.site_properties) == {"magmom"}


@pytest.mark.parametrize("structure_params", [{"use_ibrav": True}, {"use_primitive": True}])
def test_noncollinear_sites_of_equal_size_survive_the_reduction(tmp_path, structure_params):
    # the two Fe used to be merged into one: the input came out as a
    # ferromagnet with nspin = 2, without any message
    p = tmp_path / "fe.mcif"
    CifWriter(_bcc_fe([[2, 0, 0], [0, 2, 0]]), write_magmoms=True).write_file(str(p))
    pp = tmp_path / "pp.csv"
    pp.write_text("element,pseudopotential,zval\nFe,pbe,16\n")
    struct = Cif2Struct(str(p), structure_params)
    qe = Struct2QE({
        "mode": "scf",
        "optional": {"pp_file": str(pp)},
        "content": {"namelist": {"system": {"ibrav": None, "nat": None, "ntyp": None,
                                            "ecutwfc": 40, "ecutrho": 320}},
                    "ATOMIC_POSITIONS": None},
    }, struct)
    system = qe.contents[0][1].namelist["system"]
    assert system["nat"] == 2 and system["ntyp"] == 2
    assert system.get("noncolin") is True and "nspin" not in system


# --- band path: the standard cell in another orientation --------------------

def _band_path_warnings(structure, caplog):
    caplog.clear()
    with caplog.at_level("WARNING", logger="cif2x.qe.cards"):
        kpath = high_symmetry_kpath(structure)
    return kpath, [r.getMessage() for r in caplog.records if "band path" in r.getMessage()]


def test_standard_cell_read_without_orientation_gives_no_warning(caplog):
    # what a CIF file of the standard primitive cell looks like to pymatgen
    std = _fcc_primitive()
    turned = _turned(std)
    assert not np.allclose(turned.lattice.matrix, std.lattice.matrix)
    kpath, messages = _band_path_warnings(turned, caplog)
    assert messages == []
    assert set(kpath["kpoints"]) >= {"\\Gamma", "X", "L"}


def test_primitive_cell_of_a_conventional_cell_gives_no_warning(caplog):
    conv = Structure.from_spacegroup("Fm-3m", Lattice.cubic(5.62), ["Na", "Cl"],
                                     [[0, 0, 0], [0.5, 0.5, 0.5]])
    _, messages = _band_path_warnings(conv.get_primitive_structure(), caplog)
    assert messages == []


def test_zinc_blende_primitive_cell_gives_no_warning(caplog):
    # reduced from the conventional cell, As sits at 3/4 instead of 1/4: the
    # inverted arrangement, equivalent for a non-magnetic structure
    conv = Structure.from_spacegroup("F-43m", Lattice.cubic(5.65), ["Ga", "As"],
                                     [[0, 0, 0], [0.25, 0.25, 0.25]])
    _, messages = _band_path_warnings(conv.get_primitive_structure(), caplog)
    assert messages == []


def test_other_cells_still_get_the_warning(caplog):
    std = _fcc_primitive()
    conv = Structure.from_spacegroup("Fm-3m", Lattice.cubic(5.62), ["Na", "Cl"],
                                     [[0, 0, 0], [0.5, 0.5, 0.5]])
    supercell = std.copy()
    supercell.make_supercell([2, 1, 1])
    for s in (conv, supercell):
        _, messages = _band_path_warnings(s, caplog)
        assert any("may be incorrect" in m for m in messages)


# --- band path: a primitive cell with other basis vectors --------------------

def _little_group_orders(structure, kpoints):
    """For each k-point, how many operations of the point group (with and
    without time reversal) leave it in place up to a reciprocal lattice vector.

    The number belongs to the point as such: it does not depend on the basis
    vectors or on the orientation of the crystal, so it tells whether the
    coordinates name the same kind of point in two descriptions of a crystal.
    """
    from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

    ops = SpacegroupAnalyzer(structure, symprec=0.01).get_symmetry_operations(cartesian=False)
    rotations = {tuple(map(tuple, np.rint(op.rotation_matrix).astype(int))) for op in ops}
    orders = []
    for k in kpoints:
        n = 0
        for r in rotations:
            image = np.linalg.inv(np.array(r)).T @ np.asarray(k, dtype=float)
            for sign in (1, -1):
                d = sign * image - k
                n += bool(np.allclose(d, np.rint(d), atol=1.0e-5))
        orders.append(n)
    return orders


_CENTRED = {
    # body-centred tetragonal, as La2CuO4 (a sample of RESPACK)
    "bct": ("I4/mmm", Lattice.tetragonal(3.78, 13.2), ["La", "Cu", "O", "O"],
            [[0, 0, 0.361], [0, 0, 0], [0, 0.5, 0], [0, 0, 0.182]]),
    "orcf": ("Fmmm", Lattice.orthorhombic(4.1, 5.2, 6.7), ["Cu", "O"],
             [[0, 0, 0], [0, 0, 0.3]]),
    "orcc": ("Cmcm", Lattice.orthorhombic(3.1, 9.2, 5.7), ["Cu", "O"],
             [[0, 0.1, 0.25], [0, 0.4, 0.25]]),
    "rhl": ("R-3m", Lattice.hexagonal(4.14, 28.6), ["Bi", "Se", "Se"],
            [[0, 0, 0.4], [0, 0, 0], [0, 0, 0.21]]),
    "mclc": ("C2/m", Lattice.monoclinic(9.6, 3.0, 5.2, 107.0), ["Cu", "O"],
             [[0, 0, 0], [0.2, 0, 0.3]]),
}


@pytest.mark.parametrize("name", sorted(_CENTRED))
def test_path_is_converted_to_a_primitive_cell_with_other_basis(name, caplog):
    # use_primitive gives get_primitive_structure of pymatgen, whose basis
    # vectors are not those of the standardized primitive cell for these
    # lattices. The coordinates of pymatgen's path, written as they are, used
    # to name other points of this cell.
    from pymatgen.symmetry.bandstructure import HighSymmKpath

    spacegroup, lattice, species, coords = _CENTRED[name]
    cell = Structure.from_spacegroup(spacegroup, lattice, species, coords
                                     ).get_primitive_structure(tolerance=0.01)
    finder = HighSymmKpath(cell)
    standard, raw = finder.prim, finder.kpath["kpoints"]
    assert not np.allclose(cell.lattice.parameters, standard.lattice.parameters, atol=1.0e-2)

    kpath, messages = _band_path_warnings(cell, caplog)
    assert messages == []
    assert kpath["path"] == finder.kpath["path"]
    labels = list(raw)
    converted = [kpath["kpoints"][label] for label in labels]
    # the same vectors in space: lengths and mutual angles are kept ...
    cart_std = np.array([raw[label] for label in labels]) @ standard.lattice.reciprocal_lattice.matrix
    cart_new = np.array(converted) @ cell.lattice.reciprocal_lattice.matrix
    assert np.allclose(cart_std @ cart_std.T, cart_new @ cart_new.T, atol=1.0e-6)
    # ... and each point has the symmetry it has in the standard cell
    expected = _little_group_orders(standard, [raw[label] for label in labels])
    assert _little_group_orders(cell, converted) == expected
    # which the coordinates of the standard cell, taken as they are, have not
    assert _little_group_orders(cell, [raw[label] for label in labels]) != expected


def test_path_is_converted_for_another_choice_of_basis_vectors(caplog):
    std = _fcc_primitive()
    other_basis = std.copy()
    other_basis.make_supercell([[1, 1, 0], [0, 1, 0], [0, 0, 1]])   # same crystal, a' = a + b
    plain, _ = _band_path_warnings(std, caplog)
    kpath, messages = _band_path_warnings(other_basis, caplog)
    assert messages == []
    labels = list(plain["kpoints"])
    cart_std = np.array([plain["kpoints"][l] for l in labels]) @ std.lattice.reciprocal_lattice.matrix
    cart_new = np.array([kpath["kpoints"][l] for l in labels]) @ other_basis.lattice.reciprocal_lattice.matrix
    assert np.allclose(cart_std @ cart_std.T, cart_new @ cart_new.T, atol=1.0e-6)
    assert not np.allclose(np.array([plain["kpoints"][l] for l in labels]),
                           np.array([kpath["kpoints"][l] for l in labels]))


def test_path_is_not_converted_for_magnetic_structure_data(caplog):
    # pymatgen sets up the path without the moments, and a motion that matches
    # the atoms need not match the moments: the warning stays
    std = _fcc_primitive()
    other_basis = std.copy()
    other_basis.make_supercell([[1, 1, 0], [0, 1, 0], [0, 0, 1]])
    other_basis.add_site_property("magmom", [1.0, 0.0])
    _, messages = _band_path_warnings(other_basis, caplog)
    assert any("may be incorrect" in m for m in messages)


def test_rotated_copy_is_told_from_other_cells():
    std = _fcc_primitive()
    assert _is_rotated_copy(_turned(std), std)
    shifted = Structure(std.lattice, std.species, std.frac_coords + 0.3)
    assert _is_rotated_copy(shifted, std)
    swapped = Structure(std.lattice, list(reversed(std.species)), std.frac_coords)
    assert _is_rotated_copy(swapped, std)        # Na and Cl exchanged: a shift by 1/2
    moved = Structure(std.lattice, std.species, [[0, 0, 0], [0.4, 0.5, 0.5]])
    assert not _is_rotated_copy(moved, std)
    other = Structure(std.lattice, ["Na", "Br"], std.frac_coords)
    assert not _is_rotated_copy(other, std)
    assert not _is_rotated_copy(std, None)


def test_inverted_arrangement_counts_only_without_magnetic_moments():
    lattice = Lattice.from_parameters(4.0, 4.0, 4.0, 60, 60, 60)
    std = Structure(lattice, ["Ga", "As"], [[0, 0, 0], [0.25, 0.25, 0.25]])
    inverted = Structure(lattice, ["Ga", "As"], [[0, 0, 0], [0.75, 0.75, 0.75]])
    assert _is_rotated_copy(inverted, std)
    magnetic = inverted.copy()
    magnetic.add_site_property("magmom", [[0, 0, 1], [0, 0, 0]])
    assert not _is_rotated_copy(magnetic, std)


def _box_structure():
    # no symmetry, right angles: a molecule in a box
    return Structure(Lattice.cubic(10.0), ["H", "O", "N"],
                     [[0.1, 0.2, 0.3], [0.4, 0.1, 0.7], [0.8, 0.6, 0.2]])


def _pymatgen_without_a_path(monkeypatch):
    """Make pymatgen return no path, whatever the structure.

    Whether it has a path for a cell depends on its version: for a triclinic
    cell with right angles, pymatgen-core 2026.10.16 gives none and
    2026.10.31 gives the triclinic one. What cif2x does without a path is
    tested here independently of that.
    """
    import pymatgen.symmetry.bandstructure as bandstructure

    class _NoPath:
        def __init__(self, structure, *args, **kwargs):
            self.kpath = None
            self.prim = None

    monkeypatch.setattr(bandstructure, "HighSymmKpath", _NoPath)


def test_structure_without_a_path_is_an_input_error(monkeypatch):
    _pymatgen_without_a_path(monkeypatch)
    s = _box_structure()
    assert high_symmetry_kpath(s) is None
    with pytest.raises(InputValidationError, match="no high-symmetry path"):
        generate_k_points(_FakeQE(s, mode="bands"), {"option": "crystal_b"})


def test_structure_without_a_path_is_an_input_error_for_respack(monkeypatch):
    from cif2x.struct2respack import _kpath
    _pymatgen_without_a_path(monkeypatch)
    with pytest.raises(InputValidationError, match="respack: no high-symmetry path"):
        _kpath(_box_structure())


def test_cell_with_right_angles_gives_a_path_or_a_clear_error():
    # with the pymatgen that is installed: either a path that can be written,
    # or the one-line error, never a traceback or an empty K_POINTS card
    s = _box_structure()
    kpath = high_symmetry_kpath(s)
    if kpath is None:
        with pytest.raises(InputValidationError, match="no high-symmetry path"):
            generate_k_points(_FakeQE(s, mode="bands"), {"option": "crystal_b"})
    else:
        assert kpath["path"] and all(len(segment) >= 2 for segment in kpath["path"])
        card = generate_k_points(_FakeQE(s, mode="bands"), {"option": "crystal_b"})
        assert card["option"] == "crystal_b" and card["data"]


# --- template --------------------------------------------------------------

def test_unclosed_quote_in_a_template_gives_a_short_message(capsys):
    # f90nml 1.5 fails with an empty message after printing its tokenizer
    # table; 1.6 reports that the namelist does not end
    with pytest.raises(InputValidationError) as e:
        parse_namelists("&control\n prefix='a\n/\n&system\n ecutwfc=30\n/\n")
    assert "cannot parse namelists: check for a quote that is not closed" in str(e.value)
    assert capsys.readouterr().out == ""
