"""cif2x-sqs: a special quasirandom structure made with mcsqs of ATAT or icet.

ATAT is not available where the tests usually run, so `mcsqs` is replaced by
a small script that is put first in PATH. It reads rndstr.in as mcsqs does and
writes a supercell of it with the right number of atoms of each species (not
a random one: the cells are stacked along c), records how it was called, and
follows the conventions of mcsqs that cif2x relies on: one set of files for
each instance (-ip), the file "stopsqs" to stop, the seed 0 for "use the
clock". Its behaviour is chosen by environment variables. What is tested
with it is how cif2x drives mcsqs, reads its files and checks the result, not
the search. The tests named ``test_real_mcsqs_*`` run mcsqs itself and are
skipped when ATAT is not installed (as on CI).

The methods that use icet are tested with icet itself (small cells, a
fraction of a second each) and are skipped when icet is not installed.
"""

import os
import shutil
import stat
import sys
from pathlib import Path

import pytest

pytest.importorskip("pymatgen.core")

from pymatgen.core import Lattice, Structure

from cif2x import sqs
from cif2x.input_validator import InputValidationError

SAMPLE = (Path(__file__).resolve().parent.parent
          / "sample" / "cif2x" / "qe" / "FeRh05Pt05" / "FeRh0.5Pt0.5.cif")

REAL_MCSQS = shutil.which("mcsqs")
needs_atat = pytest.mark.skipif(REAL_MCSQS is None, reason="ATAT (mcsqs) is not installed")

FAKE_MCSQS = r'''
import os, sys, time
from pathlib import Path

mode = os.environ.get("FAKE_MCSQS", "ok")
args = sys.argv[1:]
ip = next((a.split("=")[1] for a in args if a.startswith("-ip=")), "")


def stacked(n_atoms):
    """rndstr.in repeated along c to n_atoms sites; the species of each kind of
    site handed out in the numbers the occupancies ask for."""
    rows = [line.split() for line in Path("rndstr.in").read_text().splitlines() if line.strip()]
    sites = rows[6:]
    k = n_atoms // len(sites)
    entries = [(float(x), float(y), float(z) + j, " ".join(occ))
               for x, y, z, *occ in sites for j in range(k)]
    out = [" ".join(row) for row in rows[:3]] + ["1 0 0", "0 1 0", "0 0 %d" % k]
    for occupation in sorted({e[3] for e in entries}):
        group = [e for e in entries if e[3] == occupation]
        species = []
        for item in occupation.split(","):
            name, _, occ = item.partition("=")
            species += [name] * round(float(occ or 1) * len(group))
        for (x, y, z, _), name in zip(group, species):
            out.append("%.10f %.10f %.10f %s" % (x, y, z, name))
    return "\n".join(out) + "\n"


def write_result(objective, n_atoms):
    given = os.environ.get("FAKE_BEST")
    Path("bestsqs%s.out" % ip).write_text(Path(given).read_text() if given else stacked(n_atoms))
    Path("bestcorr%s.out" % ip).write_text("2 2.754 0.0 0.0 0.0\nObjective_function= %s\n" % objective)


if not any(a.startswith("-n=") for a in args):
    # cluster generation: mcsqs -2=... -3=...
    Path("argv_clusters.txt").write_text(" ".join(args))
    print("Generating clusters...")
    if mode == "noclusters":
        print("Need at least one site with multiple species in lattice file.")
    else:
        sizes = os.environ.get("FAKE_CLUSTER_SIZES", "2,3,4").split(",")
        Path("clusters.out").write_text("".join("2\n2.75400\n%s\n0 0 0 0 0\n1 0 0 0 0\n\n" % s for s in sizes))
        print("2 2.75400 2")
else:
    Path("argv%s.txt" % ip).write_text(" ".join(args))
    n_atoms = int(next(a for a in args if a.startswith("-n=")).split("=")[1])
    objectives = os.environ.get("FAKE_OBJECTIVES", "-1.5").split(",")
    objective = objectives[(int(ip or 1) - 1) % len(objectives)]
    if mode == "fail":
        print("Different occupations assigned to symmetrically equivalent site")
        print("0.0 0.0 0.0")
        print("Aborting.")
        sys.exit(1)
    if mode in ("hang", "silent", "deaf"):
        # run until asked to stop, as mcsqs does without -ms
        if mode != "silent":
            write_result(objective, n_atoms)
        while mode == "deaf" or not Path("stopsqs").exists():
            time.sleep(0.02)
        Path("stopped%s.txt" % ip).write_text("stopped by the file")
        try:
            Path("stopsqs").unlink()
        except FileNotFoundError:
            pass
    else:
        if objective == "wait":     # an instance that would go on searching
            write_result("-1.0", n_atoms)
            while not Path("stopsqs").exists():
                time.sleep(0.02)
            Path("stopped%s.txt" % ip).write_text("stopped by the file")
        else:
            write_result(objective, n_atoms)
'''


@pytest.fixture
def fake_atat(tmp_path, monkeypatch):
    """A directory with the fake programs, put first in PATH."""
    bindir = tmp_path / "fake-atat"
    bindir.mkdir()
    (bindir / "fake_mcsqs.py").write_text(FAKE_MCSQS)
    scripts = {"mcsqs": f'#!/bin/sh\nexec "{sys.executable}" "{bindir}/fake_mcsqs.py" "$@"\n',
               "corrdump": "#!/bin/sh\nexit 0\n", "getclus": "#!/bin/sh\nexit 0\n"}
    for name, text in scripts.items():
        path = bindir / name
        path.write_text(text)
        path.chmod(path.stat().st_mode | stat.S_IXUSR)
    monkeypatch.setenv("PATH", str(bindir) + os.pathsep + os.environ["PATH"])
    for name in ("FAKE_MCSQS", "FAKE_BEST", "FAKE_OBJECTIVES", "FAKE_CLUSTER_SIZES"):
        monkeypatch.delenv(name, raising=False)
    return bindir


@pytest.fixture
def alloy():
    """Fe on one site, Pt and Rh sharing the other (the FeRh05Pt05 sample)."""
    return Structure(Lattice.tetragonal(2.754, 3.53),
                     ["Fe", {"Pt": 0.5, "Rh": 0.5}], [[0, 0, 0], [0.5, 0.5, 0.5]])


@pytest.fixture
def fcc():
    """The conventional cell of an fcc alloy: four sites, one primitive cell each."""
    return Structure.from_spacegroup("Fm-3m", Lattice.cubic(3.9), [{"Cu": 0.5, "Au": 0.5}], [[0, 0, 0]])


def _argv(workdir, name="argv1.txt"):
    return (Path(workdir) / name).read_text().split()


def _best(tmp_path, monkeypatch, text):
    """Have the stand-in return ``text`` as the structure it found."""
    path = tmp_path / "best.out"
    path.write_text(text)
    monkeypatch.setenv("FAKE_BEST", str(path))


CELL = "2.754 0 0\n0 2.754 0\n0 0 3.53\n"


# --- the files written for mcsqs ------------------------------------------------

def test_rndstr_keeps_ten_decimals_and_lists_the_occupations():
    hcp = Structure(Lattice.hexagonal(2.5, 4.0), [{"Co": 0.5, "Pt": 0.5}] * 2,
                    [[1 / 3, 2 / 3, 0.25], [2 / 3, 1 / 3, 0.75]])
    lines = sqs.rndstr(hcp).splitlines()
    assert lines[0] == "2.5000000000 0.0000000000 0.0000000000"
    assert lines[3:6] == ["1 0 0", "0 1 0", "0 0 1"]
    assert lines[6] == "0.3333333333 0.6666666667 0.2500000000 Co=0.5,Pt=0.5"
    assert "-0.0" not in sqs.rndstr(hcp)


def test_rndstr_is_read_back_by_pymatgen(alloy):
    from pymatgen.io.atat import Mcsqs

    charged = Structure(Lattice.cubic(4.0), [{"Fe2+": 0.5, "Fe3+": 0.5}, "O2-"],
                        [[0, 0, 0], [0.5, 0.5, 0.5]])
    for structure in (alloy, charged):
        back = Mcsqs.structure_from_str(sqs.rndstr(structure))
        assert [site.species for site in back] == [site.species for site in structure]
        assert back.lattice.matrix == pytest.approx(structure.lattice.matrix)
        assert back.frac_coords == pytest.approx(structure.frac_coords)


def test_cluster_distances_reach_the_shells_of_the_disordered_sites(alloy):
    # the disordered sites form a simple tetragonal lattice with the nearest
    # neighbours at a = 2.754; shell n is what n steps between nearest
    # neighbours reach, so its longest distance is n * a
    assert sqs.cluster_distances(alloy, {2: 1, 3: 2, 4: 3}) == pytest.approx(
        {2: 2.754 + 0.01, 3: 2 * 2.754 + 0.01, 4: 3 * 2.754 + 0.01})
    assert set(sqs.cluster_distances(alloy)) == {2, 3, 4}


@pytest.mark.parametrize("neighbours", ["as pymatgen finds them", "none", "ValueError"])
def test_sites_too_far_apart_for_any_cluster(monkeypatch, neighbours):
    # pymatgen-core 2026.10.16 fails with a ValueError when a site has no
    # neighbour within its cutoff, 2026.10.31 and later return none: the
    # message must not depend on which is installed (it did, and the search
    # went on with a range of 0.01 angstrom)
    from pymatgen.analysis.local_env import MinimumDistanceNN

    def no_neighbours(self, structure, site_idx, shell):
        if neighbours == "ValueError":
            raise ValueError("min() iterable argument is empty")
        return []

    if neighbours != "as pymatgen finds them":
        monkeypatch.setattr(MinimumDistanceNN, "get_nn_shell_info", no_neighbours)
    dilute = Structure(Lattice.cubic(10.5), [{"Cu": 0.5, "Au": 0.5}, "O"], [[0, 0, 0], [0.5, 0.5, 0.5]])
    with pytest.raises(InputValidationError, match="no partially occupied site has another one within 10 angstrom"):
        sqs.make_sqs(dilute, 2, max_steps=10)


# --- the numbers of atoms the occupancies ask for --------------------------------

def test_occupancies_are_set_to_the_numbers_of_atoms():
    rounded = Structure(Lattice.cubic(3.0), [{"Cu": 0.333, "Au": 0.667}], [[0, 0, 0]])
    fitted, targets = sqs._fit_occupancies(rounded, 3)
    assert targets == [([0], {"Cu": 1, "Au": 2})]
    assert fitted[0].species["Cu"] == pytest.approx(1 / 3, abs=1e-12)
    assert sqs._fit_occupancies(rounded, 36)[1] == [([0], {"Cu": 12, "Au": 24})]


def test_a_composition_that_does_not_fit_names_the_species(alloy):
    with pytest.raises(InputValidationError) as e:
        sqs.make_sqs(alloy, 1, max_steps=10)
    assert str(e.value) == (
        "the composition does not fit a cell of this size: Pt would take 0.5 of the 1 sites "
        "it shares; change the size (or write the occupancies with more digits, if they are rounded).")


def test_the_numbers_are_counted_for_each_group_of_equivalent_sites(fcc):
    # two inequivalent sites with the same species: three cells give each of
    # them 1.5 atoms of a species, although the six sites together hold three
    two = Structure(Lattice.tetragonal(2.754, 7.2), ["Fe", {"Rh": 0.5, "Pt": 0.5}, {"Rh": 0.5, "Pt": 0.5}],
                    [[0, 0, 0], [0.5, 0.5, 0.2], [0.5, 0.5, 0.7]])
    with pytest.raises(InputValidationError, match="Pt would take 1.5 of the 3 sites"):
        sqs.make_sqs(two, 3, max_steps=10)
    assert len(sqs._fit_occupancies(two, 2)[1]) == 3
    # equivalent sites share their atoms: one cell of fcc holds 2 Cu on 4 sites
    assert sqs._fit_occupancies(fcc, 1)[1] == [([0, 1, 2, 3], {"Cu": 2, "Au": 2})]


def test_partial_order_is_refused():
    # two sites that differ in nothing but the occupancies
    partial = Structure(Lattice.tetragonal(2.7, 3.7), [{"Fe": 0.75, "Pt": 0.25}, {"Fe": 0.25, "Pt": 0.75}],
                        [[0, 0, 0], [0.5, 0.5, 0.5]])
    for method in sqs.METHODS:
        with pytest.raises(InputValidationError) as e:
            sqs.make_sqs(partial, 8, method=method)
        assert str(e.value).startswith("the sites shared by Fe, Pt are equivalent apart from their occupancies")


# --- how mcsqs is called and read -----------------------------------------------

def test_make_sqs_runs_mcsqs_and_reads_the_result(fake_atat, alloy, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    work = tmp_path / "work"
    result = sqs.make_sqs(alloy, 2, max_steps=500, seed=7, workdir=work)

    assert result.structure.is_ordered
    assert result.structure.composition.formula == "Fe2 Pt1 Rh1"
    assert result.objective == pytest.approx(-1.5)
    assert result.stopped_by == "max_steps"
    assert Path.cwd() == tmp_path                         # the caller is not moved
    assert not list(tmp_path.glob("*.out"))               # nothing written beside it

    argv = _argv(work)
    assert "-n=4" in argv                                 # 2 cells of 2 atoms
    assert {"-ms=500", "-sig=10", "-wd=0.5", "-T=1.0", "-rt=100", "-ip=1"} <= set(argv)
    assert "-rc" not in argv
    clusters = _argv(work, "argv_clusters.txt")
    assert [a[:3] for a in clusters] == ["-2=", "-3=", "-4="]
    assert (work / "rndstr.in").read_text().splitlines()[6:] == [
        "0.0000000000 0.0000000000 0.0000000000 Fe=1.0",
        "0.5000000000 0.5000000000 0.5000000000 Pt=0.5,Rh=0.5"]
    assert not (work / "stopsqs").exists()


def test_the_temporary_directory_is_removed(fake_atat, alloy, tmp_path, monkeypatch):
    import tempfile
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path / "tmp"))
    (tmp_path / "tmp").mkdir()
    sqs.make_sqs(alloy, 2, max_steps=10)
    assert list((tmp_path / "tmp").iterdir()) == []


def test_mcsqs_is_given_the_primitive_cell_and_the_atoms_of_the_cells_asked_for(fake_atat, fcc, tmp_path):
    # mcsqs builds its supercells from the cell it reads: from the
    # conventional cell it would not reach most shapes
    work = tmp_path / "work"
    result = sqs.make_sqs(fcc, 2, max_steps=10, workdir=work)
    assert len((work / "rndstr.in").read_text().splitlines()) == 6 + 1
    assert "-n=8" in _argv(work)
    assert result.structure.composition.formula == "Cu4 Au4"


def test_three_repetitions_fix_the_supercell_and_keep_its_axes(fake_atat, fcc, tmp_path):
    work = tmp_path / "work"
    result = sqs.make_sqs(fcc, [1, 1, 2], max_steps=10, workdir=work)
    argv = _argv(work)
    assert "-rc" in argv and "-n=8" in argv
    assert (work / "sqscell.out").read_text().split() == "1 1 0 0 0 1 0 0 0 1".split()
    assert len((work / "rndstr.in").read_text().splitlines()) == 6 + 8      # the cell as given, doubled
    assert result.structure.lattice.abc == pytest.approx((3.9, 3.9, 7.8))


def test_instances_get_their_own_seed_and_never_the_clock(fake_atat, alloy, tmp_path):
    # mcsqs takes the seed 0 as "use the clock"; one seed for all the
    # instances would make them identical
    for seed, sub in ((7, "a"), (0, "b")):
        work = tmp_path / sub
        sqs.make_sqs(alloy, 2, max_steps=10, seed=seed, instances=3, workdir=work)
        for idx in (1, 2, 3):
            argv = _argv(work, f"argv{idx}.txt")
            assert f"-ip={idx}" in argv and f"-sd={seed + idx}" in argv
    with pytest.raises(InputValidationError, match="unknown seed -1"):
        sqs.make_sqs(alloy, 2, max_steps=10, seed=-1)


def test_without_a_seed_mcsqs_takes_the_clock(fake_atat, alloy, tmp_path):
    work = tmp_path / "work"
    sqs.make_sqs(alloy, 2, max_steps=10, workdir=work)
    assert not any(a.startswith("-sd=") for a in _argv(work))


def test_the_best_of_the_instances_is_taken(fake_atat, alloy, tmp_path, monkeypatch):
    monkeypatch.setenv("FAKE_OBJECTIVES", "-1.5,-2.5,-2.0")
    work = tmp_path / "work"
    result = sqs.make_sqs(alloy, 2, max_steps=10, instances=3, workdir=work)
    assert result.objective == pytest.approx(-2.5) and result.stopped_by == "max_steps"
    assert (work / "bestsqs.out").read_text() == (work / "bestsqs2.out").read_text()


def test_a_perfect_match_wins_over_any_objective_function(fake_atat, alloy, monkeypatch):
    # "mcsqs -best" sorts the values as numbers and puts a perfect match last
    monkeypatch.setenv("FAKE_OBJECTIVES", "-1.5,Perfect_match,-3.0")
    result = sqs.make_sqs(alloy, 2, max_steps=10, instances=3)
    assert result.objective is None and result.stopped_by == "perfect_match"


def test_a_perfect_match_ends_the_other_instances(fake_atat, alloy, tmp_path, monkeypatch):
    monkeypatch.setenv("FAKE_OBJECTIVES", "wait,Perfect_match")
    work = tmp_path / "work"
    result = sqs.make_sqs(alloy, 2, search_time=5.0, instances=2, workdir=work)
    assert result.stopped_by == "perfect_match"
    assert (work / "stopped1.txt").exists()               # asked to stop, long before the time limit


def test_atoms_of_a_species_stand_together_inside_the_cell(fake_atat, alloy, tmp_path, monkeypatch):
    # Pt and Rh have the same electronegativity; mcsqs lists the atoms as
    # found, and with coordinates outside the cell
    _best(tmp_path, monkeypatch, CELL + "1 0 0\n0 1 0\n0 0 4\n"
          "0.5 0.5 0.5 Rh\n0 0 0 Fe\n0.5 0.5 1.5 Pt\n0 0 1 Fe\n"
          "0.5 0.5 2.5 Rh\n0 0 2 Fe\n0.5 0.5 -0.5 Pt\n1 1 3 Fe\n")
    result = sqs.make_sqs(alloy, 4, max_steps=10)
    assert [str(sp) for sp in result.structure.species] == ["Fe"] * 4 + ["Pt"] * 2 + ["Rh"] * 2
    assert result.structure.frac_coords.min() >= 0.0 and result.structure.frac_coords.max() < 1.0
    assert sorted(result.structure.frac_coords[:4, 2].tolist()) == [0.0, 0.25, 0.5, 0.75]


def test_coordinates_are_put_inside_the_cell():
    noisy = Structure(Lattice.cubic(3.0), ["Fe", "Pt"], [[0.9999999999, 1.0, -1e-12], [0.5, 1.5, 0.25]])
    tidy = sqs._tidy(noisy)
    assert tidy.frac_coords.tolist() == [[0.0, 0.0, 0.0], [0.5, 0.5, 0.25]]


def test_the_lattice_reduction_is_applied_or_not(fake_atat, alloy, tmp_path, monkeypatch):
    # the same crystal in a sheared cell: b = a + b
    _best(tmp_path, monkeypatch, CELL + "1 0 0\n1 1 0\n0 0 2\n"
          "0 0 0 Fe\n0 0 1 Fe\n0.5 0.5 0.5 Pt\n0.5 0.5 1.5 Rh\n")
    sheared = sqs.make_sqs(alloy, 2, max_steps=10, reduction=None)
    assert max(sheared.structure.lattice.abc[:2]) == pytest.approx(2.754 * 2 ** 0.5)
    for reduction in ("auto", "LLL", "niggli"):
        reduced = sqs.make_sqs(alloy, 2, max_steps=10, reduction=reduction)
        assert sorted(reduced.structure.lattice.abc) == pytest.approx([2.754, 2.754, 7.06])
    # three repetitions fix the cell: it is left as it comes unless a reduction is asked for
    kept = sqs.make_sqs(alloy, [1, 1, 2], max_steps=10)
    assert max(kept.structure.lattice.abc[:2]) == pytest.approx(2.754 * 2 ** 0.5)
    asked = sqs.make_sqs(alloy, [1, 1, 2], max_steps=10, reduction="LLL")
    assert sorted(asked.structure.lattice.abc) == pytest.approx([2.754, 2.754, 7.06])
    with pytest.raises(InputValidationError, match="unknown reduction 'none'"):
        sqs.make_sqs(alloy, 2, max_steps=10, reduction="none")


# --- the result is checked before it is returned ------------------------------------

def test_a_result_with_the_wrong_number_of_atoms_is_refused(fake_atat, alloy, tmp_path, monkeypatch):
    # e.g. a file cut short when mcsqs was killed
    _best(tmp_path, monkeypatch, CELL + "1 0 0\n0 1 0\n0 0 2\n0 0 0 Fe\n0 0 1 Fe\n0.5 0.5 0.5 Pt\n")
    with pytest.raises(InputValidationError, match="the structure found has 3 atoms instead of 4"):
        sqs.make_sqs(alloy, 2, max_steps=10)


def test_a_result_with_the_wrong_occupation_is_refused(fake_atat, alloy, tmp_path, monkeypatch):
    # the right atoms in all, but Fe and Pt have changed places on one site each
    _best(tmp_path, monkeypatch, CELL + "1 0 0\n0 1 0\n0 0 2\n0 0 0 Fe\n0 0 1 Pt\n0.5 0.5 0.5 Fe\n0.5 0.5 1.5 Rh\n")
    with pytest.raises(InputValidationError) as e:
        sqs.make_sqs(alloy, 2, max_steps=10)
    assert str(e.value) == ("the structure found does not keep the occupancies: the sites shared by "
                            "Fe hold Fe1 Pt1 instead of Fe2; it is not written.")
    # Pt only on the shared site: what a loose tolerance of mcsqs lets through
    _best(tmp_path, monkeypatch, CELL + "1 0 0\n0 1 0\n0 0 2\n0 0 0 Fe\n0 0 1 Fe\n0.5 0.5 0.5 Pt\n0.5 0.5 1.5 Pt\n")
    with pytest.raises(InputValidationError, match="the sites shared by Pt, Rh hold Pt2 instead of Pt1 Rh1"):
        sqs.make_sqs(alloy, 2, max_steps=10)


def test_a_result_off_the_lattice_is_refused(fake_atat, alloy, tmp_path, monkeypatch):
    _best(tmp_path, monkeypatch, CELL + "1 0 0\n0 1 0\n0 0 2\n0 0 0 Fe\n0 0 1 Fe\n0.5 0.5 0.5 Pt\n0.5 0.4 1.5 Rh\n")
    with pytest.raises(InputValidationError, match="an atom that is not on a site of the structure given"):
        sqs.make_sqs(alloy, 2, max_steps=10)


# --- the clusters -------------------------------------------------------------------

def test_clusters_without_the_pairs_are_refused(alloy):
    # without them an ordered arrangement is reported as a perfect match
    with pytest.raises(InputValidationError) as e:
        sqs.make_sqs(alloy, 2, clusters={3: 2, 4: 1}, max_steps=10)
    assert str(e.value).startswith("the clusters (3:2, 4:1) do not include the pairs: add an entry 2:SHELL.")


def test_an_entry_of_the_clusters_without_effect_is_reported(fake_atat, alloy, monkeypatch, caplog):
    # the lattice has no cluster of four points in reach
    monkeypatch.setenv("FAKE_CLUSTER_SIZES", "2,3")
    with caplog.at_level("INFO"):
        sqs.make_sqs(alloy, 2, max_steps=10)                             # the default set
    records = [r for r in caplog.records if "has no effect" in r.getMessage()]
    assert [r.levelname for r in records] == ["INFO"]
    caplog.clear()
    with caplog.at_level("INFO"):
        sqs.make_sqs(alloy, 2, max_steps=10, clusters={2: 1, 4: 1})     # asked for
    records = [r for r in caplog.records if "has no effect" in r.getMessage()]
    assert [r.levelname for r in records] == ["WARNING"]
    assert records[0].getMessage() == ("no cluster of 4 points lies within 2.764 angstrom: "
                                       "the entry 4:1 of the clusters has no effect.")


# --- the time limit and interrupts ---------------------------------------------------

def test_the_search_is_stopped_when_the_time_is_up(fake_atat, alloy, tmp_path, monkeypatch, caplog):
    monkeypatch.setenv("FAKE_MCSQS", "hang")
    work = tmp_path / "work"
    with caplog.at_level("WARNING"):
        result = sqs.make_sqs(alloy, 2, search_time=0.005, instances=2, workdir=work)
    assert result.stopped_by == "search_time"
    assert result.structure.is_ordered
    assert "the search was stopped by the time limit of 0.005 min" in caplog.text
    # asked to stop through the file, not killed
    assert (work / "stopped1.txt").exists() and (work / "stopped2.txt").exists()
    assert not (work / "stopsqs").exists()
    assert not any(a.startswith("-ms=") for a in _argv(work))


def test_no_structure_within_the_time_is_an_error(fake_atat, alloy, monkeypatch):
    monkeypatch.setenv("FAKE_MCSQS", "silent")
    with pytest.raises(InputValidationError, match="found no structure within the search time of 0.005 min"):
        sqs.make_sqs(alloy, 2, search_time=0.005)


def test_an_instance_that_does_not_stop_is_killed(fake_atat, alloy, tmp_path, monkeypatch):
    monkeypatch.setenv("FAKE_MCSQS", "deaf")
    monkeypatch.setattr(sqs, "STOP_GRACE", 0.3)
    work = tmp_path / "work"
    result = sqs.make_sqs(alloy, 2, search_time=0.02, workdir=work)
    assert result.stopped_by == "search_time"
    assert not (work / "stopped1.txt").exists()


def test_an_interrupt_takes_the_best_structure_so_far(fake_atat, alloy, tmp_path, monkeypatch, caplog):
    monkeypatch.setenv("FAKE_MCSQS", "hang")
    work = tmp_path / "work"
    real_sleep = sqs.time.sleep
    calls = []

    def interrupted_once(seconds):
        calls.append(seconds)
        if len(calls) == 20:                 # about a second into the search
            raise KeyboardInterrupt
        real_sleep(seconds)

    monkeypatch.setattr(sqs.time, "sleep", interrupted_once)
    with caplog.at_level("WARNING"):
        result = sqs.make_sqs(alloy, 2, max_steps=10 ** 9, workdir=work)
    assert result.stopped_by == "interrupt" and result.structure.is_ordered
    assert "the search was interrupted; the best structure found so far is taken." in caplog.text
    assert (work / "stopped1.txt").exists()


def test_the_time_limit_defaults_to_a_minute_only_without_max_steps(fake_atat, alloy, monkeypatch):
    seen = []
    real = sqs._search

    def spy(workdir, args, instances, seed, search_time):
        seen.append(search_time)
        return real(workdir, args, instances, seed, search_time)

    monkeypatch.setattr(sqs, "_search", spy)
    sqs.make_sqs(alloy, 2)
    sqs.make_sqs(alloy, 2, max_steps=10)
    sqs.make_sqs(alloy, 2, max_steps=10, search_time=3.0)
    assert seen == [sqs.DEFAULT_SEARCH_TIME, None, 3.0]


def test_a_seed_without_max_steps_is_warned_about(fake_atat, alloy, caplog):
    with caplog.at_level("WARNING"):
        sqs.make_sqs(alloy, 2, seed=1, search_time=1.0)
    assert "a seed is given without max_steps" in caplog.text
    caplog.clear()
    with caplog.at_level("WARNING"):
        sqs.make_sqs(alloy, 2, seed=1, max_steps=10)
    assert caplog.text == ""


# --- faults -----------------------------------------------------------------------

def test_mcsqs_that_fails_gives_its_reason_not_only_its_last_line(fake_atat, alloy, monkeypatch):
    monkeypatch.setenv("FAKE_MCSQS", "fail")
    with pytest.raises(InputValidationError) as e:
        sqs.make_sqs(alloy, 2, max_steps=10)
    assert str(e.value) == ("mcsqs stopped with an error: Different occupations assigned to "
                            "symmetrically equivalent site 0.0 0.0 0.0 Aborting.")


def test_clusters_that_are_not_generated(fake_atat, alloy, monkeypatch):
    monkeypatch.setenv("FAKE_MCSQS", "noclusters")
    with pytest.raises(InputValidationError, match="mcsqs could not generate the clusters: Generating clusters... Need at least"):
        sqs.make_sqs(alloy, 2, max_steps=10)


def test_atat_that_is_not_installed(alloy, tmp_path, monkeypatch):
    monkeypatch.setenv("PATH", str(tmp_path))
    with pytest.raises(InputValidationError, match="mcsqs, corrdump, getclus not found"):
        sqs.make_sqs(alloy, 2, max_steps=10)


def test_an_ordered_structure_is_refused(fake_atat):
    ordered = Structure(Lattice.cubic(3.0), ["Fe", "Pt"], [[0, 0, 0], [0.5, 0.5, 0.5]])
    with pytest.raises(InputValidationError, match="no partially occupied site"):
        sqs.make_sqs(ordered, 2)


def test_a_vacancy_is_refused(fake_atat):
    vacant = Structure(Lattice.cubic(3.0), [{"Fe": 0.5}, "Pt"], [[0, 0, 0], [0.5, 0.5, 0.5]])
    with pytest.raises(InputValidationError, match=r"site 1 \(Fe:0.5\) has a total occupancy of 0.5; vacancies"):
        sqs.make_sqs(vacant, 2)


def test_magnetic_moments_are_warned_about(fake_atat, alloy, caplog):
    alloy.add_site_property("magmom", [2.0, 0.0])
    with caplog.at_level("WARNING"):
        result = sqs.make_sqs(alloy, 2, max_steps=10)
    assert "magnetic moments of the structure are not carried over" in caplog.text
    assert "magmom" not in result.structure.site_properties


@pytest.mark.parametrize("scaling", [0, [2, 2], [1, 0, 1], "many", 1.5, [2.5]])
def test_a_scaling_that_is_not_one_or_three_positive_integers(fake_atat, alloy, scaling):
    with pytest.raises(InputValidationError, match="unknown scaling"):
        sqs.make_sqs(alloy, scaling, max_steps=10)


def test_numpy_integers_are_taken_as_a_scaling(fake_atat, alloy):
    import numpy as np
    assert len(sqs.make_sqs(alloy, np.int64(2), max_steps=10).structure) == 4
    assert len(sqs.make_sqs(alloy, np.array([1, 1, 2]), max_steps=10).structure) == 4
    with pytest.raises(InputValidationError, match="unknown instances 0"):
        sqs.make_sqs(alloy, 2, max_steps=10, instances=0)


def test_a_work_directory_with_files_is_refused(fake_atat, alloy, tmp_path):
    work = tmp_path / "work"
    work.mkdir()
    sqs.make_sqs(alloy, 2, max_steps=10, workdir=work)       # empty: used
    with pytest.raises(InputValidationError, match="exists and is not empty"):
        sqs.make_sqs(alloy, 2, max_steps=10, workdir=work)


# --- the command ------------------------------------------------------------------

def _command(monkeypatch, *args):
    monkeypatch.setattr(sys, "argv", ["cif2x-sqs", *[str(a) for a in args]])
    sqs.main()


def test_command_writes_a_cif_that_cif2x_reads_as_ordered(fake_atat, tmp_path, monkeypatch, capsys):
    from cif2x.cif2struct import Cif2Struct

    monkeypatch.chdir(tmp_path)
    _command(monkeypatch, "-n", "2", "--max-steps", "10", "--seed", "1", SAMPLE)
    assert capsys.readouterr().out == ("sqs.cif: 4 atoms (Fe2 Pt1 Rh1), objective function -1.500000, "
                                       "stopped by the step limit\n")

    assert Cif2Struct(str(SAMPLE)).is_composite is True      # the alloy itself is disordered
    struct = Cif2Struct("sqs.cif")
    assert struct.is_composite is False
    assert [str(a) for a in struct.atoms] == ["Fe", "Fe", "Pt", "Rh"]
    assert sorted(p.name for p in tmp_path.iterdir() if p.name != "fake-atat") == ["sqs.cif"]


def test_command_says_how_the_search_ended(fake_atat, tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("FAKE_OBJECTIVES", "Perfect_match")
    _command(monkeypatch, "-n", "2", "--max-steps", "10", "-o", "p.cif", SAMPLE)
    assert capsys.readouterr().out == "p.cif: 4 atoms (Fe2 Pt1 Rh1), perfect match\n"
    monkeypatch.setenv("FAKE_OBJECTIVES", "-1.5")
    monkeypatch.setenv("FAKE_MCSQS", "hang")
    _command(monkeypatch, "-n", "2", "--search-time", "0.005", "-o", "t.cif", SAMPLE)
    assert capsys.readouterr().out == ("t.cif: 4 atoms (Fe2 Pt1 Rh1), objective function -1.500000, "
                                       "stopped by the time limit\n")


def test_command_options_reach_mcsqs(fake_atat, tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    _command(monkeypatch, SAMPLE, "-n", "1x1x2", "-o", "out.cif", "--workdir", "work",
             "--clusters", "2:1,3:1", "--max-steps", "20", "--temperature", "2",
             "--wr", "3", "--wn", "0.5", "--wd", "0", "--match-tol", "0.01")
    assert capsys.readouterr().out.startswith("out.cif: 4 atoms (Fe2 Pt1 Rh1), ")
    argv = _argv("work")
    assert {"-rc", "-n=4", "-ms=20", "-T=2.0", "-wr=3.0", "-wn=0.5", "-wd=0.0", "-tol=0.01"} <= set(argv)
    assert [a[:3] for a in _argv("work", "argv_clusters.txt")] == ["-2=", "-3="]


def test_command_use_primitive_changes_what_a_cell_is(fake_atat, tmp_path, monkeypatch, capsys):
    # the alloy doubled along c: four sites, two after the reduction
    doubled = Structure.from_file(SAMPLE)
    doubled.make_supercell([1, 1, 2])
    doubled.to(filename=str(tmp_path / "doubled.cif"), fmt="cif")
    monkeypatch.chdir(tmp_path)
    _command(monkeypatch, "-n", "2", "--max-steps", "10", "--workdir", "w1", "-o", "a.cif", "doubled.cif")
    _command(monkeypatch, "-n", "2", "--max-steps", "10", "--workdir", "w2", "-o", "b.cif",
             "--use-primitive", "--tolerance", "0.02", "doubled.cif")
    out = capsys.readouterr().out
    assert "a.cif: 8 atoms" in out and "b.cif: 4 atoms" in out
    assert "-n=8" in _argv("w1") and "-n=4" in _argv("w2")


@pytest.mark.parametrize("args, message", [
    (["-n", "2", "nofile.cif"], "structure file not found: nofile.cif"),
    (["-n", "2", "broken.cif"], "cannot read 'broken.cif' as a crystal structure"),
    (["-n", "2", "--clusters", "2-3", SAMPLE], "unknown clusters '2-3'"),
    (["-n", "2", "--clusters", "7:1", SAMPLE], "unknown clusters '7:1'"),
    (["-n", "2", "--clusters", "3:2", SAMPLE], "do not include the pairs"),
    (["-n", "2", "--tolerance", "0.1", SAMPLE], "--tolerance cannot be used without --use-primitive."),
    (["-n", "2", "-o", "nodir/sqs.cif", SAMPLE], "the output file 'nodir/sqs.cif' cannot be written"),
    (["-n", "2", "-o", "copy.cif", "copy.cif"], "the output file 'copy.cif' is the structure file itself"),
])
def test_command_faults_are_one_line_errors_before_any_search(tmp_path, monkeypatch, caplog, args, message):
    # no mcsqs in PATH: all of these are found before it is looked for
    (tmp_path / "broken.cif").write_text("not a cif\n")
    shutil.copy(SAMPLE, tmp_path / "copy.cif")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("PATH", str(tmp_path))
    with caplog.at_level("ERROR"):
        with pytest.raises(SystemExit) as excinfo:
            _command(monkeypatch, *args)
    assert excinfo.value.code == 1
    assert message in caplog.text and len(caplog.records) == 1
    assert (tmp_path / "copy.cif").read_text() == SAMPLE.read_text()


@pytest.mark.parametrize("option, value", [
    ("-n", "0"), ("-n", "2x2"), ("-n", "two"), ("--max-steps", "0"),
    ("--instances", "-1"), ("--search-time", "0"), ("--search-time", "soon"), ("--seed", "-1"),
])
def test_command_usage_errors(fake_atat, tmp_path, monkeypatch, capsys, option, value):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit) as excinfo:
        _command(monkeypatch, "-n", "2", SAMPLE, option, value)
    assert excinfo.value.code == 2
    assert f"argument {option}" in capsys.readouterr().err


def test_command_that_is_interrupted_outside_the_search(fake_atat, tmp_path, monkeypatch, caplog):
    def interrupted(*args, **kwargs):
        raise KeyboardInterrupt

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sqs, "make_sqs", interrupted)
    with caplog.at_level("ERROR"):
        with pytest.raises(SystemExit) as excinfo:
            _command(monkeypatch, "-n", "2", SAMPLE)
    assert excinfo.value.code == 130
    assert "the run was interrupted; no structure is written." in caplog.text
    assert not (tmp_path / "sqs.cif").exists()


def test_command_ends_mcsqs_when_it_is_terminated(fake_atat, tmp_path):
    # SIGTERM (a batch system, timeout, kill): the instances of mcsqs must not
    # go on running, and the temporary directory must not stay
    import signal
    import subprocess
    import time

    src = str(Path(sqs.__file__).resolve().parent.parent)
    env = dict(os.environ, FAKE_MCSQS="hang", TMPDIR=str(tmp_path / "tmp"),
               PYTHONPATH=src + os.pathsep + os.environ.get("PYTHONPATH", ""))
    (tmp_path / "tmp").mkdir()
    proc = subprocess.Popen([sys.executable, "-m", "cif2x.sqs", "-n", "2", "--max-steps", "1000000000",
                             "--instances", "2", "-o", str(tmp_path / "out.cif"), str(SAMPLE)],
                            env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    workdir = None
    for _ in range(200):                     # until both instances have started
        found = list((tmp_path / "tmp").glob("cif2x-sqs-*"))
        if found and len(list(found[0].glob("argv[0-9].txt"))) == 2:
            workdir = found[0]
            break
        time.sleep(0.1)
    assert workdir is not None, "the instances did not start"
    proc.send_signal(signal.SIGTERM)
    proc.communicate(timeout=30)
    assert proc.returncode == 128 + signal.SIGTERM
    assert not workdir.exists()
    assert not (tmp_path / "out.cif").exists()


# --- the real mcsqs ----------------------------------------------------------------

@needs_atat
def test_real_mcsqs_gives_the_same_structure_for_the_same_seed(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    # 0 too: mcsqs itself would take it as "use the clock"
    for seed in ("1", "0"):
        for name in ("a.cif", "b.cif"):
            _command(monkeypatch, "-n", "8", "--seed", seed, "--max-steps", "2000", "-o", name, SAMPLE)
        out = capsys.readouterr().out.splitlines()
        assert out[0].startswith("a.cif: 16 atoms (Fe8 Pt4 Rh4), ")
        assert (tmp_path / "a.cif").read_text() == (tmp_path / "b.cif").read_text()


@needs_atat
def test_real_mcsqs_keeps_a_perfect_match_among_the_instances(tmp_path):
    # pairs of the first two shells only: some instances match them at once
    sample = Structure.from_file(SAMPLE)
    result = sqs.make_sqs(sample, 8, clusters={2: 2}, max_steps=1, seed=1, instances=3, workdir=tmp_path / "w")
    values = [sqs._read_objective(p) for p in sorted((tmp_path / "w").glob("bestcorr?.out"))]
    assert None in values and any(v is not None for v in values), values
    assert result.stopped_by == "perfect_match" and result.objective is None


@needs_atat
def test_real_mcsqs_searches_the_shapes_of_the_primitive_cell(fcc):
    result = sqs.make_sqs(fcc, 2, seed=1, max_steps=2000)
    assert result.structure.composition.formula == "Cu4 Au4"
    # not the conventional cell doubled (3.9 x 3.9 x 7.8), which is a poor one
    assert min(result.structure.lattice.abc) == pytest.approx(3.9 / 2 ** 0.5, abs=1e-3)


@needs_atat
def test_real_mcsqs_stops_by_its_stop_file_within_the_grace_period(tmp_path, caplog):
    # 64 atoms: with mcsqs's own interval of 10000 steps it had to be killed
    sample = Structure.from_file(SAMPLE)
    result = sqs.make_sqs(sample, 32, search_time=0.03, workdir=tmp_path / "w")
    assert result.stopped_by == "search_time" and len(result.structure) == 64
    assert "Stopped" in (tmp_path / "w" / "mcsqs1.log").read_text()


@needs_atat
def test_real_mcsqs_composition_is_not_loosened_by_the_tolerance():
    cu3 = Structure(Lattice([[0, 1.95, 1.95], [1.95, 0, 1.95], [1.95, 1.95, 0]]), [{"Cu": 0.3, "Au": 0.7}], [[0, 0, 0]])
    with pytest.raises(InputValidationError, match="Au would take 2.1 of the 3 sites"):
        sqs.make_sqs(cu3, 3, max_steps=100, tol=0.11)
    rounded = Structure(cu3.lattice, [{"Cu": 0.333, "Au": 0.667}], [[0, 0, 0]])
    assert sqs.make_sqs(rounded, 3, seed=1, max_steps=500).structure.composition.formula == "Cu1 Au2"


# --- icet ---------------------------------------------------------------------------

@pytest.fixture
def icet(tmp_path, monkeypatch):
    """icet itself, with no mcsqs in PATH: the icet methods must not need ATAT."""
    module = pytest.importorskip("icet")
    monkeypatch.setenv("PATH", str(tmp_path))
    return module


def _same(a, b):
    return a.lattice.matrix.tolist() == b.lattice.matrix.tolist() \
        and a.frac_coords.tolist() == b.frac_coords.tolist() and a.species == b.species


def test_icet_enumeration_gives_one_answer(icet, alloy):
    first = sqs.make_sqs(alloy, 8, method="icet-enum")
    again = sqs.make_sqs(alloy, 8, method="icet-enum")
    assert first.structure.is_ordered
    assert first.structure.composition.formula == "Fe8 Pt4 Rh4"
    assert first.method == "icet-enum" and first.stopped_by == "enumeration"
    assert isinstance(first.objective, float)
    assert _same(first.structure, again.structure)


def test_icet_annealing_is_reproduced_by_the_seed(icet, alloy):
    first = sqs.make_sqs(alloy, 4, method="icet", seed=3, max_steps=50)
    again = sqs.make_sqs(alloy, 4, method="icet", seed=3, max_steps=50)
    assert first.structure.composition.formula == "Fe4 Pt2 Rh2"
    assert first.stopped_by == "max_steps"
    assert _same(first.structure, again.structure)


def test_icet_counts_cells_of_the_structure_that_is_given(icet, fcc):
    # the conventional cell of fcc holds four primitive cells, in which icet counts
    assert len(fcc) == 4
    result = sqs.make_sqs(fcc, 2, method="icet-enum")
    assert result.structure.composition.formula == "Cu4 Au4"


def test_icet_three_repetitions_fix_the_supercell(icet, alloy):
    result = sqs.make_sqs(alloy, [2, 1, 2], method="icet", seed=1, max_steps=300)
    assert result.structure.composition.formula == "Fe4 Pt2 Rh2"
    assert result.structure.lattice.abc == pytest.approx((2 * 2.754, 2.754, 2 * 3.53))


def test_icet_takes_occupancies_that_are_rounded(icet):
    rounded = Structure(Lattice([[0, 1.95, 1.95], [1.95, 0, 1.95], [1.95, 1.95, 0]]),
                        [{"Cu": 0.333, "Au": 0.667}], [[0, 0, 0]])
    for method in ("icet-enum", "icet"):
        result = sqs.make_sqs(rounded, 6, method=method)
        assert result.structure.composition.formula == "Cu2 Au4"


def test_icet_two_sublattices(icet):
    two = Structure(Lattice.tetragonal(4.0, 8.0),
                    [{"Fe": 0.5, "Co": 0.5}] * 2 + [{"Pt": 0.5, "Pd": 0.5}] * 2,
                    [[0, 0, 0], [0, 0, 0.5], [0.5, 0.5, 0.2], [0.5, 0.5, 0.7]])
    result = sqs.make_sqs(two, 2, method="icet-enum")
    assert result.structure.composition.formula == "Fe2 Co2 Pd2 Pt2"


def _spy_on_icet(monkeypatch):
    """Record how the parts of icet are used; what was seen."""
    import icet as icet_module
    import mchammer.calculators as calculators
    import mchammer.ensembles as ensembles

    seen = {"runs": []}
    real_space, real_calculator, real_compare, real_ensemble = (
        icet_module.ClusterSpace, calculators.TargetVectorCalculator,
        calculators.compare_cluster_vectors, ensembles.TargetClusterVectorAnnealing)

    def space(structure, cutoffs, chemical_symbols):
        seen["cutoffs"] = list(cutoffs)
        return real_space(structure, cutoffs, chemical_symbols)

    def calculator(structure, cluster_space, target_vector, **kwargs):
        seen["calculator"] = kwargs
        return real_calculator(structure, cluster_space, target_vector, **kwargs)

    def compare(*args, **kwargs):
        seen["objective"] = kwargs
        return real_compare(*args, **kwargs)

    class Ensemble(real_ensemble):
        def __init__(self, structure, calculators, **kwargs):
            seen["shapes"] = len(structure)
            seen["ensemble"] = kwargs
            super().__init__(structure=structure, calculators=calculators, **kwargs)

        def generate_structure(self, number_of_trial_steps=None):
            seen["runs"].append(number_of_trial_steps)
            if seen.get("interrupt_after") == len(seen["runs"]):
                super().generate_structure(number_of_trial_steps=30)
                raise KeyboardInterrupt
            return super().generate_structure(number_of_trial_steps=number_of_trial_steps)

    monkeypatch.setattr(icet_module, "ClusterSpace", space)
    monkeypatch.setattr(calculators, "TargetVectorCalculator", calculator)
    monkeypatch.setattr(calculators, "compare_cluster_vectors", compare)
    monkeypatch.setattr(ensembles, "TargetClusterVectorAnnealing", Ensemble)
    return seen


def test_icet_annealing_is_that_of_icets_own_function(icet, alloy):
    # the annealing is put together from the parts of icet: for the same seed
    # and steps it must give what generate_sqs_from_supercells gives
    from icet import ClusterSpace
    from icet.tools import enumerate_supercells
    from icet.tools.structure_generation import generate_sqs_from_supercells
    from pymatgen.io.ase import AseAtomsAdaptor

    mine = sqs.make_sqs(alloy, 4, method="icet", seed=3, max_steps=100, reduction=None)

    cutoffs = [mine.clusters[size] for size in (2, 3, 4)]
    host = Structure(alloy.lattice, ["Fe", "Pt"], alloy.frac_coords)
    space = ClusterSpace(AseAtomsAdaptor.get_atoms(host), cutoffs, [["Fe"], ["Pt", "Rh"]])
    shapes = list(enumerate_supercells(space.primitive_structure, [4]))
    for shape in shapes:
        shape.set_pbc(True)
    theirs = generate_sqs_from_supercells(space, shapes, {"A": {"Pt": 0.5, "Rh": 0.5}},
                                          n_steps=100 * len(shapes), random_seed=3)
    theirs = AseAtomsAdaptor.get_structure(theirs)
    assert mine.structure.lattice.matrix == pytest.approx(theirs.lattice.matrix)

    def occupation(structure):
        return {tuple(float(round(x, 6) % 1.0) for x in site.frac_coords): site.specie.symbol
                for site in structure}

    assert occupation(mine.structure) == occupation(theirs)


def test_icet_is_passed_the_options(icet, alloy, monkeypatch):
    seen = _spy_on_icet(monkeypatch)
    result = sqs.make_sqs(alloy, 4, method="icet", seed=5, max_steps=40, wr=2.0, tol=1.0e-4,
                          clusters={2: 2, 3: 1})
    # one cutoff for each cluster size, from its own shell
    assert seen["cutoffs"] == pytest.approx([result.clusters[2], result.clusters[3]])
    assert seen["cutoffs"][0] > seen["cutoffs"][1]
    # the steps are for each shape; icet takes the total
    assert seen["shapes"] > 1 and seen["runs"] == [40 * seen["shapes"]]
    assert seen["ensemble"] == {"random_seed": 5}
    assert seen["calculator"] == {"optimality_weight": 2.0, "optimality_tol": 1.0e-4}
    assert seen["objective"] == {"optimality_weight": 2.0, "tol": 1.0e-4}
    assert result.stopped_by == "max_steps"

    seen = _spy_on_icet(monkeypatch)
    sqs.make_sqs(alloy, [1, 1, 4], method="icet")
    assert seen["shapes"] == 1 and seen["runs"] == [3000]            # icet's default, for one shape
    assert seen["ensemble"] == {"random_seed": None}
    assert seen["calculator"] == {"optimality_weight": 1.0, "optimality_tol": 1.0e-5}


def test_icet_time_limit_sets_the_number_of_steps(icet, alloy, monkeypatch, caplog):
    # the default of 3000 steps in each of the 51 shapes takes about a minute
    seen = _spy_on_icet(monkeypatch)
    with caplog.at_level("WARNING"):
        result = sqs.make_sqs(alloy, 8, method="icet", seed=1, search_time=0.02)
    total = 3000 * seen["shapes"]
    assert result.stopped_by == "search_time" and result.structure.composition.formula == "Fe8 Pt4 Rh4"
    # a short annealing that is timed, then one with the steps that fit
    assert seen["runs"][0] == sqs.ICET_TRIAL_STEPS and len(seen["runs"]) == 2
    assert 0 < seen["runs"][1] < total
    assert f"the time limit of 0.02 min allows {seen['runs'][1]} of the {total} steps" in caplog.text
    assert "not reproduced by the seed" in caplog.text


def test_icet_time_limit_that_is_not_reached_changes_nothing(icet, alloy, monkeypatch, caplog):
    seen = _spy_on_icet(monkeypatch)
    with caplog.at_level("WARNING"):
        result = sqs.make_sqs(alloy, 4, method="icet", seed=1, max_steps=20, search_time=10.0)
    assert result.stopped_by == "max_steps" and caplog.text == ""
    assert seen["runs"] == [sqs.ICET_TRIAL_STEPS, 20 * seen["shapes"]]


def test_icet_time_limit_also_ends_the_search_for_shapes(icet, alloy, monkeypatch, caplog):
    # icet finds the shapes one by one; past the time, the search goes on
    # with those it has
    real = sqs._icet_shapes
    monkeypatch.setattr(sqs, "_icet_shapes", lambda primitive, n, deadline: real(primitive, n, 0.0))
    seen = _spy_on_icet(monkeypatch)
    with caplog.at_level("WARNING"):
        result = sqs.make_sqs(alloy, 4, method="icet", seed=1, max_steps=20, search_time=10.0)
    assert seen["shapes"] == 1
    assert ("finding the supercell shapes was stopped at half of the time limit: the search is "
            "done in the 1 shapes found so far") in caplog.text
    assert result.structure.composition.formula == "Fe4 Pt2 Rh2"


def test_icet_interrupt_takes_the_best_structure_so_far(icet, alloy, monkeypatch, caplog):
    seen = _spy_on_icet(monkeypatch)
    seen["interrupt_after"] = 1
    with caplog.at_level("WARNING"):
        result = sqs.make_sqs(alloy, 4, method="icet", seed=1)
    assert result.stopped_by == "interrupt"
    assert result.structure.is_ordered and result.structure.composition.formula == "Fe4 Pt2 Rh2"
    assert "the search was interrupted; the best structure found so far is taken." in caplog.text


def test_icet_without_its_private_function_still_searches(icet, alloy, monkeypatch, caplog):
    # the cluster vector of the random state comes from a function icet keeps
    # private; without it the public function is used, with no time limit
    import icet.tools.structure_generation as generation
    real = generation._get_sqs_cluster_vector

    def changed(*args, **kwargs):
        # as if icet had changed it: its own calls (by keyword) still work
        if args:
            raise TypeError("the function has changed")
        return real(**kwargs)

    monkeypatch.setattr(generation, "_get_sqs_cluster_vector", changed)
    with caplog.at_level("WARNING"):
        result = sqs.make_sqs(alloy, 4, method="icet", seed=1, max_steps=20, search_time=1.0)
    assert result.structure.composition.formula == "Fe4 Pt2 Rh2"
    assert result.stopped_by == "max_steps" and result.objective is None
    assert "the time limit cannot be applied with this version of icet" in caplog.text


def test_icet_warns_before_a_search_without_end(icet, alloy, monkeypatch, caplog):
    monkeypatch.setattr(sqs, "ICET_LARGE", 3)
    with caplog.at_level("WARNING"):
        sqs.make_sqs(alloy, 4, method="icet", seed=1, max_steps=10)
    assert ("icet goes through all the supercell shapes of 4 primitive cells and has no time limit "
            "unless --search-time is given") in caplog.text
    caplog.clear()
    with caplog.at_level("WARNING"):
        sqs.make_sqs(alloy, 4, method="icet", seed=1, max_steps=10, search_time=10.0)
    assert caplog.text == ""


@pytest.mark.parametrize("method, scaling, options, named", [
    ("icet", 8, {"wd": 0.0, "workdir": "w"}, "--wd, --workdir"),
    ("icet-enum", 8, {"search_time": 1.0}, "--search-time"),
    ("icet", 8, {"instances": 2, "temperature": 2.0, "wn": 0.5}, "--instances, --temperature, --wn"),
    ("icet-enum", 8, {"seed": 1, "max_steps": 10}, "--max-steps, --seed"),
    ("icet-enum", [2, 2, 2], {}, "-n NAxNBxNC"),
])
def test_icet_refuses_the_options_it_has_no_counterpart_for(alloy, method, scaling, options, named):
    # refused before icet is looked for: no fixture, no search
    with pytest.raises(InputValidationError) as e:
        sqs.make_sqs(alloy, scaling, method=method, **options)
    assert str(e.value) == f"{named} cannot be used with the method '{method}'."


def test_icet_does_not_take_oxidation_states(icet):
    charged = Structure(Lattice.cubic(4.2), [{"Fe2+": 0.5, "Mg2+": 0.5}, "O2-"],
                        [[0, 0, 0], [0.5, 0.5, 0.5]])
    with pytest.raises(InputValidationError, match=r"oxidation states \(Fe2\+, Mg2\+, O2-\) are not supported with icet"):
        sqs.make_sqs(charged, 4, method="icet-enum")


def test_icet_cannot_express_different_occupancies_of_the_same_species(icet):
    # inequivalent sites (a third one tells them apart) with different occupancies
    different = Structure(Lattice.tetragonal(4.0, 8.0), [{"Fe": 0.5, "Co": 0.5}, {"Fe": 0.25, "Co": 0.75}, "O"],
                          [[0, 0, 0], [0.5, 0.5, 0.3], [0.5, 0.5, 0.6]])
    with pytest.raises(InputValidationError, match="the sites shared by Co, Fe have different occupancies"):
        sqs.make_sqs(different, 4, method="icet-enum")


@pytest.mark.parametrize("method", ["icet", "icet-enum"])
def test_icet_does_not_take_a_species_on_two_kinds_of_sites(icet, method):
    # icet fixes the number of Au and Cu in all, not on each kind of site:
    # its enumeration returned Cu3 Au1 on the first site instead of Cu2 Au2
    shared = Structure(Lattice.tetragonal(3, 7), [{"Au": 0.5, "Cu": 0.5}, {"Au": 0.25, "Cu": 0.25, "Pd": 0.5}],
                       [[0, 0, 0], [0.5, 0.5, 0.4]])
    with pytest.raises(InputValidationError) as e:
        sqs.make_sqs(shared, 4, method=method)
    assert str(e.value) == ("Au, Cu is on two kinds of partially occupied sites (Au/Cu and Au/Cu/Pd), "
                            "which icet cannot express; use the method mcsqs.")


def test_icet_result_is_checked_on_each_group_of_sites(icet, monkeypatch):
    # two inequivalent sites with the same species are one sublattice to icet,
    # which may fill them unevenly; such a result must not be written
    import icet.tools.structure_generation as generation
    from ase import Atoms

    two = Structure(Lattice.tetragonal(2.754, 7.2), ["Fe", {"Rh": 0.5, "Pt": 0.5}, {"Rh": 0.5, "Pt": 0.5}],
                    [[0, 0, 0], [0.5, 0.5, 0.2], [0.5, 0.5, 0.7]])

    def uneven(*args, **kwargs):
        # Pt on both sites at z = 0.2, Rh on both at z = 0.7
        return Atoms("Fe2Pt2Rh2", cell=[2.754, 2.754, 14.4], pbc=True, positions=[
            [0, 0, 0], [0, 0, 7.2], [1.377, 1.377, 1.44], [1.377, 1.377, 8.64],
            [1.377, 1.377, 5.04], [1.377, 1.377, 12.24]])

    monkeypatch.setattr(generation, "generate_sqs_by_enumeration", uneven)
    with pytest.raises(InputValidationError, match="does not keep the occupancies: the sites shared by Pt, Rh hold Pt2"):
        sqs.make_sqs(two, 2, method="icet-enum")


@pytest.mark.parametrize("method", ["icet", "icet-enum"])
def test_icet_composition_that_does_not_fit_the_cell(icet, alloy, method):
    with pytest.raises(InputValidationError, match="Pt would take 0.5 of the 1 sites it shares"):
        sqs.make_sqs(alloy, 1, method=method)


def test_icet_clusters_without_effect_are_reported(icet, alloy, caplog):
    with caplog.at_level("WARNING"):
        sqs.make_sqs(alloy, 4, method="icet-enum", clusters={2: 1, 4: 1})
    assert "no cluster of 4 points lies within" in caplog.text


def test_icet_that_fails_gives_its_message(icet, alloy, monkeypatch):
    import icet.tools.structure_generation as generation

    def broken(*args, **kwargs):
        raise RuntimeError("something went wrong\nin icet")

    monkeypatch.setattr(generation, "generate_sqs_by_enumeration", broken)
    with pytest.raises(InputValidationError) as e:
        sqs.make_sqs(alloy, 8, method="icet-enum")
    assert str(e.value) == "icet stopped with an error: something went wrong in icet"


def test_icet_that_is_not_installed(alloy, monkeypatch):
    monkeypatch.setitem(sys.modules, "icet", None)
    with pytest.raises(InputValidationError, match="icet not found: the methods icet and icet-enum need"):
        sqs.make_sqs(alloy, 8, method="icet-enum")


def test_a_method_that_does_not_exist(alloy):
    with pytest.raises(InputValidationError, match="unknown method 'atat': use mcsqs, icet, icet-enum"):
        sqs.make_sqs(alloy, 8, method="atat")


def test_command_with_icet_says_whose_objective_function_it_is(icet, tmp_path, monkeypatch, capsys):
    from cif2x.cif2struct import Cif2Struct

    monkeypatch.chdir(tmp_path)
    _command(monkeypatch, "--method", "icet-enum", "-n", "8", "-o", "enum.cif", SAMPLE)
    out = capsys.readouterr().out
    assert out.startswith("enum.cif: 16 atoms (Fe8 Pt4 Rh4), objective function ")
    assert out.endswith(" (icet), all arrangements compared\n")
    assert Cif2Struct("enum.cif").is_composite is False

    _command(monkeypatch, "--method", "icet", "-n", "4", "--seed", "1", "--max-steps", "20", "-o", "mc.cif", SAMPLE)
    assert capsys.readouterr().out.endswith(" (icet), stopped by the step limit\n")

    _command(monkeypatch, "--method", "icet", "-n", "8", "--seed", "1", "--search-time", "0.02", "-o", "t.cif", SAMPLE)
    assert capsys.readouterr().out.endswith(" (icet), stopped by the time limit\n")

    monkeypatch.setattr(sqs, "_icet_objective", lambda *args: None)
    _command(monkeypatch, "--method", "icet-enum", "-n", "8", "-o", "enum.cif", SAMPLE)
    assert capsys.readouterr().out == ("enum.cif: 16 atoms (Fe8 Pt4 Rh4), objective function not available, "
                                       "all arrangements compared\n")


def test_command_with_icet_refuses_the_options_of_mcsqs(tmp_path, monkeypatch, caplog):
    monkeypatch.chdir(tmp_path)
    with caplog.at_level("ERROR"):
        with pytest.raises(SystemExit) as excinfo:
            _command(monkeypatch, "--method", "icet", "-n", "8", "--instances", "2", SAMPLE)
    assert excinfo.value.code == 1
    assert "--instances cannot be used with the method 'icet'." in caplog.text
