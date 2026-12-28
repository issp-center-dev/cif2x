"""cif2x-sqs: a special quasirandom structure made with mcsqs of ATAT.

ATAT is not available where the tests usually run, so `mcsqs` is replaced by
a small script that is put first in PATH. It records how it was called and
writes the files mcsqs would write (a fixed four-atom structure), and its
behaviour is chosen by the environment variable FAKE_MCSQS: what is tested
here is how cif2x drives mcsqs and reads its files, not the search. One
test runs the real mcsqs and is skipped when ATAT is not installed.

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

FAKE_MCSQS = r'''
import os, sys, time
from pathlib import Path

mode = os.environ.get("FAKE_MCSQS", "ok")
args = sys.argv[1:]
ip = next((a.split("=")[1] for a in args if a.startswith("-ip=")), "")

BEST = """2.754 0.0 0.0
0.0 2.754 0.0
0.0 0.0 3.53
1 0 0
0 1 0
0 0 2
0 0 0 Fe
0 0 1 Fe
0.5 0.5 0.5 Pt
0.5 0.5 1.5 Rh
"""

def write_result(objective):
    Path("bestsqs%s.out" % ip).write_text(BEST)
    Path("bestcorr%s.out" % ip).write_text("2 2.754 0.0 0.0 0.0\nObjective_function= %s\n" % objective)

if "-best" in args:
    Path("argv_best.txt").write_text(" ".join(args))
    Path("bestsqs.out").write_text(Path("bestsqs1.out").read_text())
    Path("bestcorr.out").write_text(Path("bestcorr1.out").read_text())
elif not any(a.startswith("-n=") for a in args):
    # cluster generation: mcsqs -2=... -3=...
    Path("argv_clusters.txt").write_text(" ".join(args))
    print("Generating clusters...")
    if mode == "noclusters":
        print("Need at least one site with multiple species in lattice file.")
    else:
        Path("clusters.out").write_text("2\n2.754\n1\n")
        print("2 2.75400 2")
else:
    Path("argv%s.txt" % ip).write_text(" ".join(args))
    if mode == "fail":
        print("Impossible to match point correlations due to incompatible supercell size.")
        sys.exit(1)
    if mode in ("hang", "silent"):
        # run until asked to stop, as mcsqs does without -ms
        if mode == "hang":
            write_result("-1.5")
        while not Path("stopsqs").exists():
            time.sleep(0.05)
        try:
            Path("stopsqs").unlink()
        except FileNotFoundError:
            pass
    elif mode == "perfect":
        write_result("Perfect_match")
    else:
        write_result("-1.5")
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
    monkeypatch.delenv("FAKE_MCSQS", raising=False)
    return bindir


@pytest.fixture
def alloy():
    """Fe on one site, Pt and Rh sharing the other (the FeRh05Pt05 sample)."""
    return Structure(Lattice.tetragonal(2.754, 3.53),
                     ["Fe", {"Pt": 0.5, "Rh": 0.5}], [[0, 0, 0], [0.5, 0.5, 0.5]])


def _argv(workdir, name="argv.txt"):
    return (Path(workdir) / name).read_text().split()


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
    assert {"-sd=7", "-ms=500", "-sig=10", "-wd=0.5", "-T=1.0"} <= set(argv)
    assert "-rc" not in argv and not any(a.startswith("-ip=") for a in argv)
    clusters = _argv(work, "argv_clusters.txt")
    assert [a[:3] for a in clusters] == ["-2=", "-3=", "-4="]
    assert (work / "rndstr.in").read_text() == sqs.rndstr(alloy)


def test_the_temporary_directory_is_removed(fake_atat, alloy, tmp_path, monkeypatch):
    import tempfile
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path / "tmp"))
    (tmp_path / "tmp").mkdir()
    sqs.make_sqs(alloy, 2, max_steps=10)
    assert list((tmp_path / "tmp").iterdir()) == []


def test_three_repetitions_fix_the_supercell(fake_atat, alloy, tmp_path):
    work = tmp_path / "work"
    sqs.make_sqs(alloy, [1, 1, 2], max_steps=10, workdir=work)
    argv = _argv(work)
    assert "-rc" in argv and "-n=4" in argv
    assert (work / "sqscell.out").read_text().split() == "1 1 0 0 0 1 0 0 0 1".split()
    assert len((work / "rndstr.in").read_text().splitlines()) == 6 + 4


def test_instances_get_their_own_seed_and_the_best_is_collected(fake_atat, alloy, tmp_path):
    work = tmp_path / "work"
    result = sqs.make_sqs(alloy, 2, max_steps=10, seed=7, instances=3, workdir=work)
    for idx in (1, 2, 3):
        argv = _argv(work, f"argv{idx}.txt")
        assert f"-ip={idx}" in argv and f"-sd={7 + idx - 1}" in argv
    assert _argv(work, "argv_best.txt") == ["-best"]
    assert result.objective == pytest.approx(-1.5)


def test_without_a_seed_mcsqs_takes_the_clock(fake_atat, alloy, tmp_path):
    work = tmp_path / "work"
    sqs.make_sqs(alloy, 2, max_steps=10, workdir=work)
    assert not any(a.startswith("-sd=") for a in _argv(work))


def test_a_perfect_match_has_no_objective_function(fake_atat, alloy, monkeypatch):
    monkeypatch.setenv("FAKE_MCSQS", "perfect")
    result = sqs.make_sqs(alloy, 2, max_steps=10)
    assert result.objective is None and result.stopped_by == "perfect_match"


def test_atoms_of_a_species_stand_together(fake_atat, alloy, tmp_path):
    # Pt and Rh have the same electronegativity; mcsqs lists them as found
    script = fake_atat / "fake_mcsqs.py"
    script.write_text(script.read_text().replace(
        "0 0 0 Fe\n0 0 1 Fe\n0.5 0.5 0.5 Pt\n0.5 0.5 1.5 Rh\n",
        "0.5 0.5 0.5 Rh\n0 0 0 Fe\n0.5 0.5 1.5 Pt\n0 0 1 Fe\n"
        "0.5 0.5 2.5 Rh\n0 0 2 Fe\n0.5 0.5 3.5 Pt\n0 0 3 Fe\n").replace("0 0 2\n", "0 0 4\n", 1))
    result = sqs.make_sqs(alloy, 4, max_steps=10)
    assert [str(sp) for sp in result.structure.species] == ["Fe"] * 4 + ["Pt"] * 2 + ["Rh"] * 2


def test_coordinates_are_put_inside_the_cell():
    noisy = Structure(Lattice.cubic(3.0), ["Fe", "Pt"], [[0.9999999999, 1.0, -1e-12], [0.5, 1.5, 0.25]])
    tidy = sqs._tidy(noisy)
    assert tidy.frac_coords.tolist() == [[0.0, 0.0, 0.0], [0.5, 0.5, 0.25]]


# --- the time limit -------------------------------------------------------------

def test_the_search_is_stopped_when_the_time_is_up(fake_atat, alloy, tmp_path, monkeypatch):
    monkeypatch.setenv("FAKE_MCSQS", "hang")
    work = tmp_path / "work"
    result = sqs.make_sqs(alloy, 2, search_time=0.005, instances=2, workdir=work)
    assert result.stopped_by == "search_time"
    assert result.structure.is_ordered
    assert not (work / "stopsqs").exists()
    assert not any(a.startswith("-ms=") for a in _argv(work, "argv1.txt"))


def test_no_structure_within_the_time_is_an_error(fake_atat, alloy, monkeypatch):
    monkeypatch.setenv("FAKE_MCSQS", "silent")
    with pytest.raises(InputValidationError, match="found no structure within the search time of 0.005 min"):
        sqs.make_sqs(alloy, 2, search_time=0.005)


def test_an_instance_that_does_not_stop_is_killed(fake_atat, alloy, monkeypatch):
    # "stopsqs" is ignored by a script that only sleeps
    (fake_atat / "fake_mcsqs.py").write_text(
        FAKE_MCSQS.replace('while not Path("stopsqs").exists():', "while True:"))
    monkeypatch.setenv("FAKE_MCSQS", "hang")
    monkeypatch.setattr(sqs, "STOP_GRACE", 0.3)
    result = sqs.make_sqs(alloy, 2, search_time=0.005)
    assert result.stopped_by == "search_time"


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

def test_mcsqs_that_fails_gives_its_message(fake_atat, alloy, monkeypatch):
    monkeypatch.setenv("FAKE_MCSQS", "fail")
    with pytest.raises(InputValidationError) as e:
        sqs.make_sqs(alloy, 2, max_steps=10)
    assert str(e.value) == ("mcsqs stopped with an error: Impossible to match point "
                            "correlations due to incompatible supercell size.")


def test_clusters_that_are_not_generated(fake_atat, alloy, monkeypatch):
    monkeypatch.setenv("FAKE_MCSQS", "noclusters")
    with pytest.raises(InputValidationError, match="mcsqs could not generate the clusters: Need at least"):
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
    assert capsys.readouterr().out == "sqs.cif: 4 atoms (Fe2 Pt1 Rh1), objective function -1.500000\n"

    assert Cif2Struct(str(SAMPLE)).is_composite is True      # the alloy itself is disordered
    struct = Cif2Struct("sqs.cif")
    assert struct.is_composite is False
    assert [str(a) for a in struct.atoms] == ["Fe", "Fe", "Pt", "Rh"]
    assert sorted(p.name for p in tmp_path.iterdir() if p.name != "fake-atat") == ["sqs.cif"]


def test_command_options_reach_mcsqs(fake_atat, tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("FAKE_MCSQS", "perfect")
    _command(monkeypatch, SAMPLE, "-n", "1x1x2", "-o", "out.cif", "--workdir", "work",
             "--clusters", "2:1,3:1", "--max-steps", "20", "--temperature", "2",
             "--wr", "3", "--wn", "0.5", "--wd", "0", "--match-tol", "0.01")
    assert capsys.readouterr().out == "out.cif: 4 atoms (Fe2 Pt1 Rh1), perfect match\n"
    argv = _argv("work")
    assert {"-rc", "-n=4", "-ms=20", "-T=2.0", "-wr=3.0", "-wn=0.5", "-wd=0.0", "-tol=0.01"} <= set(argv)
    assert [a[:3] for a in _argv("work", "argv_clusters.txt")] == ["-2=", "-3="]


def test_command_use_primitive_reduces_the_cell_first(fake_atat, tmp_path, monkeypatch, capsys):
    # a cell of the alloy doubled along c: four sites, two after the reduction
    doubled = Structure.from_file(SAMPLE)
    doubled.make_supercell([1, 1, 2])
    doubled.to(filename=str(tmp_path / "doubled.cif"), fmt="cif")
    monkeypatch.chdir(tmp_path)
    _command(monkeypatch, "-n", "2", "--max-steps", "10", "--workdir", "w1", "doubled.cif")
    _command(monkeypatch, "-n", "2", "--max-steps", "10", "--workdir", "w2", "--use-primitive", "doubled.cif")
    assert "-n=8" in _argv("w1") and "-n=4" in _argv("w2")


@pytest.mark.parametrize("args, message", [
    (["-n", "2", "nofile.cif"], "structure file not found: nofile.cif"),
    (["-n", "2", "broken.cif"], "cannot read 'broken.cif' as a crystal structure"),
    (["-n", "2", "--clusters", "2-3", SAMPLE], "unknown clusters '2-3'"),
    (["-n", "2", "--clusters", "7:1", SAMPLE], "unknown clusters '7:1'"),
    (["-n", "2", "--max-steps", "10", "-o", "nodir/sqs.cif", SAMPLE], "file error"),
])
def test_command_faults_are_one_line_errors(fake_atat, tmp_path, monkeypatch, caplog, args, message):
    (tmp_path / "broken.cif").write_text("not a cif\n")
    monkeypatch.chdir(tmp_path)
    with caplog.at_level("ERROR"):
        with pytest.raises(SystemExit) as excinfo:
            _command(monkeypatch, *args)
    assert excinfo.value.code == 1
    assert message in caplog.text and len(caplog.records) == 1


@pytest.mark.parametrize("option, value", [
    ("-n", "0"), ("-n", "2x2"), ("-n", "two"), ("--max-steps", "0"),
    ("--instances", "-1"), ("--search-time", "0"), ("--search-time", "soon"),
])
def test_command_usage_errors(fake_atat, tmp_path, monkeypatch, capsys, option, value):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit) as excinfo:
        _command(monkeypatch, "-n", "2", SAMPLE, option, value)
    assert excinfo.value.code == 2
    assert f"argument {option}" in capsys.readouterr().err


# --- the real mcsqs ----------------------------------------------------------------

@pytest.mark.skipif(REAL_MCSQS is None, reason="ATAT (mcsqs) is not installed")
def test_real_mcsqs_gives_the_same_structure_for_the_same_seed(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    for name in ("a.cif", "b.cif"):
        _command(monkeypatch, "-n", "8", "--seed", "1", "--max-steps", "2000", "-o", name, SAMPLE)
    out = capsys.readouterr().out.splitlines()
    assert out[0].startswith("a.cif: 16 atoms (Fe8 Pt4 Rh4), ")
    assert (tmp_path / "a.cif").read_text() == (tmp_path / "b.cif").read_text()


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
    first = sqs.make_sqs(alloy, 4, method="icet", seed=3, max_steps=500)
    again = sqs.make_sqs(alloy, 4, method="icet", seed=3, max_steps=500)
    assert first.structure.composition.formula == "Fe4 Pt2 Rh2"
    assert first.stopped_by == "max_steps"
    assert _same(first.structure, again.structure)


def test_icet_counts_cells_of_the_structure_that_is_given(icet):
    # the conventional cell of fcc holds four primitive cells, in which icet counts
    fcc = Structure.from_spacegroup("Fm-3m", Lattice.cubic(3.9), [{"Cu": 0.5, "Au": 0.5}], [[0, 0, 0]])
    assert len(fcc) == 4
    result = sqs.make_sqs(fcc, 2, method="icet-enum")
    assert result.structure.composition.formula == "Cu4 Au4"


def test_icet_three_repetitions_fix_the_supercell(icet, alloy):
    result = sqs.make_sqs(alloy, [2, 1, 2], method="icet", seed=1, max_steps=300, reduction=None)
    assert result.structure.composition.formula == "Fe4 Pt2 Rh2"
    assert sorted(result.structure.lattice.abc) == pytest.approx(sorted([2 * 2.754, 2.754, 2 * 3.53]))


def test_icet_takes_occupancies_that_are_rounded(icet):
    fcc = Structure.from_spacegroup("Fm-3m", Lattice.cubic(3.9), [{"Cu": 0.3333, "Au": 0.6667}], [[0, 0, 0]])
    result = sqs.make_sqs(fcc, 3, method="icet-enum")
    assert result.structure.composition.formula == "Cu4 Au8"


def test_icet_two_sublattices(icet):
    two = Structure(Lattice.tetragonal(4.0, 8.0),
                    [{"Fe": 0.5, "Co": 0.5}] * 2 + [{"Pt": 0.5, "Pd": 0.5}] * 2,
                    [[0, 0, 0], [0, 0, 0.5], [0.5, 0.5, 0.2], [0.5, 0.5, 0.7]])
    result = sqs.make_sqs(two, 2, method="icet-enum")
    assert result.structure.composition.formula == "Fe2 Co2 Pd2 Pt2"


@pytest.mark.parametrize("method, scaling, options, named", [
    ("icet", 8, {"search_time": 1.0, "wd": 0.0, "workdir": "w"}, "--search-time, --wd, --workdir"),
    ("icet", 8, {"instances": 2, "temperature": 2.0, "wn": 0.5}, "--instances, --temperature, --wn"),
    ("icet-enum", 8, {"seed": 1, "max_steps": 10}, "--max-steps, --seed"),
    ("icet-enum", [2, 2, 2], {}, "-n NAxNBxNC"),
])
def test_icet_refuses_the_options_it_has_no_counterpart_for(alloy, method, scaling, options, named):
    # refused before icet is looked for: no fixture, no search
    with pytest.raises(InputValidationError) as e:
        sqs.make_sqs(alloy, scaling, method=method, **options)
    assert str(e.value) == f"{named} cannot be used with the method '{method}'."


def test_icet_options_shared_with_mcsqs_are_accepted(icet, alloy):
    result = sqs.make_sqs(alloy, 4, method="icet", seed=1, max_steps=300, instances=1,
                          wr=2.0, tol=1.0e-4, clusters={2: 1, 3: 1})
    assert set(result.clusters) == {2, 3}


def test_icet_does_not_take_oxidation_states(icet):
    charged = Structure(Lattice.cubic(4.2), [{"Fe2+": 0.5, "Mg2+": 0.5}, "O2-"],
                        [[0, 0, 0], [0.5, 0.5, 0.5]])
    with pytest.raises(InputValidationError, match=r"oxidation states \(Fe2\+, Mg2\+, O2-\) are not supported with icet"):
        sqs.make_sqs(charged, 4, method="icet-enum")


def test_icet_cannot_express_different_occupancies_of_the_same_species(icet):
    different = Structure(Lattice.tetragonal(4.0, 8.0), [{"Fe": 0.5, "Co": 0.5}, {"Fe": 0.25, "Co": 0.75}],
                          [[0, 0, 0], [0.5, 0.5, 0.3]])
    with pytest.raises(InputValidationError, match="the sites shared by Co, Fe have different occupancies"):
        sqs.make_sqs(different, 4, method="icet-enum")


@pytest.mark.parametrize("method", ["icet", "icet-enum"])
def test_icet_composition_that_does_not_fit_the_cell(icet, alloy, method):
    with pytest.raises(InputValidationError) as e:
        sqs.make_sqs(alloy, 1, method=method)
    assert str(e.value) == ("the composition does not fit a cell of this size: Pt would take "
                            "0.5 of the 1 sites it shares; change the size.")


def test_icet_that_fails_gives_its_message(icet, alloy, monkeypatch):
    import icet.tools.structure_generation as generation

    def broken(*args, **kwargs):
        raise RuntimeError("something went wrong\nin icet")

    monkeypatch.setattr(generation, "generate_sqs_by_enumeration", broken)
    with pytest.raises(InputValidationError) as e:
        sqs.make_sqs(alloy, 8, method="icet-enum")
    assert str(e.value) == "icet stopped with an error: in icet"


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
    assert out.endswith(" (icet)\n")
    assert Cif2Struct("enum.cif").is_composite is False

    monkeypatch.setattr(sqs, "_icet_objective", lambda *args: None)
    _command(monkeypatch, "--method", "icet-enum", "-n", "8", "-o", "enum.cif", SAMPLE)
    assert capsys.readouterr().out == "enum.cif: 16 atoms (Fe8 Pt4 Rh4), objective function not available\n"


def test_command_with_icet_refuses_the_options_of_mcsqs(tmp_path, monkeypatch, caplog):
    monkeypatch.chdir(tmp_path)
    with caplog.at_level("ERROR"):
        with pytest.raises(SystemExit) as excinfo:
            _command(monkeypatch, "--method", "icet", "-n", "8", "--search-time", "2", SAMPLE)
    assert excinfo.value.code == 1
    assert "--search-time cannot be used with the method 'icet'." in caplog.text
