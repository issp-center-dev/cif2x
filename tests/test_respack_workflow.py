"""Integration regression test for the `-t respack` flow.

Runs the shipped sample (sample/cif2x/respack/SrVO3/) end-to-end so the
sample's content shape is actually exercised (issue #15: the QE tasks
used to put `control:`/`system:` outside `namelist:`, which the QE generator
treats as cards, producing an input without any namelists).

The sample follows the procedure of the RESPACK manual: qe2respack converts
the output of the scf run, with the symmetry on, so there is no nscf task.
"""

import logging
import shutil
import sys
from pathlib import Path

import pytest

pymatgen = pytest.importorskip("pymatgen.core")

SAMPLE_DIR = Path(__file__).resolve().parent.parent / "sample" / "cif2x" / "respack" / "SrVO3"


def _setup_case(workdir):
    # the sample is self-contained apart from the UPF files themselves;
    # cutoff.csv resolves both cutoffs, so no UPF needs to be read
    for name in ("input.yaml", "respack.in_tmpl", "SrVO3.cif",
                 "pp.csv", "cutoff.csv"):
        shutil.copy(SAMPLE_DIR / name, workdir / name)


def _run_cif2x(monkeypatch, workdir):
    from cif2x.main import main

    monkeypatch.chdir(workdir)
    monkeypatch.setattr(sys, "argv",
                        ["cif2x", "-t", "respack", "input.yaml", "SrVO3.cif"])
    main()


def _input_warnings(caplog):
    return [r.message for r in caplog.records if "pseudo_dir" not in r.message]


def test_sample_flow_generates_valid_inputs(tmp_path, monkeypatch, caplog):
    _setup_case(tmp_path)
    with caplog.at_level(logging.WARNING):
        _run_cif2x(monkeypatch, tmp_path)

    scf = (tmp_path / "scf.in").read_text()
    assert "&control" in scf
    assert "calculation = 'scf'" in scf
    assert "&system" in scf
    assert "ecutwfc = 80.0" in scf       # from the shipped cutoff.csv
    assert "ecutrho = 320.0" in scf
    # SrVO3 is a metal with 41 valence electrons: pw.x needs smearing
    assert "occupations = 'smearing'" in scf
    assert "degauss = 0.02" in scf
    assert "nbnd = 60" in scf            # empty bands for the cRPA screening
    # RESPACK expands the irreducible k-points itself: the symmetry stays on
    assert "nosym" not in scf and "noinv" not in scf
    assert "ATOMIC_SPECIES" in scf
    assert "Sr.ONCV_PBE-1.0.UPF" in scf  # pp.csv mapping reaches the card
    assert "ATOMIC_POSITIONS" in scf
    assert "K_POINTS {automatic}" in scf
    # the old broken shape leaked bare "control"/"system" card blocks
    assert "\ncontrol" not in scf

    respack = (tmp_path / "input.in").read_text()
    assert "&param_chiqw" in respack
    assert "n_wannier = 3" in respack
    # the initial guess of the sample: three d orbitals on V, at its position
    assert "n_initial_guess = 3" in respack
    for orbital in ("dxy", "dyz", "dzx"):
        assert f"{orbital} 0.5 0.500000 0.500000 0.500000\n" in respack
    assert "n_sym_points" in respack
    assert "&param_visualization" in respack

    # nothing to warn about in the sample (the UPF files are not shipped,
    # so the missing pseudo_dir is reported; that is not about the input)
    assert not _input_warnings(caplog)


def test_nscf_task_is_accepted_without_advice(tmp_path, monkeypatch, caplog):
    # An nscf task may still be listed (e.g. for a density of states). cif2x
    # used to ask for nosym/noinv "for qe2respack"; RESPACK needs neither.
    _setup_case(tmp_path)
    text = (tmp_path / "input.yaml").read_text()
    scf_task = text[text.index("  - mode: scf\n"):text.index("  - mode: respack\n")]
    nscf_task = scf_task.replace("mode: scf", "mode: nscf").replace("scf.in", "nscf.in")
    text = text.replace("  - mode: respack\n", nscf_task + "  - mode: respack\n")
    (tmp_path / "input.yaml").write_text(text)

    with caplog.at_level(logging.WARNING):
        _run_cif2x(monkeypatch, tmp_path)

    assert "calculation = 'nscf'" in (tmp_path / "nscf.in").read_text()
    assert not _input_warnings(caplog)
