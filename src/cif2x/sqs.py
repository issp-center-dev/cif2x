#!/usr/bin/env python3

"""
NAME
    cif2x-sqs - make a special quasirandom structure of a disordered structure

SYNOPSIS
    cif2x-sqs -n N|NAxNBxNC [-o output_cif] [--method METHOD] [options] structure_file

DESCRIPTION
    read a structure with partially occupied sites (an alloy or a mixed
    crystal) and write an ordered supercell that mimics the random occupation,
    a special quasirandom structure (SQS). The search is done by mcsqs of
    ATAT, which must be installed separately, or by the Python package icet
    (--method icet, icet-enum). The result is a CIF file that cif2x reads as
    any other structure file.

    mcsqs is run directly rather than through pymatgen's SQSTransformation:
    the seed and the number of steps can then be given (the same input gives
    the same structure), the output of mcsqs stays out of the terminal, and
    the working directory of the caller is left alone. icet is called by its
    own functions as well: pymatgen's IcetSQS names the sublattices by the
    order of the sites and fails for a structure whose first site is ordered.
"""

import contextlib
import logging
logger = logging.getLogger("cif2x-sqs")

import shutil
import subprocess
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path

from cif2x import __version__
from cif2x.input_validator import InputValidationError

# pymatgen is imported where it is used, so that `cif2x-sqs -h` returns at once

# mcsqs calls corrdump and getclus when it generates the clusters
ATAT_PROGRAMS = ("mcsqs", "corrdump", "getclus")

# clusters taken into the objective function: {number of points: shell}, the
# shell being counted in steps between nearest neighbours (cluster_distances)
DEFAULT_CLUSTERS = {2: 3, 3: 2, 4: 1}

# minutes; applies when neither search_time nor max_steps is given
DEFAULT_SEARCH_TIME = 1.0

# decimals of the files exchanged with mcsqs (its own default is 6, which
# turns 1/3 into 0.333333)
DECIMALS = 10

# total occupancy of a site may differ from 1 by this much
OCCUPANCY_TOL = 1.0e-3

# seconds mcsqs is given to stop by itself (file "stopsqs") before it is killed
STOP_GRACE = 10.0

# mcsqs of ATAT; simulated annealing of icet; exhaustive enumeration of icet
METHODS = ("mcsqs", "icet", "icet-enum")

# what icet has no counterpart for, with the option of the command (make_sqs
# takes the same names without the dashes)
_MCSQS_ONLY = {"search_time": "--search-time", "instances": "--instances",
               "temperature": "--temperature", "wn": "--wn", "wd": "--wd",
               "workdir": "--workdir"}
_NOT_FOR_ENUMERATION = {"max_steps": "--max-steps", "seed": "--seed"}

# a number of atoms of a species may differ from an integer by this much
COUNT_TOL = 0.01


@dataclass
class SQSResult:
    """The structure found, with what the search says about it.

    ``objective`` is the objective function of the method (lower is better;
    mcsqs and icet define it differently, so the values of the two are not to
    be compared), or None when there is none to report. ``stopped_by`` is
    "perfect_match" (mcsqs: all the correlations asked for match those of the
    random state), "max_steps", "search_time" or "enumeration". ``clusters``
    holds the cutoff in angstrom for each cluster size.
    """
    structure: object
    objective: object
    stopped_by: str
    clusters: dict
    method: str = "mcsqs"


# --- input ---------------------------------------------------------------------

def _check_structure(structure):
    if structure.is_ordered:
        raise InputValidationError(
            "the structure has no partially occupied site; a special "
            "quasirandom structure is made for a disordered structure.")
    for idx, site in enumerate(structure, start=1):
        total = site.species.num_atoms
        if abs(total - 1.0) > OCCUPANCY_TOL:
            raise InputValidationError(
                f"site {idx} ({site.species_string}) has a total occupancy of "
                f"{total:g}; vacancies are not supported.")
    if "magmom" in structure.site_properties:
        logger.warning("the magnetic moments of the structure are not carried "
                       "over to the special quasirandom structure.")


def _check_scaling(scaling):
    """(number of cells, None) or (None, [na, nb, nc])."""
    if isinstance(scaling, int):
        scaling = [scaling]
    try:
        values = [int(x) for x in scaling]
        valid = len(values) in (1, 3) and all(x >= 1 for x in values) \
            and all(int(x) == x for x in scaling)
    except (TypeError, ValueError):
        valid = False
    if not valid:
        raise InputValidationError(
            f"unknown scaling {scaling!r}: give the number of cells (one "
            "positive integer) or the repetitions along a, b and c (three).")
    return (values[0], None) if len(values) == 1 else (None, values)


def _check_programs():
    missing = [name for name in ATAT_PROGRAMS if shutil.which(name) is None]
    if missing:
        raise InputValidationError(
            "{} not found: the programs of ATAT (mcsqs, corrdump and getclus) "
            "must be in PATH.".format(", ".join(missing)))


@contextlib.contextmanager
def _work_directory(workdir):
    """The directory mcsqs runs in: ``workdir`` (kept), or a temporary one."""
    if workdir is None:
        with tempfile.TemporaryDirectory(prefix="cif2x-sqs-") as tmp:
            yield Path(tmp)
        return
    path = Path(workdir)
    if path.exists() and (not path.is_dir() or any(path.iterdir())):
        # files of an earlier run could be taken for the result of this one
        raise InputValidationError(
            f"work directory '{path}' exists and is not empty; give a new or "
            "an empty directory.")
    path.mkdir(parents=True, exist_ok=True)
    yield path.resolve()


# --- files of mcsqs ------------------------------------------------------------

def _atat_species(species):
    # "," and "=" separate the entries of a site in rndstr.in; pymatgen's
    # reader (pymatgen.io.atat) undoes this replacement
    return str(species).replace(",", "__").replace("=", "___")


def rndstr(structure):
    """``structure`` in the format of rndstr.in, the input of mcsqs."""
    def row(values):
        # + 0.0 turns -0.0 into 0.0
        return " ".join(f"{round(float(x), DECIMALS) + 0.0:.{DECIMALS}f}" for x in values)

    lines = [row(vec) for vec in structure.lattice.matrix]
    lines += ["1 0 0", "0 1 0", "0 0 1"]
    for site in structure:
        occupation = ",".join(f"{_atat_species(sp)}={occ}"
                              for sp, occ in sorted(site.species.items()))
        lines.append(f"{row(site.frac_coords)} {occupation}")
    return "\n".join(lines) + "\n"


def cluster_distances(structure, shells=None):
    """Cutoff (angstrom) of each cluster size, from the neighbour shells.

    ``shells`` is {number of points: shell}. Shell n of a site is what n steps
    between nearest neighbours reach on the lattice of the disordered sites,
    and the cutoff is the longest distance to it (the estimate of pymatgen's
    SQSTransformation). Clusters of that size are taken up to this cutoff.
    """
    from pymatgen.analysis.local_env import MinimumDistanceNN

    shells = DEFAULT_CLUSTERS if shells is None else shells
    disordered = structure.copy()
    disordered.remove_sites([i for i, site in enumerate(disordered) if site.is_ordered])

    finder = MinimumDistanceNN()
    distances = {}
    for size, shell in shells.items():
        longest = 0.0
        for idx, site in enumerate(disordered):
            for entry in finder.get_nn_shell_info(disordered, idx, shell):
                d = site.distance(disordered[entry["site_index"]], jimage=entry["image"])
                longest = max(longest, d)
        distances[size] = float(longest) + 0.01   # a small margin, to include the shell
    return distances


def _tidy(structure):
    """``structure`` with the coordinates inside the cell, free of the noise
    of the conversion (0.9999999999 becomes 0, not 1)."""
    import numpy as np
    from pymatgen.core import Structure

    coords = np.mod(np.round(structure.frac_coords, DECIMALS - 2), 1.0) + 0.0
    return Structure(structure.lattice, structure.species, coords)


def _last_line(text):
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    return lines[-1] if lines else "(no output)"


def _read_objective(path):
    """Objective function in bestcorr.out; None for a perfect match."""
    value = _last_line(path.read_text()).split("=")[-1].strip()
    return None if value == "Perfect_match" else float(value)


# --- running mcsqs -------------------------------------------------------------

def _generate_clusters(workdir, distances):
    args = [f"-{size}={dist:.6f}" for size, dist in sorted(distances.items())]
    proc = subprocess.run(["mcsqs", *args], cwd=workdir, text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    (workdir / "clusters.log").write_text(proc.stdout)
    clusters = workdir / "clusters.out"
    # mcsqs exits with status 0 also when it could not write the clusters
    if proc.returncode != 0 or not clusters.exists() or not clusters.read_text().strip():
        raise InputValidationError(
            "mcsqs could not generate the clusters: {}".format(_last_line(proc.stdout)))


def _stop(procs, workdir):
    """Ask the running instances to stop (each removes "stopsqs" as it does),
    and kill what is still running after STOP_GRACE."""
    stopfile = workdir / "stopsqs"
    end = time.monotonic() + STOP_GRACE
    while any(p.poll() is None for p in procs) and time.monotonic() < end:
        stopfile.touch()
        time.sleep(0.2)
    for p in procs:
        if p.poll() is None:
            p.kill()
            p.wait()
    stopfile.unlink(missing_ok=True)


def _search(workdir, args, instances, seed, search_time):
    """Run the search; True when it was stopped because the time was up."""
    timed_out = False
    with contextlib.ExitStack() as stack:
        procs = []
        try:
            for idx in range(1, instances + 1):
                cmd = ["mcsqs", *args]
                if seed is not None:
                    # the instances would otherwise all walk the same path
                    cmd.append(f"-sd={seed + idx - 1}")
                if instances > 1:
                    cmd.append(f"-ip={idx}")
                log = stack.enter_context(open(workdir / f"search{idx}.log", "w"))
                procs.append(subprocess.Popen(cmd, cwd=workdir, stdout=log,
                                              stderr=subprocess.STDOUT))

            deadline = None if search_time is None else time.monotonic() + search_time * 60.0
            for p in procs:
                try:
                    p.wait(None if deadline is None else max(0.0, deadline - time.monotonic()))
                except subprocess.TimeoutExpired:
                    timed_out = True
                    break
        finally:
            # also on an interrupt: no instance is left running
            _stop(procs, workdir)

    for idx, p in enumerate(procs, start=1):
        if p.returncode is not None and p.returncode > 0:
            raise InputValidationError(
                "mcsqs stopped with an error: {}".format(
                    _last_line((workdir / f"search{idx}.log").read_text())))

    if instances > 1:
        proc = subprocess.run(["mcsqs", "-best"], cwd=workdir, text=True,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        (workdir / "best.log").write_text(proc.stdout)
    return timed_out


def _mcsqs(structure, n_cells, repeats, distances, *, search_time, max_steps, seed,
           instances, temperature, wr, wn, wd, tol, workdir):
    """SQS by mcsqs: (structure, objective or None, what ended the search)."""
    from pymatgen.io.atat import Mcsqs

    _check_programs()

    if search_time is None and max_steps is None:
        search_time = DEFAULT_SEARCH_TIME
    if seed is not None and max_steps is None:
        logger.warning("a seed is given without max_steps: the search is stopped "
                       "by the time limit, so the same seed need not give the "
                       "same structure.")

    args = []
    if repeats is None:
        cell = structure
        args.append(f"-n={n_cells * len(structure)}")
    else:
        # the supercell is fixed: mcsqs reads it (the identity) from sqscell.out
        cell = structure.copy()
        cell.make_supercell(repeats)
        args += ["-rc", f"-n={len(cell)}"]
    args += [f"-T={temperature}", f"-wr={wr}", f"-wn={wn}", f"-wd={wd}", f"-tol={tol}",
             f"-sig={DECIMALS}"]
    if max_steps is not None:
        args.append(f"-ms={max_steps}")

    with _work_directory(workdir) as wd_path:
        (wd_path / "rndstr.in").write_text(rndstr(cell))
        if repeats is not None:
            (wd_path / "sqscell.out").write_text("1\n1 0 0\n0 1 0\n0 0 1\n")

        _generate_clusters(wd_path, distances)
        logger.info("mcsqs {} (instances: {}, seed: {})".format(" ".join(args), instances, seed))
        timed_out = _search(wd_path, args, instances, seed, search_time)

        best = wd_path / "bestsqs.out"
        if not best.exists():
            if timed_out:
                raise InputValidationError(
                    f"mcsqs found no structure within the search time of "
                    f"{search_time:g} min; give a longer search time.")
            raise InputValidationError(
                "mcsqs wrote no structure: {}".format(
                    _last_line((wd_path / "search1.log").read_text())))

        sqs = Mcsqs.structure_from_str(best.read_text())
        objective = _read_objective(wd_path / "bestcorr.out")

    if timed_out:
        stopped_by = "search_time"
    elif objective is None:
        stopped_by = "perfect_match"
    else:
        stopped_by = "max_steps"
    return sqs, objective, stopped_by


# --- icet ------------------------------------------------------------------------

def _check_icet_options(method, repeats, given):
    """Refuse what icet has no counterpart for, rather than ignore it."""
    names = [option for key, option in _MCSQS_ONLY.items() if given.get(key) is not None]
    if method == "icet-enum":
        names += [option for key, option in _NOT_FOR_ENUMERATION.items()
                  if given.get(key) is not None]
        if repeats is not None:
            # the enumeration takes a size and goes through all the shapes
            names.append("-n NAxNBxNC")
    if names:
        raise InputValidationError(
            "{} cannot be used with the method '{}'.".format(", ".join(names), method))


def _icet_concentrations(structure, symbols, sublattices, n_primitive_cells):
    """Occupation of each sublattice of icet: {"A": {"Pt": 0.5, "Rh": 0.5}}.

    icet makes one sublattice of all the sites that may take the same
    species, and takes one composition for it.
    """
    concentrations = {}
    for sub in sublattices:
        species = sorted(sub.chemical_symbols)
        occupancies = {tuple(round(float(site.species[el]), 6) for el in species)
                       for site, allowed in zip(structure, symbols) if allowed == species}
        if len(occupancies) != 1:
            raise InputValidationError(
                "the sites shared by {} have different occupancies, which icet "
                "cannot express (it takes them as one sublattice); use the "
                "method mcsqs.".format(", ".join(species)))
        n_sites = len(sub.indices) * n_primitive_cells
        total = sum(next(iter(occupancies)))
        counts = {}
        for el, occupancy in zip(species, next(iter(occupancies))):
            count = occupancy / total * n_sites
            if abs(count - round(count)) > COUNT_TOL:
                raise InputValidationError(
                    f"the composition does not fit a cell of this size: {el} would "
                    f"take {count:g} of the {n_sites} sites it shares; change the size.")
            counts[el] = round(count)
        concentrations[sub.symbol] = {el: n / n_sites for el, n in counts.items()}
    return concentrations


def _icet_objective(space, concentrations, atoms, wr, tol):
    """Objective function of icet for ``atoms``, or None.

    icet returns the structure only; the value is worked out as icet does,
    with a function it keeps private, so its absence is not an error.
    """
    try:
        from icet.tools.structure_generation import _get_sqs_cluster_vector
        from mchammer.calculators import compare_cluster_vectors
        target = _get_sqs_cluster_vector(space, concentrations)
        return float(compare_cluster_vectors(space.get_cluster_vector(atoms), target,
                                             space.as_list, optimality_weight=wr, tol=tol))
    except Exception as e:
        logger.info("the objective function of icet could not be evaluated: {}".format(e))
        return None


def _icet(structure, n_cells, repeats, distances, *, enumerate_all, max_steps, seed, wr, tol):
    """SQS by icet: (structure, objective or None, what ended the search)."""
    try:
        from icet import ClusterSpace
        from icet.tools.structure_generation import (
            generate_sqs, generate_sqs_by_enumeration, generate_sqs_from_supercells)
    except ImportError as e:
        raise InputValidationError(
            "icet not found: the methods icet and icet-enum need the Python "
            "package icet (pip install icet).") from e
    from pymatgen.core import Element, Structure
    from pymatgen.io.ase import AseAtomsAdaptor

    charged = sorted({str(sp) for site in structure for sp in site.species
                      if not isinstance(sp, Element)})
    if charged:
        raise InputValidationError(
            "species with oxidation states ({}) are not supported with icet; "
            "use the method mcsqs.".format(", ".join(charged)))

    # the lattice with one of its species on every site; icet is told which
    # species each site may take
    symbols = [sorted(el.symbol for el in site.species) for site in structure]
    host = Structure(structure.lattice, [allowed[0] for allowed in symbols], structure.frac_coords)
    atoms = AseAtomsAdaptor.get_atoms(host)
    cutoffs = [distances.get(size, 0.0) for size in range(2, max(distances) + 1)]

    try:
        space = ClusterSpace(atoms, cutoffs, symbols)
        primitive = space.primitive_structure
        # icet counts the size in primitive cells of the lattice
        n_primitive = round(len(structure) / len(primitive))
        if repeats is None:
            n_primitive *= n_cells
        else:
            n_primitive *= repeats[0] * repeats[1] * repeats[2]
        concentrations = _icet_concentrations(
            structure, symbols, space.get_sublattices(primitive).active_sublattices, n_primitive)
        logger.info("icet: {} primitive cells, concentrations {}, cutoffs {}".format(
            n_primitive, concentrations, cutoffs))

        common = dict(target_concentrations=concentrations, optimality_weight=wr, tol=tol)
        if repeats is not None:
            found = generate_sqs_from_supercells(space, [atoms.repeat(repeats)],
                                                 n_steps=max_steps, random_seed=seed, **common)
        elif enumerate_all:
            found = generate_sqs_by_enumeration(space, n_primitive,
                                                include_smaller_cells=False, **common)
        else:
            found = generate_sqs(space, n_primitive, include_smaller_cells=False,
                                 n_steps=max_steps, random_seed=seed, **common)
    except InputValidationError:
        raise
    except Exception as e:
        raise InputValidationError(
            "icet stopped with an error: {}".format(_last_line(str(e)))) from e

    objective = _icet_objective(space, concentrations, found, wr, tol)
    return AseAtomsAdaptor.get_structure(found), objective, \
        "enumeration" if enumerate_all else "max_steps"


# --- the entry -------------------------------------------------------------------

def make_sqs(structure, scaling, *, method="mcsqs", clusters=None, search_time=None,
             max_steps=None, seed=None, instances=None, temperature=None, wr=None,
             wn=None, wd=None, tol=None, reduction="LLL", workdir=None):
    """Special quasirandom structure of the disordered ``structure``.

    Args:
        structure: pymatgen Structure with partially occupied sites.
        scaling: number of cells of ``structure`` in the SQS (int; the search
            then goes through the shapes of the supercell), or the repetitions
            along the three axes ([na, nb, nc]).
        method: "mcsqs" (ATAT), "icet" (simulated annealing of icet) or
            "icet-enum" (icet, all the arrangements; for small cells).
        clusters: {number of points: neighbour shell}; DEFAULT_CLUSTERS if None.
        search_time: mcsqs only. Minutes after which the search is stopped and
            the best structure so far is taken. DEFAULT_SEARCH_TIME when
            neither this nor ``max_steps`` is given; no limit when only
            ``max_steps`` is.
        max_steps: Monte Carlo steps after which the search stops (icet:
            3000 for each shape of the supercell if None).
        seed: seed of the random numbers (the clock if None). With mcsqs the
            result is reproducible only together with ``max_steps``.
        instances: mcsqs only. Number of mcsqs processes run side by side; the
            best of their results is taken. 1 if None.
        temperature, wn, wd: mcsqs only; its options -T, -wn and -wd
            (1, 1 and 0.5 if None).
        wr: weight of the range of perfect match in the objective function,
            -wr of mcsqs and optimality_weight of icet (1 if None).
        tol: tolerance for matching the correlations (mcsqs 1e-3, icet 1e-5
            if None).
        reduction: lattice reduction of the result, "LLL", "niggli" or None.
        workdir: mcsqs only. Directory to run mcsqs in and keep its files; a
            temporary directory that is removed afterwards if None.

    The options marked "mcsqs only" are refused with the other methods, as
    are ``max_steps``, ``seed`` and three repetitions with "icet-enum".

    Returns:
        SQSResult
    """
    if method not in METHODS:
        raise InputValidationError(
            "unknown method {!r}: use {}.".format(method, ", ".join(METHODS)))
    _check_structure(structure)
    n_cells, repeats = _check_scaling(scaling)

    wr = 1.0 if wr is None else wr
    if method == "mcsqs":
        distances = cluster_distances(structure, clusters)
        logger.info("cluster cutoffs (angstrom): {}".format(distances))
        sqs, objective, stopped_by = _mcsqs(
            structure, n_cells, repeats, distances,
            search_time=search_time, max_steps=max_steps, seed=seed,
            instances=1 if instances is None else instances,
            temperature=1.0 if temperature is None else temperature,
            wr=wr, wn=1.0 if wn is None else wn, wd=0.5 if wd is None else wd,
            tol=1.0e-3 if tol is None else tol, workdir=workdir)
    else:
        _check_icet_options(method, repeats, {
            "search_time": search_time, "instances": None if instances == 1 else instances,
            "temperature": temperature, "wn": wn, "wd": wd, "workdir": workdir,
            "max_steps": max_steps, "seed": seed})
        distances = cluster_distances(structure, clusters)
        logger.info("cluster cutoffs (angstrom): {}".format(distances))
        sqs, objective, stopped_by = _icet(
            structure, n_cells, repeats, distances,
            enumerate_all=(method == "icet-enum"), max_steps=max_steps, seed=seed,
            wr=wr, tol=1.0e-5 if tol is None else tol)

    if reduction:
        sqs = sqs.get_reduced_structure(reduction_algo=reduction)
    # by electronegativity, and by name where two elements have the same one
    # (Pt and Rh): the atoms of a species then always stand together
    sqs = _tidy(sqs.get_sorted_structure(
        key=lambda site: (site.species.average_electroneg, site.species_string)))
    return SQSResult(sqs, objective, stopped_by, distances, method)


# --- command -------------------------------------------------------------------

def _positive_int(text):
    import argparse
    try:
        value = int(text)
    except ValueError:
        value = 0
    if value < 1:
        raise argparse.ArgumentTypeError(f"{text!r} is not a positive integer")
    return value


def _positive_float(text):
    import argparse
    try:
        value = float(text)
    except ValueError:
        value = 0.0
    if not value > 0.0:
        raise argparse.ArgumentTypeError(f"{text!r} is not a positive number")
    return value


def _scaling_arg(text):
    """"8" as [8]; "2x2x2" (or "2,2,2") as [2, 2, 2]."""
    import argparse
    try:
        values = [int(x) for x in text.replace(",", "x").split("x")]
    except ValueError:
        values = []
    if len(values) not in (1, 3) or min(values) < 1:
        raise argparse.ArgumentTypeError(
            f"{text!r} is neither a positive integer nor three of them as in 2x2x2")
    return values


def _parse_clusters(text):
    """"2:3,3:2,4:1" as {2: 3, 3: 2, 4: 1}."""
    clusters = {}
    try:
        for item in text.split(","):
            size, shell = (int(x) for x in item.split(":"))
            if not 2 <= size <= 6 or shell < 1 or size in clusters:
                raise ValueError(item)
            clusters[size] = shell
    except ValueError:
        raise InputValidationError(
            f"unknown clusters {text!r}: give size:shell pairs separated by "
            "commas, as in 2:3,3:2,4:1 (sizes 2 to 6, shells from 1).") from None
    return clusters


def _run(args):
    from pymatgen.core import Structure

    if not Path(args.structure_file).exists():
        raise InputValidationError(f"structure file not found: {args.structure_file}")
    try:
        structure = Structure.from_file(args.structure_file)
    except Exception as e:
        raise InputValidationError(
            f"cannot read '{args.structure_file}' as a crystal structure: {e}") from e

    clusters = None if args.clusters is None else _parse_clusters(args.clusters)

    if args.use_primitive:
        from cif2x.cif2struct import primitive_structure
        structure = primitive_structure(structure, args.tolerance)

    result = make_sqs(
        structure, args.scaling, method=args.method, clusters=clusters,
        search_time=args.search_time, max_steps=args.max_steps, seed=args.seed,
        instances=args.instances, temperature=args.temperature,
        wr=args.wr, wn=args.wn, wd=args.wd, tol=args.match_tol,
        reduction=None if args.reduction == "none" else args.reduction,
        workdir=args.workdir)

    result.structure.to(filename=args.output, fmt="cif")

    if result.stopped_by == "perfect_match":
        quality = "perfect match"
    elif result.objective is None:
        quality = "objective function not available"
    else:
        # the two programs define it differently: say whose value it is
        quality = "objective function {:.6f}{}".format(
            result.objective, "" if result.method == "mcsqs" else " (icet)")
    print("{}: {} atoms ({}), {}".format(
        args.output, len(result.structure), result.structure.composition.formula, quality))


def main():
    import argparse
    import sys

    parser = argparse.ArgumentParser(
        prog="cif2x-sqs",
        description="make a special quasirandom structure (SQS) of a structure with "
                    "partially occupied sites, with mcsqs of ATAT or with icet")
    parser.add_argument("structure_file",
                        help="structure with partially occupied sites (CIF, or another format pymatgen reads)")
    parser.add_argument("-n", "--scaling", type=_scaling_arg, required=True, metavar="N",
                        help="size of the SQS: the number of cells of the structure (8), "
                             "or the repetitions along a, b and c (2x2x2)")
    parser.add_argument("-o", "--output", default="sqs.cif", metavar="output_cif",
                        help="CIF file the SQS is written to (default: sqs.cif)")
    parser.add_argument("--method", choices=METHODS, default="mcsqs",
                        help="program that searches: mcsqs of ATAT (default), icet "
                             "(simulated annealing), or icet-enum (all arrangements; small cells)")
    parser.add_argument("--clusters", default=None, metavar="SIZE:SHELL,...",
                        help="clusters to match, as the neighbour shell for each number of points "
                             "(default: 2:3,3:2,4:1)")
    parser.add_argument("--search-time", type=_positive_float, default=None, metavar="MIN",
                        help="mcsqs: minutes after which the search is stopped "
                             "(default: 1, or no limit when --max-steps is given)")
    parser.add_argument("--max-steps", type=_positive_int, default=None, metavar="N",
                        help="Monte Carlo steps after which the search is stopped "
                             "(icet: 3000 for each shape of the supercell by default)")
    parser.add_argument("--seed", type=int, default=None, metavar="N",
                        help="seed of the random numbers (default: taken from the clock); "
                             "with mcsqs, the same seed gives the same structure only with --max-steps")
    parser.add_argument("--instances", type=_positive_int, default=None, metavar="N",
                        help="mcsqs: number of processes to run side by side (default: 1)")
    parser.add_argument("--use-primitive", action="store_true",
                        help="reduce the structure to its primitive cell first")
    parser.add_argument("--tolerance", type=_positive_float, default=0.01, metavar="TOL",
                        help="tolerance of --use-primitive (default: 0.01)")
    parser.add_argument("--temperature", type=_positive_float, default=None, metavar="T",
                        help="mcsqs: Monte Carlo temperature, its option -T (default: 1)")
    parser.add_argument("--wr", type=float, default=None,
                        help="weight of the range of perfect match in the objective function: "
                             "-wr of mcsqs, optimality_weight of icet (default: 1)")
    parser.add_argument("--wn", type=float, default=None, help="mcsqs: its option -wn (default: 1)")
    parser.add_argument("--wd", type=float, default=None, help="mcsqs: its option -wd (default: 0.5)")
    parser.add_argument("--match-tol", type=_positive_float, default=None, metavar="TOL",
                        help="tolerance for matching the correlations (default: 0.001 with mcsqs, "
                             "0.00001 with icet)")
    parser.add_argument("--reduction", choices=("LLL", "niggli", "none"), default="LLL",
                        help="lattice reduction applied to the SQS (default: LLL)")
    parser.add_argument("--workdir", default=None, metavar="DIR",
                        help="mcsqs: run it in DIR and keep its files (default: a temporary directory)")
    parser.add_argument("--version", action="version", version="%(prog)s version {}".format(__version__))
    parser.add_argument("-v", "--verbose", action="count", default=0, help="increase output verbosity")
    parser.add_argument("-q", "--quiet", action="count", default=0, help="decrease output verbosity")

    args = parser.parse_args()

    logging.basicConfig(level=logging.WARNING - (args.verbose - args.quiet) * 10)

    try:
        _run(args)
    except InputValidationError as e:
        logger.error(str(e))
        sys.exit(1)
    except OSError as e:
        # a file could not be read or written (permissions, disk full, ...)
        logger.error(f"file error: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
