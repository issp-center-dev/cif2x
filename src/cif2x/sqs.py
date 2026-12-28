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

    Whatever the search returns is checked before it is written: the number
    of atoms, and on every group of equivalent sites the number of atoms of
    each species that the occupancies ask for.
"""

import contextlib
import logging
logger = logging.getLogger("cif2x-sqs")

import operator
import shutil
import subprocess
import tempfile
import time
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

from cif2x import __version__
from cif2x.input_validator import InputValidationError

# pymatgen is imported where it is used, so that `cif2x-sqs -h` returns at once

# mcsqs calls corrdump and getclus when it generates the clusters
ATAT_PROGRAMS = ("mcsqs", "corrdump", "getclus")

# mcsqs of ATAT; simulated annealing of icet; exhaustive enumeration of icet
METHODS = ("mcsqs", "icet", "icet-enum")

# clusters taken into the objective function: {number of points: shell}, the
# shell being counted in steps between nearest neighbours (cluster_distances)
DEFAULT_CLUSTERS = {2: 3, 3: 2, 4: 1}

# minutes; applies to mcsqs when neither search_time nor max_steps is given
DEFAULT_SEARCH_TIME = 1.0

# decimals of the files exchanged with mcsqs (its own default is 6, which
# turns 1/3 into 0.333333)
DECIMALS = 10

# total occupancy of a site may differ from 1 by this much
OCCUPANCY_TOL = 1.0e-3

# a number of atoms of a species may differ from an integer by this much
# (or by OCCUPANCY_TOL for each site, for occupancies that are rounded)
COUNT_TOL = 0.01

# tolerance (angstrom) of the symmetry search and of the primitive cell
SYMPREC = 0.01

# an atom of the result is at most this far (angstrom) from a site of the input
SITE_TOL = 0.05

# mcsqs looks for the file "stopsqs" every so many steps (its option -rt;
# its default of 10000 takes longer than STOP_GRACE for some sixty atoms)
STOP_CHECK_STEPS = 100

# seconds mcsqs is given to stop by itself (file "stopsqs") before it is killed
STOP_GRACE = 10.0

# icet goes through every shape of the supercell and has no time limit of its
# own: above this many primitive cells the user is told so before a search
# without a time limit starts
ICET_LARGE = 32

# steps of the annealing of icet that are timed to see how many fit a time
# limit, and the part of the time they are then given (the rest is margin)
ICET_TRIAL_STEPS = 200
ICET_TIME_SHARE = 0.9

# what icet has no counterpart for, with the option of the command (make_sqs
# takes the same names without the dashes)
_MCSQS_ONLY = {"instances": "--instances", "temperature": "--temperature",
               "wn": "--wn", "wd": "--wd", "workdir": "--workdir"}
# an enumeration that is cut short is no longer the best of all arrangements
_NOT_FOR_ENUMERATION = {"search_time": "--search-time", "max_steps": "--max-steps",
                        "seed": "--seed"}

# how the search ended, as said on the line of the result
_ENDINGS = {"perfect_match": None,
            "max_steps": "stopped by the step limit",
            "search_time": "stopped by the time limit",
            "interrupt": "interrupted",
            "enumeration": "all arrangements compared"}


@dataclass
class SQSResult:
    """The structure found, with what the search says about it.

    ``objective`` is the objective function of the method (lower is better;
    mcsqs and icet define it differently, so the values of the two are not to
    be compared), or None when there is none to report. ``stopped_by`` is
    "perfect_match" (mcsqs: all the correlations asked for match those of the
    random state), "max_steps", "search_time", "interrupt" or "enumeration".
    ``clusters`` holds the cutoff in angstrom for each cluster size.
    """
    structure: object
    objective: object
    stopped_by: str
    clusters: dict
    method: str = "mcsqs"


# --- input ---------------------------------------------------------------------

def _names(species):
    return ", ".join(sorted(str(sp) for sp in species))


def _orbits(structure):
    """Groups of the sites of ``structure`` that are equivalent by symmetry."""
    from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
    try:
        symmetrized = SpacegroupAnalyzer(structure, symprec=SYMPREC).get_symmetrized_structure()
        return [list(group) for group in symmetrized.equivalent_indices]
    except Exception as e:
        # no symmetry found: every site by itself, which only makes the checks stricter
        logger.info("the symmetry of the structure could not be found: {}".format(e))
        return [[idx] for idx in range(len(structure))]


def _check_structure(structure):
    from pymatgen.core import Element, Structure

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

    # partial order: sites that differ in nothing but the occupancies. mcsqs
    # takes them as equivalent and stops; icet takes them as one sublattice.
    kinds = {}
    for site in structure:
        kinds.setdefault(frozenset(site.species), Element.from_Z(len(kinds) + 1))
    host = Structure(structure.lattice, [kinds[frozenset(site.species)] for site in structure],
                     structure.frac_coords)
    for orbit in _orbits(host):
        occupancies = {tuple(sorted((str(sp), round(occ, 6)) for sp, occ in structure[idx].species.items()))
                       for idx in orbit}
        if len(occupancies) > 1:
            raise InputValidationError(
                "the sites shared by {} are equivalent apart from their occupancies, "
                "which differ; such a partially ordered structure is not "
                "supported.".format(_names(structure[orbit[0]].species)))

    if "magmom" in structure.site_properties:
        logger.warning("the magnetic moments of the structure are not carried "
                       "over to the special quasirandom structure.")


def _check_scaling(scaling):
    """(number of cells, None) or (None, [na, nb, nc])."""
    try:
        values = [operator.index(scaling)]
    except TypeError:
        try:
            values = [operator.index(x) for x in scaling]
        except TypeError:
            values = []
    if len(values) not in (1, 3) or min(values) < 1:
        raise InputValidationError(
            f"unknown scaling {scaling!r}: give the number of cells (one "
            "positive integer) or the repetitions along a, b and c (three).")
    return (values[0], None) if len(values) == 1 else (None, values)


def _check_clusters(clusters):
    clusters = dict(DEFAULT_CLUSTERS if clusters is None else clusters)
    if 2 not in clusters:
        raise InputValidationError(
            "the clusters ({}) do not include the pairs: add an entry 2:SHELL. "
            "Without the pairs an ordered arrangement passes for a "
            "match.".format(", ".join(f"{size}:{shell}" for size, shell in sorted(clusters.items()))))
    return clusters


def _check_programs():
    missing = [name for name in ATAT_PROGRAMS if shutil.which(name) is None]
    if missing:
        raise InputValidationError(
            "{} not found: the programs of ATAT (mcsqs, corrdump and getclus) "
            "must be in PATH.".format(", ".join(missing)))


def _fit_occupancies(structure, n_cells):
    """The numbers of atoms the occupancies ask for in ``n_cells`` cells.

    Returns the structure with its occupancies set to those numbers exactly
    (0.333 becomes 1/3 where three sites share one atom), and for each group
    of equivalent sites (its site indices, {species: number of atoms}).
    """
    from pymatgen.core import Structure

    species = [None] * len(structure)
    targets = []
    for orbit in _orbits(structure):
        composition = structure[orbit[0]].species
        n_sites = len(orbit) * n_cells
        counts = {}
        for sp, occupancy in sorted(composition.items(), key=lambda item: str(item[0])):
            count = occupancy / composition.num_atoms * n_sites
            if abs(count - round(count)) > max(COUNT_TOL, OCCUPANCY_TOL * n_sites):
                raise InputValidationError(
                    f"the composition does not fit a cell of this size: {sp} would "
                    f"take {count:g} of the {n_sites} sites it shares; change the size "
                    "(or write the occupancies with more digits, if they are rounded).")
            counts[sp] = round(count)
        if sum(counts.values()) != n_sites:
            raise InputValidationError(
                "the composition does not fit a cell of this size: the occupancies of "
                f"{_names(composition)} do not add up to the {n_sites} sites they share; "
                "write the occupancies with more digits.")
        targets.append((orbit, {str(sp): n for sp, n in counts.items() if n > 0}))
        for idx in orbit:
            species[idx] = {sp: n / n_sites for sp, n in counts.items() if n > 0}
    return Structure(structure.lattice, species, structure.frac_coords), targets


def _check_result(structure, targets, result, n_cells):
    """Refuse a result that is not what the occupancies of ``structure`` ask for."""
    import numpy as np

    if len(result) != len(structure) * n_cells:
        raise InputValidationError(
            f"the structure found has {len(result)} atoms instead of "
            f"{len(structure) * n_cells}; it is not written.")
    # the site of the input each atom sits on
    owner = []
    for frac in structure.lattice.get_fractional_coords(result.cart_coords):
        delta = (frac - structure.frac_coords + 0.5) % 1.0 - 0.5
        distance = np.linalg.norm(delta @ structure.lattice.matrix, axis=1)
        owner.append(int(np.argmin(distance)))
        if distance[owner[-1]] > SITE_TOL:
            raise InputValidationError(
                "the structure found has an atom that is not on a site of the "
                "structure given; it is not written.")
    for orbit, counts in targets:
        found = Counter(str(site.specie) for site, idx in zip(result, owner) if idx in orbit)
        if dict(found) != counts:
            def listed(numbers):
                return " ".join(f"{sp}{n}" for sp, n in sorted(numbers.items()))
            raise InputValidationError(
                "the structure found does not keep the occupancies: the sites shared "
                f"by {_names(counts)} hold {listed(found)} instead of {listed(counts)}; "
                "it is not written.")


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
    reach = {}
    try:
        for size, shell in shells.items():
            longest = 0.0
            for idx, site in enumerate(disordered):
                for entry in finder.get_nn_shell_info(disordered, idx, shell):
                    d = site.distance(disordered[entry["site_index"]], jimage=entry["image"])
                    longest = max(longest, d)
            reach[size] = float(longest)
    except ValueError:
        # no neighbour at all within the cutoff of pymatgen: some versions
        # fail here (min() of nothing), others return no neighbours
        reach = {size: 0.0 for size in shells}
    if max(reach.values(), default=0.0) <= 0.0:
        raise InputValidationError(
            "no partially occupied site has another one within {:g} angstrom, so "
            "that there are no clusters to match.".format(getattr(finder, "cutoff", 10.0)))
    # a small margin, to include the shell
    return {size: longest + 0.01 for size, longest in reach.items()}


def _report_missing(sizes_found, distances, clusters, explicit):
    """Say which entries of the clusters have no effect on this lattice."""
    for size in sorted(set(clusters) - set(sizes_found)):
        text = ("no cluster of {} points lies within {:.3f} angstrom: the entry {}:{} "
                "of the clusters has no effect.".format(size, distances[size], size, clusters[size]))
        if explicit:
            logger.warning(text)
        else:
            logger.info(text)       # the default set: nothing the user asked for


def _tidy(structure):
    """``structure`` with the coordinates inside the cell, free of the noise
    of the conversion (0.9999999999 becomes 0, not 1)."""
    import numpy as np
    from pymatgen.core import Structure

    coords = np.mod(np.round(structure.frac_coords, DECIMALS - 2), 1.0) + 0.0
    return Structure(structure.lattice, structure.species, coords)


def _reason(text):
    """The end of the output of a program, where it says why it stopped.

    The last line alone is often "Aborting."; the reason stands above it.
    """
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    return " ".join(lines[-5:]) if lines else "(no output)"


def _read_objective(path):
    """Objective function in a bestcorr file; None for a perfect match."""
    lines = [line for line in path.read_text().splitlines() if line.strip()]
    value = lines[-1].split("=")[-1].strip()
    return None if value == "Perfect_match" else float(value)


# --- running mcsqs -------------------------------------------------------------

def _generate_clusters(workdir, distances):
    """Have mcsqs write clusters.out; the cluster sizes it holds."""
    args = [f"-{size}={dist:.6f}" for size, dist in sorted(distances.items())]
    proc = subprocess.run(["mcsqs", *args], cwd=workdir, text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    (workdir / "clusters.log").write_text(proc.stdout)
    clusters = workdir / "clusters.out"
    # mcsqs exits with status 0 also when it could not write the clusters
    if proc.returncode != 0 or not clusters.exists() or not clusters.read_text().strip():
        raise InputValidationError(
            "mcsqs could not generate the clusters: {}".format(_reason(proc.stdout)))
    # blocks of: multiplicity, diameter, number of points, then the points
    sizes = set()
    for block in clusters.read_text().split("\n\n"):
        lines = block.split()
        if len(lines) >= 3:
            sizes.add(int(lines[2]))
    return sizes


def _stop(procs, workdir):
    """Ask the running instances to stop (each removes "stopsqs" as it does),
    and kill what is still running after STOP_GRACE. Returns what was killed."""
    stopfile = workdir / "stopsqs"
    end = time.monotonic() + STOP_GRACE
    while any(p.poll() is None for p in procs) and time.monotonic() < end:
        stopfile.touch()
        time.sleep(0.1)
    killed = []
    for p in procs:
        if p.poll() is None:
            p.kill()
            p.wait()
            killed.append(p)
    stopfile.unlink(missing_ok=True)
    return killed


def _instance_result(workdir, idx):
    """(objective or None for a perfect match, text of the structure) of
    instance ``idx``, or None when it has written no complete result."""
    best, corr = workdir / f"bestsqs{idx}.out", workdir / f"bestcorr{idx}.out"
    try:
        return _read_objective(corr), best.read_text()
    except (OSError, ValueError, IndexError):
        return None


def _search(workdir, args, instances, seed, search_time):
    """Run the instances of mcsqs; what ended the search ("max_steps",
    "search_time", "interrupt" or "perfect_match")."""
    ended_by = "max_steps"
    with contextlib.ExitStack() as stack:
        procs, killed = [], []
        try:
            for idx in range(1, instances + 1):
                # -ip names the files of the instance (bestsqs1.out, ...)
                cmd = ["mcsqs", *args, f"-ip={idx}"]
                if seed is not None:
                    # one seed for each instance: with the same one they all
                    # walk the same path. Never 0, which mcsqs takes as "use
                    # the clock".
                    cmd.append(f"-sd={seed + idx}")
                log = stack.enter_context(open(workdir / f"search{idx}.log", "w"))
                procs.append(subprocess.Popen(cmd, cwd=workdir, stdout=log,
                                              stderr=subprocess.STDOUT))

            deadline = None if search_time is None else time.monotonic() + search_time * 60.0
            checked = set()
            while any(p.poll() is None for p in procs):
                for idx, p in enumerate(procs, start=1):
                    if p.poll() == 0 and idx not in checked:
                        checked.add(idx)
                        result = _instance_result(workdir, idx)
                        if result is not None and result[0] is None:
                            ended_by = "perfect_match"      # nothing better to wait for
                if ended_by == "perfect_match":
                    break
                if deadline is not None and time.monotonic() >= deadline:
                    ended_by = "search_time"
                    break
                time.sleep(0.05)
        except KeyboardInterrupt:
            # take what has been found so far, as at the time limit
            ended_by = "interrupt"
        finally:
            # also on an error or a signal: no instance is left running
            killed = _stop(procs, workdir)

    for idx, p in enumerate(procs, start=1):
        if p.returncode > 0:
            raise InputValidationError(
                "mcsqs stopped with an error: {}".format(
                    _reason((workdir / f"search{idx}.log").read_text())))
        if p.returncode < 0 and p not in killed:
            raise InputValidationError(
                f"mcsqs stopped with an error: it was ended by signal {-p.returncode}.")
    return ended_by


def _mcsqs(structure, n_cells, repeats, distances, clusters, explicit, *, search_time,
           max_steps, seed, instances, temperature, wr, wn, wd, tol, workdir):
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
        # mcsqs builds the supercells from the cell it is given: a cell that
        # is not primitive (a conventional cell) would leave out most shapes.
        # The number of atoms stays the one of n_cells cells of the structure.
        cell = structure.get_primitive_structure(tolerance=SYMPREC)
        if len(cell) < len(structure):
            logger.info("mcsqs is given the primitive cell ({} of {} sites)".format(
                len(cell), len(structure)))
        args.append(f"-n={n_cells * len(structure)}")
    else:
        # the supercell is fixed: mcsqs reads it (the identity) from sqscell.out
        cell = structure.copy()
        cell.make_supercell(repeats)
        args += ["-rc", f"-n={len(cell)}"]
    args += [f"-T={temperature}", f"-wr={wr}", f"-wn={wn}", f"-wd={wd}", f"-tol={tol}",
             f"-sig={DECIMALS}", f"-rt={STOP_CHECK_STEPS}"]
    if max_steps is not None:
        args.append(f"-ms={max_steps}")

    with _work_directory(workdir) as wd_path:
        (wd_path / "rndstr.in").write_text(rndstr(cell))
        if repeats is not None:
            (wd_path / "sqscell.out").write_text("1\n1 0 0\n0 1 0\n0 0 1\n")

        _report_missing(_generate_clusters(wd_path, distances), distances, clusters, explicit)
        logger.info("mcsqs {} (instances: {}, seed: {})".format(" ".join(args), instances, seed))
        ended_by = _search(wd_path, args, instances, seed, search_time)

        # the best of the instances; "mcsqs -best" would rank a perfect match
        # (no number) below every other result
        results = [(*r, idx) for idx in range(1, instances + 1)
                   if (r := _instance_result(wd_path, idx)) is not None]
        if not results:
            if ended_by == "search_time":
                raise InputValidationError(
                    f"mcsqs found no structure within the search time of "
                    f"{search_time:g} min; give a longer search time.")
            raise InputValidationError(
                "mcsqs wrote no structure: {}".format(
                    _reason((wd_path / "search1.log").read_text())))
        objective, text, chosen = min(results, key=lambda r: (r[0] is not None, r[0] or 0.0))
        # under the names mcsqs gives the result of a single run
        (wd_path / "bestsqs.out").write_text(text)
        shutil.copyfile(wd_path / f"bestcorr{chosen}.out", wd_path / "bestcorr.out")
        sqs = Mcsqs.structure_from_str(text)

    if objective is None:
        ended_by = "perfect_match"
    elif ended_by == "search_time":
        logger.warning(f"the search was stopped by the time limit of {search_time:g} min; "
                       "a longer search may give a better structure.")
    elif ended_by == "interrupt":
        logger.warning("the search was interrupted; the best structure found so far is taken.")
    return sqs, objective, ended_by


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


def _icet_concentrations(structure, symbols, sublattices):
    """Occupation of each sublattice of icet: {"A": {"Pt": 0.5, "Rh": 0.5}}.

    icet makes one sublattice of all the sites that may take the same
    species, and takes one composition for it.
    """
    concentrations = {}
    for sub in sublattices:
        species = sorted(sub.chemical_symbols)
        sites = [site for site, allowed in zip(structure, symbols) if allowed == species]
        if len({tuple(round(float(site.species[el]), 8) for el in species) for site in sites}) != 1:
            raise InputValidationError(
                "the sites shared by {} have different occupancies, which icet "
                "cannot express (it takes them as one sublattice); use the "
                "method mcsqs.".format(", ".join(species)))
        # the values as they are (n/N): the enumeration of icet compares exactly
        concentrations[sub.symbol] = {el: float(sites[0].species[el]) for el in species}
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


def _icet_shapes(primitive, n_primitive, deadline):
    """The supercells of ``n_primitive`` primitive cells, and whether the list
    is complete. icet finds them one by one, slowly for a large size: after
    ``deadline`` the search goes on with those found so far."""
    from icet.tools import enumerate_supercells

    supercells = []
    for supercell in enumerate_supercells(primitive, [n_primitive]):
        supercell.set_pbc(True)
        supercells.append(supercell)
        if deadline is not None and time.monotonic() > deadline:
            return supercells, False
    return supercells, True


def _icet_anneal(space, supercells, concentrations, *, max_steps, seed, wr, tol,
                 search_time, deadline):
    """Simulated annealing of icet in ``supercells``: (structure, what ended it).

    The annealing is put together here from the parts of icet, as its
    generate_sqs_from_supercells does, so that the structure found so far can
    be taken when the run is interrupted, and the number of steps be set to
    what the time limit allows.
    """
    from icet.tools.structure_generation import (
        generate_sqs_from_supercells, occupy_structure_randomly)
    from mchammer.calculators import TargetVectorCalculator
    from mchammer.ensembles import TargetClusterVectorAnnealing

    # icet takes the number of steps for all the shapes together; its default
    # is 3000 for each
    steps = (3000 if max_steps is None else max_steps) * len(supercells)
    try:
        # the cluster vector of the random state: a function icet keeps private
        from icet.tools.structure_generation import _get_sqs_cluster_vector
        target = _get_sqs_cluster_vector(space, concentrations)
    except Exception as e:
        logger.info("the parts of icet could not be put together: {}".format(e))
        if deadline is not None:
            logger.warning("the time limit cannot be applied with this version of icet; "
                           f"the search runs for its {steps} steps.")
        found = generate_sqs_from_supercells(
            space, supercells, target_concentrations=concentrations, n_steps=steps,
            random_seed=seed, optimality_weight=wr, tol=tol)
        return found, "max_steps"

    cells, calculators = [], []
    for supercell in supercells:
        cell = supercell.copy()
        occupy_structure_randomly(cell, space, concentrations, seed)
        cells.append(cell)
        calculators.append(TargetVectorCalculator(cell, space, target,
                                                  optimality_weight=wr, optimality_tol=tol))
    ensemble = TargetClusterVectorAnnealing(structure=cells, calculators=calculators,
                                            random_seed=seed)
    ended_by = "max_steps"
    try:
        if deadline is not None:
            # time a short annealing, then give the rest of the time to one
            # that runs its whole cooling schedule in the steps that fit
            trial = min(steps, ICET_TRIAL_STEPS)
            start = time.monotonic()
            ensemble.generate_structure(number_of_trial_steps=trial)
            per_step = max(time.monotonic() - start, 1.0e-6) / trial
            fitting = int((deadline - time.monotonic()) * ICET_TIME_SHARE / per_step)
            if fitting < steps:
                ended_by = "search_time"
                logger.warning(
                    f"the time limit of {search_time:g} min allows {max(fitting, 0)} of the "
                    f"{steps} steps of the annealing; a longer search may give a better "
                    "structure, and the result is not reproduced by the seed.")
                steps = fitting
        if steps > 0:
            ensemble.generate_structure(number_of_trial_steps=steps)
    except KeyboardInterrupt:
        # take what has been found so far, as with mcsqs
        ended_by = "interrupt"
        logger.warning("the search was interrupted; the best structure found so far is taken.")
    return ensemble.best_structure, ended_by


def _icet(structure, n_cells, repeats, distances, clusters, explicit, *, enumerate_all,
          max_steps, seed, wr, tol, search_time):
    """SQS by icet: (structure, objective or None, what ended the search)."""
    try:
        from icet import ClusterSpace
        from icet.tools.structure_generation import generate_sqs_by_enumeration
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
    # icet fixes the number of atoms of a species, not where they sit: a
    # species shared by two kinds of sites would be moved between them (its
    # annealing refuses this, its enumeration does not)
    mixed = sorted({tuple(s) for s in symbols if len(s) > 1})
    for i, first in enumerate(mixed):
        for second in mixed[i + 1:]:
            if set(first) & set(second):
                raise InputValidationError(
                    "{} is on two kinds of partially occupied sites ({} and {}), which "
                    "icet cannot express; use the method mcsqs.".format(
                        ", ".join(sorted(set(first) & set(second))),
                        "/".join(first), "/".join(second)))

    host = Structure(structure.lattice, [allowed[0] for allowed in symbols], structure.frac_coords)
    atoms = AseAtomsAdaptor.get_atoms(host)
    # the time limit covers finding the shapes as well as the annealing
    start = time.monotonic()
    deadline = None if search_time is None else start + search_time * 60.0
    ended_by = "enumeration"
    cutoffs = [distances.get(size, 0.0) for size in range(2, max(distances) + 1)]

    try:
        space = ClusterSpace(atoms, cutoffs, symbols)
        primitive = space.primitive_structure
        concentrations = _icet_concentrations(
            structure, symbols, space.get_sublattices(primitive).active_sublattices)
        _report_missing({orbit["order"] for orbit in space.as_list}, distances, clusters, explicit)

        common = dict(target_concentrations=concentrations, optimality_weight=wr, tol=tol)
        if enumerate_all:
            # icet counts the size in primitive cells of the lattice
            n_primitive = n_cells * round(len(structure) / len(primitive))
            logger.info("icet: enumeration in {} primitive cells, concentrations {}".format(
                n_primitive, concentrations))
            found = generate_sqs_by_enumeration(space, n_primitive,
                                                include_smaller_cells=False, **common)
        else:
            if repeats is not None:
                supercells = [atoms.repeat(repeats)]
            else:
                n_primitive = n_cells * round(len(structure) / len(primitive))
                if n_primitive > ICET_LARGE and deadline is None:
                    logger.warning(
                        f"icet goes through all the supercell shapes of {n_primitive} primitive "
                        "cells and has no time limit unless --search-time is given; this can "
                        "take very long. A fixed shape (-n NAxNBxNC) or the method mcsqs is "
                        "quicker.")
                # at most half of the time for finding the shapes
                supercells, complete = _icet_shapes(
                    primitive, n_primitive, None if deadline is None else (start + deadline) / 2.0)
                if not complete:
                    logger.warning(
                        f"finding the supercell shapes was stopped at half of the time limit: "
                        f"the search is done in the {len(supercells)} shapes found so far, "
                        "which need not be all of them.")
            logger.info("icet: annealing in {} supercell shape(s), concentrations {}".format(
                len(supercells), concentrations))
            found, ended_by = _icet_anneal(
                space, supercells, concentrations, max_steps=max_steps, seed=seed,
                wr=wr, tol=tol, search_time=search_time, deadline=deadline)
    except InputValidationError:
        raise
    except Exception as e:
        raise InputValidationError(
            "icet stopped with an error: {}".format(_reason(str(e)))) from e

    objective = _icet_objective(space, concentrations, found, wr, tol)
    return AseAtomsAdaptor.get_structure(found), objective, ended_by


# --- the entry -------------------------------------------------------------------

def make_sqs(structure, scaling, *, method="mcsqs", clusters=None, search_time=None,
             max_steps=None, seed=None, instances=None, temperature=None, wr=None,
             wn=None, wd=None, tol=None, reduction="auto", workdir=None):
    """Special quasirandom structure of the disordered ``structure``.

    Args:
        structure: pymatgen Structure with partially occupied sites.
        scaling: number of cells of ``structure`` in the SQS (int; the search
            then goes through the shapes of the supercell, which are those of
            the primitive cell also when ``structure`` is not primitive), or
            the repetitions along the three axes ([na, nb, nc]).
        method: "mcsqs" (ATAT), "icet" (simulated annealing of icet) or
            "icet-enum" (icet, all the arrangements; for small cells).
        clusters: {number of points: neighbour shell}; DEFAULT_CLUSTERS if
            None. The pairs (2) must be among them.
        search_time: minutes for the search. mcsqs is stopped after them and
            the best structure so far is taken; DEFAULT_SEARCH_TIME when
            neither this nor ``max_steps`` is given, no limit when only
            ``max_steps`` is. With "icet" there is no limit unless this is
            given; the annealing then gets the number of steps that fit, and
            finding the supercell shapes at most half of the time.
        max_steps: Monte Carlo steps after which the search stops; with icet,
            for each shape of the supercell (3000 if None).
        seed: seed of the random numbers, 0 or more (the clock if None). With
            mcsqs the result is reproducible only together with ``max_steps``.
        instances: mcsqs only. Number of mcsqs processes run side by side; the
            best of their results is taken. 1 if None.
        temperature, wn, wd: mcsqs only; its options -T, -wn and -wd
            (1, 1 and 0.5 if None).
        wr: weight of the range of perfect match in the objective function,
            -wr of mcsqs and optimality_weight of icet (1 if None).
        tol: tolerance for matching the correlations (mcsqs 1e-3, icet 1e-5
            if None).
        reduction: lattice reduction of the result: "LLL", "niggli", None, or
            "auto" (LLL, but none for three repetitions, whose axes are kept).
        workdir: mcsqs only. Directory to run mcsqs in and keep its files; a
            temporary directory that is removed afterwards if None.

    The options marked "mcsqs only" are refused with the other methods, as
    are ``search_time``, ``max_steps``, ``seed`` and three repetitions with
    "icet-enum".

    Returns:
        SQSResult
    """
    if method not in METHODS:
        raise InputValidationError(
            "unknown method {!r}: use {}.".format(method, ", ".join(METHODS)))
    if reduction not in ("auto", "LLL", "niggli", None):
        raise InputValidationError(
            "unknown reduction {!r}: use LLL, niggli or None.".format(reduction))
    if seed is not None and seed < 0:
        raise InputValidationError(f"unknown seed {seed}: give 0 or a positive integer.")
    if instances is not None and instances < 1:
        raise InputValidationError(f"unknown instances {instances}: give 1 or more.")

    _check_structure(structure)
    n_cells, repeats = _check_scaling(scaling)
    explicit = clusters is not None
    clusters = _check_clusters(clusters)
    if method != "mcsqs":
        _check_icet_options(method, repeats, {
            "search_time": search_time, "instances": None if instances == 1 else instances,
            "temperature": temperature, "wn": wn, "wd": wd, "workdir": workdir,
            "max_steps": max_steps, "seed": seed})

    total_cells = n_cells if repeats is None else repeats[0] * repeats[1] * repeats[2]
    fitted, targets = _fit_occupancies(structure, total_cells)
    distances = cluster_distances(fitted, clusters)
    logger.info("cluster cutoffs (angstrom): {}".format(
        {size: round(dist, 3) for size, dist in distances.items()}))

    wr = 1.0 if wr is None else wr
    if method == "mcsqs":
        sqs, objective, stopped_by = _mcsqs(
            fitted, n_cells, repeats, distances, clusters, explicit,
            search_time=search_time, max_steps=max_steps, seed=seed,
            instances=1 if instances is None else instances,
            temperature=1.0 if temperature is None else temperature,
            wr=wr, wn=1.0 if wn is None else wn, wd=0.5 if wd is None else wd,
            tol=1.0e-3 if tol is None else tol, workdir=workdir)
    else:
        sqs, objective, stopped_by = _icet(
            fitted, n_cells, repeats, distances, clusters, explicit,
            enumerate_all=(method == "icet-enum"), max_steps=max_steps, seed=seed,
            wr=wr, tol=1.0e-5 if tol is None else tol, search_time=search_time)

    if reduction == "auto":
        # three repetitions fix the cell: its axes are kept
        reduction = "LLL" if repeats is None else None
    if reduction:
        sqs = sqs.get_reduced_structure(reduction_algo=reduction)
    # by electronegativity, and by name where two elements have the same one
    # (Pt and Rh): the atoms of a species then always stand together
    sqs = _tidy(sqs.get_sorted_structure(
        key=lambda site: (site.species.average_electroneg, site.species_string)))
    _check_result(structure, targets, sqs, total_cells)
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


def _seed_arg(text):
    import argparse
    try:
        value = int(text)
    except ValueError:
        value = -1
    if value < 0:
        raise argparse.ArgumentTypeError(f"{text!r} is not an integer of 0 or more")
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


def _check_output(output, structure_file):
    """Faults of the output file, found before the search rather than after it."""
    import os

    target = Path(output).resolve()
    if target == Path(structure_file).resolve():
        raise InputValidationError(
            f"the output file '{output}' is the structure file itself; give "
            "another name by -o.")
    if not target.parent.is_dir() or not os.access(target.parent, os.W_OK) or target.is_dir():
        raise InputValidationError(
            f"the output file '{output}' cannot be written: check its directory.")


def _run(args):
    from pymatgen.core import Structure

    if not Path(args.structure_file).exists():
        raise InputValidationError(f"structure file not found: {args.structure_file}")
    try:
        structure = Structure.from_file(args.structure_file)
    except Exception as e:
        raise InputValidationError(
            f"cannot read '{args.structure_file}' as a crystal structure: {e}") from e
    _check_output(args.output, args.structure_file)

    clusters = None if args.clusters is None else _parse_clusters(args.clusters)

    if args.tolerance is not None and not args.use_primitive:
        raise InputValidationError("--tolerance cannot be used without --use-primitive.")
    if args.use_primitive:
        from cif2x.cif2struct import primitive_structure
        structure = primitive_structure(
            structure, SYMPREC if args.tolerance is None else args.tolerance)

    result = make_sqs(
        structure, args.scaling, method=args.method, clusters=clusters,
        search_time=args.search_time, max_steps=args.max_steps, seed=args.seed,
        instances=args.instances, temperature=args.temperature,
        wr=args.wr, wn=args.wn, wd=args.wd, tol=args.match_tol,
        reduction={None: "auto", "none": None}.get(args.reduction, args.reduction),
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
    ending = _ENDINGS[result.stopped_by]
    print("{}: {} atoms ({}), {}{}".format(
        args.output, len(result.structure), result.structure.composition.formula, quality,
        "" if ending is None else ", " + ending))


def main():
    import argparse
    import signal
    import sys

    parser = argparse.ArgumentParser(
        prog="cif2x-sqs",
        description="make a special quasirandom structure (SQS) of a structure with "
                    "partially occupied sites, with mcsqs of ATAT or with icet")
    parser.add_argument("structure_file",
                        help="structure with partially occupied sites (CIF, or another format pymatgen reads)")
    parser.add_argument("-n", "--scaling", type=_scaling_arg, required=True, metavar="N|NAxNBxNC",
                        help="size of the SQS: the number of cells of the structure (8), "
                             "or the repetitions along a, b and c (2x2x2)")
    parser.add_argument("-o", "--output", default="sqs.cif", metavar="output_cif",
                        help="CIF file the SQS is written to; a file of that name is replaced "
                             "(default: sqs.cif)")
    parser.add_argument("--method", choices=METHODS, default="mcsqs",
                        help="program that searches: mcsqs of ATAT (default), icet "
                             "(simulated annealing), or icet-enum (all arrangements; small cells)")
    parser.add_argument("--clusters", default=None, metavar="SIZE:SHELL,...",
                        help="clusters to match: for each number of points, how far they reach, "
                             "in steps between nearest neighbours; replaces the default set, "
                             "and the pairs (2:...) must be given (default: 2:3,3:2,4:1)")
    parser.add_argument("--search-time", type=_positive_float, default=None, metavar="MIN",
                        help="minutes after which the search is stopped (default with mcsqs: 1, "
                             "or no limit when --max-steps is given; with icet: no limit)")
    parser.add_argument("--max-steps", type=_positive_int, default=None, metavar="N",
                        help="Monte Carlo steps after which the search is stopped; with icet, "
                             "the steps for each shape of the supercell (default: 3000)")
    parser.add_argument("--seed", type=_seed_arg, default=None, metavar="N",
                        help="seed of the random numbers, 0 or more (default: taken from the clock); "
                             "with mcsqs, the same seed gives the same structure only with --max-steps")
    parser.add_argument("--instances", type=_positive_int, default=None, metavar="N",
                        help="mcsqs: number of processes to run side by side (default: 1)")
    parser.add_argument("--use-primitive", action="store_true",
                        help="reduce the structure to its primitive cell first; -n then counts primitive cells")
    parser.add_argument("--tolerance", type=_positive_float, default=None, metavar="TOL",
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
    parser.add_argument("--reduction", choices=("LLL", "niggli", "none"), default=None,
                        help="lattice reduction applied to the SQS (default: LLL; none with -n NAxNBxNC)")
    parser.add_argument("--workdir", default=None, metavar="DIR",
                        help="mcsqs: run it in DIR and keep its files (default: a temporary directory)")
    parser.add_argument("--version", action="version", version="%(prog)s version {}".format(__version__))
    parser.add_argument("-v", "--verbose", action="count", default=0, help="increase output verbosity")
    parser.add_argument("-q", "--quiet", action="count", default=0, help="decrease output verbosity")

    args = parser.parse_args()

    logging.basicConfig(level=logging.WARNING - (args.verbose - args.quiet) * 10)

    def terminate(signum, frame):
        # leave through the finally blocks: mcsqs is stopped, the temporary
        # directory removed
        raise SystemExit(128 + signum)

    previous = signal.signal(signal.SIGTERM, terminate)

    try:
        _run(args)
    except InputValidationError as e:
        logger.error(str(e))
        sys.exit(1)
    except OSError as e:
        # a file could not be read or written (permissions, disk full, ...)
        logger.error(f"file error: {e}")
        sys.exit(1)
    except KeyboardInterrupt:
        logger.error("the run was interrupted; no structure is written.")
        sys.exit(130)
    finally:
        signal.signal(signal.SIGTERM, previous)


if __name__ == "__main__":
    main()
