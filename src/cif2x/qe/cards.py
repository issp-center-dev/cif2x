import numpy as np
from pymatgen.core.periodic_table import Element
from pymatgen.io.vasp.inputs import Kpoints

from cif2x.input_validator import InputValidationError

import logging
logger = logging.getLogger(__name__)

def _as_integer(value):
    """``value`` as an int, or None when it is not a whole number.

    Accepts what YAML and a template can deliver for a count: an int, a float
    without a fractional part, or a string holding an integer.
    """
    if isinstance(value, bool):
        return None
    if isinstance(value, (int, np.integer)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        return int(value) if float(value).is_integer() else None
    if isinstance(value, str):
        try:
            return int(value.strip())
        except ValueError:
            return None
    return None


def generate_cell_parameters(qe, params):
    if qe.struct.use_ibrav:
        data = None
    else:
        data = qe.struct.structure.lattice.matrix
    return {
        'key': 'CELL_PARAMETERS',
        'option': 'angstrom',
        'data': data,
    }

def generate_atomic_species(qe, params):
    data = []

    if qe.pp_list is not None:
        for aname, ename in zip(qe.struct.atom_names, qe.struct.elem_names):
            ppfile = qe._pp_filename(ename)
            data += [[aname, Element(ename).atomic_mass, ppfile]]
    else:
        raise InputValidationError(
            "ATOMIC_SPECIES: optional.pp_file (the element-to-pseudopotential "
            "index) is required but not specified or not found.")
    return {
        'key': 'ATOMIC_SPECIES',
        'option': None,
        'data': data
    }

def generate_atomic_positions(qe, params):
    data = []
    option = params.get("option", "crystal")

    ign = None
    if "ignore_species" in params:
        ign = params["ignore_species"]
        if np.isscalar(ign):
            ign = [ign]

    for atom, coords in zip(qe.struct.atoms, qe.struct.structure.frac_coords):
        idx = qe.struct.atom_types.index(atom)
        atom_name = qe.struct.atom_names[idx]
        if ign is not None:
            data += [[atom_name, *coords, *([0,0,0] if atom_name in ign else []) ]]
        else:
            data += [[atom_name, *coords]]

    return {
        'key': 'ATOMIC_POSITIONS',
        'option': option,
        'data': data
    }

def generate_k_points(qe, params):

    def _get_kmesh(kresolution):
        # n_i = ceil(|b_i| / kresolution) with |b_i| the reciprocal lattice
        # vector lengths (2*pi included), so the k-point spacing along every
        # reciprocal axis is at most kresolution (1/angstrom). For orthogonal
        # cells this equals ceil(2*pi / (kresolution * a_i)).
        recip = qe.struct.structure.lattice.reciprocal_lattice.abc
        kmesh = [int(np.ceil(b / kresolution)) for b in recip]
        return kmesh

    def _get_kmesh_by_vol(vol_density):
        # kpts[0] is a tuple; return a list so it can be joined with kshifts
        kpts = Kpoints.automatic_density_by_vol(qe.struct.structure, vol_density, force_gamma=True).kpts[0]
        return [int(k) for k in kpts]

    option = params.get("option", "automatic")
    mode = getattr(qe, "mode", None)
    band_options = ("crystal_b", "tpiba_b")

    # A bands calculation must use a band-path option; reject a silent uniform
    # mesh (wrong physics) instead of generating one.
    if mode == "bands" and option not in band_options:
        raise InputValidationError(
            "mode 'bands' requires a band-path K_POINTS option such as "
            "'crystal_b' (got option '{}'). Set 'option: crystal_b' in the "
            "K_POINTS content block.".format(option)
        )

    data = []

    if option in band_options:
        # honour a hand-written block verbatim (manual escape hatch)
        if params.get("data"):
            return {'key': 'K_POINTS', 'option': option, 'data': params["data"]}
        if option == "tpiba_b":
            raise InputValidationError(
                "K_POINTS option 'tpiba_b' is not generated automatically; "
                "supply explicit data or use 'crystal_b'."
            )
        data = _generate_band_path(qe, params)
    elif option == "gamma":
        pass
    elif option in ["automatic", "crystal"]:
        # kgrid: [n1,n2,n3]
        # kgrid: n or [n] -> [n,n,n]
        # kgrid: [n1,n2]  -> [n1,n2,1]
        if "grid" in params:
            given = params["grid"]
            if isinstance(given, list):
                kgrid = [_as_integer(n) for n in given]
            else:
                kgrid = [_as_integer(given)]
            if len(kgrid) == 0 or any(n is None or n < 1 for n in kgrid):
                raise InputValidationError(
                    "K_POINTS: invalid grid {!r}; give three positive integers "
                    "such as [8, 8, 8], or one for all directions.".format(given))
            if len(kgrid) == 1:
                kgrid = kgrid * 3
            elif len(kgrid) == 2:
                kgrid = kgrid + [1]
            else:
                kgrid = kgrid[0:3]
        else:
            vol_density = params.get("vol_density", 0)
            try:
                vol_density = float(vol_density)
            except (TypeError, ValueError):
                raise InputValidationError(
                    "K_POINTS: vol_density must be a number (k-points per "
                    "reciprocal volume), got {!r}.".format(params.get("vol_density"))) from None
            if vol_density > 0:
                kgrid = _get_kmesh_by_vol(vol_density)
            else:
                kres = params.get("k_resolution", 0.15)
                try:
                    kres = float(kres)
                except (TypeError, ValueError):
                    kres = 0.0
                if kres <= 0.0:
                    raise InputValidationError(
                        "K_POINTS: k_resolution must be a positive number "
                        "(1/angstrom), got {!r}.".format(params.get("k_resolution")))
                kgrid = _get_kmesh(kres)

        if option == "automatic":
            given = params.get("kshifts", [0, 0, 0])
            kshift = [_as_integer(n) for n in given] if isinstance(given, list) else []
            if len(kshift) != 3 or any(n not in (0, 1) for n in kshift):
                raise InputValidationError(
                    "K_POINTS: kshifts must be a list of three values, each 0 "
                    "or 1, got {!r}.".format(given))
            data = [ kgrid + kshift ]
        else:
            ngrid = kgrid[0] * kgrid[1] * kgrid[2]

            def _kval(kpt):
                return kpt - np.round(kpt + 1.e-10)

            data = [ [ ngrid ] ]
            data += [ [_kval(kx/kgrid[0]), _kval(ky/kgrid[1]), _kval(kz/kgrid[2]), 1.0/ngrid]
                      for kx in range(kgrid[0])
                      for ky in range(kgrid[1])
                      for kz in range(kgrid[2]) ]
    else:
        # unknown option: keep the card as-is rather than dropping it, so a
        # hand-written K_POINTS block in a template survives.
        logger.warning("generate_k_points: passing through unrecognized option '{}'".format(option))
        return {'key': 'K_POINTS', 'option': option, 'data': params.get("data", [])}

    return {
        'key': 'K_POINTS',
        'option': option,
        'data': data
    }


def _is_rotated_copy(structure, standard, dist_tol=0.05):
    """Whether ``structure`` is ``standard`` turned as a rigid body.

    True when the two cells have the same edge lengths and angles, taken in
    the same order, and the same atoms at the same fractional coordinates up
    to a common shift of the origin. The lattices are then related by a
    rotation (or a reflection) that carries the whole crystal along, so a
    k-point given in fractional coordinates of the reciprocal basis means the
    same in both. ``dist_tol`` (angstrom) is the distance within which two
    atomic positions count as the same.

    For structure data without magnetic moments the inverted arrangement
    (all coordinates negated) counts as well: it turns k into -k, and the
    bands at k and -k are the same by time-reversal symmetry. Zinc blende
    read from a CIF file and reduced to its primitive cell is such a case.
    """
    if standard is None or len(structure) != len(standard) or len(structure) > 500:
        return False
    if not np.allclose(structure.lattice.abc, standard.lattice.abc, rtol=1.0e-4) or \
            not np.allclose(structure.lattice.angles, standard.lattice.angles, atol=1.0e-2):
        return False

    def _symbols(s):
        return np.array(["".join(sorted(el.symbol for el in site.species.elements))
                         for site in s])

    sym_a, sym_b = _symbols(standard), _symbols(structure)
    if sorted(sym_a) != sorted(sym_b):
        return False
    same_species = sym_a[:, None] == sym_b[None, :]
    frac_a, frac_b = standard.frac_coords, structure.frac_coords
    matrix = structure.lattice.matrix
    signs = (1.0,) if "magmom" in structure.site_properties else (1.0, -1.0)
    for sign in signs:
        for j in np.flatnonzero(sym_b == sym_a[0]):
            shift = frac_b[j] - sign * frac_a[0]
            diff = (sign * frac_a + shift)[:, None, :] - frac_b[None, :, :]
            diff -= np.round(diff)
            close = (np.linalg.norm(diff @ matrix, axis=2) < dist_tol) & same_species
            if close.any(axis=1).all() and close.any(axis=0).all():
                return True
    return False


def _kpath_in_cell(kpath, structure, standard, max_sites=200):
    """The path of the standard primitive cell, in the basis of ``structure``.

    pymatgen gives the high-symmetry points as fractional coordinates of the
    reciprocal basis of its standardized primitive cell. Another primitive
    cell of the same crystal (other basis vectors, as get_primitive_structure
    often returns for centred lattices) has other reciprocal basis vectors,
    so the same numbers mean other points there.

    The two structures are matched atom by atom. That gives the integer
    matrix M with (a1, a2, a3) of ``structure`` = M (a1, a2, a3) of
    ``standard``, up to the rigid motion that carries one crystal onto the
    other; a k-point with coordinates k in the standard cell then has the
    coordinates M k in ``structure``.

    Returns None when the cells do not hold the same crystal with the same
    number of atoms (a conventional cell, a supercell), and for structure
    data with magnetic moments: pymatgen sets up the path without them, and
    a motion that matches the atoms need not match the moments.
    """
    if standard is None or len(structure) != len(standard) or len(structure) > max_sites:
        return None
    if "magmom" in structure.site_properties:
        return None

    from pymatgen.analysis.structure_matcher import StructureMatcher

    matcher = StructureMatcher(ltol=0.05, stol=0.05, angle_tol=1.0,
                               primitive_cell=False, scale=False,
                               attempt_supercell=False)
    found = matcher.get_transformation(structure, standard)
    if found is None:
        return None
    matrix = np.rint(np.array(found[0], dtype=float))
    if not np.isclose(abs(np.linalg.det(matrix)), 1.0):
        return None

    labels = list(kpath["kpoints"])
    k_std = np.array([kpath["kpoints"][label] for label in labels], dtype=float)
    k_new = k_std @ matrix.T
    # the points are the same vectors in space, apart from the rigid motion:
    # their lengths and mutual angles must not change
    cart_std = k_std @ standard.lattice.reciprocal_lattice.matrix
    cart_new = k_new @ structure.lattice.reciprocal_lattice.matrix
    scale = max(1.0, float(np.abs(cart_std @ cart_std.T).max()))
    if not np.allclose(cart_std @ cart_std.T, cart_new @ cart_new.T,
                       atol=1.0e-3 * scale):
        return None
    k_new = np.round(k_new, 10) + 0.0       # no -0.0, no 1e-17
    return {
        "kpoints": {label: k for label, k in zip(labels, k_new)},
        "path": kpath["path"],
    }


def high_symmetry_kpath(structure):
    """High-symmetry points and path of ``structure`` from pymatgen.

    Returns the ``kpath`` dictionary of HighSymmKpath (``kpoints``: label to
    fractional coordinates, ``path``: list of label sequences), or None when
    pymatgen has no path for the cell. That depends on its version: for a
    triclinic cell with right angles, as for a molecule in a box,
    pymatgen-core 2026.10.16 has none and 2026.10.31 gives the triclinic
    path.

    pymatgen's coordinates refer to its standardized primitive cell, and it
    warns that "the path may be incorrect" for any other cell. Two cases are
    settled here: the standard cell in another orientation, for which the
    coordinates hold as they are, and another primitive cell of the same
    crystal, for which they are converted (``_kpath_in_cell``). Otherwise
    (conventional cell, supercell) the warning is passed on through cif2x's
    logger.
    """
    import warnings

    from pymatgen.symmetry.bandstructure import HighSymmKpath

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        finder = HighSymmKpath(structure)
        kpath = finder.kpath
    for w in caught:
        # skip unrelated deprecation noise (e.g. spglib)
        if issubclass(w.category, DeprecationWarning):
            continue
        if "standard primitive" in str(w.message) and kpath:
            standard = getattr(finder, "prim", None)
            if _is_rotated_copy(structure, standard):
                # pymatgen compares the lattice vectors component by
                # component. A cell read from a CIF file has no orientation
                # of its own, so it differs from the standard cell by a
                # rotation only: the fractional coordinates of the path hold
                # for it as they are.
                logger.info("band path: the cell is the standard primitive cell "
                            "in another orientation; the path applies as it is")
                continue
            converted = _kpath_in_cell(kpath, structure, standard)
            if converted is not None:
                kpath = converted
                logger.info("band path: the cell is a primitive cell with other "
                            "basis vectors than the standard one; the path is "
                            "converted to this cell")
                continue
        logger.warning("band path: %s", w.message)
    return kpath or None


def _generate_band_path(qe, params):
    """Build K_POINTS crystal_b rows from pymatgen's high-symmetry path.

    Each high-symmetry point becomes a row ``[kx, ky, kz, nk]`` in fractional
    coordinates; ``nk`` (the QE per-line integer = points to the next k-point)
    is ``line_npoints`` for interior points and 0 at the terminal point of each
    disjoint segment so bands.x does not interpolate across a break.
    """
    line_npoints = _as_integer(params.get("line_npoints", 20))
    if line_npoints is None or line_npoints < 1:
        raise InputValidationError(
            "K_POINTS 'line_npoints' must be a positive integer "
            "(got {!r}).".format(params.get("line_npoints"))
        )
    kpath = high_symmetry_kpath(qe.struct.structure)
    if kpath is None:
        raise InputValidationError(
            "K_POINTS: no high-symmetry path could be determined for this "
            "structure; write the k-points of the path in 'data' under "
            "'option: crystal_b'.")
    label_coords = kpath["kpoints"]
    segments = params.get("path") or kpath["path"]

    if not isinstance(segments, list) or \
            any(not isinstance(seg, (list, tuple)) for seg in segments):
        raise InputValidationError(
            "K_POINTS 'path' must be a list of label sequences "
            "(e.g. [['\\Gamma', 'X', 'M']]), not a flat list of labels."
        )

    rows = []
    for segment in segments:
        for i, label in enumerate(segment):
            if label not in label_coords:
                raise InputValidationError(
                    "unknown high-symmetry label '{}'. Available: {}.".format(
                        label, ", ".join(sorted(label_coords))
                    )
                )
            coord = label_coords[label]
            nk = 0 if i == len(segment) - 1 else line_npoints
            rows.append([float(coord[0]), float(coord[1]), float(coord[2]), nk])
    return [[len(rows)]] + rows

