"""Generate a RESPACK ``input.in`` control file from a template.

``N_wannier`` and the physics (energy windows, dense, cRPA params) come from the
template/``content``; cif2x generates the ``&param_interpolation``
high-symmetry k-path (from pymatgen).

The initial guess of the Wannier functions, which ``calc_wannier`` reads from
the lines that follow ``&param_wannier``, is given in one of two ways: written
in the template after ``&param_wannier`` (passed through after a check), or
described in ``content.initial_guess`` by element and orbitals (the lines are
generated from the atomic positions). Without either, ``N_initial_guess = 0``
is written, which ``calc_wannier`` of RESPACK does not accept.
"""

import io
import logging
import re
from pathlib import Path

import f90nml

from cif2x.input_validator import InputValidationError
from cif2x.qe.qeutil import read_namelists
from cif2x.utils import dryrun_emit

logger = logging.getLogger(__name__)

_ALLOWED_NAMELISTS = (
    "param_chiqw", "param_wannier", "param_interpolation",
    "param_visualization", "param_calc_int",
)
_NAMELIST_ORDER = _ALLOWED_NAMELISTS

# The orbital names calc_wannier knows (wannier.F compares them as written,
# in lower case).
_ORBITALS = ("s", "px", "py", "pz", "dxy", "dyz", "dz2", "dzx", "dx2")

# Fields of an initial-guess line, by flg_initial_guess_direc: orbital,
# exponent and centre (0), followed by the three local axes (1).
_GUESS_FIELDS = {0: 5, 1: 14}

_INITIAL_GUESS_KEYS = ("element", "orbitals", "exponent")


def _deepupdate(dst, src):
    for k, v in src.items():
        if isinstance(v, dict) and isinstance(dst.get(k), dict):
            _deepupdate(dst[k], v)
        else:
            dst[k] = v


def _first_unquoted_slash(text):
    """Index of the first '/' not inside a single/double-quoted string, else -1.

    Fortran namelists terminate at the first unquoted '/'; a '/' inside a quoted
    value (e.g. a file path) does not close the block.
    """
    quote = None
    for i, ch in enumerate(text):
        if quote is not None:
            if ch == quote:
                quote = None
        elif ch in ("'", '"'):
            quote = ch
        elif ch == "/":
            return i
    return -1


def _split_template(text):
    """Separate the namelists of a template from the lines after &param_wannier.

    Returns ``(namelist_text, lines)``. ``lines`` are the non-blank lines
    (comments removed) between the '/' that closes ``&param_wannier`` and the
    next namelist: the initial guess, and the BMAT rows if there are any.

    A namelist terminates at the first unquoted '/'. Text after that
    terminator on the same line, and lines outside a namelist anywhere else,
    are rejected: f90nml would drop them silently. Quoted '/' (e.g. paths)
    does not close the block. An unquoted token containing '/' still fails
    safe (rejects) rather than mis-render.
    """
    inside = False
    current = None
    kept = []
    lines = []
    for raw in text.splitlines():
        line = raw.split("!", 1)[0].strip()
        if not line:
            kept.append(raw)
            continue
        if not inside:
            if not line.startswith("&"):
                if current == "param_wannier":
                    lines.append(line)
                    continue
                raise InputValidationError(
                    "respack template: content outside &param_* namelists is "
                    "allowed only after &param_wannier (the initial guess); "
                    "cif2x generates the k-coords block. Found: "
                    f"'{line}'.")
            inside = True
            m = re.match(r"&\s*(\w+)", line)
            current = m.group(1).lower() if m else None
        slash = _first_unquoted_slash(line)
        if slash != -1:
            inside = False
            if line[slash + 1:].strip():
                raise InputValidationError(
                    "respack template: content outside &param_* namelists "
                    "must not follow the closing '/' on the same line. Found: "
                    f"'{line[slash + 1:].strip()}'.")
        kept.append(raw)
    return "\n".join(kept) + "\n", lines


def _fields(line):
    return line.replace(",", " ").split()


def _is_number(token):
    """True for a number as Fortran list-directed input reads it (1.0d0)."""
    try:
        float(re.sub(r"[dD]", "e", token))
    except ValueError:
        return False
    return True


def _as_flag(value, *, key, choices):
    if isinstance(value, bool) or not isinstance(value, int) or value not in choices:
        raise InputValidationError(
            "respack: '{}' must be {} (got {!r}).".format(
                key, " or ".join(str(c) for c in choices), value))
    return value


def _check_template_guess(lines, nigs, n_wannier, direc, flg_bmat, bmat_format):
    """Check the lines after &param_wannier against what calc_wannier reads."""
    if flg_bmat == 0:
        n_bmat, n_cols = 0, 0
    elif bmat_format == 0:
        n_bmat, n_cols = nigs, n_wannier
    else:
        n_bmat, n_cols = n_wannier, nigs
    if len(lines) != nigs + n_bmat:
        expected = f"{nigs} initial-guess line(s)"
        if n_bmat:
            expected += f" and {n_bmat} BMAT row(s)"
        raise InputValidationError(
            f"respack template: N_initial_guess = {nigs} needs {expected} "
            f"after &param_wannier, found {len(lines)} line(s).")

    for line in lines[:nigs]:
        fields = _fields(line)
        if fields[0] not in _ORBITALS:
            raise InputValidationError(
                f"respack template: unknown orbital '{fields[0]}' in the "
                f"initial guess '{line}' (use one of {', '.join(_ORBITALS)}, "
                "in lower case).")
        if direc in _GUESS_FIELDS:
            n = _GUESS_FIELDS[direc]
            if len(fields) != n or not all(_is_number(f) for f in fields[1:]):
                raise InputValidationError(
                    f"respack template: the initial guess '{line}' must be an "
                    f"orbital name followed by {n - 1} numbers "
                    f"(flg_initial_guess_direc = {direc}).")
    for line in lines[nigs:]:
        fields = _fields(line)
        if len(fields) != n_cols or not all(_is_number(f) for f in fields):
            raise InputValidationError(
                f"respack template: the BMAT row '{line}' must have {n_cols} "
                f"numbers (reading_bmat_format = {bmat_format}).")


def _site_element(site):
    elements = site.species.elements
    if len(elements) != 1:
        raise InputValidationError(
            "respack: content.initial_guess needs sites occupied by one "
            f"element (got {site.species}).")
    return elements[0].symbol


def _generate_guess(spec, structure):
    """Initial-guess lines from content.initial_guess and the atomic positions.

    Each entry names an element, the orbitals and the exponent of the
    Gaussians; one line is written for every orbital on every site of that
    element, sites in the order of the structure. The centres are the
    fractional coordinates written to ATOMIC_POSITIONS of the QE inputs.
    """
    if isinstance(spec, dict):
        spec = [spec]
    if not isinstance(spec, list) or not spec:
        raise InputValidationError(
            "respack content: 'initial_guess' must be a list of entries with "
            "the keys element, orbitals and exponent.")
    site_elements = [_site_element(site) for site in structure]
    lines = []
    for idx, entry in enumerate(spec, start=1):
        where = f"respack content: initial_guess entry {idx}"
        if not isinstance(entry, dict):
            raise InputValidationError(
                f"{where} must be a mapping with the keys element, orbitals "
                "and exponent.")
        unknown = sorted(str(k) for k in entry if k not in _INITIAL_GUESS_KEYS)
        missing = [k for k in _INITIAL_GUESS_KEYS if entry.get(k) is None]
        if unknown or missing:
            what = []
            if unknown:
                what.append("unknown key " + ", ".join(f"'{k}'" for k in unknown))
            if missing:
                what.append("missing " + ", ".join(f"'{k}'" for k in missing))
            raise InputValidationError(
                f"{where}: {'; '.join(what)} (the keys are element, orbitals "
                "and exponent).")
        element = str(entry["element"])
        orbitals = entry["orbitals"]
        if isinstance(orbitals, str):
            orbitals = [orbitals]
        if (not isinstance(orbitals, list) or not orbitals
                or any(o not in _ORBITALS for o in orbitals)):
            raise InputValidationError(
                f"{where}: 'orbitals' must be taken from "
                f"{', '.join(_ORBITALS)} (got {entry['orbitals']!r}).")
        exponent = entry["exponent"]
        if (isinstance(exponent, bool) or not isinstance(exponent, (int, float))
                or exponent <= 0):
            raise InputValidationError(
                f"{where}: 'exponent' must be a positive number "
                f"(got {exponent!r}).")
        sites = [site for site, el in zip(structure, site_elements) if el == element]
        if not sites:
            raise InputValidationError(
                f"{where}: element '{element}' is not in the structure "
                f"(elements: {', '.join(dict.fromkeys(site_elements))}).")
        for site in sites:
            # '+ 0.0' turns a negative zero into zero
            x, y, z = (float(c) + 0.0 for c in site.frac_coords)
            for orb in orbitals:
                lines.append("{} {} {:.6f} {:.6f} {:.6f}".format(
                    orb, float(exponent), x, y, z))
    return lines


def _kpath(structure):
    """Return (n_sym_points list, [(label, (kx,ky,kz)), ...]) from HighSymmKpath."""
    from cif2x.qe.cards import high_symmetry_kpath

    kpath = high_symmetry_kpath(structure)
    if kpath is None:
        raise InputValidationError(
            "respack: no high-symmetry path could be determined for this "
            "structure.")
    coords = kpath["kpoints"]
    segments = kpath["path"]
    n_sym_points = [len(seg) for seg in segments]
    rows = []
    for seg in segments:
        for label in seg:
            c = coords[label]
            rows.append((label, (float(c[0]), float(c[1]), float(c[2]))))
    return n_sym_points, rows


def _as_three_ints(value, *, key):
    if isinstance(value, bool):
        raise InputValidationError(
            "respack: '{}' must be three integers (got {!r}).".format(key, value))
    if isinstance(value, int):
        return [value, value, value]
    if (isinstance(value, (list, tuple)) and len(value) == 3
            and all(isinstance(v, int) and not isinstance(v, bool) for v in value)):
        return list(value)
    raise InputValidationError(
        "respack: '{}' must be three integers (got {!r}).".format(key, value))


class Struct2RESPACK:
    def __init__(self, params, struct):
        self.params = params
        self.struct = struct
        (self._data, self._n_sym_points, self._kpath_rows,
         self._guess_lines) = self._build()

    def _build(self):
        template = self.params.get("template")
        if not template:
            raise InputValidationError("respack task: 'template' is required.")
        path = Path(template)
        if not path.exists():
            raise InputValidationError(f"respack template not found: {template}")
        text, template_lines = _split_template(path.read_text())
        try:
            nml = read_namelists(text)
        except ValueError as e:
            raise InputValidationError(
                f"failed to parse RESPACK template '{template}': {e}") from e
        for name in nml:
            if name not in _ALLOWED_NAMELISTS:
                raise InputValidationError(
                    f"respack template: unexpected namelist '&{name}'. Only RESPACK "
                    f"&param_* namelists are allowed.")

        data = {k: dict(v) for k, v in nml.items()}
        content = dict(self.params.get("content") or {})
        guess_spec = None
        for k in list(content):
            if str(k).lower() == "initial_guess":
                guess_spec = content.pop(k)
        norm = {}
        for k, v in content.items():
            name = str(k).lower()
            if name not in _ALLOWED_NAMELISTS:
                raise InputValidationError(
                    "respack content: unexpected namelist '{}'. Only RESPACK "
                    "&param_* namelists are allowed.".format(name))
            if v is None:
                norm[name] = {}
            elif isinstance(v, dict):
                norm[name] = {str(kk).lower(): vv for kk, vv in v.items()}
            else:
                raise InputValidationError(
                    "respack content: '{}' must be a mapping of namelist keys.".format(k))
        _deepupdate(data, norm)

        wann = data.setdefault("param_wannier", {})
        n_wannier = wann.get("n_wannier")
        if not isinstance(n_wannier, int) or isinstance(n_wannier, bool) or n_wannier <= 0:
            raise InputValidationError(
                "respack: &param_wannier 'N_wannier' must be a positive integer "
                f"(got {n_wannier!r}); it is user physics and is not auto-derived.")
        guess_lines = self._initial_guess(wann, n_wannier, template_lines, guess_spec)
        lo = wann.get("lower_energy_window")
        hi = wann.get("upper_energy_window")
        if (not isinstance(lo, (int, float)) or isinstance(lo, bool)
                or not isinstance(hi, (int, float)) or isinstance(hi, bool)):
            raise InputValidationError(
                "respack: 'Lower_energy_window' and 'Upper_energy_window' are "
                "required numeric values in &param_wannier.")
        if lo >= hi:
            raise InputValidationError(
                f"respack: energy window must have lower < upper (got {lo} >= {hi}).")

        interp = data.setdefault("param_interpolation", {})
        rsf = interp.get("reading_sk_format", 0)
        if isinstance(rsf, bool) or (isinstance(rsf, float) and not rsf.is_integer()):
            raise InputValidationError(
                "respack: 'reading_sk_format' must be an integer (got {!r}).".format(rsf))
        try:
            rsf = int(rsf)
        except (TypeError, ValueError) as e:
            raise InputValidationError(
                "respack: 'reading_sk_format' must be an integer (got {!r}).".format(
                    interp.get("reading_sk_format"))) from e
        if rsf != 0:
            raise InputValidationError(
                "respack: only reading_sk_format = 0 is supported.")
        interp["dense"] = _as_three_ints(interp.get("dense"), key="dense")

        n_sym_points, rows = _kpath(self.struct.structure)
        interp["n_sym_points"] = n_sym_points

        # calc_wannier reads &param_visualization whether or not anything is
        # set in it, so the block is always written.
        data.setdefault("param_visualization", {})
        return data, n_sym_points, rows, guess_lines

    def _initial_guess(self, wann, n_wannier, template_lines, guess_spec):
        """Settle N_initial_guess and the lines that follow &param_wannier."""
        direc = _as_flag(wann.get("flg_initial_guess_direc", 0),
                         key="flg_initial_guess_direc", choices=(0, 1, 2))
        flg_bmat = _as_flag(wann.get("flg_bmat", 0), key="flg_BMAT", choices=(0, 1))
        bmat_format = _as_flag(wann.get("reading_bmat_format", 0),
                               key="reading_bmat_format", choices=(0, 1))
        given = wann.get("n_initial_guess")
        if given is not None and (
                isinstance(given, bool) or not isinstance(given, int) or given < 0):
            raise InputValidationError(
                "respack: 'N_initial_guess' must be a non-negative integer "
                f"(got {given!r}).")

        if guess_spec is not None:
            if template_lines:
                raise InputValidationError(
                    "respack: the initial guess is given twice, after "
                    "&param_wannier in the template and in "
                    "content.initial_guess. Use one of them.")
            if direc != 0 or flg_bmat != 0:
                raise InputValidationError(
                    "respack: content.initial_guess is for "
                    "flg_initial_guess_direc = 0 and flg_BMAT = 0. Write the "
                    "initial guess in the template for the other forms.")
            lines = _generate_guess(guess_spec, self.struct.structure)
            if given is not None and given != len(lines):
                raise InputValidationError(
                    f"respack: content.initial_guess gives {len(lines)} "
                    f"initial-guess line(s), but N_initial_guess = {given}. "
                    "Leave N_initial_guess out or correct it.")
            nigs = len(lines)
        else:
            lines = template_lines
            if given is not None:
                nigs = given
            elif flg_bmat == 0:
                nigs = len(lines)
            else:
                raise InputValidationError(
                    "respack: 'N_initial_guess' is required with flg_BMAT = 1.")
            _check_template_guess(lines, nigs, n_wannier, direc, flg_bmat, bmat_format)

        if nigs == 0:
            logger.warning(
                "respack: no initial guess is given, so N_initial_guess = 0 is "
                "written. calc_wannier of RESPACK does not accept it (it stops "
                "with 'wrong input: nigs/=n_occ'); give the initial guess after "
                "&param_wannier in the template or in content.initial_guess.")
        elif flg_bmat == 0 and nigs != n_wannier:
            raise InputValidationError(
                f"respack: the initial guess has {nigs} line(s), but "
                f"N_wannier = {n_wannier}. They must be equal unless "
                "flg_BMAT = 1.")
        wann["n_initial_guess"] = nigs
        return lines

    def render(self):
        out = []
        for name in _NAMELIST_ORDER:
            if name not in self._data:
                continue
            buf = io.StringIO()
            f90nml.Namelist({name: self._data[name]}).write(buf)
            out.append(buf.getvalue())
            if name == "param_wannier":
                out.extend(line + "\n" for line in self._guess_lines)
            if name == "param_interpolation":
                for label, (x, y, z) in self._kpath_rows:
                    out.append("{:.6f} {:.6f} {:.6f}  ! {}\n".format(x, y, z, label))
        return "".join(out)

    def write_input(self, output_file, output_dir, dry_run=False):
        content = self.render()
        if dry_run:
            dryrun_emit(str(Path(output_dir, output_file)), content)
            return
        Path(output_dir).mkdir(parents=True, exist_ok=True)
        with open(Path(output_dir, output_file), "w") as fp:
            fp.write(content)
