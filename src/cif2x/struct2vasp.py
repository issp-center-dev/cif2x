
from pathlib import Path
from pymatgen.io.vasp import VaspInput, Incar, Poscar, Potcar, PotcarSingle, Kpoints
from pymatgen.symmetry.bandstructure import HighSymmKpath
from pymatgen.core import SETTINGS
from monty.io import zopen
from monty.os.path import zpath
from pandas import read_csv

from cif2x.input_validator import InputValidationError
from cif2x.utils import dryrun_emit, inflate, serializer, deserializer

import logging
logger = logging.getLogger(__name__)

class Content:
    def __init__(self, incar, kpoints, poscar, potcar, **kwargs):
        self.content = { "incar": incar, "kpoints": kpoints, "poscar": poscar, "potcar": potcar }

    def __getitem__(self, item):
        return self.content.get(item, None)

    def as_dict(self):
        d = { k: v for k, v in self.content.items() }
        return d
        
    @classmethod
    def from_dict(cls, d):
        return cls(**d)

    def serialize(self):
        return serializer(self.as_dict())

    @classmethod
    def deserialize(cls, str):
        d = deserializer(str)
        return Content.from_dict(d)

def _fill_magmom(vsp, incar):
    """Set MAGMOM (and ISPIN / LNONCOLLINEAR) from the structure's moments.

    Collinear moments give one value per site in POSCAR order; non-collinear
    moments give one 3-vector per site. A MAGMOM given by the user is kept.
    """
    struct = vsp.struct
    if not getattr(struct, "is_mag", False) or "MAGMOM" in incar:
        return
    # VASP reads MAGMOM as 3 values per atom whenever LNONCOLLINEAR or LSORBIT
    # is on, so follow the user's INCAR, not only the shape of the moments
    user_noncollinear = _incar_true(incar.get("LNONCOLLINEAR")) or _incar_true(incar.get("LSORBIT"))
    if struct._are_collinear() and not user_noncollinear:
        incar["MAGMOM"] = [ round(m, 6) for m in struct.collinear_moments() ]
        incar.setdefault("ISPIN", 2)
        logger.info("MAGMOM and ISPIN = 2 set from the magnetic structure data")
    else:
        incar["MAGMOM"] = [ [ round(x, 6) for x in v ] for v in struct.vector_moments() ]
        if not user_noncollinear:
            incar.setdefault("LNONCOLLINEAR", True)
        logger.info("MAGMOM (3 per site) set from the magnetic structure data")
        if "SAXIS" in incar:
            logger.warning("MAGMOM vectors are written in cartesian coordinates of the "
                           "POSCAR cell, but SAXIS is set: VASP interprets them relative "
                           "to SAXIS. Check the orientation or give MAGMOM explicitly.")


def _incar_true(value):
    """Truth of an INCAR logical given as bool or as a Fortran-style string."""
    if isinstance(value, bool):
        return value
    if isinstance(value, str):
        return value.strip().lstrip(".").upper().startswith("T")
    return False


def _resolve_kpoints(vsp, content, incar_dict):
    """KPOINTS of the input set, or None when VASP derives the mesh itself.

    The source is content.kpoints when given, otherwise the KPOINTS file of
    template_dir. With neither, VASP can still run when the INCAR sets
    KSPACING, and then no KPOINTS file is written; otherwise the input set
    would be unusable, so that is an error rather than a silent default.
    """
    spec = content["kpoints"]
    if "@optional" in spec:
        return generate_kpoints(vsp, spec["@optional"])
    if spec:
        return Kpoints.from_dict(spec)
    if incar_dict.get("KSPACING") is not None:
        logger.info("no KPOINTS is written: the k mesh is left to KSPACING in the INCAR")
        return None
    raise InputValidationError(
        "KPOINTS: no k-point setting is given. Add content.kpoints (for example "
        "'type: gamma_automatic' with 'kpoints: [nx, ny, nz]'), put a KPOINTS "
        "file in template_dir, or set KSPACING in the INCAR.")


def build_vaspinput(vsp, content):
    incar_dict = dict(content["incar"])
    _fill_magmom(vsp, incar_dict)
    incar = Incar.from_dict(incar_dict)

    kpoints = _resolve_kpoints(vsp, content, incar_dict)

    poscar = generate_poscar(vsp, content["poscar"].get("@optional", {}))
    _report_repeated_groups(vsp, poscar.site_symbols, incar_dict)

    # the POTCAR is assembled for the species line of this very POSCAR, one
    # data set per group, so that the two files have the same species
    potcar = generate_potcar(vsp, content["potcar"].get("@optional", {}),
                             elements=poscar.site_symbols)

    return VaspInput(incar, kpoints, poscar, potcar)


def write_content(vsp, content, output_dir):
    build_vaspinput(vsp, content).write_input(output_dir)


class Struct2Vasp:
    def __init__(self, info, struct):
        logger.debug("__init__")
        self.info = info
        self.struct = struct

        if struct.is_composite:
            raise InputValidationError(
                "the structure has partially occupied (disordered) sites, which "
                "VASP input generation does not support; use an ordered "
                "structure (cif2x-sqs makes one from this structure) or the "
                "akaikkr target.")

        # setup content from input params and template
        self.content = self._setup_content()

        # expand list
        self.contents = inflate(self.content)
        for key, content in self.contents:
            logger.debug("content {}: {}".format(key, content.content))

    def write_input(self, filename, dirname, dry_run=False):
        for key, content in self.contents:
            logger.debug(f"write_input: key=\"{key}\"")
            if dry_run:
                vaspinput = build_vaspinput(self, content)
                # mirror VaspInput.write_input(), which skips None components
                for fname, fcontent in vaspinput.items():
                    if fcontent is not None:
                        dryrun_emit(Path(dirname, key, fname), str(fcontent))
            else:
                write_content(self, content, Path(dirname, key))

    def _read_input(self, dirname):
        sub_d = {}
        # INCAR
        try:
            fullzpath = zpath(Path(dirname, "INCAR"))
            # workaround pymatgen Incar input: handle multiline with escape character
            with zopen(fullzpath, "rt") as f:
                content = f.read()
                sub_d["incar"] = Incar.from_str(content.replace("\\\n", ""))
            logger.info("read_input: read {} from {}".format("INCAR", fullzpath))
        except FileNotFoundError:
            sub_d["incar"] = None

        # KPOINTS
        try:
            fullzpath = zpath(Path(dirname, "KPOINTS"))
            sub_d["kpoints"] = Kpoints.from_file(fullzpath)
            logger.info("read_input: read {} from {}".format("KPOINTS", fullzpath))
        except FileNotFoundError:
            sub_d["kpoints"] = None

        # POSCAR and POTCAR are always generated (from the structure and from
        # the optional section); template files of these names are not read,
        # so a stale or invalid one cannot break the run
        for fname in ("POSCAR", "POTCAR"):
            if Path(dirname, fname).exists() or Path(dirname, fname + ".gz").exists():
                logger.info("read_input: {} in template_dir is ignored (always generated)".format(fname))
        sub_d["poscar"] = None
        sub_d["potcar"] = None

        return VaspInput(**sub_d)

    def _setup_content(self):
        logger.debug("_setup_template")

        def _is_valid(cnt, t):
            return t in cnt and cnt[t] is not None

        if "template_dir" in self.info:
            if not Path(self.info["template_dir"]).is_dir():
                raise InputValidationError(
                    f"template_dir not found: {self.info['template_dir']}")
            infile = self._read_input(Path(self.info["template_dir"]))
        else:
            infile = None

        if "content" in self.info:
            def _fold(d):
                if isinstance(d, dict):
                    return { k.upper(): _fold(v) for k, v in d.items() }
                else:
                    return d
            content = _fold(self.info["content"])
        else:
            content = None
            
        tbl = {}

        # INCAR data: template and content field
        if infile and _is_valid(infile, "INCAR"):
            tbl["incar"] = infile["INCAR"].as_dict()
        else:
            tbl["incar"] = {}
        if content and _is_valid(content, "INCAR"):
            tbl["incar"].update(content["INCAR"])

        # check incar tags
        incar_params_list_type = [
           "CMBJ",
           "DIPOL",
           "EFIELD_PEAD",
           "EINT",
           "FERDO",
           "FERWE",
           "IBAND",
           "INCREM",
           "KPOINT_BSE",
           "KPUSE",
           "LANGEVIN_GAMMA",
           "LATTICE_CONSTRAINTS",
           "LDAUJ",
           "LDAUL",
           "LDAUU",
           "M_CONSTR",
           "MAGMOM",
           "ML_EATOM_REF",
           "ML_ICOUPLE",
           "NCRPA_BANDS",
           "NGYROMAG",
           "NSUBSYS",
           "NTARGET_STATES",
           "PHON_BORN_CHARGES",
           "PHON_DIELECTRIC",
           "PHON_TLIST",
           "PSUBSYS",
           "QMAXFOCKAE",
           "QSPIRAL",
           "QUAD_EFG",
           "RANDOM_SEED",
           "ROPT",
           "RWIGS",
           "SAXIS",
           "SMEARINGS",
           "TSUBSYS",
           "VALUE_MAX",
           "VALUE_MIN",
           "VDW_ALPHA",
           "VDW_C6",
           "VDW_C6AU",
           "VDW_R0",
           "VDW_R0AU",
        ]
        for tag in incar_params_list_type:
            if tag in tbl["incar"]:
                # logger.debug("INCAR list tag: {}".format(tag))
                if isinstance(tbl["incar"][tag], str):

                    def _as_number(s):
                        try:
                            return int(s)
                        except ValueError:
                            pass
                        try:
                            return float(s)
                        except ValueError:
                            pass
                        return s

                    retv = []
                    terms = tbl["incar"][tag].split()
                    for term in terms:
                        if "*" in term:
                            token = term.split("*")
                            if len(token) > 2:
                                retv.extend([_as_number(token[2])] * int(token[1]) * int(token[0]))
                            elif len(token) > 1:
                                retv.extend([_as_number(token[1])] * int(token[0]))
                            else:
                                retv.extend([_as_number(token[0])])
                        else:
                            retv.extend([_as_number(term)])
                    tbl["incar"][tag] = retv

        # KPOINTS: content field, or template
        if content and _is_valid(content, "KPOINTS"):
            tbl["kpoints"] = { "@optional": content["KPOINTS"] }
        elif infile and _is_valid(infile, "KPOINTS"):
            tbl["kpoints"] = infile["KPOINTS"].as_dict()
        else:
            tbl["kpoints"] = {}

        # POSCAR: content field. template ignored
        if content and _is_valid(content, "POSCAR"):
            tbl["poscar"] = { "@optional": content["POSCAR"] }
        else:
            tbl["poscar"] = {}

        # POTCAR: content field. template ignored
        if content and _is_valid(content, "POTCAR"):
            tbl["potcar"] = { "@optional": content["POTCAR"] }
        else:
            tbl["potcar"] = {}

        return Content(**tbl)

def generate_kpoints(vsp, params):
    logger.debug("generate_kpoints")

    mode = params.get("TYPE", "gamma_automatic")

    if mode == "automatic":
        grid = params.get("GRID", 1)
        kpt = Kpoints.automatic(grid)

    elif mode == "gamma_automatic":
        grid = params.get("KPOINTS", [1,1,1])
        shift = params.get("SHIFT", [0.,0.,0.])
        logger.debug(f"mode={mode}, grid={tuple(grid)}, shift={tuple(shift)}")
        kpt = Kpoints.gamma_automatic(tuple(grid), tuple(shift))

    elif mode == "monkhorst_automatic":
        grid = params.get("KPOINTS", [2,2,2])
        shift = params.get("SHIFT", [0.,0.,0.])
        logger.debug(f"mode={mode}, grid={tuple(grid)}, shift={tuple(shift)}")
        kpt = Kpoints.monkhorst_automatic(tuple(grid), tuple(shift))

    elif mode == "automatic_density":
        kppa = params.get("GRID_DENSITY", 0.1)
        force_gamma = params.get("FORCE_GAMMA", False)
        logger.debug(f"mode={mode}, kppa={kppa}, force_gamma={force_gamma}")
        kpt = Kpoints.automatic_density(vsp.struct.structure, kppa, force_gamma)

    elif mode == "automatic_gamma_density":
        kppa = params.get("GRID_DENSITY", 0.1)
        logger.debug(f"mode={mode}, kppa={kppa}")
        kpt = Kpoints.automatic_gamma_density(vsp.struct.structure, kppa)

    elif mode == "automatic_density_by_vol":
        kppvol = params.get("GRID_DENSITY", 1)
        force_gamma = params.get("FORCE_GAMMA", False)
        logger.debug(f"mode={mode}, kppvol={kppvol}, force_gamma={force_gamma}")
        kpt = Kpoints.automatic_density_by_vol(vsp.struct.structure, kppvol, force_gamma)

    elif mode == "automatic_density_by_lengths":
        length_density = params.get("LENGTH_DENSITY", [10.0, 10.0, 10.0])
        force_gamma = params.get("FORCE_GAMMA", False)
        logger.debug(f"mode={mode}, length_density={tuple(length_density)}, force_gamma={force_gamma}")
        kpt = Kpoints.automatic_density_by_lengths(vsp.struct.structure, length_density, force_gamma)

    elif mode == "automatic_linemode":
        div = params.get("DIVISION", 1)
        path_type = params.get("PATH_TYPE", None)
        if path_type:
            ibz = HighSymmKpath(vsp.struct.structure, path_type=path_type)
        else:
            ibz = HighSymmKpath(vsp.struct.structure)
        logger.debug(f"mode={mode}, division={div}, path_type={path_type}")
        kpt = Kpoints.automatic_linemode(div, ibz)

    else:
        raise InputValidationError(
            f"kpoints: unknown type '{mode}'. Choose from automatic, "
            "gamma_automatic, monkhorst_automatic, automatic_density, "
            "automatic_gamma_density, automatic_density_by_vol, "
            "automatic_density_by_lengths, or automatic_linemode.")

    return kpt

def generate_poscar(vsp, params):
    logger.debug("generate_poscar")

    fix_species = params.get("FIX_SPECIES", None)

    if fix_species is not None:
        if not isinstance(fix_species, list):
            fix_species = [ fix_species ]

        if fix_species == []:
            logger.debug("empty fix_species")

            if "selective_dynamics" in vsp.struct.structure.site_properties:
                # remove property from structure
                struct = vsp.struct.structure.copy()
                struct.remove_site_property("selective_dynamics")
                pos = Poscar(struct)

            else:
                pos = Poscar(vsp.struct.structure)

        else:
            # structure.species rather than struct.atoms: the latter holds
            # (species, magmom) pairs for magnetic structure data
            seldyn = [ [False,False,False] if t.symbol in fix_species else [True,True,True]
                       for t in vsp.struct.structure.species ]
            logger.debug(f"fix_species = {fix_species}")
            logger.debug(f"seldyn = {seldyn}")

            pos = Poscar(vsp.struct.structure, selective_dynamics=seldyn)

    else:
        if "selective_dynamics" in vsp.struct.structure.site_properties:
            t = vsp.struct.structure.site_properties["selective_dynamics"]
            logger.warning(f"selective_dynamics is set: {t}")
        pos = Poscar(vsp.struct.structure)

    return pos

# INCAR tags that take one value per species, i.e. per group of the POSCAR
_PER_SPECIES_TAGS = ("LDAUL", "LDAUU", "LDAUJ", "RWIGS", "ROPT", "POMASS", "ZVAL",
                     "NGYROMAG", "QUAD_EFG", "VDW_C6", "VDW_R0", "VDW_ALPHA")


def _report_repeated_groups(vsp, symbols, incar):
    """Warn, once per task, when an element is in more than one POSCAR group.

    That happens when the atoms of an element are not contiguous in the
    structure data. The input set is consistent (the POTCAR repeats the
    entries), but VASP then counts every group as a species, which changes
    how many values the per-species INCAR tags need.
    """
    if len(set(symbols)) == len(symbols) or getattr(vsp, "_repeated_groups_reported", False):
        return
    vsp._repeated_groups_reported = True
    tags = [ tag for tag in _PER_SPECIES_TAGS if tag in incar ]
    logger.warning(
        "POSCAR: the species line is '{}': an element is in more than one group, "
        "because its atoms are not contiguous in the structure data. VASP counts "
        "every group as a species of its own, and the POTCAR repeats the entries "
        "accordingly. INCAR tags that take one value per species need one value "
        "per group{}".format(
            " ".join(symbols),
            " (this INCAR sets {}).".format(", ".join(tags)) if tags else "."))


def _read_index(path, option, column):
    """Read a CSV index of the optional section that maps elements to ``column``.

    A fault of the file is an InputValidationError: none of them may end in a
    traceback or, worse, in a POTCAR other than the one that was asked for.
    """
    try:
        table = read_csv(path, index_col=0)
    except Exception as e:
        raise InputValidationError(
            f"POTCAR: cannot read optional.{option} '{path}': {e}") from e
    if column not in table.columns:
        raise InputValidationError(
            f"POTCAR: optional.{option} '{path}' has no '{column}' column. "
            f"The file needs the header line 'element,{column}'.")
    repeated = list(dict.fromkeys(str(el) for el in table.index[table.index.duplicated()]))
    if repeated:
        raise InputValidationError(
            f"POTCAR: optional.{option} '{path}' lists an element more than "
            f"once: {', '.join(repeated)}.")
    return table


def _index_entry(table, element, column, option, path):
    """The entry of ``element`` in a table read by _read_index, as a string."""
    value = table.at[element, column]
    if not isinstance(value, str) or not value.strip():
        raise InputValidationError(
            f"POTCAR: optional.{option} '{path}' has no entry for '{element}' "
            f"in the '{column}' column.")
    return value.strip()


def _dataset_count(data):
    """Number of POTCAR data sets in the text of a file.

    The criterion is the one of pymatgen's Potcar.from_str. PotcarSingle takes
    a text with several data sets without complaint and writes all of it out.
    """
    return sum(1 for part in data.split("End of Dataset") if part.strip())


def generate_potcar(vsp, params, elements=None):
    """Build the POTCAR, or return None only when the user asked to skip it.

    ``elements`` are the element symbols of the species line of the POSCAR
    (``Poscar.site_symbols``); the POTCAR gets one entry for each, in that
    order. They are taken from the structure when not given.

    Every failure to assemble a POTCAR raises InputValidationError, so that a
    VASP input set is never written without its POTCAR by accident. Set
    ``content.potcar.skip: true`` to omit it deliberately.
    """
    logger.debug("generate_potcar")

    if params.get("SKIP"):
        logger.info("POTCAR skipped as requested (content.potcar.skip)")
        return None

    def _find_option(key, default=None):
        optional = vsp.info.get("optional")
        if optional is not None:
            return optional.get(key)
        else:
            return default

    # csv file for mapping element types to POTCAR files
    pp_file = _find_option("pp_file")
    # base directory for POTCAR files
    pp_dir = _find_option("pseudo_dir")

    pp_list = None
    if pp_file is not None:
        pp_list = _read_index(pp_file, "pp_file", "pseudopotential")

    logger.debug(f"generate_potcar: pp_file = {pp_file}, pseudo_dir = {pp_dir}")

    # VASP reads one POTCAR entry per species group of the POSCAR. pymatgen
    # writes a group for every run of equal elements, so a structure whose
    # atoms of one element are not contiguous ("Na Cl Na Cl") has more groups
    # than elements, and the POTCAR must repeat the entries accordingly.
    # Magnetic structure data split the atom types by moment, but the POSCAR
    # groups (and the POTCAR) go by element.
    if elements is None:
        elements = Poscar(vsp.struct.structure).site_symbols

    if pp_list is not None:
        unique = list(dict.fromkeys(elements))

        # the index file is checked for every element before a file is opened
        for el in unique:
            if el not in pp_list.index:
                raise InputValidationError(
                    f"POTCAR: element '{el}' is not listed in optional.pp_file "
                    f"'{pp_file}'. Add a row for it, or set content.potcar.skip: "
                    "true to omit the POTCAR.")

        # read the POTCAR file of each element once
        potcar_map = {}
        for el in unique:
            p = _index_entry(pp_list, el, "pseudopotential", "pp_file", pp_file)
            if pp_dir:
                p = Path(pp_dir, p)
            logger.debug(f"generate_potcar: read POTCAR for {el} from {p}")
            try:
                with zopen(p, "rt") as f:
                    dat = f.read()
            except Exception as e:
                raise InputValidationError(
                    f"POTCAR: cannot read the POTCAR file for '{el}' ({p}): {e}. "
                    "Check optional.pseudo_dir and pp_file, or set "
                    "content.potcar.skip: true to omit the POTCAR.") from e
            # one row of pp_file stands for one species group of the POSCAR,
            # so its file must hold the POTCAR of one element
            if (count := _dataset_count(dat)) > 1:
                raise InputValidationError(
                    f"POTCAR: the file for '{el}' ({p}) holds {count} POTCAR data "
                    "sets. optional.pp_file needs a file with the POTCAR of one "
                    "element in each row.")
            # parse here, per file, so that a file that is not a POTCAR is
            # reported with its element and path instead of a traceback
            try:
                potcar_map[el] = PotcarSingle(dat)
            except Exception as e:
                raise InputValidationError(
                    f"POTCAR: the file for '{el}' ({p}) is not a valid POTCAR "
                    f"file (pymatgen could not parse it: {type(e).__name__}: {e}). "
                    "Check optional.pseudo_dir and pp_file, or set "
                    "content.potcar.skip: true to omit the POTCAR.") from e

        potcar = Potcar()
        potcar.extend(potcar_map[el] for el in elements)

    else:
        # pymatgen-way of POTCAR handling
        pseudo_functional = _find_option("pseudo_functional")
        pseudo_map_file = _find_option("pseudo_map")

        logger.debug(f"generate_potcar: pseudo_functional = {pseudo_functional}, pseudo_map = {pseudo_map_file}")

        # a pseudo_map that cannot be used is an error, not a warning: going
        # on without it would silently pick other POTCARs than the user chose
        elem_map = None
        if pseudo_map_file:
            elem_map = _read_index(pseudo_map_file, "pseudo_map", "symbol")

        if "PMG_VASP_PSP_DIR" not in SETTINGS:
            raise InputValidationError(
                "POTCAR: no pseudopotential source. Give optional.pp_file (with "
                "optional.pseudo_dir), or set PMG_VASP_PSP_DIR in "
                "~/.config/.pmgrc.yaml or the environment for pymatgen, or set "
                "content.potcar.skip: true to omit the POTCAR.")

        logger.debug(f"atom_types = {elements}")
        logger.debug("psp_dir = {}, functional = {}, default = {}".format(
            SETTINGS.get("PMG_VASP_PSP_DIR", None),
            pseudo_functional,
            SETTINGS.get("PMG_DEFAULT_FUNCTIONAL", "PBE")
        ))

        elem_list = elements
        if elem_map is not None:
            elem_list = [ _index_entry(elem_map, el, "symbol", "pseudo_map", pseudo_map_file)
                          if el in elem_map.index else el for el in elem_list ]
        logger.debug("element list = {}".format(elem_list))

        try:
            potcar = Potcar(elem_list, functional=pseudo_functional)
        except Exception as e:
            raise InputValidationError(
                f"POTCAR: pymatgen could not assemble the POTCAR for {elem_list}: "
                f"{e}. Check PMG_VASP_PSP_DIR and optional.pseudo_functional, or "
                "set content.potcar.skip: true to omit the POTCAR.") from e

        for single in potcar:
            if (count := _dataset_count(single.data)) > 1:
                raise InputValidationError(
                    f"POTCAR: the file that pymatgen found for '{single.symbol}' "
                    f"holds {count} POTCAR data sets; it must hold the POTCAR of "
                    "one element. Check the files under PMG_VASP_PSP_DIR.")

    return potcar
