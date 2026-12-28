
import os
from pathlib import Path
import numpy as np

from cif2x.input_validator import InputValidationError
from cif2x.utils import CaseInsensitiveDict, dryrun_emit, inflate, serializer, deserializer

import logging
logger = logging.getLogger(__name__)

from cif2x.openmx.vps_table import VPS_TABLE
def _lookup_vps_table(elem, variant=None):
    """Row of VPS_TABLE for ``elem``.

    Some elements (Fe, Co, Ni, Cu, Zn) have two pseudopotential variants, a
    hard one (``..._PBE19H``, more valence electrons) and a soft one
    (``..._PBE19S``). ``variant`` selects one by suffix (``"H"``/``"S"``) or
    by the full VPS name; without it the first row (the hard one) is used.
    """
    rows = [v for v in VPS_TABLE if v[0] == elem]
    if not rows:
        # no way around it is offered: the species block and the electron
        # numbers of every atom are always generated from the table
        raise InputValidationError(
            f"OpenMX: element '{elem}' is not in the built-in pseudo-atomic "
            "orbital table (cif2x.openmx.vps_table); cif2x cannot generate "
            "OpenMX input for a structure that contains it. To support the "
            "element, a row for it has to be added to the table.")
    if variant is None:
        return rows[0]
    variant = str(variant).upper()
    for v in rows:
        if v[1].upper() == variant or v[1].upper().endswith(variant):
            return v
    raise InputValidationError(
        f"OpenMX: no pseudopotential variant '{variant}' for {elem}; available: "
        + ", ".join(v[1] for v in rows))


def _vps_variants(elem):
    return [v[1] for v in VPS_TABLE if v[0] == elem]

class Content(CaseInsensitiveDict):
    # def __init__(self):
    #     super().__init__()

    # def __getitem__(self, item):
    #     return self.get(item, None)

    # def as_dict(self):
    #     d = { k: v for k, v in self.items() }
    #     return d

    @classmethod
    def from_dict(cls, d):
        return cls(**d)

    def serialize(self):
        return serializer(self.as_dict())

    @classmethod
    def deserialize(cls, str):
        d = deserializer(str)
        return Content.from_dict(d)

    def __str__(self):
        return self.to_str()

    def to_str(self):
        def _smart_value(x):
            if isinstance(x, int):
                return str(x)
            elif isinstance(x, float):
                if abs(x) < 1.0e-4 and not x == 0.0:
                    return "{:.6e}".format(x)
                else:
                    return "{:.6f}".format(x)
            else:
                return x

        buf = ""
        for k, v in self.items():
            kk = str(k)
            if v is None:
                # a keyword left blank is not written; Struct2OpenMX reports
                # it once, this method may be called any number of times
                continue
            elif isinstance(v, list):
                if len(v) > 0 and isinstance(v[0], list):
                    # block style
                    buf += "<{}\n".format(kk)
                    for vv in v:
                        buf += "  ".join([_smart_value(t) for t in vv]) + "\n"
                    buf += "{}>\n".format(kk)
                else:
                    buf += "{:30s} {}\n".format(kk, " ".join([_smart_value(t) for t in v]))
            else:
                buf += "{:30s} {}\n".format(kk, _smart_value(v))
        return buf

    @classmethod
    def from_file(cls, input_file):
        def _smart_type(x):
            if isinstance(x, dict):
                return { k: _smart_type(v) for k,v in x.items() }
            if isinstance(x, list):
                return [ _smart_type(t) for t in x ]
            try:
                t = int(x)
                return t
            except ValueError:
                pass
            try:
                t = float(x)
                return t
            except ValueError:
                pass
            return str(x)

        with open(input_file, "r") as fp:
            lines = fp.readlines()

        def _fault(message, lineno=None):
            where = f"template file {input_file}"
            if lineno is not None:
                where += f", line {lineno}"
            return InputValidationError(f"{where}: {message}")

        content = cls()

        in_block, blk, blk_key, blk_line = False, [], "", 0

        for lineno, line in enumerate(lines, 1):
            words = line.split("#")[0].split()
            if not words:
                continue

            if in_block:
                if words[0].endswith(">"):  # end block
                    # OpenMX keywords are case-insensitive
                    if words[0][:-1].lower() != blk_key.lower():
                        raise _fault(
                            f"the block '<{blk_key}' (line {blk_line}) is closed "
                            f"by '{words[0]}'; expected '{blk_key}>'.", lineno)
                    content[blk_key] = blk
                    in_block, blk, blk_key = False, [], ""
                else:
                    blk.append([_smart_type(t) for t in words])
            else:
                if words[0].startswith("<"):   # start block
                    blk_key = words[0][1:]
                    if not blk_key:
                        raise _fault("a block starts with '<' but has no name "
                                     "('<Keyword' is expected).", lineno)
                    in_block, blk_line = True, lineno
                elif len(words) == 1:
                    raise _fault(f"the keyword '{words[0]}' has no value.", lineno)
                elif len(words) > 2:
                    content[words[0]] = [_smart_type(t) for t in words[1:]]
                else:
                    content[words[0]] = _smart_type(words[1])

        if in_block:
            raise _fault(f"the block '<{blk_key}' that starts at line {blk_line} "
                         f"is not closed ('{blk_key}>' is missing).")

        return content

class Struct2OpenMX:
    def __init__(self, info, struct):
        logger.debug("__init__")
        self.info = info
        self.struct = struct

        if struct.is_composite:
            raise InputValidationError(
                "the structure has partially occupied (disordered) sites, which "
                "OpenMX input generation does not support; use an ordered "
                "structure (cif2x-sqs makes one from this structure) or the "
                "akaikkr target.")

        # optional.vps_variant: {element: "H" | "S" | full VPS name}
        optional = self.info.get("optional") or {}
        self.vps_variant = optional.get("vps_variant") or {}
        if not isinstance(self.vps_variant, dict):
            raise InputValidationError(
                "optional.vps_variant must be a mapping of element to variant "
                "(for example {Fe: S}).")

        # setup content from input params and template
        self.content = self._setup_content()

        # expand list
        self.contents = inflate(self.content)
        for key, content in self.contents:
            logger.debug("content {}: {}".format(key, content))
            self._fill_content(content)

        # A keyword left blank is not written. Said here, once per task and
        # after the generated keywords are filled in: to_str() runs for every
        # member of a parameter set (and for debug output), and a blank
        # keyword that cif2x generates, such as Atoms.Number, does get a value.
        if self.contents:
            for key, value in self.contents[0][1].items():
                if value is None:
                    logger.warning(f"OpenMX: the keyword '{key}' has no value; it "
                                   "is not written to the input file.")

    def write_input(self, filename, dirname, dry_run=False):
        for key, content in self.contents:
            logger.debug(f"write_input: key=\"{key}\"")
            if dry_run:
                dryrun_emit(Path(dirname, key, filename), content.to_str())
            else:
                os.makedirs(Path(dirname, key), exist_ok=True)
                with open(Path(dirname, key, filename), "w") as fp:
                    fp.write(content.to_str())

    def _setup_content(self):
        logger.debug("_setup_template")
        if "template" in self.info:
            try:
                cnt = Content.from_file(self.info["template"])
            except OSError as e:
                raise InputValidationError(
                    f"cannot read template file {self.info['template']}: {e}") from e
        else:
            cnt = Content()
        if "optional" in self.info and self.info["optional"] is not None:
            if "data_path" in self.info["optional"]:
                cnt.update({"DATA.PATH": self.info["optional"]["data_path"]})
        if "content" in self.info and self.info["content"] is not None:
            cnt.update(self.info["content"])
        return cnt

    def _fill_content(self, content):
        self._fill_system_name(content)
        self._fill_species(content)
        self._fill_atoms(content)
        if self.struct.is_isolated and self.struct.is_cellshape_auto:
            pass
        else:
            self._fill_unitvectors(content)

    def _fill_system_name(self, content):
        if "system.name" not in content:
            basename = os.path.splitext(os.path.basename(self.struct.cif_file))[0]
            content["system.name"] = basename
            logger.info("system.name={}".format(basename))

    def _fill_species(self, content):
        precision = self.info.get("precision", "quick")
        prec_table = { "quick": 3, "standard": 4, "precise": 5 }
        if precision not in prec_table:
            raise InputValidationError(
                f"precision must be one of quick, standard, precise (got {precision!r}).")
        prec = prec_table[precision]

        # OpenMX species are elements; magnetic structure data split the atom
        # types by moment, so collapse to the distinct elements in order
        elements = list(dict.fromkeys(self.struct.elem_names))
        content["Species.Number"] = len(elements)

        tbl = []
        for atom in elements:
            variant = self.vps_variant.get(atom)
            variants = _vps_variants(atom)
            if variant is None and len(variants) > 1:
                logger.info(f"OpenMX: {atom} has pseudopotential variants "
                            f"{', '.join(variants)}; using {variants[0]} "
                            "(choose with optional.vps_variant)")
            entry = _lookup_vps_table(atom, variant)
            tbl.append([atom, entry[prec], entry[1]])
        content["Definition.of.Atomic.Species"] = tbl

    def _fill_atoms(self, content):
        content["Atoms.Number"] = len(self.struct.atoms)
        content["Atoms.SpeciesAndCoordinates.Unit"] = "Ang"

        # initial spin: the valence electrons split as (N+m)/2 up, (N-m)/2 down
        # from the collinear moment m of the structure data
        is_mag = self.struct.is_mag
        if is_mag and not self.struct._are_collinear():
            raise InputValidationError(
                "the structure data carry non-collinear magnetic moments; cif2x "
                "generates OpenMX initial spins only for collinear moments. Write "
                "Atoms.SpeciesAndCoordinates by hand for a non-collinear run.")
        moments = self.struct.collinear_moments() if is_mag else None

        tbl = []
        species = self.struct.structure.species
        for idx, (atom, coords) in enumerate(zip(species, self.struct.structure.cart_coords)):
            entry = _lookup_vps_table(atom.symbol, self.vps_variant.get(atom.symbol))
            nv = entry[2]
            m = moments[idx] if is_mag else 0.0
            up, down = (nv + m) / 2, (nv - m) / 2
            if up < 0 or down < 0:
                raise InputValidationError(
                    f"atom {idx+1} ({atom.symbol}): moment {m:.3f} muB exceeds the "
                    f"{nv:g} valence electrons of its pseudopotential.")
            # drop floating-point noise (e.g. 4.5e-16) like the unit vectors do
            coords = [ 0.0 if abs(x) < 1.0e-12 else float(x) for x in coords ]
            tbl += [[(idx+1), atom.symbol, *coords, up, down]]

        content["Atoms.SpeciesAndCoordinates"] = tbl
        if is_mag and "scf.SpinPolarization" not in content:
            content["scf.SpinPolarization"] = "on"
            logger.info("scf.SpinPolarization = on set from the magnetic structure data")

    def _fill_unitvectors(self, content):
        if self.struct.is_isolated and self.struct.is_cellshape_auto:
            logger.info("Atoms.UnitVectors omitted: autoshape")
        else:
            content["Atoms.UnitVectors.Unit"] = "Ang"
            mat = self.struct.structure.lattice.matrix
            mat = np.where(np.abs(mat) < 1.0e-12, 0.0, mat)
            content["Atoms.UnitVectors"] = [ list(x) for x in mat ]
