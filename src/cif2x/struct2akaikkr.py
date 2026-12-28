
import os
from pathlib import Path
#from pymatgen.io.vasp import VaspInput, Incar, Poscar, Potcar, Kpoints
#from monty.io import zopen
#from monty.os.path import zpath
import copy

from cif2x.input_validator import InputValidationError
from cif2x.utils import dryrun_emit, inflate, serializer, deserializer

from cif2x.akaikkr.cif2kkr import struct2kkrparam
from cif2x.akaikkr.read_input import read_input_file
from cif2x.akaikkr.make_input import make_inputcard

import logging
logger = logging.getLogger(__name__)

class Content:
    def __init__(self, **kwargs):
        self.content = {}
        for k,v in kwargs.items():
            self.content[k] = v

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

def write_content(content, output_file):
    card = make_inputcard(content.as_dict())
    with open(output_file, "w") as fp:
        fp.write(card)


class Struct2AkaiKKR:
    def __init__(self, info, struct):
        logger.debug("__init__")
        self.info = info
        self.struct = struct

        # setup content from input params and template
        self.content = self._setup_content()

        # go decides what kind of run it is and has no default; without it
        # the input file cannot be written
        go = self.content["go"]
        if not isinstance(go, str) or not go.strip():
            raise InputValidationError(
                "AkaiKKR: 'go' is not given. Give it in the template or in "
                "content (for example 'go: go').")

        # expand list
        self.contents = inflate(self.content)
        for key, content in self.contents:
            logger.debug("content {}: {}".format(key, content.content))

    def write_input(self, filename, dirname, dry_run=False):
        for key, content in self.contents:
            logger.debug(f"write_input: key=\"{key}\"")
            if dry_run:
                dryrun_emit(Path(dirname, key, filename), make_inputcard(content.as_dict()))
            else:
                os.makedirs(Path(dirname, key), exist_ok=True)
                write_content(content, Path(dirname, key, filename))

    def _setup_content(self):
        logger.debug("_setup_content")

        if "template" in self.info:
            try:
                infile = read_input_file(Path(self.info["template"]))
            except OSError as e:
                raise InputValidationError(
                    f"cannot read template file {self.info['template']}: {e}") from e
        else:
            infile = None

        if "content" in self.info:
            def _fold(d):
                if isinstance(d, dict):
                    return { k.lower(): _fold(v) for k, v in d.items() }
                else:
                    return d
            content = _fold(self.info["content"])
        else:
            content = None

        optional = self.info.get("optional") or {}
        if "workdir" in optional or "workdir" in self.info:
            logger.info("optional.workdir is accepted but no longer used: "
                        "the structure is converted in memory, without a temporary file")

        struct_data = struct2kkrparam(self.struct.structure)

        tbl = {}
        if infile is not None:
            tbl.update(infile)
        if content is not None:
            tbl.update(content)

        if struct_data is not None:
            # if brvtyp is given in input parameter and is "aux",
            # use that value instead of overwriting by cif data.
            if isinstance(tbl.get("brvtyp"), str) and "aux" in tbl["brvtyp"]:
                pass
            else:
                tbl["brvtyp"] = struct_data["brvtyp"]

            # lattice parameters are overwritten by cif data.
            for key in ["a","c/a","b/a","alpha","beta","gamma","r1","r2","r3"]:
                tbl[key] = struct_data[key]
            for key in ["angl"]:
                tbl.pop(key, None)

            # type parameters: overwrite following parameters.
            for key in ["ntyp", "type", "ncmp", "mxl", "anclr", "conc"]:
                tbl[key] = copy.deepcopy(struct_data[key])
            #   rmt and field may be given in input parameters, as a list
            #   with one value per type. Anything else is not used; that is
            #   said when the value comes from content (a template normally
            #   holds the values of its placeholder structure).
            ntyp = len(struct_data["type"])
            for key in ["rmt", "field"]:
                value = tbl.get(key)
                if isinstance(value, (list, tuple)) and len(value) == ntyp:
                    pass
                else:
                    given = content.get(key) if content is not None else None
                    if given is not None and given != [] and given != "":
                        if isinstance(given, (list, tuple)):
                            what = "has {} value{}".format(len(given), "" if len(given) == 1 else "s")
                        else:
                            what = "is not a list"
                        logger.warning(
                            f"AkaiKKR: '{key}' in content {what}, but the structure "
                            f"has {ntyp} types; it is not used. Give a list with one "
                            "value per type, in the order of the types (see the "
                            "output of --dry-run).")
                    tbl[key] = copy.deepcopy(struct_data[key])

            # atom parameters: overwrite
            for key in ["natm", "atmicx"]:
                tbl[key] = copy.deepcopy(struct_data[key])

            # kpath parameters: keep each user-provided value (an explicit
            # value, including an empty list, is respected); fill from cif data
            # only when the key is absent or None. Done per key so overriding
            # only kpath still backfills kdiv/fmt from the cif data.
            if "kpath" in struct_data:
                for k in ["kpath", "kdiv", "fmt"]:
                    if k in struct_data and (k not in tbl or tbl[k] is None):
                        tbl[k] = copy.deepcopy(struct_data[k])

        logger.debug("content: {}".format(tbl))

        return Content(**tbl)
