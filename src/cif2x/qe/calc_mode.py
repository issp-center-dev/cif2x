import logging
logger = logging.getLogger(__name__)

import numpy as np

from .cards import (generate_atomic_positions, generate_atomic_species,
                    generate_cell_parameters, generate_k_points)
from .tools import is_empty_key
from cif2x.input_validator import InputValidationError

def create_modeproc(mode, qe):
    if mode in ["scf", "nscf", "relax", "vc-relax", "bands"]:
        modeproc = QEmode_pw(qe)
    else:
        modeproc = QEmode_generic(qe)
    return modeproc

class QEmode_base:
    def __init__(self, qe):
        self.qe = qe
        self.card_table = {}

    def update_namelist(self, content):
        pass
        
    def update_cards(self, content):
        if not content.cards:
            return
        new_cards = {}
        for key, card in content.cards.items():
            logger.debug(f"update_cards: {key}")
            if card is not None and not isinstance(card, dict):
                raise InputValidationError(
                    f"content.{key} must be a mapping (for example "
                    f"'option: ...') or left blank, got {card!r}.")
            if key in self.card_table.keys() and self.card_table[key] is not None:
                proc = self.card_table[key]
                logger.debug(f"card_input = {card}")
                # a bare "K_POINTS:" in YAML parses to None: generate with defaults
                d = proc(self.qe, card if card is not None else {})
                logger.debug(f"card_result = {d}")
                new_cards[key] = d
            else:
                # no generator for this card (e.g. generic/non-pw modes, or a
                # card supplied verbatim in the template): pass it through
                # unchanged rather than dropping it.
                logger.debug(f"card {key} has no generator; passed through")
                new_cards[key] = card
        content.cards = new_cards

class QEmode_generic(QEmode_base):
    def __init__(self, qe):
        super().__init__(qe)
        pass

    def update_namelist(self, content):
        super().update_namelist(content)

    def update_cards(self, content):
        super().update_cards(content)

class QEmode_pw(QEmode_base):
    def __init__(self, qe):
        super().__init__(qe)

        self.card_table = {
            'CELL_PARAMETERS': generate_cell_parameters,
            'ATOMIC_SPECIES': generate_atomic_species,
            'ATOMIC_POSITIONS': generate_atomic_positions,
            'K_POINTS': generate_k_points,
        }

    def update_namelist(self, content):
        system = content.namelist.get("system") if content.namelist else None
        if not isinstance(system, dict):
            # pw.x cannot run without a &system namelist (ecutwfc, nat and
            # ntyp live there); a bare "system:" in YAML parses to None and
            # is equally unusable: reject instead of emitting invalid input
            raise InputValidationError(
                "pw.x input requires a &system namelist; add one to the "
                "template or content.namelist.system")
        if "control" in content.namelist and content.namelist["control"] is None:
            # a blank "control:" asks for the namelist with what cif2x fills
            # in (calculation), like a card left blank
            content.namelist["control"] = {}
        self._update_struct_info(content)
        self._update_cutoff_info(content)
        self._update_nspin_info(content)
        self._update_nbnd_info(content)
        self._update_mode_info(content)
        self._update_control_info(content)

    def update_cards(self, content):
        super().update_cards(content)
        
    def _update_mode_info(self, content):
        if "control" in content.namelist:
            if "calculation" in content.namelist["control"] and content.namelist["control"]["calculation"] is not None:
                logger.warning("overwrite calculation to {}".format(self.qe.mode))
            content.namelist["control"]["calculation"] = self.qe.mode

    def _update_control_info(self, content):
        if "control" in content.namelist:
            if is_empty_key(content.namelist["control"], "pseudo_dir"):
                content.namelist["control"]["pseudo_dir"] = self.qe.pseudo_dir
            
    def _update_struct_info(self, content):
        if "system" in content.namelist:
            if "ibrav" in content.namelist["system"]:
                for x in ["a", "b", "c", "cosab", "cosac", "cosbc", "celldm"] + ["celldm({})".format(i+1) for i in range(6)]:
                    if x in content.namelist["system"]:
                        del content.namelist["system"][x]
                if self.qe.struct.use_ibrav:
                    logger.debug("struct.system = {}".format(self.qe.struct.system))
                    content.namelist["system"].update(self.qe.struct.system)
                else:
                    content.namelist["system"]["ibrav"] = 0
            if "nat" in content.namelist["system"]:
                content.namelist["system"]["nat"] = len(self.qe.struct.atoms)
            if "ntyp" in content.namelist["system"]:
                content.namelist["system"]["ntyp"] = len(self.qe.struct.atom_types)

    def _update_cutoff_info(self, content):
        system = content.namelist["system"]
        # a cutoff given by the user goes to the input as it is: reject what
        # is not a number, and turn a numeric string ("100") into a number so
        # that it is not rendered as a quoted Fortran string
        for key in ("ecutwfc", "ecutrho"):
            value = system.get(key)
            if value is None:
                continue
            try:
                number = float(value)
            except (TypeError, ValueError):
                number = None
            if number is None or isinstance(value, bool):
                raise InputValidationError(
                    "content.namelist.system.{} must be numeric, "
                    "got {!r}".format(key, value))
            if isinstance(value, str):
                system[key] = number
        # ecutwfc is mandatory for pw.x: fill it also when the template
        # omits the key entirely, not only on a blank placeholder
        wfc_absent = "ecutwfc" not in system
        need_wfc = wfc_absent or system["ecutwfc"] is None
        # an absent ecutrho normally means "leave it to pw.x", but when the
        # template carries no cutoff keys at all it has no say on cutoffs,
        # so a suggested ecutrho (vital for ultrasoft pseudos) is resolved too
        need_rho = is_empty_key(system, "ecutrho") or \
            (wfc_absent and "ecutrho" not in system)
        if need_wfc or need_rho:
            known_wfc = None
            if not need_wfc:
                # the user-supplied value (checked above) feeds the
                # 4*ecutwfc floor; it is written as a float, as before
                known_wfc = float(system["ecutwfc"])
                system["ecutwfc"] = known_wfc
            ecutwfc, ecutrho = self.qe._find_cutoff_info(need_wfc, need_rho,
                                                         known_wfc)
            if need_wfc:
                system["ecutwfc"] = ecutwfc
            if need_rho:
                if ecutrho is None:
                    # ecutrho is optional in QE: drop the key and let
                    # pw.x default to 4*ecutwfc
                    system.pop("ecutrho", None)
                else:
                    system["ecutrho"] = ecutrho

    def _update_nspin_info(self, content):
        if "system" in content.namelist:
            for k in ["nspin", "noncolin", "lspinorb"]:
                if k in content.namelist["system"]:
                    del content.namelist["system"][k]
            if self.qe.is_col:
                content.namelist["system"]["nspin"] = 2
            elif self.qe.is_noncol:
                content.namelist["system"]["noncolin"] = True
            else:
                pass
            if self.qe.is_soc:
                content.namelist["system"]["lspinorb"] = True
            if self.qe.struct.is_mag and (self.qe.is_col or self.qe.is_noncol):
                self._update_magnetization_info(content)

    def _update_magnetization_info(self, content):
        """Write starting_magnetization(i) (and angle1/angle2 for noncollinear
        runs) from the magnetic moments of the structure data.

        QE's starting_magnetization is the spin polarization as a fraction of
        the valence charge, so the moment (in Bohr magnetons) is divided by the
        valence charge of the pseudopotential (see Struct2QE._find_elem_zvalence).
        Keys already given by the user (a literal ``starting_magnetization(i)``
        or a bare ``starting_magnetization`` list) are left untouched.
        """
        system = content.namelist["system"]
        struct = self.qe.struct
        if "starting_magnetization" in system:
            logger.info("starting_magnetization given as a list; not generated from the structure")
            return
        noncol = self.qe.is_noncol
        vecs = struct.vector_moments(per_type=True)
        scalars = struct.collinear_moments(per_type=True)
        for i, ename in enumerate(struct.elem_names, start=1):
            key = f"starting_magnetization({i})"
            if system.get(key) is not None:
                logger.info(f"{key} given explicitly; kept")
                continue
            vec = np.array(vecs[i - 1], dtype=float)
            mag = float(np.linalg.norm(vec)) if noncol else scalars[i - 1]
            if abs(mag) < 1.0e-8:
                continue
            zval = self.qe._find_elem_zvalence(ename, i)
            value = mag / zval
            if abs(value) > 1.0:
                logger.warning(f"{key}: moment {mag:.3f} muB exceeds the valence "
                               f"charge {zval:g} of {ename}; clipped to {np.sign(value):+.0f}")
                value = float(np.sign(value))
            system[key] = round(value, 6)
            if noncol:
                theta = float(np.degrees(np.arccos(np.clip(vec[2] / mag, -1.0, 1.0))))
                phi = float(np.degrees(np.arctan2(vec[1], vec[0])))
                for akey, aval in ((f"angle1({i})", theta), (f"angle2({i})", phi)):
                    if system.get(akey) is None:
                        system[akey] = round(aval, 6)

    def _update_nbnd_info(self, content):
        if "system" in content.namelist:
            if is_empty_key(content.namelist["system"], "nbnd"):
                content.namelist["system"]["nbnd"] = self.qe._find_nbnd_info()
