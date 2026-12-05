"""Electronic-state preparation for one-electron (0H+/1e-) redox workflows.

A *parent* structure (the uploaded XYZ, with user-declared charge q and spin
multiplicity M) defines up to three fixed-geometry-start electronic states:

* parent   : charge q,     multiplicity M
* reduced  : charge q - 1, multiplicity M_red (one electron added)
* oxidized : charge q + 1, multiplicity M_ox  (one electron removed)

Both couples are expressed with the reduction-potential convention:

* reduction couple: parent  + e- -> reduced     E(P/P-)
* oxidation couple: oxidized + e- -> parent     E(P+/P)  (= oxidation potential of P)

XYZ coordinates carry no bond orders or formal-charge distribution. Only
electron-count/multiplicity parity is checked here; whether the requested
spin state is the ground state is a chemical judgement left to the user.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from itertools import combinations
import math
from pathlib import Path
from typing import Literal

from .config import validate_spin_multiplicity
from .errors import ConfigurationError, StructureError
from .molecule import XYZStructure, parse_xyz

Mode = Literal["reduction", "oxidation", "both"]
MODES: tuple[str, ...] = ("reduction", "oxidation", "both", "parent")
# "parent": only the given state (e.g. a protonated species for pH-dependent potentials); no couple.
# Legacy CLI value: `--mode one-electron` means both couples.
MODE_ALIASES = {"one-electron": "both"}

REDUCTION_COUPLE = "reduction_couple"
OXIDATION_COUPLE = "oxidation_couple"
LEGACY_REACTION_NAMES = {
    "neutral_to_radical_anion_reduction": REDUCTION_COUPLE,
    "radical_cation_to_neutral_reduction": OXIDATION_COUPLE,
}

# Directory names used by the first CLI version for the default closed-shell case.
_LEGACY_STATE_NAMES = {
    ("parent", 0, 1): "neutral_singlet",
    ("reduced", -1, 2): "radical_anion_doublet",
    ("oxidized", 1, 2): "radical_cation_doublet",
}

MAX_ATOMS = 500
MIN_INTERATOMIC_DISTANCE_ANGSTROM = 0.5
MAX_MULTIPLICITY = 7


def normalize_mode(mode: str) -> str:
    value = MODE_ALIASES.get(mode, mode)
    if value not in MODES:
        raise ConfigurationError(f"Unsupported mode {mode!r}; use reduction, oxidation, both, or parent")
    return value


def normalize_reaction_name(name: str) -> str:
    return LEGACY_REACTION_NAMES.get(name, name)


@dataclass(frozen=True)
class ElectronicState:
    name: str
    role: Literal["parent", "reduced", "oxidized"]
    charge: int
    multiplicity: int
    electron_count: int
    description: str
    multiplicity_source: Literal["user", "default", "override"]

    @property
    def unpaired_electrons(self) -> int:
        return self.multiplicity - 1

    def to_dict(self) -> dict:
        data = asdict(self)
        data["unpaired_electrons"] = self.unpaired_electrons
        data["reference"] = "RKS" if self.multiplicity == 1 else "UKS"
        return data


@dataclass(frozen=True)
class RedoxCouple:
    name: str
    oxidized_state: str
    reduced_state: str
    label: str

    @property
    def reaction(self) -> str:
        return f"{self.oxidized_state} + e- -> {self.reduced_state}"


def state_name(role: str, charge: int, multiplicity: int) -> str:
    legacy = _LEGACY_STATE_NAMES.get((role, charge, multiplicity))
    if legacy:
        return legacy
    sign = "p" if charge > 0 else "m" if charge < 0 else ""
    return f"{role}_q{sign}{abs(charge)}_m{multiplicity}"


def _describe(role: str, charge: int, multiplicity: int) -> str:
    spin = {1: "singlet", 2: "doublet", 3: "triplet", 4: "quartet", 5: "quintet"}.get(
        multiplicity, f"multiplicity {multiplicity}"
    )
    kind = {"parent": "parent", "reduced": "one-electron-reduced", "oxidized": "one-electron-oxidized"}[role]
    return f"{kind} state, charge {charge:+d}, {spin}"


def default_multiplicity(electron_count: int) -> int:
    """Lowest multiplicity compatible with the electron count (1 or 2)."""
    return 1 if electron_count % 2 == 0 else 2


def validate_geometry(xyz: Path | str, max_atoms: int = MAX_ATOMS) -> XYZStructure:
    """Strict XYZ parsing plus atom-count and atom-overlap checks."""
    path = Path(xyz)
    structure = parse_xyz(path)
    if len(structure.symbols) < 2:
        raise ConfigurationError("A molecule XYZ must contain at least two atoms")
    if len(structure.symbols) > max_atoms:
        raise ConfigurationError(f"XYZ has {len(structure.symbols)} atoms; the limit is {max_atoms}")
    lines = path.read_text(encoding="utf-8").splitlines()
    coords = [tuple(float(v) for v in line.split()[1:4]) for line in lines[2 : 2 + len(structure.symbols)]]
    for (i, a), (j, b) in combinations(enumerate(coords), 2):
        distance = math.dist(a, b)
        if distance < MIN_INTERATOMIC_DISTANCE_ANGSTROM:
            raise StructureError(
                f"Atoms {i + 1} ({structure.symbols[i]}) and {j + 1} ({structure.symbols[j]}) are "
                f"{distance:.3f} Å apart; check that the XYZ uses Ångström and has no duplicated atoms"
            )
    return structure


def _check_multiplicity(structure: XYZStructure, charge: int, multiplicity: int, label: str) -> None:
    if not isinstance(multiplicity, int) or multiplicity < 1 or multiplicity > MAX_MULTIPLICITY:
        raise ConfigurationError(f"{label}: multiplicity must be an integer from 1 to {MAX_MULTIPLICITY}")
    validate_spin_multiplicity(structure, charge, multiplicity, label)


def derive_states(
    structure: XYZStructure,
    mode: str,
    parent_charge: int = 0,
    parent_multiplicity: int = 1,
    reduced_multiplicity: int | None = None,
    oxidized_multiplicity: int | None = None,
) -> list[ElectronicState]:
    """Return validated parent/reduced/oxidized states for the requested mode."""
    mode = normalize_mode(mode)
    if not isinstance(parent_charge, int) or abs(parent_charge) > 10:
        raise ConfigurationError("parent charge must be an integer between -10 and +10")
    _check_multiplicity(structure, parent_charge, parent_multiplicity, "parent state")
    states = [
        ElectronicState(
            name=state_name("parent", parent_charge, parent_multiplicity), role="parent",
            charge=parent_charge, multiplicity=parent_multiplicity,
            electron_count=structure.nuclear_electron_count(parent_charge),
            description=_describe("parent", parent_charge, parent_multiplicity), multiplicity_source="user",
        )
    ]
    derived = []
    if mode in ("reduction", "both"):
        derived.append(("reduced", parent_charge - 1, reduced_multiplicity))
    elif reduced_multiplicity is not None:
        raise ConfigurationError("reduced-state multiplicity given but reduction was not requested")
    if mode in ("oxidation", "both"):
        derived.append(("oxidized", parent_charge + 1, oxidized_multiplicity))
    elif oxidized_multiplicity is not None:
        raise ConfigurationError("oxidized-state multiplicity given but oxidation was not requested")
    for role, charge, override in derived:
        electrons = structure.nuclear_electron_count(charge)
        if electrons <= 0:
            raise ConfigurationError(f"{role} state would have {electrons} electrons")
        multiplicity = override if override is not None else default_multiplicity(electrons)
        _check_multiplicity(structure, charge, multiplicity, f"{role} state")
        states.append(ElectronicState(
            name=state_name(role, charge, multiplicity), role=role, charge=charge,
            multiplicity=multiplicity, electron_count=electrons,
            description=_describe(role, charge, multiplicity),
            multiplicity_source="override" if override is not None else "default",
        ))
    return states


def state_warnings(states: list[ElectronicState]) -> list[str]:
    """Chemistry caveats the user should consider; never fatal."""
    notes = []
    for state in states:
        if state.role != "parent" and state.multiplicity_source == "default" and state.multiplicity == 1:
            notes.append(
                f"{state.name}: low-spin singlet assumed by default; a triplet (multiplicity 3) may be "
                "lower in energy for this even-electron state. Consider an expert override."
            )
        if state.multiplicity >= 3:
            notes.append(f"{state.name}: high-spin state (multiplicity {state.multiplicity}) requested.")
    parent = states[0]
    for state in states[1:]:
        if abs(state.multiplicity - parent.multiplicity) != 1:
            notes.append(
                f"{state.name}: multiplicity {state.multiplicity} differs from the parent ({parent.multiplicity}) "
                "by more than one; adding/removing one electron changes S by 1/2, so this compares "
                "different spin manifolds (thermodynamically allowed only if each is the ground state)."
            )
    if parent.multiplicity != 1:
        notes.append("Parent is open-shell; check that the requested multiplicity is the ground state.")
    return notes


def couples_for(states: list[ElectronicState]) -> list[RedoxCouple]:
    by_role = {state.role: state for state in states}
    parent = by_role["parent"]
    couples = []
    if "reduced" in by_role:
        couples.append(RedoxCouple(REDUCTION_COUPLE, parent.name, by_role["reduced"].name,
                                   "reduction couple E(P/P-): parent + e- -> reduced"))
    if "oxidized" in by_role:
        couples.append(RedoxCouple(OXIDATION_COUPLE, by_role["oxidized"].name, parent.name,
                                   "oxidation couple E(P+/P): oxidized + e- -> parent"))
    return couples
