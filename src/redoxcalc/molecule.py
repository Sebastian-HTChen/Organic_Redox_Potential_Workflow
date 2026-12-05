"""Minimal XYZ handling for composition and electron-count validation.

XYZ does not encode bonds. Phase 1 deliberately uses it only to validate atom
counts and spin/electron parity; it does not infer protonation or connectivity.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
import math
from pathlib import Path
import re

from .errors import StructureError

try:  # RDKit supplies the periodic table in a normal project installation.
    from rdkit import Chem

    _PERIODIC_TABLE = Chem.GetPeriodicTable()
except ImportError:  # Keep Phase 1 validation runnable in minimal test setups.
    _PERIODIC_TABLE = None

_ELEMENTS = (
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
    "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce "
    "Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn "
    "Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh "
    "Fl Mc Lv Ts Og"
).split()
_FALLBACK_ATOMIC_NUMBERS = {symbol: index for index, symbol in enumerate(_ELEMENTS, start=1)}


@dataclass(frozen=True)
class XYZStructure:
    """Parsed atom symbols and Cartesian coordinates from one XYZ file."""

    path: Path
    symbols: tuple[str, ...]
    counts: Counter[str]

    @property
    def formula(self) -> str:
        """Return a simple Hill-system formula for diagnostics."""
        order = (["C", "H"] if "C" in self.counts else []) + sorted(
            symbol for symbol in self.counts if symbol not in {"C", "H"}
        )
        if "C" not in self.counts:
            order = sorted(self.counts)
        return "".join(
            symbol + (str(self.counts[symbol]) if self.counts[symbol] != 1 else "")
            for symbol in order
        )

    def nuclear_electron_count(self, charge: int) -> int:
        """Compute total molecular electrons from the nuclei and charge."""
        return sum(atomic_number(symbol) for symbol in self.symbols) - charge


def atomic_number(symbol: str) -> int:
    """Return an element's atomic number, using RDKit when installed."""
    if _PERIODIC_TABLE is not None:
        try:
            number = int(_PERIODIC_TABLE.GetAtomicNumber(symbol))
        except RuntimeError:  # RDKit raises for unknown symbols instead of returning 0
            number = 0
        if number > 0:
            return number
    elif symbol in _FALLBACK_ATOMIC_NUMBERS:
        return _FALLBACK_ATOMIC_NUMBERS[symbol]
    raise StructureError(f"Unknown or unsupported element symbol: {symbol!r}")


def parse_xyz(path: Path | str) -> XYZStructure:
    """Read a strict, standard XYZ file and validate symbols and coordinates."""
    xyz_path = Path(path)
    try:
        lines = xyz_path.read_text(encoding="utf-8").splitlines()
    except OSError as exc:
        raise StructureError(f"Cannot read XYZ file {xyz_path}: {exc}") from exc
    if len(lines) < 2:
        raise StructureError(f"XYZ file {xyz_path} must contain an atom count and comment line")
    try:
        atom_count = int(lines[0].strip())
    except ValueError as exc:
        raise StructureError(f"First line of {xyz_path} must be an integer atom count") from exc
    if atom_count <= 0:
        raise StructureError(f"XYZ atom count in {xyz_path} must be positive")
    atom_lines = lines[2:]
    if len(atom_lines) != atom_count:
        raise StructureError(
            f"XYZ file {xyz_path} declares {atom_count} atoms but contains {len(atom_lines)} atom records"
        )

    symbols: list[str] = []
    symbol_pattern = re.compile(r"^[A-Z][a-z]?$")
    for line_number, line in enumerate(atom_lines, start=3):
        fields = line.split()
        if len(fields) < 4:
            raise StructureError(f"Malformed XYZ atom record at {xyz_path}:{line_number}")
        symbol = fields[0]
        if not symbol_pattern.fullmatch(symbol):
            raise StructureError(f"Invalid element symbol at {xyz_path}:{line_number}: {symbol!r}")
        atomic_number(symbol)
        try:
            xyz = tuple(float(item) for item in fields[1:4])
        except ValueError as exc:
            raise StructureError(f"Invalid coordinate at {xyz_path}:{line_number}") from exc
        if not all(math.isfinite(value) for value in xyz):
            raise StructureError(f"Non-finite coordinate at {xyz_path}:{line_number}")
        symbols.append(symbol)
    return XYZStructure(path=xyz_path, symbols=tuple(symbols), counts=Counter(symbols))
