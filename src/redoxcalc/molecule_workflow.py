"""Reusable single-molecule charge-state workflow (``redoxcalc molecule`` and the GUI).

For one molecule supplied as XYZ with a declared parent charge/multiplicity,
this module runs independent ORCA calculations for the parent state and the
one-electron reduced and/or oxidized states (see :mod:`redoxcalc.states`).
Default for a closed-shell neutral organic molecule:

* neutral singlet           (charge  0, multiplicity 1)
* radical anion doublet     (charge -1, multiplicity 2)
* radical cation doublet    (charge +1, multiplicity 2)

Each state receives PBE0-D4/def2-SVP/SMD Opt+Freq followed by a higher-level
PBE0-D4/def2-TZVPP/SMD single point (methods are configurable). The two
one-electron, zero-proton couples are assembled in the reduction convention:

* reduction couple: ``parent + e- -> reduced``
* oxidation couple: ``oxidized + e- -> parent`` (E equals the oxidation potential of the parent)

The 2H+/2e- computational hydrogen electrode (CHE) is deliberately *not*
available here. Absolute potentials are reported only when a separately
configured 0H+/1e- electrode reference is supplied (a matched reference
reaction or an explicitly sourced absolute-SHE convention). Otherwise the
workflow reports Gibbs energies and reaction free energies only and states
that absolute redox potentials cannot yet be calculated.
"""

from __future__ import annotations

import csv
import hashlib
import json
import logging
import math
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from types import SimpleNamespace
from typing import Annotated, Literal

from pydantic import BaseModel, BeforeValidator, ConfigDict, Field, StrictInt, field_validator, model_validator
import yaml

from .config import MethodsConfig, ORCAConfig, ResourcesConfig
from .errors import ConfigurationError
from .molecule import XYZStructure
from .orca import _run_species, check_orca_version, detect_orca, parse_spin_expectation
from .phase3 import potential_from_absolute_she, potential_from_reference_reaction
from .states import (
    ElectronicState,
    OXIDATION_COUPLE,
    REDUCTION_COUPLE,
    couples_for,
    derive_states,
    normalize_mode,
    normalize_reaction_name,
    state_warnings,
    validate_geometry,
)
from .units import FARADAY_CONSTANT_C_PER_MOL, HARTREE_TO_KJ_PER_MOL

GAS_CONSTANT_J_PER_MOL_K = 8.314462618
STANDARD_PRESSURE_PA_1ATM = 101325.0

REACTION_NAMES = (REDUCTION_COUPLE, OXIDATION_COUPLE)
ReactionName = Annotated[
    Literal["reduction_couple", "oxidation_couple"],
    BeforeValidator(lambda value: normalize_reaction_name(value) if isinstance(value, str) else value),
]

# Output-directory markers written by the ox/red Phase 2/3 workflows. The molecule
# workflow refuses to write into such directories so earlier results stay untouched.
_FOREIGN_WORKFLOW_MARKERS = ("quantum_chemistry_summary.json", "ox", "red", "h2_gas", "redox_potentials.json")

# Approximate spherical-harmonic basis-function counts per atom (used only for the
# resource plan). Unknown element/basis combinations are reported as unknown.
_BASIS_FUNCTIONS = {
    "def2-svp": {"H": 5, "B": 14, "C": 14, "N": 14, "O": 14, "F": 14,
                 "Si": 18, "P": 18, "S": 18, "Cl": 18},
    "def2-tzvp": {"H": 6, "B": 31, "C": 31, "N": 31, "O": 31, "F": 31,
                  "Si": 37, "P": 37, "S": 37, "Cl": 37},
    "def2-tzvpp": {"H": 14, "B": 31, "C": 31, "N": 31, "O": 31, "F": 31,
                   "Si": 42, "P": 42, "S": 42, "Cl": 42},
}

_DEFAULT_MOLECULAR_STANDARD_STATE = "ORCA ideal-gas thermochemistry at 1 atm with SMD electronic solvation"


# --------------------------------------------------------------------------- settings


class ResultsDeltaGSource(BaseModel):
    """Take the reference ΔG from an earlier ``redoxcalc molecule`` run of a reference molecule."""

    model_config = ConfigDict(extra="forbid")

    results_json: Path
    reaction: ReactionName


_REFERENCE_REACTION_FIELDS = (
    "applies_to", "protons", "electrons", "reference_couple", "delta_g_uncertainty_kJ_mol",
    "experimental_potential_uncertainty_V", "solvent", "temperature_K", "molecular_standard_state",
)


class ReportedPotential(BaseModel):
    """An experimental potential exactly as published, before any electrode conversion."""

    model_config = ConfigDict(extra="forbid")

    value_V: float
    versus: str = Field(min_length=1)          # e.g. "Ag/AgCl (3 M NaCl)"
    potential_type: Literal["standard", "formal", "half_wave"]
    conditions: str = Field(min_length=1)      # electrolyte, pH, temperature as reported
    source: str = Field(min_length=1)


class ElectrodeConversion(BaseModel):
    """Explicitly sourced conversion of a reference-electrode scale to SHE."""

    model_config = ConfigDict(extra="forbid")

    electrode: str = Field(min_length=1)
    potential_V_vs_SHE: float
    uncertainty_V: float = Field(ge=0)
    source: str = Field(min_length=1)
    note: str | None = None
_ABSOLUTE_SHE_FIELDS = (
    "applies_to", "protons", "electrons", "absolute_she_potential_V", "absolute_she_uncertainty_V",
    "absolute_she_source", "absolute_she_sign_convention", "electron_gibbs_energy_kJ_mol",
    "electron_convention_source", "solvent", "temperature_K",
)


class ElectrodeReferenceConfig(BaseModel):
    """Separately configured electrode reference for 0H+/1e- reactions only.

    ``reference_reaction``: E_target = E_ref + (ΔG_ref - ΔG_target)/F, where both
    ΔG values are molecular reduction free energies (reduced minus oxidized,
    excluding the electron) computed with the same method/solvent/temperature.

    ``absolute_she``: E_target = -(ΔG_target - G(e-))/F - E_abs(SHE), with the
    electron Gibbs energy convention and the absolute SHE value both supplied
    and sourced explicitly (they must belong to the same convention).
    """

    model_config = ConfigDict(extra="forbid")

    convention: Literal["none", "reference_reaction", "absolute_she"] = "none"
    applies_to: list[ReactionName] | None = None
    protons: StrictInt | None = None
    electrons: StrictInt | None = None
    # reference_reaction fields
    reference_couple: str | None = None
    delta_g_kJ_mol: float | None = None
    delta_g_from_results: ResultsDeltaGSource | None = None
    delta_g_uncertainty_kJ_mol: float | None = None
    delta_g_source: str | None = None
    experimental_potential_V_vs_SHE: float | None = None
    experimental_potential_uncertainty_V: float | None = None
    experimental_potential_source: str | None = None
    experimental_reported: ReportedPotential | None = None
    electrode_conversion: ElectrodeConversion | None = None
    reference_caveats: list[str] = Field(default_factory=list)
    molecular_standard_state: str | None = None
    # absolute_she fields
    absolute_she_potential_V: float | None = None
    absolute_she_uncertainty_V: float | None = None
    absolute_she_source: str | None = None
    absolute_she_sign_convention: Literal["electrode_potential_vs_vacuum"] | None = None
    electron_gibbs_energy_kJ_mol: float | None = None
    electron_convention_source: str | None = None
    # shared
    solvent: str | None = None
    temperature_K: float | None = None

    def experimental_vs_she(self) -> tuple[float, float | None]:
        """Experimental reference potential vs SHE and its uncertainty (conversion included)."""
        if self.experimental_potential_V_vs_SHE is not None:
            return self.experimental_potential_V_vs_SHE, self.experimental_potential_uncertainty_V
        if self.experimental_reported is None or self.electrode_conversion is None:
            raise ValueError("no experimental reference potential configured")
        value = self.experimental_reported.value_V + self.electrode_conversion.potential_V_vs_SHE
        sigma = (
            None if self.experimental_potential_uncertainty_V is None
            else math.hypot(self.experimental_potential_uncertainty_V, self.electrode_conversion.uncertainty_V)
        )
        return value, sigma

    @field_validator("applies_to")
    @classmethod
    def unique_reactions(cls, value: list[str] | None) -> list[str] | None:
        if value is not None:
            if not value:
                raise ValueError("applies_to must list at least one reaction")
            if len(set(value)) != len(value):
                raise ValueError("applies_to contains duplicate reactions")
        return value

    @model_validator(mode="after")
    def validate_reference_data(self) -> "ElectrodeReferenceConfig":
        all_fields = set(_REFERENCE_REACTION_FIELDS) | set(_ABSOLUTE_SHE_FIELDS) | {
            "delta_g_kJ_mol", "delta_g_from_results", "delta_g_source", "experimental_potential_V_vs_SHE",
            "experimental_potential_source", "experimental_reported", "electrode_conversion",
        }
        if self.convention == "none":
            supplied = sorted(name for name in all_fields if getattr(self, name) is not None)
            if supplied:
                raise ValueError(
                    "electrode reference fields were supplied but convention is 'none': " + ", ".join(supplied)
                )
            return self
        required = (
            _REFERENCE_REACTION_FIELDS if self.convention == "reference_reaction" else _ABSOLUTE_SHE_FIELDS
        )
        missing = [name for name in required if getattr(self, name) is None]
        if missing:
            raise ValueError(f"{self.convention} requires " + ", ".join(missing))
        if self.protons != 0 or self.electrons != 1:
            raise ValueError(
                "molecule mode supports only zero-proton, one-electron (0H+/1e-) electrode references; "
                "the 2H+/2e- CHE equation is never applied to one-electron reactions"
            )
        if self.convention == "reference_reaction":
            if (self.delta_g_kJ_mol is None) == (self.delta_g_from_results is None):
                raise ValueError("reference_reaction requires exactly one of delta_g_kJ_mol or delta_g_from_results")
            if self.delta_g_kJ_mol is not None and not self.delta_g_source:
                raise ValueError("reference_reaction with delta_g_kJ_mol requires delta_g_source")
            direct = self.experimental_potential_V_vs_SHE is not None
            converted = self.experimental_reported is not None or self.electrode_conversion is not None
            if direct == converted:
                raise ValueError(
                    "reference_reaction requires exactly one of experimental_potential_V_vs_SHE (+ "
                    "experimental_potential_source) or experimental_reported + electrode_conversion"
                )
            if direct and not self.experimental_potential_source:
                raise ValueError("experimental_potential_V_vs_SHE requires experimental_potential_source")
            if converted:
                if self.experimental_reported is None or self.electrode_conversion is None:
                    raise ValueError("experimental_reported and electrode_conversion must be given together")
                if (self.experimental_reported.versus.strip().casefold()
                        != self.electrode_conversion.electrode.strip().casefold()):
                    raise ValueError("electrode_conversion.electrode must match experimental_reported.versus")
            other = [n for n in _ABSOLUTE_SHE_FIELDS if n not in required and getattr(self, n) is not None]
            numeric = (
                self.delta_g_uncertainty_kJ_mol, self.experimental_vs_she()[0],
                self.experimental_potential_uncertainty_V, self.temperature_K,
            ) + ((self.delta_g_kJ_mol,) if self.delta_g_kJ_mol is not None else ())
            uncertainties = (self.delta_g_uncertainty_kJ_mol, self.experimental_potential_uncertainty_V)
            texts = ("reference_couple", "solvent", "molecular_standard_state")
        else:
            other = [
                n for n in _REFERENCE_REACTION_FIELDS + (
                    "delta_g_kJ_mol", "delta_g_from_results", "delta_g_source", "experimental_potential_V_vs_SHE",
                    "experimental_potential_source", "experimental_reported", "electrode_conversion",
                )
                if n not in required and getattr(self, n) is not None
            ]
            numeric = (
                self.absolute_she_potential_V, self.absolute_she_uncertainty_V,
                self.electron_gibbs_energy_kJ_mol, self.temperature_K,
            )
            uncertainties = (self.absolute_she_uncertainty_V,)
            texts = ("absolute_she_source", "electron_convention_source", "solvent")
        if other:
            raise ValueError(f"fields not used by convention {self.convention}: " + ", ".join(sorted(other)))
        if not all(math.isfinite(value) for value in numeric):
            raise ValueError("electrode reference numeric inputs must be finite")
        if any(value < 0 for value in uncertainties):
            raise ValueError("electrode reference uncertainties cannot be negative")
        if self.temperature_K <= 0:
            raise ValueError("electrode reference temperature must be positive")
        for name in texts:
            if not str(getattr(self, name)).strip():
                raise ValueError(f"{name} must be non-empty")
        return self


# Backward-compatible name used by the first version of this module.
ReferenceReactionConfig = ElectrodeReferenceConfig


def _molecule_resources_default() -> ResourcesConfig:
    # Open-shell Opt+Freq jobs for 30-50 atom molecules can exceed one hour on a laptop.
    return ResourcesConfig(execution_timeout_seconds=14400)


class StateSpec(BaseModel):
    """Parent charge/multiplicity and optional expert multiplicity overrides."""

    model_config = ConfigDict(extra="forbid")

    parent_charge: StrictInt = 0
    parent_multiplicity: StrictInt = Field(default=1, ge=1)
    reduced_multiplicity: StrictInt | None = Field(default=None, ge=1)
    oxidized_multiplicity: StrictInt | None = Field(default=None, ge=1)


class MoleculeSettings(BaseModel):
    model_config = ConfigDict(extra="forbid")

    temperature_K: float = Field(default=298.15, gt=0)
    solvent: str = "water"
    molecular_standard_state: str = _DEFAULT_MOLECULAR_STANDARD_STATE
    methods: MethodsConfig = Field(default_factory=MethodsConfig)
    resources: ResourcesConfig = Field(default_factory=_molecule_resources_default)
    orca: ORCAConfig = Field(default_factory=ORCAConfig)
    electrode_reference: ElectrodeReferenceConfig = Field(default_factory=ElectrodeReferenceConfig)
    spin_contamination_tolerance: float = Field(default=0.10, gt=0)
    imaginary_frequency_threshold_cm1: float = Field(default=-20.0, lt=0)
    states: StateSpec = Field(default_factory=StateSpec)

    @model_validator(mode="after")
    def settings_match_reference(self) -> "MoleculeSettings":
        if not math.isfinite(self.temperature_K) or not self.solvent.strip() or not self.molecular_standard_state.strip():
            raise ValueError("temperature, solvent, and molecular standard state must be valid")
        ref = self.electrode_reference
        if ref.convention != "none":
            if abs(ref.temperature_K - self.temperature_K) > 1e-8:
                raise ValueError("electrode reference temperature must match molecule calculation temperature")
            if ref.solvent.strip().casefold() != self.solvent.strip().casefold():
                raise ValueError("electrode reference solvent must match molecule calculation solvent")
        if ref.convention == "reference_reaction":
            if ref.molecular_standard_state.strip() != self.molecular_standard_state.strip():
                raise ValueError("reference and molecular standard states must match exactly")
        return self


def load_molecule_settings(path: Path | str | None) -> MoleculeSettings:
    """Load optional molecule settings YAML, resolving relative paths against the file."""
    if path is None:
        return MoleculeSettings()
    settings_path = Path(path).expanduser().resolve()
    try:
        raw = yaml.safe_load(settings_path.read_text(encoding="utf-8"))
        if raw is None:
            raw = {}
        if not isinstance(raw, dict):
            raise ConfigurationError("Molecule settings root must be a YAML mapping")
        orca = raw.get("orca")
        if isinstance(orca, dict) and orca.get("executable"):
            executable = Path(orca["executable"]).expanduser()
            if not executable.is_absolute():
                orca["executable"] = str((settings_path.parent / executable).resolve())
        reference = raw.get("electrode_reference")
        if isinstance(reference, dict) and isinstance(reference.get("delta_g_from_results"), dict):
            results = reference["delta_g_from_results"].get("results_json")
            if results:
                results_path = Path(results).expanduser()
                if not results_path.is_absolute():
                    reference["delta_g_from_results"]["results_json"] = str(
                        (settings_path.parent / results_path).resolve()
                    )
        return MoleculeSettings.model_validate(raw)
    except OSError as exc:
        raise ConfigurationError(f"Cannot read molecule settings {settings_path}: {exc}") from exc
    except (yaml.YAMLError, ValueError) as exc:
        raise ConfigurationError(f"Invalid molecule settings in {settings_path}: {exc}") from exc




# --------------------------------------------------------------------------- validation


def validate_neutral_structure(xyz: Path) -> XYZStructure:
    """Backward-compatible check used by the CLI: default neutral closed-shell parent."""
    structure = validate_geometry(xyz)
    derive_states(structure, "both")
    return structure


def resolve_states(xyz: Path | str, mode: str, settings: MoleculeSettings) -> tuple[XYZStructure, list[ElectronicState]]:
    structure = validate_geometry(Path(xyz))
    spec = settings.states
    states = derive_states(
        structure, mode, spec.parent_charge, spec.parent_multiplicity,
        spec.reduced_multiplicity, spec.oxidized_multiplicity,
    )
    return structure, states


def _basis_function_count(structure: XYZStructure, basis: str) -> int | None:
    table = _BASIS_FUNCTIONS.get(basis.strip().casefold())
    if table is None or any(symbol not in table for symbol in structure.counts):
        return None
    return sum(table[symbol] * count for symbol, count in structure.counts.items())


def _existing_stage_status(output: Path | None, label: str) -> dict[str, str]:
    if output is None:
        return {}
    checkpoint = output / label / "checkpoint.json"
    if not checkpoint.is_file():
        return {}
    try:
        stages = json.loads(checkpoint.read_text(encoding="utf-8")).get("stages", {})
        return {stage: str(data.get("status", "unknown")) for stage, data in stages.items()}
    except (OSError, json.JSONDecodeError, AttributeError):
        return {"checkpoint": "unreadable"}


def build_molecule_plan(
    xyz_path: Path | str,
    mode: str,
    settings: MoleculeSettings,
    output_dir: Path | str | None = None,
) -> dict:
    """Validate a request and describe the planned ORCA work and resources.

    No ORCA executable is detected or started here.
    """
    mode = normalize_mode(mode)
    xyz = Path(xyz_path).expanduser().resolve()
    structure, states = resolve_states(xyz, mode, settings)
    couples = couples_for(states)
    output = Path(output_dir).expanduser().resolve() if output_dir is not None else None
    parallel = min(settings.resources.max_parallel_calculations, len(states))
    nprocs = max(1, settings.resources.cpu_cores // parallel)
    maxcore_per_job_mb = nprocs * settings.resources.max_memory_mb_per_process
    opt_basis = settings.methods.optimization_frequency.basis_set
    sp_basis = settings.methods.single_point.basis_set
    ref = settings.electrode_reference
    warnings: list[str] = list(state_warnings(states))
    if len(structure.symbols) >= 25 and settings.resources.execution_timeout_seconds < 7200:
        warnings.append(
            f"{len(structure.symbols)} atoms with a {settings.resources.execution_timeout_seconds} s per-stage "
            "timeout: open-shell Opt+Freq jobs may be killed before completion; consider 14400 s or more"
        )
    if ref.convention == "none":
        warnings.append(
            "No electrode reference configured: Gibbs energies and reaction ΔG will be reported, "
            "but absolute redox potentials cannot yet be calculated"
        )
    else:
        missing = [c.name for c in couples if c.name not in (ref.applies_to or [])]
        if missing:
            warnings.append(f"Electrode reference does not apply to: {', '.join(missing)} (ΔG only for these)")
    warnings.append(
        "XYZ coordinates define no bond orders or formal-charge distribution; only electron-count/"
        "multiplicity parity is validated"
    )
    stage_status = {state.name: _existing_stage_status(output, state.name) for state in states}
    reusable = sum(1 for status in stage_status.values() for value in status.values() if value == "completed")
    n_jobs = len(states) * 2
    return {
        "xyz": str(xyz),
        "xyz_sha256": hashlib.sha256(xyz.read_bytes()).hexdigest(),
        "output": str(output) if output is not None else None,
        "formula": structure.formula,
        "atom_count": len(structure.symbols),
        "mode": mode,
        "temperature_K": settings.temperature_K,
        "solvent": settings.solvent,
        "molecular_standard_state": settings.molecular_standard_state,
        "states": [
            {**state.to_dict(), "existing_checkpoint_stages": stage_status[state.name]} for state in states
        ],
        "stages": ["geometry optimization + harmonic frequencies (opt_freq)", "higher-level single point (single_point)"],
        "total_orca_stage_calculations": n_jobs,
        "stages_with_completed_checkpoints": reusable,
        "methods": {
            "optimization_frequency": settings.methods.optimization_frequency.model_dump(),
            "single_point": settings.methods.single_point.model_dump(),
            "solvation": f"SMD({settings.solvent})",
            "gibbs_assembly": "G = E_SP + (G_OptFreq - E_OptFreq)",
        },
        "approx_basis_functions": {
            opt_basis: _basis_function_count(structure, opt_basis),
            sp_basis: _basis_function_count(structure, sp_basis),
        },
        "resources": {
            "cpu_cores_total": settings.resources.cpu_cores,
            "parallel_state_calculations": parallel,
            "cpu_cores_per_orca_job": nprocs,
            "maxcore_mb_per_orca_core": settings.resources.max_memory_mb_per_process,
            "approx_maxcore_allocation_mb": maxcore_per_job_mb * parallel,
            "execution_timeout_seconds_per_stage": settings.resources.execution_timeout_seconds,
            "max_attempts_per_stage": settings.resources.max_retries + 1,
            "worst_case_wall_time_hours": round(
                n_jobs * (settings.resources.max_retries + 1)
                * settings.resources.execution_timeout_seconds / parallel / 3600, 1
            ),
        },
        "redox_reactions": [
            {"name": c.name, "label": c.label, "reaction": c.reaction, "oxidized_state": c.oxidized_state,
             "reduced_state": c.reduced_state, "protons": 0, "electrons": 1}
            for c in couples
        ],
        "electrode_reference_convention": ref.convention,
        "electrode_reference_configured": ref.convention != "none",
        "potential_availability": (
            f"{ref.convention} calibration for: {', '.join(ref.applies_to)}"
            if ref.convention != "none"
            else "Gibbs energies only; absolute potentials unavailable until a validated 0H+/1e- reference is configured"
        ),
        "che_2h_2e_used": False,
        "warnings": warnings,
    }


def format_plan(plan: dict) -> str:
    """Human-readable calculation plan for the console."""
    res = plan["resources"]
    methods = plan["methods"]
    of, sp = methods["optimization_frequency"], methods["single_point"]
    lines = [
        "=" * 72,
        "redoxcalc molecule - calculation plan (no ORCA calculation has started)",
        "=" * 72,
        f"Input XYZ        : {plan['xyz']}",
        f"Formula / atoms  : {plan['formula']} / {plan['atom_count']} atoms",
        f"Mode             : {plan['mode']}",
        f"Output directory : {plan['output'] or '(not given)'}",
        f"Conditions       : {plan['temperature_K']} K, {methods['solvation']}",
        "",
        "States (each in its own directory with checkpoint.json and calculation.log):",
    ]
    for state in plan["states"]:
        existing = state["existing_checkpoint_stages"]
        existing_text = (", existing: " + ", ".join(f"{k}={v}" for k, v in existing.items())) if existing else ""
        lines.append(
            f"  - {state['name']:<24} charge {state['charge']:+d}  mult {state['multiplicity']}  "
            f"electrons {state['electron_count']}  {state['reference']}{existing_text}"
        )
    bf = plan["approx_basis_functions"]
    lines += [
        "",
        "ORCA stages per state:",
        f"  1. Opt+Freq   : {of['functional']}/{of['basis_set']}/{methods['solvation']} TightSCF"
        f"  (~{bf.get(of['basis_set']) or '?'} basis functions)",
        f"  2. Single pt  : {sp['functional']}/{sp['basis_set']}/{methods['solvation']} TightSCF"
        f"  (~{bf.get(sp['basis_set']) or '?'} basis functions)",
        f"  Gibbs energy  : {methods['gibbs_assembly']}",
        f"  Total ORCA jobs: {plan['total_orca_stage_calculations']}"
        f" ({plan['stages_with_completed_checkpoints']} already have completed checkpoints; verified before reuse)",
        "",
        "Resources:",
        f"  CPU cores total {res['cpu_cores_total']}, {res['parallel_state_calculations']} state(s) at a time, "
        f"{res['cpu_cores_per_orca_job']} core(s) per ORCA job",
        f"  MaxCore {res['maxcore_mb_per_orca_core']} MB/core -> about {res['approx_maxcore_allocation_mb']} MB "
        "configured memory in use at once (actual ORCA usage can differ)",
        f"  Timeout {res['execution_timeout_seconds_per_stage']} s per stage, up to {res['max_attempts_per_stage']} "
        f"attempt(s) per stage; worst case about {res['worst_case_wall_time_hours']} h",
        "",
        "Couples (0 H+, 1 e-, reduction convention; the 2H+/2e- CHE equation is not used):",
    ]
    for reaction in plan["redox_reactions"]:
        lines.append(f"  - {reaction['name']}: {reaction['reaction']}")
    if not plan["redox_reactions"]:
        lines.append("  (none: parent mode, Gibbs energy of the given state only)")
    lines += ["", f"Electrode reference: {plan['electrode_reference_convention']}",
              f"  -> {plan['potential_availability']}"]
    if plan["warnings"]:
        lines += ["", "Warnings / assumptions:"] + [f"  ! {w}" for w in plan["warnings"]]
    lines.append("=" * 72)
    return "\n".join(lines)


# --------------------------------------------------------------------------- reference


def _resolve_reference_delta_g(settings: MoleculeSettings, orca_version: str) -> tuple[float, str]:
    """Return (ΔG_ref in kJ/mol, provenance string) for a reference_reaction reference."""
    ref = settings.electrode_reference
    if ref.delta_g_kJ_mol is not None:
        return ref.delta_g_kJ_mol, str(ref.delta_g_source)
    source = ref.delta_g_from_results
    assert source is not None
    path = Path(source.results_json)
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ConfigurationError(f"Cannot read reference results {path}: {exc}") from exc
    if data.get("status") != "completed" or data.get("workflow") != "single_molecule_charge_states":
        raise ConfigurationError(f"{path} is not a completed redoxcalc molecule result")
    plan = data.get("calculation_plan", {})
    checks = {
        "methods.optimization_frequency": (plan.get("methods", {}).get("optimization_frequency"),
                                           settings.methods.optimization_frequency.model_dump()),
        "methods.single_point": (plan.get("methods", {}).get("single_point"),
                                 settings.methods.single_point.model_dump()),
        "solvent": (str(data.get("solvent", "")).casefold(), settings.solvent.casefold()),
        "temperature_K": (data.get("temperature_K"), settings.temperature_K),
        "molecular_standard_state": (data.get("molecular_standard_state"), settings.molecular_standard_state),
        "orca_version": (data.get("orca_version"), orca_version),
    }
    mismatched = [name for name, (theirs, ours) in checks.items() if theirs != ours]
    if mismatched:
        raise ConfigurationError(
            f"Reference results {path} were computed with different settings ({', '.join(mismatched)}); "
            "a reference-reaction cycle requires the same method, solvent, temperature, standard state, and ORCA version"
        )
    for row in data.get("redox_reactions", []):
        if normalize_reaction_name(str(row.get("name"))) == source.reaction:
            value = float(row["delta_g_kJ_mol"])
            if not math.isfinite(value):
                raise ConfigurationError(f"Non-finite reference ΔG in {path}")
            return value, f"{path} [{source.reaction}, formula {data.get('formula')}]"
    raise ConfigurationError(f"Reaction {source.reaction} not found in {path}")


def _calibrate(
    reaction: str, delta_g: float, settings: MoleculeSettings, ref_delta_g: float | None
) -> tuple[float | None, float | None, str]:
    ref = settings.electrode_reference
    if ref.convention == "none":
        return None, None, "unavailable_missing_electrode_reference"
    if reaction not in (ref.applies_to or []):
        return None, None, f"unavailable_reference_not_configured_for_this_reaction ({ref.convention})"
    a = 1000.0 / FARADAY_CONSTANT_C_PER_MOL
    if ref.convention == "reference_reaction":
        assert ref_delta_g is not None
        e_ref, e_ref_sigma = ref.experimental_vs_she()
        potential = potential_from_reference_reaction(delta_g, 1, ref_delta_g, 1, e_ref)
        sigma = math.hypot(e_ref_sigma, a * ref.delta_g_uncertainty_kJ_mol)
        return potential, sigma, "reference_reaction_calibrated"
    # absolute_she: subtract the electron Gibbs energy so ΔG* excludes the electron explicitly.
    potential = potential_from_absolute_she(delta_g - ref.electron_gibbs_energy_kJ_mol, 1, ref.absolute_she_potential_V)
    return potential, ref.absolute_she_uncertainty_V, "absolute_she_calibrated"


# --------------------------------------------------------------------------- execution


def _guard_output_directory(output: Path, xyz: Path, states: list[ElectronicState]) -> None:
    if output.exists() and not output.is_dir():
        raise ConfigurationError(f"Output path {output} exists and is not a directory")
    if output.is_dir():
        foreign = [name for name in _FOREIGN_WORKFLOW_MARKERS if (output / name).exists()]
        if foreign:
            raise ConfigurationError(
                f"{output} contains results from another redoxcalc workflow ({', '.join(foreign)}); "
                "choose a new output directory so earlier results are not modified"
            )
    input_bytes = xyz.read_bytes()
    preserved = output / "input" / "neutral_input.xyz"
    if preserved.exists() and preserved.read_bytes() != input_bytes:
        raise ConfigurationError(
            f"{preserved} differs from the requested XYZ; use a new output directory to preserve prior data"
        )
    for state in states:
        state_original = output / state.name / "original.xyz"
        if state_original.exists() and state_original.read_bytes() != input_bytes:
            raise ConfigurationError(
                f"{state_original} differs from the requested XYZ; use a new output directory to preserve prior data"
            )


def _make_file_logger(name: str, path: Path) -> tuple[logging.Logger, logging.Handler]:
    logger = logging.getLogger(name)
    logger.setLevel(logging.INFO)
    logger.propagate = False
    for handler in list(logger.handlers):
        logger.removeHandler(handler)
        handler.close()
    handler = logging.FileHandler(path, encoding="utf-8")
    handler.setFormatter(logging.Formatter("%(asctime)s %(levelname)s %(message)s"))
    logger.addHandler(handler)
    return logger, handler


def standard_state_correction_kj_mol(temperature_K: float) -> float:
    """ΔG(1 atm ideal gas -> 1 mol/L) = RT ln(RT c°/p°) for one solute particle, in kJ/mol."""
    rt = GAS_CONSTANT_J_PER_MOL_K * temperature_K
    molar_volume_l = rt / STANDARD_PRESSURE_PA_1ATM * 1000.0
    return rt * math.log(molar_volume_l) / 1000.0


def assemble_state_result(state: dict, data: dict, settings: MoleculeSettings, ss_correction: float) -> dict:
    """Combine one state's ORCA results into energies and diagnostics (no ORCA calls)."""
    gibbs = data["solution_phase_gibbs_estimate"]
    opt, sp = data["opt_freq"], data["single_point"]
    s = (state["multiplicity"] - 1) / 2
    ideal_s2 = s * (s + 1)
    s2_values = {
        "opt_freq": parse_spin_expectation(opt["output_file"]),
        "single_point": parse_spin_expectation(sp["output_file"]),
    }
    frequencies = list(opt.get("frequencies_cm1") or [])
    imaginary = [f for f in frequencies if f < settings.imaginary_frequency_threshold_cm1]
    warnings = []
    if imaginary:
        warnings.append(
            f"{len(imaginary)} imaginary frequency/frequencies below "
            f"{settings.imaginary_frequency_threshold_cm1:g} cm-1 ({', '.join(f'{f:.1f}' for f in imaginary)}); "
            "the optimized structure may not be a minimum"
        )
    spin_ok = True
    if state["multiplicity"] > 1:
        for stage, value in s2_values.items():
            if value is None:
                spin_ok = False
                warnings.append(f"{stage}: <S**2> not found in ORCA output; verify an unrestricted calculation ran")
            elif value - ideal_s2 > settings.spin_contamination_tolerance:
                spin_ok = False
                warnings.append(
                    f"{stage}: spin contamination <S**2> = {value:.4f} (ideal {ideal_s2:.4f}); "
                    "inspect the wavefunction before interpreting this state"
                )
    sp_energy = sp["final_energy_hartree"]
    return {
        "role": state["role"],
        "charge": data["charge"],
        "multiplicity": data["multiplicity"],
        "electron_count": state["electron_count"],
        "single_point_energy_hartree": sp_energy,
        "opt_freq_electronic_energy_hartree": opt["final_energy_hartree"],
        "opt_freq_gibbs_energy_hartree": opt.get("final_gibbs_free_energy_hartree"),
        "gibbs_thermal_correction_hartree": opt["thermal_correction_gibbs_hartree"],
        "energy_hartree": gibbs["energy_hartree"],
        "energy_kJ_mol": gibbs["energy_kJ_mol"],
        "gibbs_1M_standard_state_kJ_mol": gibbs["energy_kJ_mol"] + ss_correction,
        "definition": gibbs["definition"],
        "diagnostics": {
            "opt_freq_normal_termination": opt.get("normal_termination"),
            "opt_freq_scf_converged": opt.get("scf_converged"),
            "optimization_converged": opt.get("optimization_converged"),
            "single_point_normal_termination": sp.get("normal_termination"),
            "single_point_scf_converged": sp.get("scf_converged"),
            "n_frequencies": len(frequencies),
            "lowest_frequency_cm1": min(frequencies) if frequencies else None,
            "imaginary_frequency_threshold_cm1": settings.imaginary_frequency_threshold_cm1,
            "spin_contamination_acceptable": spin_ok,
        },
        "imaginary_frequencies_cm1": imaginary,
        "spin_s2_expectation": s2_values,
        "spin_s2_ideal": ideal_s2,
        "warnings": warnings,
        "optimized_xyz": data["optimized_xyz"],
        "checkpoint": data["checkpoint"],
        "status": data["status"],
    }


def write_results(
    *,
    output: Path,
    plan: dict,
    settings: MoleculeSettings,
    state_results: dict[str, dict],
    mode: str,
    orca_version: str,
    orca_executable: str,
    xyz: Path,
    ref_delta_g: float | None = None,
    ref_delta_g_provenance: str | None = None,
    provenance: dict | None = None,
) -> dict[str, Path]:
    """Assemble Gibbs energies, couples, and optional potentials from finished state results.

    Shared by the local (Windows) and PBS (HPC) execution backends; performs no ORCA calls.
    """
    version, executable = orca_version, orca_executable
    ss_correction = standard_state_correction_kj_mol(settings.temperature_K)
    state_energies: dict[str, dict] = {}
    warnings: list[str] = []
    for state in plan["states"]:
        result = assemble_state_result(state, state_results[state["name"]], settings, ss_correction)
        state_energies[state["name"]] = result
        warnings.extend(f"{state['name']}: {w}" for w in result["warnings"])

    reference = settings.electrode_reference
    redox_results = []
    for couple in plan["redox_reactions"]:
        ox_label, red_label = couple["oxidized_state"], couple["reduced_state"]
        delta_g = (
            state_energies[red_label]["energy_hartree"] - state_energies[ox_label]["energy_hartree"]
        ) * HARTREE_TO_KJ_PER_MOL
        potential, uncertainty, status = _calibrate(couple["name"], delta_g, settings, ref_delta_g)
        redox_results.append({
            "name": couple["name"],
            "label": couple["label"],
            "reaction": couple["reaction"],
            "oxidized_state": ox_label,
            "reduced_state": red_label,
            "protons": 0,
            "electrons": 1,
            "delta_g_kJ_mol": delta_g,
            "delta_g_eV": delta_g * 1000.0 / FARADAY_CONSTANT_C_PER_MOL,
            "potential_V_vs_SHE": potential,
            "potential_std_uncertainty_V_from_reference_inputs": uncertainty,
            "potential_status": status,
            "pH_dependence": "none: 0 H+ in the couple (ideal Nernst model, fixed species)",
        })

    any_potential = any(row["potential_V_vs_SHE"] is not None for row in redox_results)
    overall_status = (
        f"{reference.convention}_calibrated" if any_potential
        else "absolute redox potentials unavailable: no electrode reference configured"
        if reference.convention == "none"
        else "absolute redox potentials unavailable for the computed reactions"
    )
    notes = [
        "Reduction-potential convention for both couples: ΔG = G(reduced) - G(oxidized), electron excluded.",
        "oxidation_couple (oxidized + e- -> parent) gives E(P+/P), i.e. the oxidation potential of the parent; "
        "the Gibbs energy of P -> P+ + e- (electron excluded) is -ΔG of that couple.",
        "The 1 atm -> 1 M standard-state correction is identical for both sides of a 0H+/1e- "
        "reaction and cancels in ΔG; per-state 1 M values are reported for reference only.",
        "For fixed-species 0H+/1e- couples, E vs SHE is independent of pH under the ideal Nernst model.",
        "The 2H+/2e- computational hydrogen electrode (CHE) equation is not applied.",
    ]
    for caveat in reference.reference_caveats:
        notes.append(f"Reference caveat: {caveat}")
    if not any_potential:
        notes.append(
            "Absolute redox potentials cannot yet be calculated: configure a validated 0H+/1e- "
            "electrode reference (reference_reaction or absolute_she) and re-run; completed ORCA "
            "stages will be reused."
        )
    json_path = output / "molecule_redox_results.json"
    payload = {
        "status": "completed",
        "workflow": "single_molecule_charge_states",
        "mode": mode,
        "orca_version": version,
        "orca_executable": str(executable),
        "xyz": str(xyz),
        "formula": plan["formula"],
        "temperature_K": settings.temperature_K,
        "solvent": settings.solvent,
        "molecular_standard_state": settings.molecular_standard_state,
        "standard_state_correction_1atm_to_1M_kJ_mol": ss_correction,
        "potential_status": overall_status,
        "electrode_reference": reference.model_dump(mode="json"),
        "electrode_reference_delta_g_kJ_mol": ref_delta_g,
        "electrode_reference_delta_g_provenance": ref_delta_g_provenance,
        "reference_uncertainty_scope": "configured reference inputs only; target DFT/model uncertainty is not quantified",
        "states": state_energies,
        "redox_reactions": redox_results,
        "warnings": warnings,
        "notes": notes,
        "calculation_plan": plan,
        **({"provenance": provenance} if provenance else {}),
    }
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    csv_path = output / "molecule_redox_results.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as stream:
        fields = ["name", "reaction", "protons", "electrons", "delta_g_kJ_mol", "delta_g_eV",
                  "potential_V_vs_SHE", "potential_std_uncertainty_V_from_reference_inputs", "potential_status"]
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for result in redox_results:
            writer.writerow({field: result[field] for field in fields})
    states_csv = output / "molecule_state_energies.csv"
    with states_csv.open("w", encoding="utf-8", newline="") as stream:
        fields = ["state", "role", "charge", "multiplicity", "electron_count", "single_point_energy_hartree",
                  "opt_freq_electronic_energy_hartree", "gibbs_thermal_correction_hartree", "energy_hartree",
                  "energy_kJ_mol", "gibbs_1M_standard_state_kJ_mol", "n_imaginary_frequencies",
                  "s2_single_point", "s2_ideal"]
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for label, data in state_energies.items():
            row = {field: data.get(field) for field in fields}
            row["state"] = label
            row["n_imaginary_frequencies"] = len(data["imaginary_frequencies_cm1"])
            row["s2_single_point"] = data["spin_s2_expectation"]["single_point"]
            row["s2_ideal"] = data["spin_s2_ideal"]
            writer.writerow(row)

    report_path = output / "scientific_report.md"
    report_path.write_text(_report(payload), encoding="utf-8")
    summary_path = output / "calculation_summary.json"
    summary_path.write_text(json.dumps({
        "status": "completed", "workflow": "single_molecule_charge_states",
        "orca_version": version, "states": list(state_results),
        "potentials_calculated": any_potential,
        "potential_status": overall_status,
        "warnings": warnings,
        "outputs": [json_path.name, csv_path.name, states_csv.name, report_path.name,
                    "calculation_plan.json", "calculation.log"],
    }, indent=2) + "\n", encoding="utf-8")
    return {
        "json": json_path, "csv": csv_path, "states_csv": states_csv, "report": report_path,
        "summary": summary_path, "plan": output / "calculation_plan.json", "log": output / "calculation.log",
    }


def run_molecule_calculation(
    xyz_path: Path | str,
    mode: str,
    output_dir: Path | str,
    settings: MoleculeSettings,
) -> dict[str, Path]:
    """Run the requested states and assemble Gibbs energies and optional 0H+/1e- potentials.

    Call :func:`build_molecule_plan` and :func:`format_plan` first to review the plan;
    this function starts ORCA immediately.
    """
    xyz = Path(xyz_path).expanduser().resolve()
    output = Path(output_dir).expanduser().resolve()
    plan = build_molecule_plan(xyz, mode, settings, output)
    mode = plan["mode"]
    _, states = resolve_states(xyz, mode, settings)
    _guard_output_directory(output, xyz, states)

    executable = detect_orca(settings.orca.executable)
    version = check_orca_version(executable, settings.orca.minimum_version)
    ref_delta_g: float | None = None
    ref_delta_g_provenance: str | None = None
    if settings.electrode_reference.convention == "reference_reaction":
        # Resolve before ORCA starts so an unusable reference fails fast.
        ref_delta_g, ref_delta_g_provenance = _resolve_reference_delta_g(settings, version)

    output.mkdir(parents=True, exist_ok=True)
    input_dir = output / "input"
    input_dir.mkdir(exist_ok=True)
    preserved_xyz = input_dir / "neutral_input.xyz"
    if not preserved_xyz.exists():
        preserved_xyz.write_bytes(xyz.read_bytes())
    (output / "calculation_plan.json").write_text(json.dumps(plan, indent=2) + "\n", encoding="utf-8")

    parallel = plan["resources"]["parallel_state_calculations"]
    nprocs = plan["resources"]["cpu_cores_per_orca_job"]
    conditions = SimpleNamespace(temperature_K=settings.temperature_K, solvent=settings.solvent)

    def calculate(state: dict) -> tuple[str, dict]:
        label = state["name"]
        state_root = output / label
        state_root.mkdir(parents=True, exist_ok=True)
        state_logger, state_handler = _make_file_logger(
            f"redoxcalc.molecule.{output}.{label}", state_root / "calculation.log"
        )
        species = SimpleNamespace(xyz=preserved_xyz, charge=state["charge"], multiplicity=state["multiplicity"])
        state_config = SimpleNamespace(
            species={label: species}, methods=settings.methods,
            conditions=conditions, resources=settings.resources,
        )
        try:
            state_logger.info(
                "State %s: charge %d, multiplicity %d, %d electrons",
                label, species.charge, species.multiplicity, state["electron_count"],
            )
            result = _run_species(
                label, executable, state_config, output, nprocs, state_logger, version,
                allow_resource_only_changes=True,
            )
            state_logger.info("State %s completed", label)
            return label, result
        except Exception:
            state_logger.exception("State %s failed; ORCA attempts were preserved", label)
            raise
        finally:
            state_logger.removeHandler(state_handler)
            state_handler.close()

    logger, handler = _make_file_logger(f"redoxcalc.molecule.{output}", output / "calculation.log")
    try:
        logger.info("Molecule workflow started for %s (%s), mode %s, ORCA %s at %s",
                    xyz, plan["formula"], mode, version, executable)
        logger.info(
            "Plan: %d states, %d ORCA stages, %d CPU cores total, %d parallel",
            len(plan["states"]), plan["total_orca_stage_calculations"], settings.resources.cpu_cores, parallel,
        )
        if parallel == 1:
            state_results = dict(calculate(state) for state in plan["states"])
        else:
            with ThreadPoolExecutor(max_workers=parallel, thread_name_prefix="orca-charge-state") as pool:
                futures = [pool.submit(calculate, state) for state in plan["states"]]
                state_results = dict(future.result() for future in futures)

        outputs = write_results(
            output=output, plan=plan, settings=settings, state_results=state_results, mode=mode,
            orca_version=version, orca_executable=str(executable), xyz=xyz,
            ref_delta_g=ref_delta_g, ref_delta_g_provenance=ref_delta_g_provenance,
        )
        payload = json.loads(outputs["json"].read_text(encoding="utf-8"))
        warnings, overall_status = payload["warnings"], payload["potential_status"]
        for warning in warnings:
            logger.warning(warning)
        logger.info("Completed all molecule charge states; potentials: %s", overall_status)
        return outputs
    except Exception:
        logger.exception("Molecule charge-state workflow failed; ORCA attempts were preserved")
        raise
    finally:
        logger.removeHandler(handler)
        handler.close()


def _fmt(value: float | None, digits: int = 3) -> str:
    return "n/a" if value is None else f"{value:.{digits}f}"


def _report(payload: dict) -> str:
    lines = [
        f"# One-electron redox calculation: {payload['formula']}",
        "",
        f"- Input: `{payload['xyz']}`",
        f"- Mode: {payload['mode']}",
        f"- ORCA {payload['orca_version']}, {payload['temperature_K']} K, SMD({payload['solvent']})",
        f"- Opt+Freq: {payload['calculation_plan']['methods']['optimization_frequency']}",
        f"- Single point: {payload['calculation_plan']['methods']['single_point']}",
        "- Gibbs estimate: G = E_SP + (G_OptFreq - E_OptFreq) (ORCA ideal-gas thermochemistry, 1 atm)",
        "",
        "## State Gibbs energies",
        "",
        "| State | q | 2S+1 | e- | E_SP (Eh) | G (Eh) | G, 1 M (kJ/mol) | imag. freq. | <S²> SP |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for label, s in payload["states"].items():
        lines.append(
            f"| {label} | {s['charge']:+d} | {s['multiplicity']} | {s['electron_count']} | "
            f"{s['single_point_energy_hartree']:.8f} | {s['energy_hartree']:.8f} | "
            f"{s['gibbs_1M_standard_state_kJ_mol']:.2f} | "
            f"{len(s['imaginary_frequencies_cm1'])} | {_fmt(s['spin_s2_expectation']['single_point'], 4)} |"
        )
    lines += ["", "## 0H+/1e- couples (reduction convention)", "",
              "| Couple | Reaction | ΔG (kJ/mol) | ΔG (eV) | E (V vs SHE) | ± ref. inputs (V) | Status |",
              "|---|---|---|---|---|---|---|"]
    for r in payload["redox_reactions"]:
        lines.append(
            f"| {r['name']} | {r['reaction']} | {r['delta_g_kJ_mol']:.2f} | {r['delta_g_eV']:.3f} | "
            f"{_fmt(r['potential_V_vs_SHE'])} | {_fmt(r['potential_std_uncertainty_V_from_reference_inputs'])} | "
            f"{r['potential_status']} |"
        )
    lines += ["", f"**Potential status:** {payload['potential_status']}", "", "## Notes", ""]
    lines += [f"- {note}" for note in payload["notes"]]
    if payload["warnings"]:
        lines += ["", "## Warnings", ""] + [f"- {w}" for w in payload["warnings"]]
    ref = payload["electrode_reference"]
    if ref["convention"] != "none":
        lines += ["", "## Electrode reference", "", "```json", json.dumps(ref, indent=2), "```"]
        if payload.get("electrode_reference_delta_g_provenance"):
            lines.append(f"Reference ΔG: {payload['electrode_reference_delta_g_kJ_mol']:.3f} kJ/mol from "
                         f"{payload['electrode_reference_delta_g_provenance']}")
    lines += ["", "Reported uncertainties cover configured reference inputs only; DFT/model error is not quantified.", ""]
    return "\n".join(lines)
