"""Pydantic configuration schema and YAML loading for Phases 1 and 2."""

from __future__ import annotations

from collections import Counter
from decimal import Decimal, InvalidOperation
from pathlib import Path
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field, StrictInt, field_validator, model_validator
import yaml

from .errors import ConfigurationError
from .molecule import XYZStructure, parse_xyz


class StrictModel(BaseModel):
    model_config = ConfigDict(extra="forbid")


class SpeciesConfig(StrictModel):
    xyz: Path
    charge: StrictInt
    multiplicity: StrictInt = Field(ge=1)


class ReactionConfig(StrictModel):
    electrons: StrictInt = Field(ge=1)
    protons: StrictInt = Field(ge=0)


class PHRangeConfig(StrictModel):
    start: float
    stop: float
    step: float = Field(gt=0)

    @field_validator("start", "stop", "step")
    @classmethod
    def ensure_finite(cls, value: float) -> float:
        if not (float("-inf") < value < float("inf")):
            raise ValueError("pH values must be finite")
        return value

    @model_validator(mode="after")
    def ordered_and_bounded(self) -> "PHRangeConfig":
        if self.stop < self.start:
            raise ValueError("pH_range.stop must be greater than or equal to pH_range.start")
        try:
            count = (Decimal(str(self.stop)) - Decimal(str(self.start))) / Decimal(str(self.step))
        except (InvalidOperation, ZeroDivisionError) as exc:
            raise ValueError("pH_range values do not define a valid grid") from exc
        if count > 100_000:
            raise ValueError("pH grid exceeds the supported limit of 100,001 points")
        return self

    def values(self) -> list[float]:
        """Generate an inclusive-start grid, including stop only when aligned."""
        start, stop, step = map(Decimal, (str(self.start), str(self.stop), str(self.step)))
        count = int((stop - start) // step)
        return [float(start + index * step) for index in range(count + 1)]


class ConditionsConfig(StrictModel):
    temperature_K: float = Field(gt=0)
    pH_range: PHRangeConfig
    solvent: str = Field(min_length=1)

    @field_validator("temperature_K")
    @classmethod
    def finite_temperature(cls, value: float) -> float:
        if not (float("-inf") < value < float("inf")):
            raise ValueError("temperature_K must be finite")
        return value


class MethodConfig(StrictModel):
    functional: str = Field(min_length=1)
    basis_set: str = Field(min_length=1)


class MethodsConfig(StrictModel):
    optimization_frequency: MethodConfig = Field(
        default_factory=lambda: MethodConfig(functional="PBE0-D4", basis_set="def2-SVP")
    )
    single_point: MethodConfig = Field(
        default_factory=lambda: MethodConfig(functional="PBE0-D4", basis_set="def2-TZVPP")
    )


class ResourcesConfig(StrictModel):
    cpu_cores: StrictInt = Field(default=4, ge=1)
    max_memory_mb_per_process: StrictInt = Field(default=2000, ge=1)
    max_parallel_calculations: StrictInt = Field(default=1, ge=1, le=2)
    max_retries: StrictInt = Field(default=1, ge=0, le=5)
    execution_timeout_seconds: StrictInt = Field(default=3600, ge=1)

    @model_validator(mode="after")
    def enough_cores_for_parallel_jobs(self) -> "ResourcesConfig":
        if self.max_parallel_calculations > self.cpu_cores:
            raise ValueError("max_parallel_calculations cannot exceed cpu_cores")
        return self


class ORCAConfig(StrictModel):
    executable: Path | None = None
    minimum_version: str = "6.0.0"


class ReferenceCalibrationConfig(StrictModel):
    """Explicit reference inputs; numerical reference values have no defaults."""

    convention: Literal["not_configured", "absolute_she", "reference_reaction", "che"] = "not_configured"
    che_h2_standard_pressure_bar: float = Field(default=1.0, gt=0)
    absolute_she_V: float | None = None
    absolute_she_uncertainty_V: float | None = None
    absolute_she_source: str | None = None
    absolute_she_sign_convention: Literal["electrode_potential_vs_vacuum"] | None = None
    solvated_proton_gibbs_energy_kJ_mol: float | None = None
    solvated_proton_uncertainty_kJ_mol: float | None = None
    solvated_proton_source: str | None = None
    proton_standard_state: str | None = None
    target_molecular_standard_state: str | None = None
    reference_reaction_delta_g_kJ_mol: float | None = None
    reference_reaction_delta_g_uncertainty_kJ_mol: float | None = None
    reference_reaction_source: str | None = None
    reference_reaction_electrons: StrictInt | None = Field(default=None, ge=1)
    reference_reaction_protons: StrictInt | None = Field(default=None, ge=0)
    reference_experimental_potential_V_vs_SHE: float | None = None
    reference_experimental_uncertainty_V: float | None = None
    reference_experimental_source: str | None = None
    reference_standard_state: str | None = None
    reference_solvent: str | None = None
    reference_temperature_K: float | None = Field(default=None, gt=0)

    @model_validator(mode="after")
    def calibration_is_explicit(self) -> "ReferenceCalibrationConfig":
        if self.convention == "absolute_she":
            missing = [
                name for name in (
                    "absolute_she_V", "absolute_she_uncertainty_V", "absolute_she_source",
                    "absolute_she_sign_convention", "target_molecular_standard_state"
                )
                if getattr(self, name) is None
            ]
            if missing:
                raise ValueError("absolute_she convention requires " + ", ".join(missing))
            self._require_proton_reference()
            self._require_matching_standard_states()
        if self.convention == "reference_reaction":
            names = (
                "reference_reaction_delta_g_kJ_mol",
                "reference_reaction_electrons",
                "reference_reaction_protons",
                "reference_reaction_source",
                "reference_experimental_potential_V_vs_SHE",
                "reference_experimental_uncertainty_V",
                "reference_experimental_source",
                "reference_reaction_delta_g_uncertainty_kJ_mol",
                "reference_standard_state",
                "target_molecular_standard_state",
                "reference_solvent",
                "reference_temperature_K",
            )
            missing = [name for name in names if getattr(self, name) is None]
            if missing:
                raise ValueError("reference_reaction convention requires " + ", ".join(missing))
            self._require_proton_reference()
            self._require_matching_standard_states()
        for field_name in (
            "absolute_she_V",
            "absolute_she_uncertainty_V",
            "solvated_proton_gibbs_energy_kJ_mol",
            "solvated_proton_uncertainty_kJ_mol",
            "reference_reaction_delta_g_kJ_mol",
            "reference_reaction_delta_g_uncertainty_kJ_mol",
            "reference_experimental_potential_V_vs_SHE",
            "reference_experimental_uncertainty_V",
            "reference_temperature_K",
        ):
            value = getattr(self, field_name)
            if value is not None and not (float("-inf") < value < float("inf")):
                raise ValueError(f"{field_name} must be finite")
            if value is not None and "uncertainty" in field_name and value < 0:
                raise ValueError(f"{field_name} cannot be negative")
        return self

    def _require_proton_reference(self) -> None:
        names = (
            "solvated_proton_gibbs_energy_kJ_mol",
            "solvated_proton_uncertainty_kJ_mol",
            "solvated_proton_source",
            "proton_standard_state",
        )
        missing = [name for name in names if getattr(self, name) is None]
        if missing:
            raise ValueError("electrochemical calibration requires " + ", ".join(missing))

    def _require_matching_standard_states(self) -> None:
        states = (self.target_molecular_standard_state, self.proton_standard_state)
        if any(state is None for state in states):
            return
        if states[0].strip() != states[1].strip():
            raise ValueError("target molecular and solvated-proton standard states must match")
        if self.convention == "reference_reaction":
            if self.reference_standard_state is None or states[0].strip() != self.reference_standard_state.strip():
                raise ValueError("target, reference reaction, and proton standard states must match")


class ThermodynamicsConfig(StrictModel):
    mode: Literal["known_e0", "dft"]
    known_e0_V_vs_SHE: float | None = None
    reference_calibration: ReferenceCalibrationConfig = Field(default_factory=ReferenceCalibrationConfig)
    species_model: Literal["fixed_species"] = "fixed_species"

    @model_validator(mode="after")
    def known_potential_is_unambiguous(self) -> "ThermodynamicsConfig":
        if self.mode == "known_e0" and self.known_e0_V_vs_SHE is None:
            raise ValueError("known_e0 mode requires known_e0_V_vs_SHE")
        if self.mode == "dft" and self.known_e0_V_vs_SHE is not None:
            raise ValueError("known_e0_V_vs_SHE must be omitted in dft mode")
        if self.known_e0_V_vs_SHE is not None and not (
            float("-inf") < self.known_e0_V_vs_SHE < float("inf")
        ):
            raise ValueError("known_e0_V_vs_SHE must be finite")
        return self


class ValidationConfig(StrictModel):
    """Independent experimental comparison data, never used for calibration."""

    experimental_potential_V_vs_SHE: float | None = None
    source: str | None = None

    @model_validator(mode="after")
    def paired_validation_fields(self) -> "ValidationConfig":
        if (self.experimental_potential_V_vs_SHE is None) != (self.source is None):
            raise ValueError("validation potential and source must either both be supplied or both omitted")
        if self.experimental_potential_V_vs_SHE is not None and not (
            float("-inf") < self.experimental_potential_V_vs_SHE < float("inf")
        ):
            raise ValueError("validation experimental potential must be finite")
        return self


class ProjectConfig(StrictModel):
    species: dict[Literal["ox", "red"], SpeciesConfig]
    reaction: ReactionConfig
    conditions: ConditionsConfig
    methods: MethodsConfig = Field(default_factory=MethodsConfig)
    resources: ResourcesConfig = Field(default_factory=ResourcesConfig)
    orca: ORCAConfig = Field(default_factory=ORCAConfig)
    thermodynamics: ThermodynamicsConfig
    validation: ValidationConfig = Field(default_factory=ValidationConfig)

    @model_validator(mode="after")
    def exactly_two_species_and_charge_balanced(self) -> "ProjectConfig":
        if set(self.species) != {"ox", "red"}:
            raise ValueError("species must define exactly 'ox' and 'red'")
        ox_charge = self.species["ox"].charge
        red_charge = self.species["red"].charge
        expected_red_charge = ox_charge + self.reaction.protons - self.reaction.electrons
        if red_charge != expected_red_charge:
            raise ValueError(
                "Reaction charge is not conserved: q(Ox) + m - n must equal q(Red); "
                f"got {ox_charge} + {self.reaction.protons} - {self.reaction.electrons} "
                f"= {expected_red_charge}, but q(Red)={red_charge}"
            )
        if self.thermodynamics.reference_calibration.convention == "che":
            if (self.reaction.protons, self.reaction.electrons) != (2, 2):
                raise ValueError(
                    "CHE reference currently supports only Ox + 2 H+ + 2 e- -> Red "
                    "using one H2 molecule"
                )
        return self

    def pH_values(self) -> list[float]:
        return self.conditions.pH_range.values()


def validate_spin_multiplicity(structure: XYZStructure, charge: int, multiplicity: int, label: str) -> None:
    """Check whether the electron count and spin multiplicity have compatible parity."""
    electrons = structure.nuclear_electron_count(charge)
    if electrons < 0:
        raise ConfigurationError(f"{label} has a negative total electron count ({electrons})")
    if multiplicity > electrons + 1 or electrons % 2 != (multiplicity - 1) % 2:
        raise ConfigurationError(
            f"{label} spin multiplicity {multiplicity} is inconsistent with {electrons} electrons; "
            "electron-count parity must match multiplicity minus one"
        )


def validate_reaction_composition(
    config: ProjectConfig,
    ox_structure: XYZStructure,
    red_structure: XYZStructure,
) -> None:
    """Validate atom balance for Ox + m H+ + n e- -> Red."""
    expected = ox_structure.counts.copy()
    expected["H"] += config.reaction.protons
    expected += Counter()  # remove any zero-count elements
    actual = red_structure.counts.copy()
    if expected != actual:
        symbols = sorted(set(expected) | set(actual))
        differences = [
            f"{symbol}: expected {expected[symbol]}, found {actual[symbol]}"
            for symbol in symbols
            if expected[symbol] != actual[symbol]
        ]
        raise ConfigurationError(
            f"Elemental composition is not balanced for the explicit species: " + "; ".join(differences)
        )
    validate_spin_multiplicity(
        ox_structure, config.species["ox"].charge, config.species["ox"].multiplicity, "Ox"
    )
    validate_spin_multiplicity(
        red_structure, config.species["red"].charge, config.species["red"].multiplicity, "Red"
    )


def load_config(path: Path | str) -> ProjectConfig:
    """Load YAML, resolve structure paths relative to it, and validate structures."""
    config_path = Path(path).expanduser().resolve()
    try:
        raw = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    except OSError as exc:
        raise ConfigurationError(f"Cannot read configuration {config_path}: {exc}") from exc
    except yaml.YAMLError as exc:
        raise ConfigurationError(f"Invalid YAML in {config_path}: {exc}") from exc
    if not isinstance(raw, dict):
        raise ConfigurationError("Configuration root must be a YAML mapping")
    try:
        for label in ("ox", "red"):
            relative_path = Path(raw["species"][label]["xyz"]).expanduser()
            if not relative_path.is_absolute():
                raw["species"][label]["xyz"] = (config_path.parent / relative_path).resolve()
        if isinstance(raw.get("orca"), dict) and raw["orca"].get("executable"):
            executable = Path(raw["orca"]["executable"]).expanduser()
            if not executable.is_absolute():
                raw["orca"]["executable"] = (config_path.parent / executable).resolve()
        config = ProjectConfig.model_validate(raw)
    except (KeyError, TypeError, ValueError) as exc:
        raise ConfigurationError(f"Invalid configuration {config_path}: {exc}") from exc

    ox = parse_xyz(config.species["ox"].xyz)
    red = parse_xyz(config.species["red"].xyz)
    validate_reaction_composition(config, ox, red)
    return config
