"""Project-specific errors with messages suitable for CLI users."""


class RedoxCalcError(Exception):
    """Base exception for expected input and calculation failures."""


class ConfigurationError(RedoxCalcError):
    """The YAML configuration is missing or contains invalid values."""


class StructureError(RedoxCalcError):
    """An XYZ structure is malformed or chemically inconsistent."""


class PhaseNotImplementedError(RedoxCalcError):
    """A valid request belongs to a later development phase."""
