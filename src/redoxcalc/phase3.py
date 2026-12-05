"""Electrode-reference calibration helpers for the ``molecule`` workflow.

The ``redoxcalc molecule`` workflow only needs the two pure functions below.
They are copied unchanged from the full redoxcalc Phase 3 implementation, with
NumPy's ``isfinite`` replaced by the standard library so this skill does not
require NumPy, matplotlib, or the CHE/H2 code paths.
"""

from __future__ import annotations

import math

from .units import FARADAY_CONSTANT_C_PER_MOL


def potential_from_reference_reaction(
    target_delta_g_non_electron_kj_mol: float,
    target_electrons: int,
    reference_delta_g_non_electron_kj_mol: float,
    reference_electrons: int,
    reference_potential_v_vs_she: float,
) -> float:
    """Calibrate the electron reference by a matched reference reaction cycle.

    Both ΔG* values include all molecular, proton, solvation, and standard-state
    terms and exclude electrons. E_target = E_ref + (ΔG*_ref/n_ref -
    ΔG*_target/n_target)/F. Energies are kJ/mol and potentials are volts.
    """
    if target_electrons <= 0 or reference_electrons <= 0:
        raise ValueError("target and reference electron counts must be positive")
    values = (target_delta_g_non_electron_kj_mol, reference_delta_g_non_electron_kj_mol,
              reference_potential_v_vs_she)
    if not all(math.isfinite(value) for value in values):
        raise ValueError("thermodynamic cycle inputs must be finite")
    return reference_potential_v_vs_she + 1000.0 / FARADAY_CONSTANT_C_PER_MOL * (
        reference_delta_g_non_electron_kj_mol / reference_electrons
        - target_delta_g_non_electron_kj_mol / target_electrons
    )


def potential_from_absolute_she(
    target_delta_g_non_electron_kj_mol: float,
    electrons: int,
    absolute_she_potential_v: float,
) -> float:
    """Map a vacuum-referenced reaction free energy to E vs the explicit SHE value.

    At equilibrium ΔG* - n*mu_e = 0. With vacuum electron energy zero and
    mu_e = -F*phi for electrode potential phi vs vacuum, phi = -ΔG*/(nF).
    The result subtracts the signed absolute SHE electrode potential.
    """
    if electrons <= 0:
        raise ValueError("electrons must be positive")
    if not all(math.isfinite(v) for v in (target_delta_g_non_electron_kj_mol, absolute_she_potential_v)):
        raise ValueError("absolute-reference inputs must be finite")
    return -1000.0 * target_delta_g_non_electron_kj_mol / (
        electrons * FARADAY_CONSTANT_C_PER_MOL
    ) - absolute_she_potential_v
