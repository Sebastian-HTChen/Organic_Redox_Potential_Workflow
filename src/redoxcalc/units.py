"""Named unit conversions used by redox thermodynamics."""

HARTREE_TO_KJ_PER_MOL = 2625.4996394799
JOULES_PER_KILOJOULE = 1000.0
FARADAY_CONSTANT_C_PER_MOL = 96485.33212


def hartree_to_kj_per_mol(energy_hartree: float) -> float:
    return energy_hartree * HARTREE_TO_KJ_PER_MOL


def kj_per_mol_to_j_per_mol(energy_kj_per_mol: float) -> float:
    return energy_kj_per_mol * JOULES_PER_KILOJOULE


def j_per_mol_to_kj_per_mol(energy_j_per_mol: float) -> float:
    return energy_j_per_mol / JOULES_PER_KILOJOULE


def delta_g_j_per_mol_to_reduction_potential_v(delta_g_j_per_mol: float, electrons: int) -> float:
    """Convert a *fully referenced* reduction reaction ΔG to E = -ΔG/(nF).

    This unit helper does not provide missing proton/electron/reference terms.
    """
    if electrons <= 0:
        raise ValueError("electrons must be positive")
    return -delta_g_j_per_mol / (electrons * FARADAY_CONSTANT_C_PER_MOL)
