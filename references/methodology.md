# Scientific methodology and limitations

## Scope

The workflow treats one supplied XYZ as the *parent* state P and explicitly computes three fixed electronic states:

| State | Charge q | Multiplicity (default) |
|---|---|---|
| parent P | q | M (user-declared) |
| one-electron-reduced P⁻ | q − 1 | lowest compatible with electron count |
| one-electron-oxidized P⁺ | q + 1 | lowest compatible with electron count |

XYZ carries atomic composition and coordinates but no bond orders or formal-charge distribution, so only element counts, interatomic-distance sanity, and electron-count/multiplicity parity are validated. Whether a requested spin state is the ground state is a chemical judgement left to the user.

## ORCA stages and Gibbs assembly

Each state runs a solvent-phase geometry optimization + harmonic frequency job, then a higher-level solvent-phase single point on the optimized geometry. With the default methods:

- Opt+Freq: `PBE0-D4/def2-SVP`, SMD(solvent), TightSCF;
- Single point: `PBE0-D4/def2-TZVPP`, SMD(solvent), TightSCF;
- Gibbs estimate: `G = E_SP(high) + [G_OptFreq(low) − E_OptFreq(low)]`.

ORCA harmonic/QRRHO thermochemistry uses its ideal-gas statistical-mechanics treatment at the reported pressure even when SMD is enabled. The per-state 1 atm → 1 M ideal-solute correction is reported separately; because every couple has one solute species on each side, that correction cancels in ΔG and in IP/EA.

## Redox couples

Both couples are expressed with the reduction-potential convention, electron excluded:

- reduction couple: `P + e⁻ → P⁻`, `ΔG_red = G(P⁻) − G(P)`;
- oxidation couple: `P⁺ + e⁻ → P`, `ΔG_ox = G(P) − G(P⁺)`.

The oxidation couple therefore reports the oxidation potential of P, `E(P⁺/P)`. No protons are transferred, so these fixed-species reaction free energies have no proton chemical-potential term. Without a configured electrode reference, only Gibbs energies and ΔG are reported.

## Electrode references

Two 0H⁺/1e⁻ references are supported, each restricted to the reactions named in `applies_to`:

**`reference_reaction`** — a matched reference couple eliminates the electron chemical potential by a thermodynamic cycle:

```
E_target = E_ref + (ΔG_ref − ΔG_target) / F
```

where both ΔG values are molecular reduction free energies (reduced minus oxidized, electron excluded) computed with the same method, solvent, temperature, standard state, and ORCA version. The reference ΔG may be given with a source, or read from a completed `redoxcalc molecule` result of the reference molecule (`delta_g_from_results`); in that case those settings are verified against the target before ORCA starts.

**`absolute_she`** — with an explicitly sourced signed SHE electrode potential vs vacuum and an electron Gibbs energy from the same convention:

```
E_target = −(ΔG_target − G(e⁻)) / F − E_abs(SHE)
```

An unsigned work function or electron binding energy is not an acceptable substitute. All reference values, uncertainties, and sources are mandatory; placeholders are rejected. Reported potential uncertainties cover configured reference inputs only and exclude target DFT/model error.

## Hardness descriptors

For the parent state, the workflow derives adiabatic, solution-phase Gibbs descriptors from its own couples:

```
IP  = G(P⁺) − G(P) = −ΔG(oxidation_couple)
EA  = G(P) − G(P⁻) = −ΔG(reduction_couple)
η   = (IP − EA) / 2
χ   = (IP + EA) / 2
ω   = χ² / (2η)
```

where η is chemical hardness, χ is the Mulliken electronegativity (chemical potential μ = −χ), and ω is the electrophilicity index. The electron is excluded from both couples by construction, so the resulting IP/EA are the molecular Gibbs differences between the neutral and charged states. The 1 atm → 1 M standard-state correction cancels in each two-state difference.

These descriptors are **not** vertical (Koopmans) ionization energies and **not** gas-phase conceptual-DFT quantities: they use relaxed geometries, SMD electronic solvation, and finite-temperature ORCA thermochemistry. They should be compared only against descriptors derived under the same convention. Hardness and the derived quantities require both couples (`--mode both`).

## Diagnostics

A significant imaginary frequency (below −20 cm⁻¹) is retained and flagged rather than treated as a minimum. For open-shell states, the unrestricted `⟨S²⟩` is parsed and flagged when it exceeds `S(S+1)` by more than `spin_contamination_tolerance` (default 0.10).

## Limitations

- No benchmark or end-to-end predictive-accuracy claim is made.
- The ideal-activity, fixed-species model omits activity coefficients, ion pairing, and ionic-strength effects.
- Acid-base equilibria and pKa are outside scope; results are not apparent/formal potentials.
- Conformer sampling, solvent-model validity, functional/basis performance, and benchmark accuracy remain unvalidated.
- The example XYZ is an illustrative composition fixture, not an ORCA result and not a published reference value.
