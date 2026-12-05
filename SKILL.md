---
name: deepseek-hardness
description: ORCA redox-potential and chemical-hardness workflow for organic molecules. Use when the user provides a chemical structure (XYZ or SMILES) and wants one-electron oxidation/reduction potentials, ionization potential (IP), electron affinity (EA), chemical hardness η=(IP−EA)/2, electronegativity χ=(IP+EA)/2, electrophilicity ω, or the three-state charge-state DFT workflow (parent / radical anion / radical cation). 对有机分子计算氧化还原电位、电离能/电子亲和能、化学硬度、电负性与亲电指数时使用。
---

# Deepseek-hardness: ORCA redox potential and chemical hardness

Run a standardized, checkpointed ORCA workflow that computes three charge states of one organic molecule — parent (P), one-electron-reduced (P⁻), one-electron-oxidized (P⁺) — and assembles (a) solution-phase Gibbs energies, (b) two 0H⁺/1e⁻ redox couples with optional vs-SHE potentials, and (c) conceptual-DFT descriptors: IP, EA, chemical hardness η, Mulliken electronegativity χ, and electrophilicity index ω.

Do **not** trigger for generic geometry optimization / frequency / single-point requests (use the `organic-calculation` skill), for literature-only questions, for acid-base/pKa or apparent-potential modelling, or for non-ORCA programs.

## Prerequisites

- ORCA 6.x installed separately; this skill never redistributes it. Set `ORCA_EXE`, `orca.executable` in the settings YAML, or put `orca.exe` on `PATH`.
- Python ≥ 3.11 with `pydantic`, `PyYAML`, `psutil`. From this skill's directory run `python -m pip install -e .` (installs the `deepseek-hardness` command). RDKit is optional and only needed for SMILES→XYZ conversion.

## Workflow

1. **Obtain the XYZ.** If the user gives SMILES, generate a 3D XYZ first (RDKit ETKDG or the `organic-calculation` skill) and sanity-check it. This workflow validates atom counts and electron/multiplicity parity, not connectivity or bond orders.
2. **Decide mode, charge, multiplicity** (decision rules below).
3. **Show the plan without starting ORCA**, and review it before any run:
   ```
   python scripts/redox_run.py molecule --xyz <molecule.xyz> --mode both --output <outdir> --settings assets/molecule_settings.yaml --plan-only
   ```
4. **Run** after reviewing (`--yes` skips the confirmation prompt):
   ```
   python scripts/redox_run.py molecule --xyz <molecule.xyz> --mode both --output <outdir> --settings assets/molecule_settings.yaml --yes
   ```
   Re-running the same command reuses verified completed stages and retries the first unfinished stage in a new `attempt_NNN` folder.
5. **Derive hardness descriptors** from the finished run:
   ```
   python scripts/derive_hardness.py --results <outdir>/molecule_redox_results.json
   ```
6. **Report** state Gibbs energies, the two reaction ΔG values, optional potentials vs SHE, and IP/EA/η/χ/ω. Restate which quantities are computed vs unavailable, and surface imaginary-frequency and spin-contamination warnings instead of silently accepting the result.

Resolve all `scripts/`, `assets/`, and `references/` paths relative to this skill's own directory, not the process working directory. Scripts work without pip installation (`redox_run.py` still needs the three Python dependencies; `derive_hardness.py` needs none).

## Decision rules

- **Mode.** `--mode both` (alias `one-electron`) is the default for full descriptors; it computes P, P⁻, P⁺. Use `reduction` (only EA) or `oxidation` (only IP) when the other radical is chemically irrelevant. `parent` computes only the given state and yields no couple.
- **Charge / multiplicity.** Parent defaults to charge 0, multiplicity 1. Derived states default to the lowest multiplicity compatible with their electron count (radical anion/cation doublets for a closed-shell parent). Expert overrides: `--reduced-multiplicity`, `--oxidized-multiplicity`; use them when a triplet/high-spin state is the ground state. The plan prints a warning when multiplicities differ from the parent by more than one.
- **Methods (defaults).** Opt+Freq: `PBE0-D4/def2-SVP`, SMD(solvent), TightSCF. Single point on the optimized geometry: `PBE0-D4/def2-TZVPP`, SMD(solvent), TightSCF. Gibbs estimate: `G = E_SP + (G_OptFreq − E_OptFreq)`. Change methods only when the user asks or the system demands it.
- **Solvent / temperature.** Default water, 298.15 K. A configured electrode reference must use the same solvent and temperature.
- **Imaginary frequencies.** A significant mode (< −20 cm⁻¹) is flagged, not silently accepted; the optimized structure may not be a minimum.
- **Spin contamination.** For open-shell states, `⟨S²⟩` above `S(S+1) + 0.10` is flagged; inspect the wavefunction before interpreting the state.
- **Resources.** Defaults are 4 cores, one state at a time, `%maxcore 2000` MB/core, 4 h timeout per stage, one retry. Lower `max_memory_mb_per_process` if RAM is short; changing only cores/MaxCore does not invalidate completed stages.

## Electrode references (absolute potentials)

Without a reference (`electrode_reference: {convention: none}`), the workflow reports Gibbs energies, reaction ΔG, and hardness descriptors only, and states that absolute redox potentials cannot yet be calculated. To report E vs SHE, configure a 0H⁺/1e⁻ reference in the settings YAML (`assets/molecule_reference_settings_template.yaml` for `reference_reaction`, or `assets/molecule_absolute_she_template.yaml` for `absolute_she`). Only zero-proton, one-electron references are accepted; the 2H⁺/2e⁻ CHE equation is never applied here.

## Interpretation of hardness descriptors

The descriptors come from the workflow's own reduction-convention couples:
`IP = −ΔG(oxidation_couple)`, `EA = −ΔG(reduction_couple)`, then `η = (IP−EA)/2`, `χ = (IP+EA)/2`, `ω = χ²/(2η)`. They are **adiabatic, solution-phase Gibbs descriptors** (relaxed geometries, SMD solvation, finite-temperature thermochemistry) — not vertical/Koopmans IP/EA and not gas-phase conceptual-DFT values. Hardness and the derived descriptors require both couples (`--mode both`). See `references/methodology.md` for the sign conventions and limitations.

## Outputs

Per molecule: `calculation_plan.json`, `calculation.log`, `input/neutral_input.xyz`, one directory per state (`opt_freq/attempt_NNN`, `single_point/attempt_NNN`, `checkpoint.json`, `calculation.log`), `molecule_state_energies.csv`, `molecule_redox_results.csv`, `molecule_redox_results.json`, `scientific_report.md`, `calculation_summary.json`. The hardness step adds `hardness_descriptors.json` and `hardness_descriptors.csv`.

## Validation of a finished run

A result is reportable only when: ORCA terminated normally, SCF converged, the optimization reported convergence, the frequency job produced all-real (or explicitly explained) modes, and the single-point energy was parsed. Keep the `.out` files; they are the primary evidence. A descriptor derived from a run with flagged warnings must be reported together with those warnings.

For method details and troubleshooting, see `references/workflow-details.md`; for the scientific basis and limitations, see `references/methodology.md`.
