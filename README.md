# deepseek-hardness

**English** | [中文](README.zh-CN.md)

ORCA-based redox-potential and chemical-hardness workflow for organic molecules. It is packaged both as a reusable agent skill (`SKILL.md`) and as an installable Python command (`deepseek-hardness`).

For one molecule given as an XYZ of the neutral/parent state, it computes three electronic states — parent P, radical anion P⁻, radical cation P⁺ — each via PBE0-D4/def2-SVP/SMD optimization + frequencies followed by a PBE0-D4/def2-TZVPP/SMD single point, and assembles:

- per-state solution-phase Gibbs energies `G = E_SP + (G_OptFreq − E_OptFreq)`;
- two 0H⁺/1e⁻ reduction couples: `P + e⁻ → P⁻` and `P⁺ + e⁻ → P`;
- optional standard potentials vs SHE through an explicitly configured, sourced electrode reference (`reference_reaction` or `absolute_she`);
- conceptual-DFT descriptors: ionization potential IP, electron affinity EA, chemical hardness η = (IP−EA)/2, Mulliken electronegativity χ = (IP+EA)/2, and electrophilicity index ω = χ²/(2η).

The workflow vendors the one-electron charge-state core of `redoxcalc` (organic-redox-orca, v0.2.0) and adds the hardness layer. It does not include the full CLI's known-E0 Nernst path, 2H⁺/2e⁻ CHE, Pourbaix, Streamlit GUI, or PBS/HPC backend.

## Install

Python ≥ 3.11, ORCA 6.x installed separately (this project does not redistribute ORCA). RDKit is optional.

```powershell
python -m pip install -e ".[smiles]"
deepseek-hardness molecule --xyz assets/example_neutral.xyz --mode both --output results/example --settings assets/molecule_settings.yaml --plan-only
```

ORCA discovery order: `orca.executable` in the settings YAML → `ORCA_EXE` → `ORCA_DIR` → `orca` on `PATH`. For example:

```powershell
$env:ORCA_EXE = 'D:\ORCA\orca.exe'
deepseek-hardness molecule --xyz assets/example_neutral.xyz --mode both --output results/example --settings assets/molecule_settings.yaml --yes
deepseek-hardness hardness --results results/example/molecule_redox_results.json
```

The two `scripts/` wrappers run without pip installation (from the repository root):

```powershell
python scripts/redox_run.py molecule --xyz assets/example_neutral.xyz --mode both --output results/example --settings assets/molecule_settings.yaml --plan-only
python scripts/derive_hardness.py --results results/example/molecule_redox_results.json
```

`derive_hardness.py` needs only the standard library.

## Hardness descriptors

The workflow stores each couple in the reduction convention `ΔG = G(reduced) − G(oxidized)`, electron excluded. The skill therefore reads

- `IP = −ΔG(oxidation_couple)` — from `P⁺ + e⁻ → P`;
- `EA = −ΔG(reduction_couple)` — from `P + e⁻ → P⁻`;

and derives η, χ, and ω. These are adiabatic, solution-phase Gibbs descriptors (relaxed geometries, SMD electronic solvation, ORCA finite-temperature thermochemistry), not vertical/Koopmans IP/EA and not gas-phase conceptual-DFT values. Both couples are required; `--mode both` (or `one-electron`) is the default.

## Electrode references

Without a reference, the output reports Gibbs energies, reaction ΔG, and hardness descriptors only, and states that absolute potentials cannot yet be calculated. To obtain E vs SHE, configure a 0H⁺/1e⁻ reference in the settings YAML:

- `assets/molecule_reference_settings_template.yaml` — matched reference-reaction cycle,
  `E_target = E_ref + (ΔG_ref − ΔG_target)/F`;
- `assets/molecule_absolute_she_template.yaml` — absolute-SHE convention,
  `E_target = −(ΔG_target − G(e⁻))/F − E_abs(SHE)`.

Only zero-proton, one-electron references are accepted; the 2H⁺/2e⁻ CHE equation is never applied. All reference values must carry explicit sources and uncertainties; placeholders are rejected.

## Repository layout

```text
SKILL.md                 agent-skill instructions
README.md
LICENSE                  MIT
pyproject.toml
src/redoxcalc/           vendored workflow core + hardness.py
scripts/
  redox_run.py           no-install entry point for the ORCA workflow
  derive_hardness.py     no-install descriptor derivation
references/
  methodology.md         scientific basis, sign conventions, limitations
  workflow-details.md    ORCA templates, decision rules, troubleshooting
assets/
  molecule_settings.yaml
  molecule_reference_settings_template.yaml
  molecule_absolute_she_template.yaml
  example_neutral.xyz    hydroquinone composition fixture (illustrative only)
```

## Limitations

The example XYZ is a composition fixture, not an ORCA result. No benchmark or predictive-accuracy claim is made. The workflow is a fixed-species model: it does not enumerate protonation states, does not compute pKa, and does not report apparent/formal potentials. Imaginary-frequency and spin-contamination warnings are reported, not silently accepted. Reported uncertainties for potentials cover the configured reference inputs only and exclude target DFT/model error.

## License

MIT — see [LICENSE](LICENSE).
