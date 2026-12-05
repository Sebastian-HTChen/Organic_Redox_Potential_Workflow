# Workflow details: ORCA templates, decision rules, troubleshooting

## ORCA input template

The generator writes one input per stage. For the default methods and ORCA 6, the route line is assembled as `! <functional> <basis> TightSCF <task> SMD(<solvent>)`, with `%pal nprocs N end`, `%maxcore <MB>`, `%freq Temp <T> end` (Opt+Freq only), and a named-geometry `* xyzfile <charge> <multiplicity> geometry.xyz` block. Concretely:

**Opt+Freq (PBE0-D4/def2-SVP):**

```
! PBE0 D4 def2-SVP TightSCF Opt Freq SMD(water)
%pal nprocs 4 end
%maxcore 2000
%freq Temp 298.15 end
* xyzfile 0 1 geometry.xyz
```

**Single point (PBE0-D4/def2-TZVPP):**

```
! PBE0 D4 def2-TZVPP TightSCF SP SMD(water)
%pal nprocs 4 end
%maxcore 2000
* xyzfile 0 1 geometry.xyz
```

Open-shell states (multiplicity > 1) run as UKS, which is ORCA's default for those multiplicities.

## Decision rules

- **Charge/multiplicity.** Parent default `(0, 1)`. Derived states default to the lowest multiplicity compatible with their electron count. Override only with a chemical reason (e.g. a lower-lying triplet). Adding/removing one electron changes S by 1/2, so a derived multiplicity that differs from the parent by more than one compares different spin manifolds.
- **Methods.** Keep `PBE0-D4/def2-SVP → def2-TZVPP` unless the user explicitly requests another level of theory. The functional label must request D4 explicitly (e.g. `PBE0-D4`).
- **Solvent/temperature.** Default water, 298.15 K. An electrode reference must use the same solvent and temperature.
- **Thresholds.** Imaginary frequency < −20 cm⁻¹ → investigate; `⟨S²⟩` above `S(S+1) + 0.10` → inspect the wavefunction.
- **Resources.** Default 4 cores, 1 state at a time, `%maxcore 2000` MB/core, 4 h timeout/stage, 1 retry. With 8+ cores, `max_parallel_calculations: 2` runs two states at once (each gets half the cores). Changing only cores/MaxCore does not invalidate completed stages.

## Checkpointing and reuse

A completed stage is reused only when all of the following match: input geometry bytes, charge, multiplicity, method/basis, solvent, temperature, ORCA version, generated input (ignoring `%pal`/`%maxcore`), and the recorded SHA-256 hashes of the input, output, and geometries. The output must still parse as normally terminated and converged. A scientific mismatch creates a new `attempt_NNN` folder and preserves the old one. Timeouts are not retried with the same input.

The workflow refuses to write into an output directory that contains results from a different structure or another workflow's markers (`ox/`, `red/`, `h2_gas/`, `quantum_chemistry_summary.json`, `redox_potentials.json`).

## Troubleshooting

| Message | Action |
|---|---|
| `ORCA executable was not found` | Set `ORCA_EXE` or `orca.executable` in the settings YAML |
| `spin multiplicity ... inconsistent with N electrons` | The XYZ is not a closed-shell neutral, or the multiplicity is wrong for the electron count |
| `Atoms i and j ... apart` | Duplicated atoms or coordinates not in Ångström |
| `differs from the requested XYZ` | Use a new `--output` folder for a different structure |
| `contains results from another workflow` | Choose a new `--output` folder |
| `... failed after N attempt(s)` | Open the latest `attempt_NNN/job.out`; adjust settings or geometry and re-run |
| `use --plan-only or pass --yes` | Non-interactive shell: review with `--plan-only`, then pass `--yes` |

## Validation

A run is reportable only when every state's Opt+Freq and single point terminated normally, SCF converged, the optimization reported convergence, the frequency list parsed, and the single-point energy was parsed. Imaginary-frequency and spin-contamination warnings must accompany the result, not be suppressed.
