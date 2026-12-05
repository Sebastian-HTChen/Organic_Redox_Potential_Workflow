"""Command-line entry point for the deepseek-hardness skill.

Exposes the vendored one-electron charge-state workflow (``molecule``) and the
conceptual-DFT descriptor derivation (``hardness``). The full redoxcalc CLI
(known-E0, CHE, Pourbaix, Streamlit GUI, PBS/HPC backend) is not part of this
skill and is not vendored here.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from .errors import RedoxCalcError
from .hardness import main as hardness_main
from .molecule_workflow import (
    build_molecule_plan,
    format_plan,
    load_molecule_settings,
    run_molecule_calculation,
)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="deepseek-hardness",
        description="ORCA redox-potential and chemical-hardness workflow for organic molecules",
    )
    commands = parser.add_subparsers(dest="command", required=True)

    molecule = commands.add_parser(
        "molecule", help="calculate parent, radical-anion, and radical-cation states for one molecule"
    )
    molecule.add_argument("--xyz", required=True, type=Path, help="XYZ geometry of the parent molecule")
    molecule.add_argument(
        "--mode", required=True, choices=("one-electron", "both", "reduction", "oxidation", "parent"),
        help="couples to calculate; one-electron = both; parent = only the given state (no couple)",
    )
    molecule.add_argument("--charge", type=int, help="parent-state charge (default from settings, else 0)")
    molecule.add_argument("--multiplicity", type=int, help="parent-state spin multiplicity (default 1)")
    molecule.add_argument("--reduced-multiplicity", type=int, help="expert override for the reduced state")
    molecule.add_argument("--oxidized-multiplicity", type=int, help="expert override for the oxidized state")
    molecule.add_argument("--output", required=True, type=Path, help="output directory for state calculations")
    molecule.add_argument("--settings", type=Path, help="optional YAML methods/resources/reference settings")
    molecule.add_argument("--plan-only", action="store_true", help="validate and print plan without running ORCA")
    molecule.add_argument("--yes", action="store_true", help="run ORCA after printing the plan without prompting")
    molecule.add_argument("--plan-format", choices=("text", "json"), default="text")

    hardness = commands.add_parser(
        "hardness", help="derive IP/EA/hardness/electronegativity/electrophilicity from a completed molecule run"
    )
    hardness.add_argument("--results", required=True, type=Path, help="molecule_redox_results.json")
    hardness.add_argument("--output", type=Path, help="output directory (default: the results file directory)")
    hardness.add_argument("--format", choices=("text", "json", "csv"), default="text")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        if args.command == "molecule":
            settings = load_molecule_settings(args.settings)
            overrides = {
                key: value
                for key, value in (
                    ("parent_charge", args.charge),
                    ("parent_multiplicity", args.multiplicity),
                    ("reduced_multiplicity", args.reduced_multiplicity),
                    ("oxidized_multiplicity", args.oxidized_multiplicity),
                )
                if value is not None
            }
            if overrides:
                settings = settings.model_copy(update={"states": settings.states.model_copy(update=overrides)})
            plan = build_molecule_plan(args.xyz, args.mode, settings, args.output)
            if args.plan_format == "json":
                print(json.dumps(plan, indent=2))
            else:
                print(format_plan(plan))
            if args.plan_only:
                return 0
            if not args.yes:
                if not sys.stdin.isatty():
                    print(
                        "deepseek-hardness: use --plan-only or pass --yes to run in a non-interactive shell",
                        file=sys.stderr,
                    )
                    return 2
                try:
                    answer = input("Start these ORCA calculations? [y/N] ").strip().casefold()
                except EOFError:
                    answer = ""
                if answer not in {"y", "yes"}:
                    print("No ORCA calculations were started.")
                    return 0
            outputs = run_molecule_calculation(args.xyz, args.mode, args.output, settings)
            for label, path in outputs.items():
                print(f"{label}: {path}")
            results = json.loads(outputs["json"].read_text(encoding="utf-8"))
            print()
            for name, state in results["states"].items():
                print(f"G({name}) = {state['energy_hartree']:.8f} Eh")
            for row in results["redox_reactions"]:
                potential = row["potential_V_vs_SHE"]
                shown = "unavailable" if potential is None else f"{potential:.3f} V vs SHE"
                print(f"{row['reaction']}: dG = {row['delta_g_kJ_mol']:.2f} kJ/mol, E = {shown}")
            if any(row["potential_V_vs_SHE"] is None for row in results["redox_reactions"]):
                print(
                    "Absolute redox potentials cannot yet be calculated for reactions marked 'unavailable': "
                    "no validated 0H+/1e- electrode reference is configured for them. "
                    "Gibbs energies and reaction dG values are reported."
                )
            for warning in results.get("warnings", []):
                print(f"WARNING: {warning}")
            return 0
        if args.command == "hardness":
            argv = ["--results", str(args.results), "--format", args.format]
            if args.output:
                argv += ["--output", str(args.output)]
            return hardness_main(argv)
    except RedoxCalcError as exc:
        print(f"deepseek-hardness: error: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
