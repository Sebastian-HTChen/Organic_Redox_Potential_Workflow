"""Conceptual-DFT reactivity descriptors from a ``redoxcalc molecule`` result.

Reads a completed ``molecule_redox_results.json`` and derives adiabatic,
solution-phase Gibbs-based descriptors of the parent state:

    IP    = G(P+) - G(P)         (ionization potential; oxidation couple)
    EA    = G(P)  - G(P-)        (electron affinity; reduction couple)
    eta   = (IP - EA) / 2        (chemical hardness)
    chi   = (IP + EA) / 2        (Mulliken electronegativity)
    omega = chi**2 / (2 * eta)   (electrophilicity index; requires eta > 0)

The workflow stores each couple in the reduction convention,
``delta_g = G(reduced) - G(oxidized)`` with the electron excluded, so
``IP = -delta_g(oxidation_couple)`` and ``EA = -delta_g(reduction_couple)``.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import sys
from pathlib import Path

from .units import FARADAY_CONSTANT_C_PER_MOL

EV_PER_KJ_PER_MOL = 1000.0 / FARADAY_CONSTANT_C_PER_MOL

DESCRIPTOR_ORDER = (
    "ionization_potential",
    "electron_affinity",
    "chemical_hardness",
    "electronegativity",
    "electrophilicity_index",
)

DESCRIPTOR_LABELS = {
    "ionization_potential": "IP    = G(P+) - G(P)",
    "electron_affinity": "EA    = G(P) - G(P-)",
    "chemical_hardness": "eta   = (IP - EA) / 2",
    "electronegativity": "chi   = (IP + EA) / 2  (Mulliken)",
    "electrophilicity_index": "omega = chi^2 / (2*eta)  (Parr)",
}


def _value(row: dict | None, key: str) -> float | None:
    if row is None:
        return None
    value = row.get(key)
    return None if value is None else float(value)


def _energy(kj: float | None, ev: float | None) -> dict:
    return {"kJ_per_mol": kj, "eV": ev}


def derive_descriptors(payload: dict) -> dict:
    """Return IP/EA/eta/chi/omega plus derivation metadata for a completed result."""
    if payload.get("status") != "completed":
        raise ValueError("results JSON is not a completed redoxcalc molecule result")
    if payload.get("workflow") != "single_molecule_charge_states":
        raise ValueError("results JSON is not from the single_molecule_charge_states workflow")

    couples = {row.get("name"): row for row in payload.get("redox_reactions", [])}
    ox = couples.get("oxidation_couple")
    red = couples.get("reduction_couple")

    ip_kj = None if _value(ox, "delta_g_kJ_mol") is None else -_value(ox, "delta_g_kJ_mol")
    ea_kj = None if _value(red, "delta_g_kJ_mol") is None else -_value(red, "delta_g_kJ_mol")
    ip_ev = None if _value(ox, "delta_g_eV") is None else -_value(ox, "delta_g_eV")
    ea_ev = None if _value(red, "delta_g_eV") is None else -_value(red, "delta_g_eV")
    if ip_ev is None and ip_kj is not None:
        ip_ev = ip_kj * EV_PER_KJ_PER_MOL
    if ea_ev is None and ea_kj is not None:
        ea_ev = ea_kj * EV_PER_KJ_PER_MOL

    eta_kj = eta_ev = chi_kj = chi_ev = omega_kj = omega_ev = None
    warnings: list[str] = []
    if ip_kj is None and ea_kj is None:
        warnings.append(
            "No oxidation or reduction couple is present; run with --mode both (or one-electron) "
            "to obtain IP, EA, and the derived descriptors."
        )
    elif ip_kj is None:
        warnings.append("The oxidation couple is missing; only EA is reported (IP, eta, chi, omega require it).")
    elif ea_kj is None:
        warnings.append("The reduction couple is missing; only IP is reported (EA, eta, chi, omega require it).")
    else:
        eta_kj = (ip_kj - ea_kj) / 2.0
        eta_ev = (ip_ev - ea_ev) / 2.0
        chi_kj = (ip_kj + ea_kj) / 2.0
        chi_ev = (ip_ev + ea_ev) / 2.0
        if eta_kj > 0.0:
            omega_kj = chi_kj ** 2 / (2.0 * eta_kj)
            omega_ev = chi_ev ** 2 / (2.0 * eta_ev)
        else:
            warnings.append(
                f"Chemical hardness is non-positive ({eta_ev:.6f} eV); the electrophilicity index is undefined."
            )

    descriptors = {
        "ionization_potential": _energy(ip_kj, ip_ev),
        "electron_affinity": _energy(ea_kj, ea_ev),
        "chemical_hardness": _energy(eta_kj, eta_ev),
        "electronegativity": _energy(chi_kj, chi_ev),
        "electrophilicity_index": _energy(omega_kj, omega_ev),
    }

    plan = payload.get("calculation_plan", {})
    return {
        "status": "completed",
        "workflow": "conceptual_dft_hardness",
        "formula": payload.get("formula"),
        "temperature_K": payload.get("temperature_K"),
        "solvent": payload.get("solvent"),
        "orca_version": payload.get("orca_version"),
        "molecular_standard_state": payload.get("molecular_standard_state"),
        "methods": plan.get("methods"),
        "descriptors": descriptors,
        "derivation": {
            "convention": (
                "Adiabatic, solution-phase Gibbs descriptors: IP = G(P+) - G(P), "
                "EA = G(P) - G(P-), electron excluded, from the workflow's two reduction-convention couples."
            ),
            "standard_state_note": (
                "The 1 atm -> 1 M solute correction cancels in IP and EA (each is a two-state "
                "difference), so these values are identical from 1 atm or 1 M Gibbs energies."
            ),
            "not_vertical": (
                "These are not vertical (Koopmans) IP/EA and not gas-phase conceptual-DFT values; "
                "they use relaxed geometries, SMD electronic solvation, and ORCA finite-temperature "
                "harmonic thermochemistry."
            ),
        },
        "warnings": warnings,
    }


def _fmt(value: float | None) -> str:
    return "" if value is None else f"{value:.6f}"


def to_csv_rows(result: dict) -> list[tuple[str, str, str]]:
    rows: list[tuple[str, str, str]] = [("descriptor", "kJ_per_mol", "eV")]
    for name in DESCRIPTOR_ORDER:
        d = result["descriptors"][name]
        rows.append((name, _fmt(d["kJ_per_mol"]), _fmt(d["eV"])))
    return rows


def _csv(result: dict) -> str:
    buffer = io.StringIO()
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerows(to_csv_rows(result))
    return buffer.getvalue()


def format_text(result: dict) -> str:
    lines = [
        f"Chemical-hardness descriptors for {result.get('formula') or 'unknown formula'}",
        f"ORCA {result.get('orca_version')}, {result.get('temperature_K')} K, SMD({result.get('solvent')})",
        "",
        f"{'descriptor':<22} {'kJ/mol':>16} {'eV':>16}",
    ]
    for name in DESCRIPTOR_ORDER:
        d = result["descriptors"][name]
        lines.append(f"{name:<22} {_fmt(d['kJ_per_mol']):>16} {_fmt(d['eV']):>16}")
    lines += ["", "Definitions:"]
    lines += [f"  {name}: {DESCRIPTOR_LABELS[name]}" for name in DESCRIPTOR_ORDER]
    lines += [
        "",
        "Convention:",
        f"  {result['derivation']['convention']}",
        "",
        f"  {result['derivation']['standard_state_note']}",
        "",
        f"  {result['derivation']['not_vertical']}",
    ]
    if result.get("warnings"):
        lines += ["", "Warnings:"]
        lines += [f"  ! {w}" for w in result["warnings"]]
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="deepseek-hardness hardness",
        description="Derive IP, EA, chemical hardness, electronegativity, and electrophilicity "
                    "from a completed `redoxcalc molecule` run.",
    )
    parser.add_argument("--results", required=True, type=Path, help="molecule_redox_results.json")
    parser.add_argument("--output", type=Path, help="output directory (default: results file directory)")
    parser.add_argument("--format", choices=("text", "json", "csv"), default="text")
    args = parser.parse_args(argv)

    results_path = Path(args.results).expanduser().resolve()
    try:
        payload = json.loads(results_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        print(f"deepseek-hardness: error: cannot read results {results_path}: {exc}", file=sys.stderr)
        return 2
    try:
        result = derive_descriptors(payload)
    except ValueError as exc:
        print(f"deepseek-hardness: error: {exc}", file=sys.stderr)
        return 2

    result["source_results"] = str(results_path)
    output_dir = Path(args.output).expanduser().resolve() if args.output else results_path.parent
    output_dir.mkdir(parents=True, exist_ok=True)
    json_path = output_dir / "hardness_descriptors.json"
    csv_path = output_dir / "hardness_descriptors.csv"
    json_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    csv_path.write_text(_csv(result), encoding="utf-8")

    if args.format == "json":
        print(json.dumps(result, indent=2))
    elif args.format == "csv":
        print(_csv(result), end="")
    else:
        print(format_text(result))
        print()
        print(f"Wrote {json_path}")
        print(f"Wrote {csv_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
