#!/usr/bin/env python3
"""Run the vendored deepseek-hardness workflow without pip installation.

Requires Python >= 3.11 with pydantic, PyYAML, and psutil importable. Equivalent
to the installed `deepseek-hardness molecule` command.

Usage:
  python scripts/redox_run.py molecule --xyz <molecule.xyz> --mode both \
      --output <outdir> --settings assets/molecule_settings.yaml --plan-only
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from redoxcalc.cli import main  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(main())
