#!/usr/bin/env python3
"""Derive IP/EA/hardness/electronegativity/electrophilicity from a completed run.

No third-party dependencies are needed for this script (standard library only).
Equivalent to the installed `deepseek-hardness hardness` command.

Usage:
  python scripts/derive_hardness.py --results <outdir>/molecule_redox_results.json
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from redoxcalc.hardness import main  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(main())
