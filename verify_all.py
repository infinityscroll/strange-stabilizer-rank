#!/usr/bin/env python3
"""Run the dependency-light replay and artifact-integrity audit suite."""

from __future__ import annotations

from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
SCRIPTS = (
    ROOT / "verify" / "verify_strange_stabilizer_alignment.py",
    ROOT / "verify" / "verify_qutrit_graph_hdet_ising.py",
    ROOT / "verify" / "verify_qutrit_gram_integrality.py",
    ROOT / "verify" / "verify_qutrit_stabilizer_gram_bound.py",
    ROOT / "audits" / "audit_strange_gram_rank.py",
    ROOT / "audits" / "audit_wall_minkowski_rank.py",
)


def main() -> None:
    for script in SCRIPTS:
        print(f"\n=== {script.relative_to(ROOT)} ===", flush=True)
        subprocess.run([sys.executable, str(script)], check=True)
    print("\nPASS dependency-light verification suite", flush=True)


if __name__ == "__main__":
    main()
