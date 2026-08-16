#!/usr/bin/env python3
"""Exact bounded SVP check for an integral Euclidean lattice basis.

PARI/GP's robust Fincke--Pohst implementation (qfminim flag 2) is asked to
enumerate every nonzero coefficient vector whose exact integral Gram norm is
at most ``bound``.  Only one representative is stored, but qfminim still
returns the total count.  A returned count of zero is therefore a replayable
certificate that the lattice has no vector through that integral bound.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import time


def dot(left: list[int], right: list[int]) -> int:
    return sum(x * y for x, y in zip(left, right))


def gp_matrix(matrix: list[list[int]]) -> str:
    return "[" + ";".join(",".join(map(str, row)) for row in matrix) + "]"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("basis", type=Path)
    parser.add_argument("--bound", type=int, required=True)
    parser.add_argument("--gp", default="gp")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()

    raw = args.basis.read_bytes()
    basis = [list(map(int, line.split())) for line in raw.splitlines() if line]
    if not basis or any(len(row) != len(basis[0]) for row in basis):
        raise ValueError("basis must be a nonempty rectangular integer matrix")
    gram = [[dot(left, right) for right in basis] for left in basis]
    assert gram == [list(row) for row in zip(*gram)]

    # m=1 limits stored witnesses, not the exact total count N.  flag=2 asks
    # for PARI's slower robust Fincke--Pohst path.
    marker = "QFMINIM_RESULT="
    program = (
        f"G={gp_matrix(gram)};\n"
        f'r=qfminim(G,{args.bound},1,2);print("{marker}",r);\n'
    )
    started = time.time()
    completed = subprocess.run(
        [args.gp, "-q"],
        input=program,
        text=True,
        capture_output=True,
        check=True,
    )
    elapsed = time.time() - started
    match = re.search(rf"^{marker}\[(\d+),", completed.stdout, re.MULTILINE)
    if match is None:
        raise RuntimeError(
            "could not parse qfminim output:\n"
            + completed.stdout
            + "\nstderr:\n"
            + completed.stderr
        )
    count = int(match.group(1))
    payload = {
        "basis": str(args.basis),
        "basis_sha256": hashlib.sha256(raw).hexdigest(),
        "rank": len(basis),
        "ambient_dimension": len(basis[0]),
        "bound_squared_norm_inclusive": args.bound,
        "qfminim_vector_count": count,
        "no_nonzero_vector_through_bound": count == 0,
        "elapsed_seconds": elapsed,
        "pari_stdout": completed.stdout.strip(),
        "pari_stderr": completed.stderr.strip(),
    }
    rendered = json.dumps(payload, indent=2) + "\n"
    print(rendered, end="")
    if args.output:
        args.output.write_text(rendered)


if __name__ == "__main__":
    main()
