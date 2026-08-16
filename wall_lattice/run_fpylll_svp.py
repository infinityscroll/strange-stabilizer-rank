#!/usr/bin/env python3
"""Run LLL/BKZ/SVP on an emitted integer Euclidean lattice basis."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import time

from fpylll import BKZ, GSO, IntegerMatrix, LLL, SVP


def norm_sq(row: list[int]) -> int:
    return sum(x * x for x in row)


def rows(matrix: IntegerMatrix) -> list[list[int]]:
    return [[int(matrix[i, j]) for j in range(matrix.ncols)] for i in range(matrix.nrows)]


def report(matrix: IntegerMatrix, label: str) -> tuple[int, list[int]]:
    vectors = rows(matrix)
    vector = min(vectors, key=norm_sq)
    value = norm_sq(vector)
    print(json.dumps({"stage": label, "shortest_row_norm_sq": value}), flush=True)
    return value, vector


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("basis", type=Path)
    parser.add_argument("--target", type=int, required=True)
    parser.add_argument("--bkz", type=int, nargs="*", default=(20, 30, 40))
    parser.add_argument("--svp", action="store_true")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--reduced-basis", type=Path)
    args = parser.parse_args()

    raw_basis = args.basis.read_bytes()
    data = [list(map(int, line.split())) for line in raw_basis.splitlines()]
    basis = IntegerMatrix.from_matrix(data)
    started = time.time()
    print(
        json.dumps(
            {
                "rank": basis.nrows,
                "ambient_dimension": basis.ncols,
                "target_norm_sq": args.target,
            }
        ),
        flush=True,
    )
    report(basis, "input")
    LLL.reduction(basis)
    best_norm, best_vector = report(basis, "lll")

    for block_size in args.bkz:
        parameters = BKZ.Param(block_size=block_size, max_loops=8)
        BKZ.reduction(basis, parameters)
        value, vector = report(basis, f"bkz-{block_size}")
        if value < best_norm:
            best_norm, best_vector = value, vector

    svp_proved_norm = None
    if args.svp:
        svp_vector = list(map(int, SVP.shortest_vector(basis, method="proved")))
        value = norm_sq(svp_vector)
        svp_proved_norm = value
        print(json.dumps({"stage": "svp-proved", "norm_sq": value}), flush=True)
        if value < best_norm:
            best_norm, best_vector = value, svp_vector

    payload = {
        "basis": str(args.basis),
        "basis_sha256": hashlib.sha256(raw_basis).hexdigest(),
        "elapsed_seconds": time.time() - started,
        "best_norm_sq": best_norm,
        "target_norm_sq": args.target,
        "below_target": best_norm < args.target,
        "svp_method": "proved" if args.svp else None,
        "svp_proved_norm_sq": svp_proved_norm,
        "best_vector": best_vector,
    }
    print(json.dumps(payload), flush=True)
    if args.output:
        args.output.write_text(json.dumps(payload, indent=2) + "\n")
    if args.reduced_basis:
        args.reduced_basis.write_text(
            "\n".join(" ".join(map(str, row)) for row in rows(basis)) + "\n"
        )


if __name__ == "__main__":
    main()
