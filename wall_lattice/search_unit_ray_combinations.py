#!/usr/bin/env python3
"""GPU stress test for short unit-coefficient stabilizer combinations.

Input rows are common-scaled qutrit stabilizer rays in interleaved
Eisenstein coordinates (a,b), where a+b*omega and omega^2+omega+1=0.
Each ray has embedded squared norm 2*3^n.  The search samples distinct rays
and coefficients among the six Eisenstein units, screens in complex64 on a
GPU, and recomputes every reported incumbent exactly over Z[omega].

This is a falsification search, not a certificate of nonexistence.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import time

import cupy as cp
import numpy as np


UNITS = np.array(
    [
        [1, 0],
        [0, 1],
        [-1, -1],
        [-1, 0],
        [0, -1],
        [1, 1],
    ],
    dtype=np.int64,
)


def multiply_unit(vector: np.ndarray, unit_index: int) -> np.ndarray:
    a = vector[0::2]
    b = vector[1::2]
    c, d = UNITS[unit_index]
    result = np.empty_like(vector, dtype=np.int64)
    result[0::2] = a * c - b * d
    result[1::2] = a * d + b * c - b * d
    return result


def exact_twice_norm(
    rays: np.ndarray, indices: list[int], units: list[int]
) -> tuple[int, list[int]]:
    total = np.zeros(rays.shape[1], dtype=np.int64)
    for index, unit in zip(indices, units):
        total += multiply_unit(rays[index], unit)
    a = total[0::2]
    b = total[1::2]
    value = int(np.dot(a, a) + np.dot(b, b) + np.dot(a - b, a - b))
    return value, total.tolist()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("rays", type=Path)
    parser.add_argument("--k", type=int, nargs="+", required=True)
    parser.add_argument("--batches", type=int, default=100)
    parser.add_argument("--batch-size", type=int, default=262_144)
    parser.add_argument("--device", type=int, default=0)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()

    raw_rays = np.load(args.rays).astype(np.int64, copy=False)
    if raw_rays.ndim != 2 or raw_rays.shape[1] % 2:
        raise ValueError("expected rows of interleaved Eisenstein coordinates")
    dimension = raw_rays.shape[1] // 2
    n = round(math.log(dimension, 3))
    if 3**n != dimension:
        raise ValueError("coordinate dimension is not a qutrit power")
    target = 2 * 3**n

    omega = complex(-0.5, math.sqrt(3) / 2)
    complex_rays = raw_rays[:, 0::2] + omega * raw_rays[:, 1::2]
    cp.cuda.Device(args.device).use()
    states = cp.asarray(complex_rays, dtype=cp.complex64)
    phases = cp.asarray(
        [1, omega, omega**2, -1, -omega, -(omega**2)], dtype=cp.complex64
    )
    generator = cp.random.RandomState(args.seed)

    best: dict[str, object] | None = None
    total_samples = 0
    started = time.time()
    found = False
    for k in args.k:
        if not 3 <= k <= 8:
            raise ValueError("this stress test is scoped to 3 <= k <= 8")
        for batch_index in range(args.batches):
            indices = generator.randint(len(states), size=(args.batch_size, k))
            units = generator.randint(6, size=(args.batch_size, k))
            sums = cp.zeros((args.batch_size, dimension), dtype=cp.complex64)
            for position in range(k):
                selected = states[indices[:, position]]
                sums += selected * phases[units[:, position], None]
            norms = cp.sum(cp.abs(sums) ** 2, axis=1)
            kept = min(32, args.batch_size)
            order = cp.asnumpy(cp.argpartition(norms, kept - 1)[:kept])
            candidate_indices_batch = cp.asnumpy(indices[order])
            candidate_units_batch = cp.asnumpy(units[order])
            total_samples += args.batch_size
            for row in range(kept):
                candidate_indices = candidate_indices_batch[row].tolist()
                if len(set(candidate_indices)) != k:
                    continue
                candidate_units = candidate_units_batch[row].tolist()
                exact_norm, exact_vector = exact_twice_norm(
                    raw_rays, candidate_indices, candidate_units
                )
                if exact_norm == 0:
                    continue
                if best is None or exact_norm < int(best["exact_embedded_norm_sq"]):
                    best = {
                        "k": k,
                        "indices": candidate_indices,
                        "unit_indices": candidate_units,
                        "units_as_a_b": UNITS[candidate_units].tolist(),
                        "exact_embedded_norm_sq": exact_norm,
                        "normalized_physical_norm_sq": exact_norm / target,
                        "exact_sum_a_b": exact_vector,
                        "sample_number": total_samples,
                    }
                    print(json.dumps({"incumbent": best}), flush=True)
                if exact_norm < target:
                    found = True
                    break
            if found:
                break
            if (batch_index + 1) % 10 == 0:
                print(
                    json.dumps(
                        {
                            "progress_k": k,
                            "batches": batch_index + 1,
                            "total_samples": total_samples,
                            "best_exact_embedded_norm_sq": None
                            if best is None
                            else best["exact_embedded_norm_sq"],
                        }
                    ),
                    flush=True,
                )
        if found:
            break

    payload = {
        "n": n,
        "ray_count": len(raw_rays),
        "target_embedded_norm_sq": target,
        "searched_k": args.k,
        "total_random_samples": total_samples,
        "distinct_ray_combinations": True,
        "unit_coefficients": True,
        "short_vector_found": found,
        "best": best,
        "elapsed_seconds": time.time() - started,
        "status": "falsification search only; no-short-vector is not a proof",
    }
    rendered = json.dumps(payload, indent=2) + "\n"
    print(rendered, end="")
    if args.output:
        args.output.write_text(rendered)


if __name__ == "__main__":
    main()
