#!/usr/bin/env python3
"""Replay finite cases of the quantitative qutrit stabilizer Gram lemma.

This is a falsification/constant check for the analytic proof, not a
replacement for its all-n induction.  It exhausts all independent subsets of
the 12 one-qutrit stabilizer rays, exhausts all pairs among the 360 two-qutrit
rays, and checks deterministic broad samples of triples and quadruples.
The smallest sampled candidates are recomputed from exact phase descriptors
at high precision.
"""

from __future__ import annotations

from itertools import combinations, product
import math

import mpmath as mp
import numpy as np


# A state descriptor is (support_dimension, ((basis_index, omega_exponent), ...)).
Descriptor = tuple[int, tuple[tuple[int, int], ...]]


def one_qutrit_descriptors() -> list[Descriptor]:
    states: list[Descriptor] = []
    for x in range(3):
        states.append((0, ((x, 0),)))
    for a, b in product(range(3), repeat=2):
        states.append(
            (1, tuple((x, (a * x * x + b * x) % 3) for x in range(3)))
        )
    assert len(states) == 12
    return states


def canonical_lines() -> list[tuple[tuple[int, int], tuple[int, int]]]:
    directions = ((1, 0), (0, 1), (1, 1), (1, 2))
    lines: list[tuple[tuple[int, int], tuple[int, int]]] = []
    for u, v in directions:
        for level in range(3):
            offsets = [
                (x, y)
                for x, y in product(range(3), repeat=2)
                if (-v * x + u * y) % 3 == level
            ]
            lines.append((min(offsets), (u, v)))
    return lines


def two_qutrit_descriptors() -> list[Descriptor]:
    states: list[Descriptor] = []
    for x, y in product(range(3), repeat=2):
        states.append((0, ((3 * x + y, 0),)))

    for offset, direction in canonical_lines():
        for a, b in product(range(3), repeat=2):
            support = []
            for t in range(3):
                x = (offset[0] + t * direction[0]) % 3
                y = (offset[1] + t * direction[1]) % 3
                support.append((3 * x + y, (a * t * t + b * t) % 3))
            states.append((1, tuple(support)))

    for a, b, c, d, e in product(range(3), repeat=5):
        support = []
        for x, y in product(range(3), repeat=2):
            exponent = a * x * x + b * y * y + c * x * y + d * x + e * y
            support.append((3 * x + y, exponent % 3))
        states.append((2, tuple(support)))

    assert len(states) == 360
    return states


def vectors(descriptors: list[Descriptor], dimension: int) -> np.ndarray:
    omega = np.exp(2j * np.pi / 3)
    result = np.zeros((len(descriptors), dimension), dtype=np.complex128)
    for row, (support_dimension, support) in enumerate(descriptors):
        scale = 3.0 ** (-support_dimension / 2)
        for index, exponent in support:
            result[row, index] = scale * omega**exponent
    return result


def high_precision_gram(
    descriptors: list[Descriptor], indices: tuple[int, ...], precision: int = 80
) -> mp.matrix:
    mp.mp.dps = precision
    omega = mp.e ** (2j * mp.pi / 3)
    maps = [dict(descriptors[index][1]) for index in indices]
    gram = mp.matrix(len(indices), len(indices))
    for i, index_i in enumerate(indices):
        r_i = descriptors[index_i][0]
        for j, index_j in enumerate(indices):
            r_j = descriptors[index_j][0]
            common = maps[i].keys() & maps[j].keys()
            total = sum(
                (omega ** ((maps[j][x] - maps[i][x]) % 3) for x in common),
                mp.mpc(0),
            )
            gram[i, j] = total / mp.sqrt(mp.mpf(3) ** (r_i + r_j))
    return gram


def precise_minimum(
    descriptors: list[Descriptor], indices: tuple[int, ...]
) -> mp.mpf:
    eigenvalues, _ = mp.eighe(high_precision_gram(descriptors, indices))
    return min(mp.re(eigenvalues[j]) for j in range(len(indices)))


def exhaustive_minima(
    gram: np.ndarray, max_size: int
) -> dict[int, tuple[float, tuple[int, ...], int]]:
    result: dict[int, tuple[float, tuple[int, ...], int]] = {}
    for size in range(1, max_size + 1):
        minimum = math.inf
        witness: tuple[int, ...] = ()
        independent = 0
        for subset in combinations(range(gram.shape[0]), size):
            eigenvalue = float(np.linalg.eigvalsh(gram[np.ix_(subset, subset)])[0])
            if eigenvalue <= 1e-10:
                continue
            independent += 1
            if eigenvalue < minimum:
                minimum = eigenvalue
                witness = subset
        result[size] = minimum, witness, independent
    return result


def sampled_minimum(
    gram: np.ndarray, size: int, sample_count: int, seed: int
) -> tuple[float, tuple[int, ...], int]:
    rng = np.random.default_rng(seed)
    minimum = math.inf
    witness: tuple[int, ...] = ()
    independent = 0
    for _ in range(sample_count):
        subset = tuple(sorted(int(x) for x in rng.choice(gram.shape[0], size, False)))
        eigenvalue = float(np.linalg.eigvalsh(gram[np.ix_(subset, subset)])[0])
        if eigenvalue <= 1e-10:
            continue
        independent += 1
        if eigenvalue < minimum:
            minimum = eigenvalue
            witness = subset
    return minimum, witness, independent


def log10_recurrence(max_k: int) -> list[float]:
    log_b = 0.0
    values = [log_b]
    for k in range(2, max_k + 1):
        log_epsilon = log_b - math.log(2 * k)
        log_connected = (1 - k) * math.log(k) + 2 * k * (k - 1) * log_epsilon
        log_b = min(log_b - math.log(2), log_connected)
        values.append(log_b)
    return [value / math.log(10) for value in values]


def main() -> None:
    one = one_qutrit_descriptors()
    one_vectors = vectors(one, 3)
    one_gram = one_vectors.conj() @ one_vectors.T
    one_results = exhaustive_minima(one_gram, 3)

    two = two_qutrit_descriptors()
    two_vectors = vectors(two, 9)
    two_gram = two_vectors.conj() @ two_vectors.T
    off_diagonal = np.abs(two_gram - np.eye(len(two)))
    assert float(off_diagonal.max()) < 1.0 - 1e-10  # all 360 rays are distinct

    pair_result = exhaustive_minima(two_gram, 2)[2]
    triple_result = sampled_minimum(two_gram, 3, 50_000, 20260816)
    quadruple_result = sampled_minimum(two_gram, 4, 50_000, 20260817)

    log_bounds = log10_recurrence(6)
    assert abs(log_bounds[1] - math.log10(1 / 512)) < 1e-12

    print("Analytic recurrence lower bounds:")
    print("  b_1 = 1")
    print("  b_2 = 1/512")
    for k in range(3, 7):
        print(f"  log10(b_{k}) = {log_bounds[k - 1]:.6f}")

    print("Exhaustive one-qutrit independent-family minima:")
    for size, (minimum, witness, count) in one_results.items():
        precise = precise_minimum(one, witness)
        assert math.log10(float(precise)) >= log_bounds[size - 1] - 1e-8
        print(
            f"  k={size}: lambda_min={mp.nstr(precise, 30)} "
            f"over {count} independent subsets; witness={witness}"
        )

    print("Two-qutrit checks:")
    for size, result, label in (
        (2, pair_result, "all pairs"),
        (3, triple_result, "50,000 deterministic triples"),
        (4, quadruple_result, "50,000 deterministic quadruples"),
    ):
        minimum, witness, independent = result
        precise = precise_minimum(two, witness)
        assert math.log10(float(precise)) >= log_bounds[size - 1] - 1e-8
        print(
            f"  k={size}: lambda_min={mp.nstr(precise, 30)}; "
            f"{label}, {independent} independent; witness={witness}"
        )

    print("PASS every finite check lies above the analytic b_k recurrence")


if __name__ == "__main__":
    main()
