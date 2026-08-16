#!/usr/bin/env python3
"""Exact stress test for the qutrit stabilizer Gram-integrality lemma.

This is not a replacement for the analytic proof.  It exhausts all pairs of
the 360 canonical two-qutrit stabilizer rays and tests exact scaled Gram
determinants on deterministic random families.
"""

from __future__ import annotations

import itertools
import math
import random
from dataclasses import dataclass


# Eisenstein integer a+b*omega with omega^2=-1-omega.
Eisenstein = tuple[int, int]


def eadd(x: Eisenstein, y: Eisenstein) -> Eisenstein:
    return x[0] + y[0], x[1] + y[1]


def eneg(x: Eisenstein) -> Eisenstein:
    return -x[0], -x[1]


def emul(x: Eisenstein, y: Eisenstein) -> Eisenstein:
    a, b = x
    c, d = y
    return a * c - b * d, a * d + b * c - b * d


def econj(x: Eisenstein) -> Eisenstein:
    a, b = x
    return a - b, -b


def epow(k: int) -> Eisenstein:
    return ((1, 0), (0, 1), (-1, -1))[k % 3]


def enorm(x: Eisenstein) -> int:
    a, b = x
    return a * a - a * b + b * b


@dataclass(frozen=True)
class CanonicalState:
    # Map computational-basis labels to exponents of omega.  The omitted
    # normalization is the reciprocal square root of len(phases).
    phases: tuple[tuple[int, int], ...]

    @property
    def support_size(self) -> int:
        return len(self.phases)

    def as_dict(self) -> dict[int, int]:
        return dict(self.phases)


def canonical_lines() -> list[tuple[tuple[int, int], tuple[int, int]]]:
    directions = ((1, 0), (0, 1), (1, 1), (1, 2))
    lines: list[tuple[tuple[int, int], tuple[int, int]]] = []
    for u, v in directions:
        for level in range(3):
            offsets = [
                (x, y)
                for x, y in itertools.product(range(3), repeat=2)
                if (-v * x + u * y) % 3 == level
            ]
            lines.append((min(offsets), (u, v)))
    return lines


def all_two_qutrit_states() -> list[CanonicalState]:
    states: list[CanonicalState] = []
    for x, y in itertools.product(range(3), repeat=2):
        states.append(CanonicalState((((3 * x + y), 0),)))

    for offset, direction in canonical_lines():
        for a, b in itertools.product(range(3), repeat=2):
            entries = []
            for t in range(3):
                x = (offset[0] + t * direction[0]) % 3
                y = (offset[1] + t * direction[1]) % 3
                entries.append((3 * x + y, (a * t * t + b * t) % 3))
            states.append(CanonicalState(tuple(sorted(entries))))

    for a, b, c, d, e in itertools.product(range(3), repeat=5):
        entries = []
        for x, y in itertools.product(range(3), repeat=2):
            exponent = a * x * x + b * y * y + c * x * y + d * x + e * y
            entries.append((3 * x + y, exponent % 3))
        states.append(CanonicalState(tuple(entries)))

    assert len(states) == 360
    assert len(set(states)) == 360
    return states


def scaled_inner(left: CanonicalState, right: CanonicalState) -> Eisenstein:
    """Return sqrt(|A_left||A_right|) times the normalized inner product."""
    a = left.as_dict()
    b = right.as_dict()
    total = (0, 0)
    for label in a.keys() & b.keys():
        total = eadd(total, epow(b[label] - a[label]))
    return total


def permutation_sign(perm: tuple[int, ...]) -> int:
    inversions = sum(
        perm[i] > perm[j]
        for i in range(len(perm))
        for j in range(i + 1, len(perm))
    )
    return -1 if inversions % 2 else 1


def determinant(matrix: list[list[Eisenstein]]) -> Eisenstein:
    n = len(matrix)
    total = (0, 0)
    for perm in itertools.permutations(range(n)):
        term = (1, 0)
        for i, j in enumerate(perm):
            term = emul(term, matrix[i][j])
        if permutation_sign(perm) < 0:
            term = eneg(term)
        total = eadd(total, term)
    return total


def exact_pair_audit(states: list[CanonicalState]) -> None:
    pairs = 0
    nonzero = 0
    for i, left in enumerate(states):
        for right in states[i:]:
            pairs += 1
            h = scaled_inner(left, right)
            if h != (0, 0):
                nonzero += 1
            u = min(left.support_size, right.support_size)
            # |<left|right>|^2<=u/v is exactly Norm(h)<=u^2.
            assert enorm(h) <= u * u
            assert scaled_inner(right, left) == econj(h)
    print(f"PASS exact support-ratio and Hermiticity audit on {pairs} pairs; "
          f"{nonzero} overlaps nonzero")


def determinant_audit(states: list[CanonicalState]) -> None:
    rng = random.Random(20260816)
    checked = 0
    dependent = 0
    for size, trials in ((2, 1000), (3, 1000), (4, 750), (5, 300), (6, 100)):
        for _ in range(trials):
            family = rng.sample(states, size)
            h = [
                [scaled_inner(family[i], family[j]) for j in range(size)]
                for i in range(size)
            ]
            for i in range(size):
                for j in range(size):
                    assert h[j][i] == econj(h[i][j])
            det = determinant(h)
            # Hermitian plus Eisenstein-integral forces the omega coefficient
            # to vanish.  Positivity makes the remaining integer nonnegative.
            assert det[1] == 0
            assert det[0] >= 0
            if det[0] == 0:
                dependent += 1
                continue
            checked += 1
            assert det[0] >= 1
            product_supports = math.prod(state.support_size for state in family)
            # det(G)=det(H)/product_supports.
            assert det[0] / product_supports >= 1 / product_supports
    print(f"PASS {checked} positive exact scaled Gram determinants; "
          f"{dependent} dependent samples skipped")


def connected_path_audit(states: list[CanonicalState]) -> None:
    rng = random.Random(20260817)
    roots = [state for state in states if state.support_size == 1]
    connected = 0
    for size in range(2, 8):
        for _ in range(1000):
            family = [rng.choice(roots)] + rng.sample(states, size - 1)
            for epsilon in (0.2, 0.35, 0.5, 0.7):
                adjacency = [[] for _ in family]
                for i in range(size):
                    for j in range(i + 1, size):
                        h = scaled_inner(family[i], family[j])
                        overlap_sq = enorm(h) / (
                            family[i].support_size * family[j].support_size
                        )
                        if overlap_sq >= epsilon * epsilon:
                            adjacency[i].append(j)
                            adjacency[j].append(i)
                seen = {0}
                frontier = [0]
                while frontier:
                    i = frontier.pop()
                    for j in adjacency[i]:
                        if j not in seen:
                            seen.add(j)
                            frontier.append(j)
                if len(seen) != size:
                    continue
                connected += 1
                bound = epsilon ** (-2 * (size - 1))
                assert max(state.support_size for state in family) <= bound + 1e-12
    print(f"PASS support propagation on {connected} connected threshold graphs")


def main() -> None:
    states = all_two_qutrit_states()
    exact_pair_audit(states)
    determinant_audit(states)
    connected_path_audit(states)


if __name__ == "__main__":
    main()
