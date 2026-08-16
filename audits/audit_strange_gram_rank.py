#!/usr/bin/env python3
"""Independent exact checks for the qutrit stabilizer Gram/rank argument.

This is not a replacement for the analytic proof.  It targets its two
normalization-sensitive inputs:

* after multiplying canonical stabilizer rays by the square root of their
  support size, every Gram entry is an Eisenstein integer and every
  nonsingular Gram determinant is a positive ordinary integer;
* the stated logarithmic recurrence really has
  ``-log(b_k) <= (64 k^2)^k`` (a deliberately loose explicit envelope).

All one-qutrit families are checked exhaustively.  Two-qutrit families are
checked exhaustively in pairs and on deterministic samples of larger tuples.
"""

from __future__ import annotations

from itertools import combinations, permutations, product
import math
import random


Eisenstein = tuple[int, int]  # a+b*omega, omega^2=-1-omega


def add(x: Eisenstein, y: Eisenstein) -> Eisenstein:
    return x[0] + y[0], x[1] + y[1]


def neg(x: Eisenstein) -> Eisenstein:
    return -x[0], -x[1]


def mul(x: Eisenstein, y: Eisenstein) -> Eisenstein:
    a, b = x
    c, d = y
    return a * c - b * d, a * d + b * c - b * d


def conj(x: Eisenstein) -> Eisenstein:
    a, b = x
    return a - b, -b


def norm(x: Eisenstein) -> int:
    return mul(conj(x), x)[0]


def omega(k: int) -> Eisenstein:
    return ((1, 0), (0, 1), (-1, -1))[k % 3]


def inner(x: tuple[Eisenstein, ...], y: tuple[Eisenstein, ...]) -> Eisenstein:
    out = (0, 0)
    for a, b in zip(x, y, strict=True):
        out = add(out, mul(conj(a), b))
    return out


def determinant(matrix: tuple[tuple[Eisenstein, ...], ...]) -> Eisenstein:
    n = len(matrix)
    out = (0, 0)
    for p in permutations(range(n)):
        inversions = sum(p[i] > p[j] for i in range(n) for j in range(i + 1, n))
        term = (1, 0)
        for i, j in enumerate(p):
            term = mul(term, matrix[i][j])
        out = add(out, neg(term) if inversions % 2 else term)
    return out


def gram(vectors: tuple[tuple[Eisenstein, ...], ...]) -> tuple[tuple[Eisenstein, ...], ...]:
    return tuple(tuple(inner(x, y) for y in vectors) for x in vectors)


def one_qutrit_rays() -> list[tuple[tuple[Eisenstein, ...], int]]:
    rays: list[tuple[tuple[Eisenstein, ...], int]] = []
    zero = (0, 0)
    for point in range(3):
        ray = [zero] * 3
        ray[point] = (1, 0)
        rays.append((tuple(ray), 1))
    for a, b in product(range(3), repeat=2):
        rays.append((tuple(omega(a * x * x + b * x) for x in range(3)), 3))
    assert len(rays) == 12
    return rays


def affine_lines() -> list[tuple[tuple[int, int], tuple[int, int]]]:
    result = []
    for u, v in ((1, 0), (0, 1), (1, 1), (1, 2)):
        for level in range(3):
            points = [
                (x, y)
                for x, y in product(range(3), repeat=2)
                if (-v * x + u * y) % 3 == level
            ]
            result.append((min(points), (u, v)))
    return result


def two_qutrit_rays() -> list[tuple[tuple[Eisenstein, ...], int]]:
    zero = (0, 0)
    rays: list[tuple[tuple[Eisenstein, ...], int]] = []
    for x, y in product(range(3), repeat=2):
        ray = [zero] * 9
        ray[3 * x + y] = (1, 0)
        rays.append((tuple(ray), 1))
    for offset, direction in affine_lines():
        for a, b in product(range(3), repeat=2):
            ray = [zero] * 9
            for t in range(3):
                x = (offset[0] + t * direction[0]) % 3
                y = (offset[1] + t * direction[1]) % 3
                ray[3 * x + y] = omega(a * t * t + b * t)
            rays.append((tuple(ray), 3))
    for a, b, c, d, e in product(range(3), repeat=5):
        ray = []
        for x, y in product(range(3), repeat=2):
            ray.append(omega(a * x * x + b * y * y + c * x * y + d * x + e * y))
        rays.append((tuple(ray), 9))
    assert len(rays) == 360
    return rays


def check_family(family: tuple[tuple[Eisenstein, ...], ...]) -> None:
    det = determinant(gram(family))
    assert det[1] == 0, det
    # An unnormalized Gram determinant is zero for a dependent family and a
    # positive ordinary integer for an independent family.
    assert det[0] >= 0, det
    if det != (0, 0):
        assert det[0] >= 1


def check_overlap_support_bound(
    left: tuple[Eisenstein, ...], u: int, right: tuple[Eisenstein, ...], v: int
) -> None:
    # If u<=v, |<sigma|tau>|^2<=u/v is equivalent to
    # Norm(<left_un,right_un>)<=u^2.
    if u > v:
        left, right, u, v = right, left, v, u
    assert norm(inner(left, right)) <= u * u


def check_exact_gram_arithmetic() -> None:
    one = one_qutrit_rays()
    for size in (1, 2, 3):
        for indices in combinations(range(len(one)), size):
            check_family(tuple(one[i][0] for i in indices))

    two = two_qutrit_rays()
    for i, j in combinations(range(len(two)), 2):
        check_overlap_support_bound(two[i][0], two[i][1], two[j][0], two[j][1])
        check_family((two[i][0], two[j][0]))

    rng = random.Random(20260816)
    for size, trials in ((3, 4000), (4, 1000), (5, 200)):
        for _ in range(trials):
            indices = rng.sample(range(len(two)), size)
            check_family(tuple(two[i][0] for i in indices))


def check_log_recurrence() -> None:
    # L_k=-log(b_k).  Formula (16) gives this exact recurrence in log space.
    value = 0.0
    for k in range(2, 31):
        connected = (k - 1) * math.log(k) + 2 * k * (k - 1) * (
            value + math.log(2 * k)
        )
        value = max(value + math.log(2), connected)
        assert math.log(value) <= k * math.log(64 * k * k)


def main() -> None:
    check_exact_gram_arithmetic()
    check_log_recurrence()
    print("PASS exact Eisenstein Gram arithmetic and determinant integrality")
    print("PASS all one-qutrit families and all 64,620 two-qutrit pairs")
    print("PASS deterministic larger-family samples and explicit recurrence envelope")


if __name__ == "__main__":
    main()
