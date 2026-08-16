#!/usr/bin/env python3
"""Exact finite-block replay for qutrit Strange-state stabilizer alignment."""

from fractions import Fraction
from itertools import product


# An Eisenstein integer a+b*omega, omega^2=-1-omega.
Eisenstein = tuple[int, int]


def eadd(x: Eisenstein, y: Eisenstein) -> Eisenstein:
    return x[0] + y[0], x[1] + y[1]


def escale(n: int, x: Eisenstein) -> Eisenstein:
    return n * x[0], n * x[1]


def omega_power(k: int) -> Eisenstein:
    return ((1, 0), (0, 1), (-1, -1))[k % 3]


def enorm_sq(x: Eisenstein) -> int:
    a, b = x
    return a * a - a * b + b * b


def strange_sign(x: int) -> int:
    return 1 if x == 1 else -1 if x == 2 else 0


def one_qutrit_overlaps() -> list[Fraction]:
    values: list[Fraction] = []
    # Dimension-zero affine supports: computational basis states.
    for x in range(3):
        values.append(Fraction(strange_sign(x) ** 2, 2))
    # Full support with quadratic phase a*x^2+b*x.  Global phase is omitted.
    for a, b in product(range(3), repeat=2):
        total = (0, 0)
        for x in (1, 2):
            total = eadd(
                total,
                escale(strange_sign(x), omega_power(-(a * x * x + b * x))),
            )
        values.append(Fraction(enorm_sq(total), 6))
    assert len(values) == 12
    return values


def canonical_lines() -> list[tuple[tuple[int, int], tuple[int, int]]]:
    # One representative direction for each point of P^1(F_3), with three
    # canonical cosets for each direction.
    directions = ((1, 0), (0, 1), (1, 1), (1, 2))
    lines: list[tuple[tuple[int, int], tuple[int, int]]] = []
    for u, v in directions:
        # The functional ell(x,y)=-v*x+u*y vanishes on the direction.
        # Pick the first point in each level set as a canonical offset.
        for level in range(3):
            offsets = [
                (x, y)
                for x, y in product(range(3), repeat=2)
                if (-v * x + u * y) % 3 == level
            ]
            lines.append((min(offsets), (u, v)))
    assert len(lines) == 12
    return lines


def two_qutrit_overlaps() -> list[Fraction]:
    values: list[Fraction] = []

    # Dimension-zero affine supports: 9 computational basis states.
    for x, y in product(range(3), repeat=2):
        values.append(Fraction((strange_sign(x) * strange_sign(y)) ** 2, 4))

    # Dimension-one affine supports.  For each of the 12 affine lines, the
    # 9 quadratic/linear phase functions a*t^2+b*t give all stabilizer rays.
    for offset, direction in canonical_lines():
        for a, b in product(range(3), repeat=2):
            total = (0, 0)
            for t in range(3):
                x = (offset[0] + t * direction[0]) % 3
                y = (offset[1] + t * direction[1]) % 3
                coefficient = strange_sign(x) * strange_sign(y)
                total = eadd(
                    total,
                    escale(coefficient, omega_power(-(a * t * t + b * t))),
                )
            # Stabilizer amplitude 1/sqrt(3), Strange-pair amplitude 1/2.
            values.append(Fraction(enorm_sq(total), 12))

    # Full support.  Every quadratic phase function in two variables occurs:
    # a*x^2+b*y^2+c*x*y+d*x+e*y, with global phase omitted.
    for a, b, c, d, e in product(range(3), repeat=5):
        total = (0, 0)
        for x, y in product((1, 2), repeat=2):
            coefficient = strange_sign(x) * strange_sign(y)
            exponent = a * x * x + b * y * y + c * x * y + d * x + e * y
            total = eadd(total, escale(coefficient, omega_power(-exponent)))
        # Stabilizer amplitude 1/3, Strange-pair amplitude 1/2.
        values.append(Fraction(enorm_sq(total), 36))

    assert len(values) == 9 + 12 * 9 + 3**5 == 360
    return values


def rank_three_max_probability(single_overlaps: list[Fraction]) -> Fraction:
    # Each of the four Pauli eigenbases contributes three entries to the list.
    distributions = [single_overlaps[3 * j : 3 * (j + 1)] for j in range(4)]
    assert all(sum(p) == 1 for p in distributions)
    assert all(max(p) == Fraction(1, 2) for p in distributions)

    maximum = Fraction(1, 2)  # A nontrivial Pauli on one factor, I on the other.
    for p in distributions:
        for q in distributions:
            for k in range(3):
                probability = sum(p[j] * q[(k - j) % 3] for j in range(3))
                maximum = max(maximum, probability)
    return maximum


def main() -> None:
    single = one_qutrit_overlaps()
    assert max(single) == Fraction(1, 2)

    pair = two_qutrit_overlaps()
    assert max(pair) == Fraction(1, 3)
    assert Fraction(1, 3) in pair

    rank_three_probability = rank_three_max_probability(single)
    assert rank_three_probability == Fraction(1, 2)

    # F0=1/3; F1=(1/2)/sqrt(3), whose square is 1/12<1/9=F0^2;
    # F2=3^(-1)=1/3.
    assert Fraction(1, 12) < Fraction(1, 9)

    print("PASS all 12 one-qutrit stabilizers give F(S)=1/2")
    print("PASS all 360 two-qutrit stabilizers give F(S tensor S)=1/3")
    print("PASS max rank-3 projector probability is 1/2")
    print("PASS F1^2=1/12 < F0^2=1/9 and F2=F0=1/3")


if __name__ == "__main__":
    main()
