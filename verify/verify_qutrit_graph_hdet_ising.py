#!/usr/bin/env python3
"""Exact replay for the qutrit graph-state hyperdeterminant reduction."""

from itertools import product


# Represent a+b*omega as (a,b), with omega^2=-1-omega.
def eadd(x: tuple[int, int], y: tuple[int, int]) -> tuple[int, int]:
    return x[0] + y[0], x[1] + y[1]


def escale(n: int, x: tuple[int, int]) -> tuple[int, int]:
    return n * x[0], n * x[1]


def omega_power(k: int) -> tuple[int, int]:
    return ((1, 0), (0, 1), (-1, -1))[k % 3]


def enorm_sq(x: tuple[int, int]) -> int:
    # |a+b*omega|^2=(a+b*omega)(a+b*omega^2)=a^2-a*b+b^2.
    a, b = x
    return a * a - a * b + b * b


def q_value(edges: tuple[tuple[int, int, int], ...], x: tuple[int, ...]) -> int:
    return sum(a * x[u] * x[v] for u, v, a in edges) % 3


def boolean_sum(
    n: int, edges: tuple[tuple[int, int, int], ...]
) -> tuple[int, int]:
    total = (0, 0)
    for signs in product((1, -1), repeat=n):
        character = 1
        for sign in signs:
            character *= sign
        phase = omega_power(-q_value(edges, signs))
        total = eadd(total, escale(character, phase))
    return total


def direct_permutation_sum(
    n: int, edges: tuple[tuple[int, int, int], ...]
) -> tuple[int, int]:
    """Raw contraction before the graph-state factor 3^(-3N/2)."""
    total = (0, 0)
    # Each local permutation is r -> b+d*r over F_3.
    local_permutations = tuple(product(range(3), (1, -1)))
    for choices in product(local_permutations, repeat=n):
        sign = 1
        phase_exponent = 0
        for _, d in choices:
            sign *= d
        for r in range(3):
            x = tuple((b + d * r) % 3 for b, d in choices)
            phase_exponent += q_value(edges, x)
        total = eadd(total, escale(sign, omega_power(phase_exponent)))
    return total


def verify_affine_reduction() -> None:
    examples = (
        (2, ((0, 1, 1),)),
        (4, ((0, 1, 1), (0, 2, 2), (1, 3, 1), (2, 3, 2))),
    )
    for n, edges in examples:
        direct = direct_permutation_sum(n, edges)
        reduced = escale(3**n, boolean_sum(n, edges))
        assert direct == reduced, (n, direct, reduced)


def verify_matching_and_odd_cancellation() -> None:
    for m in range(1, 5):
        n = 2 * m
        edges = tuple((2 * j, 2 * j + 1, 1 + (j % 2)) for j in range(m))
        z = boolean_sum(n, edges)
        # Each edge contributes squared magnitude 12.
        assert enorm_sq(z) == 12**m, (m, z)

    odd_examples = (
        (1, ()),
        (3, ((0, 1, 1), (1, 2, 2))),
        (5, ((0, 1, 1), (1, 2, 1), (2, 3, 2), (3, 4, 1))),
    )
    for n, edges in odd_examples:
        assert boolean_sum(n, edges) == (0, 0), (n, edges)


def verify_all_four_vertex_graphs() -> tuple[int, int]:
    pairs = tuple((u, v) for u in range(4) for v in range(u + 1, 4))
    target_norm_sq = 12 ** (4 // 2)
    maximum = -1
    equality_count = 0
    graph_count = 0
    for weights in product(range(3), repeat=len(pairs)):
        edges = tuple(
            (u, v, a) for (u, v), a in zip(pairs, weights) if a != 0
        )
        norm_sq = enorm_sq(boolean_sum(4, edges))
        graph_count += 1
        if norm_sq > maximum:
            maximum = norm_sq
            equality_count = 1
        elif norm_sq == maximum:
            equality_count += 1
        assert norm_sq <= target_norm_sq, (weights, norm_sq, target_norm_sq)
    assert graph_count == 3**6
    assert maximum == target_norm_sq
    return graph_count, equality_count


def main() -> None:
    verify_affine_reduction()
    verify_matching_and_odd_cancellation()
    graph_count, equality_count = verify_all_four_vertex_graphs()
    print("PASS exact affine-permutation reduction on N=2 and N=4 examples")
    print("PASS exact matching equality through N=8 and odd-N cancellation")
    print(
        f"PASS all {graph_count} weighted N=4 graphs satisfy the bound; "
        f"{equality_count} attain the exact maximum"
    )


if __name__ == "__main__":
    main()
