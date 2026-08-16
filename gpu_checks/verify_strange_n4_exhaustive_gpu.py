#!/usr/bin/env python3
"""Exhaust all 7,439,040 four-qutrit stabilizer rays against Strange^4.

This is a redundant finite falsification test for the analytic alignment
proof.  It enumerates canonical affine supports and every quadratic phase,
computes the overlap numerator in exact Eisenstein arithmetic on integer
tensors, and checks F_stab(S^4) = 1/9.  Heavy execution belongs on the remote
GPU box, not on the local Mac.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path
from typing import Iterator

import torch


def gaussian_binomial(n: int, k: int, q: int = 3) -> int:
    numerator = 1
    denominator = 1
    for i in range(k):
        numerator *= q ** (n - i) - 1
        denominator *= q ** (k - i) - 1
    assert numerator % denominator == 0
    return numerator // denominator


def rref_subspaces(n: int, k: int) -> Iterator[tuple[tuple[int, ...], torch.Tensor]]:
    """Yield every k-space in F_3^n once, as an RREF row-basis matrix."""
    if k == 0:
        yield (), torch.zeros((0, n), dtype=torch.int64)
        return
    for pivots in combinations(range(n), k):
        pivot_set = set(pivots)
        nonpivots = [j for j in range(n) if j not in pivot_set]
        free = [
            (i, j)
            for i, pivot in enumerate(pivots)
            for j in nonpivots
            if j > pivot
        ]
        for values in product(range(3), repeat=len(free)):
            w = torch.zeros((k, n), dtype=torch.int64)
            for i, pivot in enumerate(pivots):
                w[i, pivot] = 1
            for (i, j), value in zip(free, values):
                w[i, j] = value
            yield tuple(pivots), w


def affine_supports(n: int, k: int) -> Iterator[dict[str, object]]:
    """Yield every affine k-flat once using zero pivot coordinates."""
    for pivots, w in rref_subspaces(n, k):
        nonpivots = [j for j in range(n) if j not in set(pivots)]
        for values in product(range(3), repeat=n - k):
            x0 = torch.zeros(n, dtype=torch.int64)
            for j, value in zip(nonpivots, values):
                x0[j] = value
            yield {"pivots": pivots, "w": w, "x0": x0}


def y_points(k: int) -> torch.Tensor:
    if k == 0:
        return torch.zeros((1, 0), dtype=torch.int64)
    return torch.tensor(list(product(range(3), repeat=k)), dtype=torch.int64)


def quadratic_features(ys: torch.Tensor) -> torch.Tensor:
    """Feature order: linear, square, then mixed quadratic monomials."""
    k = ys.shape[1]
    cols: list[torch.Tensor] = []
    for i in range(k):
        cols.append(ys[:, i])
    for i in range(k):
        cols.append((ys[:, i] * ys[:, i]) % 3)
    for i in range(k):
        for j in range(i + 1, k):
            cols.append((ys[:, i] * ys[:, j]) % 3)
    if not cols:
        return torch.zeros((ys.shape[0], 0), dtype=torch.int64)
    return torch.stack(cols, dim=1)


def base3_digits(start: int, stop: int, width: int, device: torch.device) -> torch.Tensor:
    if width == 0:
        return torch.zeros((stop - start, 0), dtype=torch.float32, device=device)
    ids = torch.arange(start, stop, dtype=torch.int64, device=device)
    digits: list[torch.Tensor] = []
    for _ in range(width):
        digits.append((ids % 3).to(torch.float32))
        ids = torch.div(ids, 3, rounding_mode="floor")
    return torch.stack(digits, dim=1)


def phase_table(features: torch.Tensor, device: torch.device, batch: int) -> torch.Tensor:
    """Return all c dot feature(y) mod 3 as an int8 table."""
    width = features.shape[1]
    count = 3**width
    ft = features.to(device=device, dtype=torch.float32).T.contiguous()
    pieces: list[torch.Tensor] = []
    for start in range(0, count, batch):
        stop = min(start + batch, count)
        coeff = base3_digits(start, stop, width, device)
        if width == 0:
            phases = torch.zeros((stop - start, features.shape[0]), dtype=torch.int8, device=device)
        else:
            phases = torch.remainder(coeff @ ft, 3).to(torch.int8)
        pieces.append(phases)
    return torch.cat(pieces, dim=0)


def decode_base3(index: int, width: int) -> list[int]:
    out: list[int] = []
    for _ in range(width):
        out.append(index % 3)
        index //= 3
    return out


def target_signs(support: dict[str, object], ys: torch.Tensor, device: torch.device) -> torch.Tensor:
    w = support["w"]
    x0 = support["x0"]
    assert isinstance(w, torch.Tensor) and isinstance(x0, torch.Tensor)
    if ys.shape[1] == 0:
        xs = x0.unsqueeze(0)
    else:
        xs = torch.remainder(ys @ w + x0, 3)
    nonzero = torch.all(xs != 0, dim=1)
    signs = torch.where(xs == 1, 1, -1).prod(dim=1)
    return torch.where(nonzero, signs, 0).to(device=device, dtype=torch.int64)


def exact_norms(phases: torch.Tensor, signs: torch.Tensor, batch: int) -> Iterator[tuple[int, torch.Tensor]]:
    for start in range(0, phases.shape[0], batch):
        ph = phases[start : start + batch]
        c0 = torch.where(ph == 0, signs, 0).sum(dim=1)
        c1 = torch.where(ph == 1, signs, 0).sum(dim=1)
        c2 = torch.where(ph == 2, signs, 0).sum(dim=1)
        norm = c0 * c0 + c1 * c1 + c2 * c2 - c0 * c1 - c1 * c2 - c2 * c0
        yield start, norm


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    parser.add_argument("--phase-batch", type=int, default=262_144)
    parser.add_argument("--eval-batch", type=int, default=262_144)
    parser.add_argument("--output", type=Path, default=Path("strange_n4_exhaustive.json"))
    args = parser.parse_args()

    device = torch.device(args.device)
    n = 4
    expected_subspaces = (1, 40, 130, 40, 1)
    expected_total = 7_439_040
    global_best = Fraction(0, 1)
    global_count = 0
    total_states = 0
    best_witness: dict[str, object] | None = None
    per_k: list[dict[str, object]] = []

    for k in range(n + 1):
        ys = y_points(k)
        features = quadratic_features(ys)
        width = features.shape[1]
        phases = phase_table(features, device, args.phase_batch)
        phase_count = phases.shape[0]
        support_count = 0
        k_best = Fraction(0, 1)
        k_count = 0
        denominator = (2**n) * (3**k)
        threshold_rhs = (2**n) * (3**k)

        for support in affine_supports(n, k):
            support_count += 1
            signs = target_signs(support, ys, device)
            for start, norms in exact_norms(phases, signs, args.eval_batch):
                if bool(torch.any(norms * 9 > threshold_rhs).item()):
                    bad = int(torch.nonzero(norms * 9 > threshold_rhs, as_tuple=False)[0].item())
                    raise AssertionError(f"counterexample at k={k}, phase={start + bad}")
                local_max = int(norms.max().item())
                local_count = int((norms == local_max).sum().item())
                value = Fraction(local_max, denominator)
                if value > k_best:
                    k_best = value
                    k_count = local_count
                elif value == k_best:
                    k_count += local_count
                if value > global_best:
                    global_best = value
                    global_count = local_count
                    idx = int(torch.nonzero(norms == local_max, as_tuple=False)[0].item())
                    w = support["w"]
                    x0 = support["x0"]
                    assert isinstance(w, torch.Tensor) and isinstance(x0, torch.Tensor)
                    best_witness = {
                        "k": k,
                        "pivots": list(support["pivots"]),
                        "w": w.tolist(),
                        "x0": x0.tolist(),
                        "phase_index": start + idx,
                        "phase_coefficients": decode_base3(start + idx, width),
                        "overlap_squared": str(value),
                    }
                elif value == global_best:
                    global_count += local_count

        linear_subspaces = support_count // (3 ** (n - k))
        assert linear_subspaces == gaussian_binomial(n, k)
        assert linear_subspaces == expected_subspaces[k]
        states_k = support_count * phase_count
        total_states += states_k
        per_k.append(
            {
                "k": k,
                "linear_subspaces": linear_subspaces,
                "affine_supports": support_count,
                "quadratic_phases_per_support": phase_count,
                "states": states_k,
                "max_overlap_squared": str(k_best),
                "maximizers_within_k": k_count,
            }
        )
        print(
            f"k={k}: supports={support_count}, phases={phase_count}, states={states_k}, "
            f"max={k_best}, maximizers={k_count}",
            flush=True,
        )
        del phases
        if device.type == "cuda":
            torch.cuda.empty_cache()

    assert total_states == expected_total
    assert global_best == Fraction(1, 9)
    result = {
        "n": n,
        "total_stabilizer_rays": total_states,
        "exact_max_overlap_squared": str(global_best),
        "global_maximizer_count": global_count,
        "best_witness": best_witness,
        "per_support_dimension": per_k,
        "device": str(device),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(f"PASS exhaustive F_stab(S^4)=1/9 over {total_states} rays")
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
