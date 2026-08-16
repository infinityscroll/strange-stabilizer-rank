#!/usr/bin/env python3
"""Audit the normalization-sensitive constants in the Wall/Minkowski route."""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import sympy as sp


ROOT = Path(__file__).resolve().parents[1]
CERTIFICATES = ROOT / "wall_lattice" / "certificates"


def load_json(name: str) -> dict:
    return json.loads((CERTIFICATES / name).read_text())


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def audit_wall_indices() -> dict[int, int]:
    exponents = {n: ((2 * n + 1) * 3**n - 1) // 4 for n in (1, 2, 3)}
    assert exponents == {1: 2, 2: 11, 3: 47}
    return exponents


def audit_real_gram_covolume() -> None:
    """Check det Gram_R = (3/4)^k (det Gram_C)^2 exactly."""

    i = sp.I
    omega = (-1 + i * sp.sqrt(3)) / 2
    columns = sp.Matrix(
        [
            [1, 1 + i],
            [i, 2],
            [1 - i, -1],
        ]
    )
    complex_gram = sp.conjugate(columns).T * columns
    k = columns.cols

    real_columns = []
    for j in range(k):
        vector = columns[:, j]
        for unit in (1, omega):
            phased = unit * vector
            real_columns.append(
                sp.Matrix(
                    [sp.re(x).expand(complex=True) for x in phased]
                    + [sp.im(x).expand(complex=True) for x in phased]
                )
            )
    real_basis = sp.Matrix.hstack(*real_columns)
    real_gram = sp.simplify(real_basis.T * real_basis)
    expected = sp.Rational(3, 4) ** k * sp.det(complex_gram) ** 2
    assert sp.simplify(sp.det(real_gram) - expected) == 0


def audit_certificates(exponents: dict[int, int]) -> int:
    embedded_hashes = {
        1: "4da8d34c496fe3997631fb82c256f4a03b67e5e09f57b4644c53498b98602f5a",
        2: "b9b598821cb2a9673a20972a64c6bc79dbd1e327ef321aaf7c7b401f17905f5d",
        3: "f1b61779044a21e9abbe443b657366b713d00bc50c81ecceda7949d258fa512c",
    }
    for n, expected_sha in embedded_hashes.items():
        basis = CERTIFICATES / f"qutrit_orbit_lattice_n{n}.embedded.txt"
        assert sha256(basis) == expected_sha
        metadata = load_json(f"qutrit_orbit_lattice_n{n}.json")
        assert metadata["n"] == n
        assert metadata["real_rank"] == 2 * 3**n
        assert metadata["target_embedded_squared_norm"] == 2 * 3**n
        assert metadata["hnf_determinant_abs"] == 3 ** exponents[n]

    for n, name, target_minus_one in (
        (1, "qutrit_n1_exact_below6.json", 5),
        (2, "qutrit_n2_exact_below18.json", 17),
    ):
        payload = load_json(name)
        assert payload["basis_sha256"] == embedded_hashes[n]
        assert payload["bound_squared_norm_inclusive"] == target_minus_one
        assert payload["qfminim_vector_count"] == 0
        assert payload["no_nonzero_vector_through_bound"] is True

    # Preferred n=3 artifact: the proved SVP run consumed the packaged HNF
    # basis directly, so its input hash ties the solver result to construction.
    n3 = load_json("qutrit_n3_svp_from_hnf.json")
    assert Path(n3["basis"]).name == "qutrit_orbit_lattice_n3.embedded.txt"
    assert n3["basis_sha256"] == embedded_hashes[3]
    assert n3["svp_method"] == "proved"
    assert n3["svp_proved_norm_sq"] == n3["target_norm_sq"] == 54
    assert n3["best_norm_sq"] == sum(x * x for x in n3["best_vector"]) == 54
    assert n3["below_target"] is False

    # Retain and validate the earlier pre-reduced-basis computation as an
    # independent archived cross-check, not as the primary provenance chain.
    reduced_basis = CERTIFICATES / "qutrit_n3_bkz40.basis.txt"
    reduced_sha = "b1b7f5012a186c5421902cae16dc69b481a3a70ffaf2faac883cb033fc0c9eb5"
    assert sha256(reduced_basis) == reduced_sha
    reduced_n3 = load_json("qutrit_n3_svp_proved_v2.json")
    assert reduced_n3["basis_sha256"] == reduced_sha
    assert reduced_n3["svp_method"] == "proved"
    assert reduced_n3["svp_proved_norm_sq"] == reduced_n3["target_norm_sq"] == 54
    assert reduced_n3["below_target"] is False

    total_samples = 0
    for name in (
        "unit_search_k34.json",
        "unit_search_k56.json",
        "unit_search_k7.json",
        "unit_search_k8.json",
    ):
        payload = load_json(name)
        assert payload["short_vector_found"] is False
        assert payload["best"]["exact_embedded_norm_sq"] >= 54
        assert "falsification" in payload["status"]
        total_samples += payload["total_random_samples"]
    assert total_samples == 367_001_600
    return total_samples


def audit_rank_constants() -> None:
    c = math.pi / (2 * math.sqrt(3))
    assert 0 < c < 1
    previous_log_bound = None
    for k in range(1, 201):
        a_k = 1.0 if k == 1 else (k / (k - 1)) ** (k - 1)
        assert a_k <= math.e
        log_bound = (
            k * math.log(c)
            - math.log(k)
            - math.log(a_k)
            - math.lgamma(k + 1)
        )
        if previous_log_bound is not None:
            assert log_bound < previous_log_bound
        previous_log_bound = log_bound


def main() -> None:
    exponents = audit_wall_indices()
    audit_real_gram_covolume()
    samples = audit_certificates(exponents)
    audit_rank_constants()
    print(
        json.dumps(
            {
                "wall_index_exponents": exponents,
                "real_gram_covolume_identity": "PASS",
                "n3_direct_hnf_proved_svp_embedded_norm_sq": 54,
                "gpu_falsification_samples": samples,
                "rank_constant": "pi/(2*sqrt(3))",
            },
            indent=2,
            sort_keys=True,
        )
    )
    print("PASS Wall/Minkowski normalization audit")


if __name__ == "__main__":
    main()
