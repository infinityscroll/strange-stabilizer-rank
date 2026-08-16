# Qutrit Strange-state stabilizer rank

[![Exact replay suite](https://github.com/infinityscroll/strange-stabilizer-rank/actions/workflows/verify.yml/badge.svg)](https://github.com/infinityscroll/strange-stabilizer-rank/actions/workflows/verify.yml)

This repository gives a candidate proof of the first quantitative asymptotic
lower bound for the exact stabilizer rank of tensor powers of the qutrit
Strange state

```text
|S> = (|1> - |2>)/sqrt(2).
```

For every integer `m >= 1`, the main results are

```text
F_stab(S^tensor(2m)) = 3^(-m),
xi(S^tensor(2m))     = 3^m,
chi(S^tensor(2m))    = Omega(log(m) / log log(m)).
```

Here `F_stab`, `xi`, and `chi` are stabilizer fidelity, stabilizer extent,
and exact stabilizer rank.  The fidelity and extent formulas are exact and
sharp.  The rank statement follows from a new explicit qutrit Gram-matrix
bound based on affine supports and Eisenstein-integral determinants.

## Why this appears new

Labib and Russo's May 2026 paper on qutrit magic-state orbits proves
asymptotic lower bounds for the Hadamard and Norrell states but explicitly
leaves any asymptotic lower bound for the Strange state as an open direction.
The result here answers that direction with a weaker but growing
`Omega(log(m)/log log(m))` bound.  A current literature search found no later
resolution; see [the priority audit](audits/PRIORITY_AUDIT.md).

This is a candidate priority claim pending external expert review.  It is not
a claim about approximate stabilizer rank at constant error.

## Proof structure

1. The two-copy block `S tensor S` is shown to be qutrit
   stabilizer-aligned, with exact fidelity `1/3`.
2. A prime-qutrit extension of stabilizer-alignment multiplicativity gives
   `F_stab(S^tensor(2m)) = 3^(-m)`.
3. The known two-term decomposition of `S tensor S` and the fidelity dual
   bound give exact extent `3^m`.
4. For any independent family of `k` qutrit stabilizer states, a threshold
   graph either splits into smaller Gram blocks or bounds every affine
   support.  In the connected case, diagonal support scaling turns the Gram
   matrix into a positive-definite Hermitian matrix over `Z[omega]`, so its
   determinant is a positive integer.  The resulting explicit eigenvalue
   recurrence converts exponentially small fidelity into the stated rank
   lower bound.

The full proof, constants, and claim boundaries are in [THEOREM.md](THEOREM.md).

## Reproduce the checks

Use Python 3.11 or later:

```bash
python3 -m pip install -r requirements.txt
python3 verify_all.py
```

The suite includes:

- exact enumeration of all 12 one-qutrit and 360 two-qutrit stabilizer rays
  for the two-copy alignment constants;
- all 64,980 two-qutrit ray pairs for support-ratio and Eisenstein-integrality
  checks;
- thousands of exact positive Gram determinants and connected threshold
  graphs;
- all 64,620 independent two-qutrit pairs plus deterministic high-precision
  triple and quadruple samples;
- a separately implemented recurrence and determinant audit.

An additional GPU-only check exhausts all `7,439,040` four-qutrit
stabilizer rays and recovers the exact `1/9` maximum independently of the
alignment proof; see [gpu_checks/README.md](gpu_checks/README.md).

These finite checks stress the normalization-sensitive steps.  The
all-copy claims rest on the analytic proof.

## Additional consequence

The exact fidelity theorem also proves the sharp even-copy
Levi-Civita/hyperdeterminant bound throughout the qutrit graph-state
subfamily.  The reduction and its exact replay are in
[appendices/QUTRIT_GRAPH_HDET_ISING_REDUCTION.md](appendices/QUTRIT_GRAPH_HDET_ISING_REDUCTION.md).

## Claim boundary

This repository does not prove:

- a constant-error approximate-rank lower bound;
- the unrestricted all-copy Werner-Holevo/hyperdeterminant conjecture;
- a historical priority claim beyond the documented search; or
- external acceptance, which requires independent expert or peer review.

## Primary references

- [Labib--Russo, *Stabilizer rank bounds for magic-state orbits*](https://arxiv.org/abs/2605.28586)
- [Bravyi et al., stabilizer alignment](https://arxiv.org/abs/1808.00128)
- [Looi--Griffiths, prime-qudit stabilizer normal forms](https://arxiv.org/abs/1107.1761)
- [Mehraban--Tahmasbi, rank versus fidelity](https://arxiv.org/abs/2410.24202)
- [Hostens--Dehaene--De Moor, qudit stabilizer canonical form](https://arxiv.org/abs/quant-ph/0408190)
- [Kliuchnikov--Schoennenbeck, Barnes--Wall limitation for qutrits](https://arxiv.org/abs/2404.17677)

Research authorship and AI-assistance details are recorded in
[PROVENANCE.md](PROVENANCE.md).
