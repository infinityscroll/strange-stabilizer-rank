# Qutrit Strange-state stabilizer rank

[![Verification suite](https://github.com/infinityscroll/strange-stabilizer-rank/actions/workflows/verify.yml/badge.svg)](https://github.com/infinityscroll/strange-stabilizer-rank/actions/workflows/verify.yml)

This repository gives a candidate proof of an apparently first quantitative asymptotic
lower bound for the exact stabilizer rank of tensor powers of the qutrit
Strange state

```text
|S> = (|1> - |2>)/sqrt(2).
```

For every integer `m >= 1`, the exact even-copy results are

```text
F_stab(S^tensor(2m)) = 3^(-m),
xi(S^tensor(2m))     = 3^m.
```

The exact-rank bound holds through all copy numbers:

```text
chi(S^tensor(t)) = Omega(t / log(t)),
liminf chi(S^tensor(t)) log(t) / t >= log(3)/2.
```

Here `F_stab`, `xi`, and `chi` are stabilizer fidelity, stabilizer extent,
and exact stabilizer rank.  The fidelity and extent formulas are exact and
sharp.  The rank statement identifies phase-adjusted qutrit stabilizer
states with minimal vectors of G. E. Wall's principal qutrit Clifford
lattice, then applies Minkowski's theorem to their Gram matrices.

## Why this appears new

Labib and Russo's May 2026 paper on qutrit magic-state orbits proves
asymptotic lower bounds for the Hadamard and Norrell states but explicitly
leaves any asymptotic lower bound for the Strange state as an open direction.
The result here answers that direction with an `Omega(t/log t)` bound,
matching the order obtained for the Hadamard and Norrell orbits.  Wall's
1962 all-copy lattice-minimum theorem is a classical input and is fully
credited.  The new claim is the combined consequence of the exact Strange
fidelity, the Wall minimum, and the Minkowski rank argument; the
qutrit-stabilizer normalization is the identification used to connect those
inputs.  A current literature search found no prior statement of this
combination; see
[the priority audit](audits/PRIORITY_AUDIT.md).

This is a candidate priority claim pending external expert review.  It is not
a claim about approximate stabilizer rank at constant error.

## Proof structure

1. The two-copy block `S tensor S` is shown to be qutrit
   stabilizer-aligned, with exact fidelity `1/3`.
2. A prime-qutrit extension of stabilizer-alignment multiplicativity gives
   `F_stab(S^tensor(2m)) = 3^(-m)`.
3. The known two-term decomposition of `S tensor S` and the fidelity dual
   bound give exact extent `3^m`.
4. Wall's Theorem 4.3.1 makes the phase-adjusted normalized qutrit
   stabilizer states the minimum-one vectors of one common all-copy lattice.
   Minkowski's theorem then gives
   `det(G) >= (pi/(2 sqrt(3)))^k/k!` for every independent `k`-state Gram
   matrix.  This converts exponentially small fidelity into the
   `Omega(t/log t)` rank lower bound.  Computational-basis postselection
   makes exact stabilizer rank nondecreasing with the number of
   Strange-state copies, extending the bound and its leading constant to all
   copy numbers.

The repository also retains a self-contained affine-support/Eisenstein
argument giving the weaker `Omega(log t/log log t)` bound as an independent
fallback.

The full proof, constants, and claim boundaries are in [THEOREM.md](THEOREM.md).
A typeset manuscript is available as
[output/pdf/strange_stabilizer_rank.pdf](output/pdf/strange_stabilizer_rank.pdf).
The Wall source mapping and finite lattice certificates are in
[wall_lattice/](wall_lattice/).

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
- a separately implemented recurrence and determinant audit;
- integrity checks for the packaged Wall-lattice construction metadata and
  archived exact shortest-vector outputs at one, two, and three qutrits.

An additional GPU-only check exhausts all `7,439,040` four-qutrit
stabilizer rays and recovers the exact `1/9` maximum independently of the
alignment proof; see [gpu_checks/README.md](gpu_checks/README.md).

These finite checks stress the normalization-sensitive steps.  The
all-copy claims rest on the analytic proof.

The default `verify_all.py` suite performs integrity and metadata checks on
the archived lattice outputs, including the packaged `n=3` basis hash; it
does not independently rerun the PARI enumeration or the fpylll proved-SVP
calculation. Optional exact replay commands and their additional
dependencies are documented in
[wall_lattice/certificates/README.md](wall_lattice/certificates/README.md).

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
- [Wall, principal odd-prime Clifford lattices and their minimal vectors](https://doi.org/10.1017/S0027763000023837)
- [Kalra--Sinha, the qubit Minkowski rank method](https://quantum-journal.org/papers/q-2026-07-29-2179/)
- [Kliuchnikov--Schoennenbeck, Barnes--Wall limitation for qutrits](https://arxiv.org/abs/2404.17677)

Research authorship and AI-assistance details are recorded in
[PROVENANCE.md](PROVENANCE.md).
