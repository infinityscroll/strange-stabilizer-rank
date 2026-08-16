# Priority and source audit

Audit date: 2026-08-16.

## Open-problem source

Farrokh Labib and Vincent Russo, *Stabilizer rank bounds for magic-state
orbits*, arXiv:2605.28586v1 (submitted 2026-05-27), proves the first
`Omega(m/log m)` bounds for the qutrit Hadamard and Norrell orbits.  It says
that its subset-sum method gives no asymptotic lower bound for the Strange
orbit and lists establishing such a bound as an open direction.

Primary source: <https://arxiv.org/abs/2605.28586>.

## Searches performed

Current searches through 2026-08-16 included:

```text
"Strange state" "stabilizer rank" lower bound qutrit
"stabilizer fidelity" qutrit Strange tensor powers
"stabilizer extent" qutrit Strange state tensor
qutrit stabilizer lattice Eisenstein integers Clifford group
minimum eigenvalue Gram matrix stabilizer states quantitative bound
```

The searches found the Labib--Russo open problem and related work on qubit
Barnes--Wall bounds, but no later paper proving an asymptotic Strange-state
rank lower bound or the exact even-copy fidelity and extent formulas here.

A fresh-crawl repetition on 2026-08-16 searched up to 30 results for each of
the rank, fidelity, extent, and Gram-matrix formulations.  The only direct
rank hit remained Labib--Russo.  The nearest post-May papers concern qubit
Barnes--Wall bounds, bounded-extent tomography, or other qutrit magic
monotones; none states a Strange-state asymptotic stabilizer-rank lower bound.
OpenAlex indexed the Labib--Russo preprint with zero citing works on the audit
date.  This is supporting search evidence, not proof of priority.

## Closest related results and boundaries

- Mehraban--Tahmasbi, arXiv:2410.24202, proves a dimension-independent
  rank-to-fidelity compactness theorem for qubits.  The proof here supplies
  a quantitative qutrit-specific argument instead of silently importing it.
- Kalra--Sinha, arXiv:2503.04101, obtains a much stronger quantitative
  rank-to-fidelity theorem for qubits from Barnes--Wall lattices.
- Kliuchnikov--Schoennenbeck, arXiv:2404.17677, explicitly says the qutrit
  lattice analogue lacks the tensor-product structure used in the qubit
  theorem and requires a different approach.
- The result here concerns exact rank.  It does not establish a
  constant-error approximate-rank lower bound.

## Priority status

The documented evidence supports calling the result an apparently new
answer to the May 2026 open direction.  It does not by itself establish
historical priority or community acceptance.  Those require circulation to
domain experts and ordinary peer review.
