# Priority and source audit

Audit date: 2026-08-16.

## Scope of the possible novelty

The only result for which this audit records a possible novelty claim is the
following **combined consequence**:

> For the qutrit Strange state $S$, combine the exact even-copy stabilizer
> fidelity, Wall's minimum-vector theorem for his first principal odd-prime
> Clifford lattice at $p=3$, and a Minkowski covolume bound for independent
> stabilizer Gram matrices to obtain
>
> \[
>   \chi(S^{\otimes t})=\Omega(t/\log t),
>   \qquad
>   \liminf_{t\to\infty}
>   \frac{\chi(S^{\otimes t})\log t}{t}\geq\frac{\log 3}{2}.
> \]

No novelty is claimed here for Wall's lattice theorem, Minkowski's theorem,
the affine-quadratic stabilizer normal form, the Barnes--Wall geometric
template, or any other ingredient in isolation.  This audit also does not use
the absence of a search hit to claim priority for the exact fidelity or extent
formulas separately.

## Open-problem source

Farrokh Labib and Vincent Russo, *Stabilizer rank bounds for magic-state
orbits*, arXiv:2605.28586v1 (submitted 2026-05-27), prove
$\Omega(m/\log m)$ exact-rank lower bounds for the qutrit Hadamard and
Norrell orbits.  They state that their subset-sum method gives no asymptotic
lower bound for the Strange orbit and list establishing such a bound as an
open direction.

Primary source: <https://arxiv.org/abs/2605.28586>.

## Search finding

The search was run in two complementary modes:

1. unrestricted-date searches for the Strange-rank conclusion and for the
   qutrit Clifford/Eisenstein-lattice ingredients; and
2. fresh-crawl searches restricted to dates after 2026-05-26, with special
   attention to work appearing after the Labib--Russo preprint.

The search found no prior statement **at any date** of the combined
$\Omega(t/\log t)$ Strange-state consequence above.  In the post-May 2026
searches, the only direct Strange-rank source remained Labib--Russo, which
poses rather than solves the lower-bound problem.  The other close results
concern qubit Barnes--Wall bounds, finite-copy or single-qutrit lattice/magic
correspondences, bounded-extent tomography, or other magic monotones; none of
the inspected sources states the combined consequence.

This is a report of what the documented searches found, not a proof that no
earlier or contemporaneous result exists.  Search coverage, indexing, titles,
terminology, and unpublished circulation can all be incomplete.  Exact query
strings, date filters, request IDs, and result counts are preserved in
[`SEARCH_LOG.md`](SEARCH_LOG.md).

## Closest sources and exact boundaries

- **Wall (1962).** G. E. Wall, *On the Clifford Collineation, Transform and
  Similarity Groups (IV): An Application to Quadratic Forms*, Nagoya
  Mathematical Journal 21 (1962), 199--222,
  <https://doi.org/10.1017/S0027763000023837>.  Wall supplies the classical
  all-$n$ principal-lattice span and minimum-vector classification.  The
  paper does not discuss stabilizer rank or the Strange state.
- **Ohta--Sakurai (2026).** Misaki Ohta and Kazuki Sakurai, *Extremal Magic
  States from Symmetric Lattices*, Research Square, posted 2026-01-20,
  <https://doi.org/10.21203/rs.3.rs-7784331/v1>.  It relates the shortest
  vectors of $E_6$ to all 12 single-qutrit stabilizer states and studies
  extremal magic states.  It is an important close lattice/magic source, but
  it does not state an all-copy Wall-lattice Gram bound or an asymptotic
  Strange-state stabilizer-rank lower bound.
- **Kliuchnikov--Schönnenbeck (2024).** Vadym Kliuchnikov and Sebastian
  Schönnenbeck, *Stabilizer operators and Barnes--Wall lattices*,
  arXiv:2404.17677, <https://arxiv.org/abs/2404.17677>.  Their minimum-vector
  result and tensor-product basis are for qubits.  They explicitly note that
  the qutrit analogue lacks the tensor-product structure used there and needs
  a different approach.
- **Kalra--Sinha (2026).** Amolak Ratan Kalra and Pulkit Sinha, *Stabilizer
  Ranks, Barnes Wall Lattices and Magic Monotones*, Quantum 10, 2179 (2026),
  <https://doi.org/10.22331/q-2026-07-29-2179>.  They derive quantitative
  rank-to-fidelity bounds for qubits using Barnes--Wall geometry and
  Minkowski's theorem.  The determinant step here follows that geometric
  template only after establishing the distinct qutrit input from Wall.
- **Labib--Russo (2026).** Farrokh Labib and Vincent Russo,
  *Stabilizer rank bounds for magic-state orbits*, arXiv:2605.28586,
  <https://arxiv.org/abs/2605.28586>.  They prove the matching
  $\Omega(m/\log m)$ order for the qutrit Hadamard and Norrell orbits and
  explicitly leave the Strange lower bound open.
- **Mehraban--Tahmasbi (2025).** Saeed Mehraban and Mehrdad Tahmasbi,
  *Improved Bounds for Testing Low Stabilizer Complexity States*,
  arXiv:2410.24202, <https://arxiv.org/abs/2410.24202>.  Their compactness and
  rank-to-fidelity results are a related qubit input, not the qutrit
  Wall--Minkowski conclusion.

## Priority status and permitted wording

The documented evidence supports the cautious wording:

> A search through 2026-08-16 found no prior statement of the combined
> Wall--Minkowski $\Omega(t/\log t)$ exact stabilizer-rank lower bound for
> the qutrit Strange state; it therefore appears to answer the open direction
> stated by Labib and Russo.

It does **not** support “first ever,” “proved priority,” or any assertion of
external acceptance.  Historical priority, correctness, authorship, and
significance remain distinct questions and require expert circulation and
ordinary peer review.
