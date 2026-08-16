# Wall's qutrit Clifford lattice gives a linear-over-log Strange-rank bound

Status: theorem-grade derivation, independently audited and integrated into
the manuscript in this repository.  The lattice-minimum input is a classical
theorem of Wall.  The novelty claim is only the combined consequence of that
minimum, the Minkowski Gram argument, and the exact even-copy Strange-state
stabilizer fidelity proved in this project.

## 1. Result

Let

```text
|S> = (|1>-|2>)/sqrt(2)
```

be the qutrit Strange state.  If

```text
k = chi(S^tensor(2m)),
C = 2sqrt(3)/pi,
a_1 = 1,
a_k = (k/(k-1))^(k-1) for k>=2,
```

then

```text
3^m <= k a_k k! C^k.                                      (1)
```

Consequently

```text
chi(S^tensor(2m)) >= (log(3)-o(1)) m/log(m),               (2)
```

and stabilizer postselection gives

```text
chi(S^tensor(t)) >= (log(3)/2-o(1)) t/log(t)               (3)
```

through all copy numbers.  Equation (2) is meant as a lower bound with the
displayed leading constant, not an asymptotic equality.  All logarithms in
this note are natural.

More generally, every normalized `n`-qutrit state `|psi>` of exact stabilizer
rank `k` obeys

```text
F_stab(psi) >= (pi/(2sqrt(3)))^k / (k a_k k!).             (4)
```

## 2. The classical lattice theorem that was missing

Write `omega=exp(2 pi i/3)` and `E=Q(omega)`, whose ring of integers is
`O_E=Z[omega]`.  In Section 4 of

G. E. Wall, *On the Clifford collineation, transform and similarity groups
(IV): an application to quadratic forms*, Nagoya Mathematical Journal 21
(1962), 199--222, <https://doi.org/10.1017/S0027763000023837>,

Wall studies odd-prime Clifford lattices in all tensor powers.  The exact
source locations used here are: the generators on page 209; the span/orbit
description in (4.1.1) on page 210; the index formulas
(4.1.11)--(4.1.12) on page 214; the trace metric (4.2.1), (4.2.5) on pages
214--215; and the minimum-vector classification, Theorem 4.3.1, on page
219.  For `p=3`, his Gauss sum is

```text
theta = sum_(x in F_3) omega^(x^2) = 1+2omega = i sqrt(3). (5)
```

For every `r`-dimensional affine coset `C` in `F_3^n` and every quadratic
phase function `f:C -> F_3`, Wall defines (page 209)

```text
[C;f] = theta^(n-r) sum_(x in C) omega^f(x) e_x.           (6)
```

His first principal lattice `Lambda_n^(1)` is exactly the `Z[omega]`-span of
the vectors (6); see equation (4.1.1) and its orbit characterization on page
210.  Theorem 4.3.1 on page 219 determines the minimal vectors of
`Lambda_n^(1)`: they are precisely the vectors (6), up to sign.

There is also a strong exact cross-check on this identification.  Wall's
equations (4.1.11)--(4.1.12) give, at `p=3`,

```text
[Z[omega]^(3^n) : Lambda_n^(1)]
  = 3^e_n,
e_n = ((2n+1)3^n-1)/4.                                   (6a)
```

Thus `e_1=2`, `e_2=11`, and `e_3=47`, exactly the three independently
computed HNF determinant exponents in this directory.  In particular, the
initial extrapolation `e_n=3*4^(n-1)-1` from only those three values was a
coincidence and must not be used beyond `n=3`.

Wall uses the trace metric.  For `p=3`, it is twice the ordinary squared
complex norm:

```text
x*x = Tr_(E/Q) sum_x |x_x|^2 = 2 ||x||_2^2.               (7)
```

Every vector (6) has ordinary squared norm

```text
|theta|^(2(n-r)) |C| = 3^(n-r) 3^r = 3^n.                (8)
```

Therefore Wall's theorem says, for every `n`,

```text
0 != v in Lambda_n^(1)  =>  ||v||_2^2 >= 3^n.             (9)
```

### Exact identification with normalized qutrit stabilizers

The affine-quadratic normal form for a normalized qutrit stabilizer state is

```text
|sigma_(C,f)> = 3^(-r/2) sum_(x in C) omega^f(x) e_x.     (10)
```

Combining (5), (6), and (10),

```text
[C;f] = 3^(n/2) i^(n-r) |sigma_(C,f)>.                   (11)
```

Thus the rescaled Wall lattice

```text
M_n = 3^(-n/2) Lambda_n^(1)                              (12)
```

is the `Z[omega]`-span of phase-adjusted normalized `n`-qutrit stabilizer
states, and (9) becomes

```text
0 != v in M_n  =>  ||v||_2 >= 1.                          (13)
```

This is exactly the all-`n` minimum-one statement needed by the
rank-to-fidelity argument.  The phases `i^(n-r)` are harmless: each
stabilizer ray can be rephased in a decomposition and the inverse phase
absorbed into its complex coefficient.

## 3. A determinant bound for every qutrit stabilizer Gram matrix

Let `|sigma_1>,...,|sigma_k>` be linearly independent normalized qutrit
stabilizer states, rephased as in (11), and let

```text
G_ij = <sigma_i|sigma_j>.                                  (14)
```

Consider the real `2k`-dimensional lattice

```text
L = {sum_j z_j |sigma_j> : z_j in Z[omega]}.              (15)
```

It is a sublattice of `M_n`, so (13) says that its minimum length is at
least one.

The coefficient lattice `Z[omega]^k` has real covolume
`(sqrt(3)/2)^k`.  The complex-linear map whose columns are the
`|sigma_j>` has real volume multiplier `det(G)`: its complex singular
values are the square roots of the eigenvalues of `G`, and each occurs
twice in the realification.  Hence, with covolume computed inside the real
span of `L`,

```text
covol(L) = (sqrt(3)/2)^k det(G).                           (16)
```

The open unit ball in dimension `2k` contains no nonzero point of `L`.
Minkowski's convex-body theorem, applied to balls of radius tending to one,
therefore gives

```text
pi^k/k! <= 2^(2k) covol(L).                               (17)
```

Substitution of (16) yields the uniform Gram determinant bound

```text
det(G) >= (pi/(2sqrt(3)))^k / k!.                         (18)
```

Let `lambda_min` be the smallest eigenvalue of `G`.  Since `tr(G)=k`,
AM--GM applied to the other `k-1` eigenvalues gives, for `k>=2`,

```text
det(G)
 <= lambda_min ((k-lambda_min)/(k-1))^(k-1)
 <= a_k lambda_min.                                       (19)
```

The same conclusion holds with `a_1=1`.  Combining (18) and (19),

```text
lambda_min(G) >= (pi/(2sqrt(3)))^k / (a_k k!).            (20)
```

## 4. Rank to fidelity

Let a normalized state have a minimum stabilizer decomposition

```text
|psi> = sum_(j=1)^k c_j |sigma_j>.                         (21)
```

Minimum cardinality makes the columns linearly independent.  From
`1=c^dagger G c` and (20),

```text
||c||_1^2 <= k ||c||_2^2
            <= k/lambda_min(G)
            <= k a_k k! (2sqrt(3)/pi)^k.                  (22)
```

On the other hand, with `F=F_stab(psi)`,

```text
1 = |<psi|psi>|
  <= sum_j |c_j| |<psi|sigma_j>|
  <= sqrt(F) ||c||_1.                                     (23)
```

Equations (22)--(23) prove (4).

For `psi=S^tensor(2m)`, the exact fidelity theorem in this project gives
`F=3^(-m)`.  Substitution in (4) proves (1).

Taking logarithms and using `a_k<=e` and `k!<=k^k` gives the convenient
fully explicit implication

```text
m log(3) <= k log(C k) + log(e k).                         (24)
```

For every `m` with `k>m`, the ratio `k log(m)/m` is larger than
`log(m)`.  For every `m` with `k<=m`, (24) gives

```text
k >= (m log(3)-log(e m))/(log(m)+log(C)),                  (25)
```

whenever the numerator is positive.  Taking the smaller of the two
pointwise case bounds proves (2).

Finally, applying `I tensor <1|` to an exact stabilizer decomposition of
`S^tensor(t+1)` maps every nonzero term to a scalar multiple of a
`t`-qutrit stabilizer state and maps the target to
`2^(-1/2) S^tensor(t)`.  Therefore

```text
chi(S^tensor(t+1)) >= chi(S^tensor(t)),                    (26)
```

which extends the even-copy estimate to (3).

Indeed, take `2m` to be the largest even integer at most `t`; then
`m=t/2+O(1)` and `log(m)=log(t)+O(1)`, so (2) and (26) give the displayed
leading constant in (3).

## 5. What is new and what is not

- Wall's all-copy minimum-vector theorem is classical and must be credited
  as the lattice input.  It is not a discovery of this project.
- The exact formula `F_stab(S^tensor(2m))=3^(-m)` is proved separately in
  this project.
- Combining those two ingredients with the determinant argument gives the
  linear-over-log exact Strange-state rank lower bound.  A current literature
  search found no source stating this combination.
- Labib--Russo, *Stabilizer rank bounds for magic-state orbits*,
  arXiv:2605.28586, explicitly leaves any growing Strange-orbit rank lower
  bound as an open direction.  The result above matches the
  `Omega(m/log m)` order they obtain for the Hadamard and Norrell qutrit
  orbits.
- Kliuchnikov--Schoennenbeck, arXiv:2404.17677, observe that their qutrit
  orbit lattices lack the qubit Barnes--Wall tensor-product basis and say a
  different approach is required.  Wall's `Pi`-adic construction is that
  different approach; no tensor-product basis is used here.
- This establishes exact-rank, not constant-error approximate-rank, bounds.

## 6. Audit and replay record

The proof has four logically separate inputs:

1. Wall's classical all-`n` minimum-vector theorem and equations (5)--(13).
2. The elementary covolume/Minkowski calculation (14)--(20).
3. The elementary coefficient/fidelity calculation (21)--(24).
4. The independently proved exact identity
   `F_stab(S^tensor(2m))=3^(-m)`.

Finite computations are not used in the all-`n` proof.  They provide the
following independent checks:

- exact HNF indices `3^2`, `3^11`, `3^47` for `n=1,2,3`, matching (6a);
- exact bounded PARI enumeration below the generator norm for `n=1,2`;
- fpylll proved-SVP minimum `2*3^3=54` for the `n=3` integer embedding;
- 367,001,600 random distinct 3--8-ray unit-coefficient combinations on four
  A100 GPUs, with no exact embedded norm below 54 (falsification evidence,
  not a certificate).

Relevant files in this isolated lane are `build_eisenstein_orbit_lattice.py`,
`run_fpylll_svp.py`, `run_pari_exact_short_vector.py`, and
`search_unit_ray_combinations.py`.

The default `python3 verify_all.py` command performs an integrity and
normalization audit of these archived outputs: it checks their recorded
fields and constants, verifies the packaged `n=3` basis SHA-256, and
recomputes the covolume and rank-bound constants. It does not rerun either
PARI's exact bounded enumeration or fpylll's proved-SVP calculation.
Fresh exact replay is optional, requires the corresponding external
dependencies, and is documented in `certificates/README.md`.

An independent proof audit passed the Wall normalization, the fact that the
`p=3` exception in Theorem 4.3.1 concerns only `Lambda^(2)`, the covolume
factor in (16), Minkowski's inequality, and the rank-to-fidelity deduction.
Two terminology boundaries are important: Wall's star *squared norm* is
twice physical squared norm (so lengths differ by `sqrt(2)`), and the
quantity in (16) is covolume, while Wall's `D` is the real Gram determinant
(covolume squared).
