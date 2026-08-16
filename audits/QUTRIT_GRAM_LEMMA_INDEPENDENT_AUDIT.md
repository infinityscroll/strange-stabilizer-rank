# Independent audit of the quantitative qutrit Gram lemma

Date: 2026-08-16

Verdict: **pass** for the two points targeted in this audit.  The connected
threshold graph does bound every affine support size, and the proposed row
and column scaling produces a Hermitian Eisenstein-integral Gram matrix with
positive integer determinant.  No counterexample or missing factor was
found.

This note audits Section 5 of
`STRANGE_STABILIZER_FIDELITY_MULTIPLICATIVITY.md`.  It does not independently
reaudit the earlier stabilizer-alignment theorem or its cited normal forms.
The affine-quadratic input used here is stated explicitly for every odd prime
in Theorem 3.3 of F. Labib, *Stabilizer rank and higher-order Fourier
analysis*, <https://arxiv.org/abs/2107.10551>; for `p>2` the phases are
classical `p`th-root quadratic phases, so at `p=3` they lie in `Z[omega]`
after the normalization is cleared.

## 1. Threshold paths control all supports

After a common Clifford maps a chosen root ray to a computational-basis ray,
the root support has size one.  Write `d_i=|A_i|` for the affine support size
of the `i`th canonical stabilizer ray.

For two rays with `u<=v`, their normalized overlap is

```text
(uv)^(-1/2) sum_(x in A intersect B) omega^(Q_B(x)-Q_A(x)).
```

The intersection has at most `u` elements, so the triangle inequality gives

```text
|overlap|<=u/sqrt(uv)=sqrt(u/v).                       (1)
```

Consequently a threshold edge `|overlap|>=epsilon` forces

```text
max(u,v)<=epsilon^(-2) min(u,v).                       (2)
```

Here `epsilon_k<=1`, directly from its definition.  Along an edge oriented
away from the root, (2) therefore gives

```text
d_next<=epsilon_k^(-2)d_previous
```

whether the support grows or shrinks at that step.  A connected graph on at
most `k` vertices has a simple root-to-vertex path of length at most `k-1`.
Starting from `d_root=1` proves for every vertex, not just a selected path,

```text
d_i<=epsilon_k^(-2(k-1))=:D.                           (3)
```

Thus the direction changes of support sizes along a path do not create a
gap in the argument.

The common Clifford changes the individual computational supports but
preserves the Gram matrix and the absolute threshold graph.  Every resulting
stabilizer ray can then be independently rephased into its canonical
affine-quadratic form; these ray phases conjugate the Gram matrix by a
diagonal unitary and do not change its eigenvalues or determinant.

## 2. The scaled Gram matrix is exactly integral and Hermitian

Choose the canonical representative

```text
|sigma_i>=d_i^(-1/2) sum_(x in A_i) omega^(Q_i(x)) |x>.
```

Let `R=diag(sqrt(d_i))` and `H=RGR`.  Entrywise,

```text
H_ij=sum_(x in A_i intersect A_j) omega^(Q_j(x)-Q_i(x)). (4)
```

Therefore every entry belongs to `Z[omega]`; no denominator or square root
remains.  Moreover

```text
H_ji=conjugate(H_ij),
```

either directly from (4) or because positive real diagonal scaling preserves
Hermiticity.  Since `G` is positive definite for a linearly independent
family and `R` is invertible, `H` is positive definite as well.

The determinant is a polynomial with integer coefficients in the entries,
so `det(H) in Z[omega]`.  Hermiticity makes `det(H)` real.  If
`a+b omega` is real with integers `a,b`, then `b=0`; hence

```text
Z[omega] intersect R = Z.
```

Positive definiteness now gives

```text
det(H) in Z_(>0),       det(H)>=1.                     (5)
```

Finally,

```text
det(G)=det(H)/det(R)^2
      =det(H)/product_i d_i
      >=D^(-k),                                          (6)
```

using (3).  There is no missing square in this normalization:
`det(R)^2=product_i d_i`.

## 3. Induction and eigenvalue conversion

In the disconnected case, each off-block entry has magnitude below
`epsilon_k`.  Its deleted Hermitian matrix has absolute row sum below
`(k-1)epsilon_k<k epsilon_k=b_(k-1)/2`, so its operator norm is at most that
quantity.  Weyl then gives the stated `b_(k-1)/2` branch.

In the connected case, if the eigenvalues of the normalized `k by k` Gram
matrix are positive and sum to `k`, the other `k-1` eigenvalues are each at
most `k`.  Hence

```text
lambda_min(G)>=det(G)/k^(k-1),                          (7)
```

which combines with (6) to give exactly the second branch in the recurrence.

For a family of size `ell<k`, one should say explicitly that the already
proved bound `b_ell` applies and `b_ell>=b_k` because the recurrence is
non-increasing.  This is only an exposition clarification; it closes the
wording "at most k" without changing the proof or constants.

The asymptotic conversion is also consistent.  With `L_k=-log b_k`, the
recurrence gives

```text
L_k=O(k^2(L_(k-1)+log k)),
```

and an induction with a sufficiently large universal `C` gives
`L_k<=(Ck^2)^k`.  Taking a sufficiently small constant multiple of
`log(m)/log log(m)` makes `L_k=o(m)`, which is enough for the strict fidelity
criterion used in the rank lower bound.

## 4. Exact finite stress test

Run

```text
python3 asymptotic_wh/verify_qutrit_gram_integrality.py
```

The verifier uses exact Eisenstein-pair arithmetic.  In the current replay it

- exhausted all `64,980` unordered pairs (with repetition) among the `360`
  canonical two-qutrit stabilizer rays and checked (1) and Hermiticity;
- checked `3,138` positive exact scaled Gram determinants for deterministic
  random independent families through size six, with every determinant a
  positive ordinary integer;
- checked (3) on `5,919` connected threshold graphs rooted at a one-point
  support.

These finite checks are hostile tests of the normalization and graph logic,
not a proof for arbitrary qutrit number.  Equations (1)--(7) above are the
dimension-independent analytic audit.
