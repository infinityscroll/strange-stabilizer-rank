# Exact qutrit graph-state reduction to an Ising sum and Strange-state fidelity

## Scope

This note gives an exact reduction for the qutrit graph-state subfamily.  It
does **not** prove the sharp all-tensor hyperdeterminant norm conjecture, or
even the remaining graph-state inequality stated below.

Let `omega=exp(2 pi i/3)`.  For a symmetric zero-diagonal matrix `A` over
`F_3`, write

```text
Q_A(x)=sum_(u<v) A_uv x_u x_v  (mod 3)
```

and define the normalized `N`-qutrit graph state

```text
w_A(x)=3^(-N/2) omega^(Q_A(x)).
```

For the side-three Levi-Civita contraction

```text
T_N(w,w,w)
 = sum_(x,y,z in F_3^N) [prod_i epsilon_(x_i,y_i,z_i)] w(x)w(y)w(z),
```

the following identity is exact:

```text
T_N(w_A,w_A,w_A)
 = 3^(-N/2) sum_(d in {+1,-1}^N)
       (prod_i d_i) omega^(-Q_A(d)).                 (1)
```

Here `-1` is represented by `2` when inserted into `Q_A` over `F_3`.

## Proof of (1)

At each site, every nonzero Levi-Civita term is a permutation of `F_3`.
Every permutation has a unique affine representation

```text
r -> b_i+d_i r,  b_i in F_3, d_i in {+1,-1},
```

and its sign is `d_i`.  For every edge `{u,v}`,

```text
sum_(r in F_3) (b_u+d_u r)(b_v+d_v r) = -d_u d_v  (mod 3),
```

because `sum 1=sum r=0` and `sum r^2=-1` in `F_3`.  The phase is therefore
independent of all `b_i`.  Summing them contributes `3^N`; combining this
with the three graph-state normalization factors `3^(-3N/2)` gives (1).

For odd `N`, changing every `d_i` to `-d_i` leaves the quadratic phase fixed
and changes `prod_i d_i` by a minus sign, so the sum vanishes.

## Equivalent Strange-state fidelity problem

Let the qutrit Strange magic state be

```text
|S>=(|1>-|2>)/sqrt(2)
```

and let

```text
|G_A>=3^(-N/2) sum_(x in F_3^N) omega^(Q_A(x)) |x>.
```

If `Z_A` denotes the Boolean sum in (1), then directly from the support and
signs of `|S>`,

```text
<G_A|S^tensor N> = 6^(-N/2) Z_A,
|T_N(w_A,w_A,w_A)| = 2^(N/2) |<G_A|S^tensor N>|.    (2)
```

Thus for even `N`, the conjectured graph-state bound

```text
|T_N| <= (2/sqrt(3))^(N/2)
```

is exactly equivalent to

```text
|<G_A|S^tensor N>|^2 <= 3^(-N/2).                   (3)
```

This identifies the missing graph-only inequality as a sharp stabilizer
fidelity question for tensor powers of the qutrit Strange state.

## Exact saturating family

Suppose `A` is a disjoint union of `m=N/2` nonzero weighted edges.  For an
edge of weight `a in {1,2}`, its factor in `Z_A` is

```text
sum_(d,e in {+1,-1}) d e omega^(-a d e)
 = 2(omega^(-a)-omega^a),
```

whose magnitude is `2 sqrt(3)`.  Hence

```text
|Z_A|=(2 sqrt(3))^m,
|T_N|=(2/sqrt(3))^m,
|<G_A|S^tensor N>|^2=3^(-m).
```

Disjoint weighted matchings therefore attain equality in (3).

## Sharp graph-state inequality

The exact statement for arbitrary weighted qutrit graphs is

```text
|sum_(d in {+1,-1}^N) (prod_i d_i) omega^(-Q_A(d))|
    <= (2 sqrt(3))^(N/2)                              (4)
```

for even `N`.  It is now proved in
`STRANGE_STABILIZER_FIDELITY_MULTIPLICATIVITY.md`: the stronger theorem there
shows that every `N=2m` qutrit stabilizer state has squared overlap at most
`3^(-m)` with `|S>^tensor N`.  Together with (2), this proves (4), and the
matching calculation above proves sharpness.

Two nearby results did not by themselves close the gap:

1. *Stabilizer rank bounds for magic-state orbits* (arXiv:2605.28586)
   gives an exact rank-two stabilizer decomposition of `|S>^tensor 2`, but
   not the sharp many-copy fidelity bound (3).
2. The min-thauma value in *Efficiently computable bounds for magic state
   distillation* (arXiv:1812.10145) implies only a `((3/5)^N)`-type upper
   bound on squared stabilizer overlap, weaker than `3^(-N/2)`.

## Exact replay

Run

```bash
python3 verify/verify_qutrit_graph_hdet_ising.py
```

The script checks the affine-permutation reduction in exact Eisenstein
arithmetic, the matching equality, odd-`N` cancellation, and every weighted
four-vertex graph.  The general proof is in the companion alignment note.
