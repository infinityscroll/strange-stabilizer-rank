# Exact Strange-state fidelity, extent, and a linear-over-log rank bound

## Theorem

Let

```text
|S>=(|1>-|2>)/sqrt(2)
```

be the qutrit Strange state, and let `STAB_n^(3)` denote the pure `n`-qutrit
stabilizer states.  For every integer `m>=1`,

```text
max_(|sigma> in STAB_(2m)^(3)) |<sigma|S^tensor(2m)>|^2 = 3^(-m).   (1)
```

The lower bound is attained by a tensor product of `m` maximally entangled
qutrit pairs.  In addition,

```text
xi(S^tensor(2m))=3^m,
chi(S^tensor(t))=Omega(t/log t),
liminf_(t->infinity) chi(S^tensor(t)) log(t)/t >= log(3)/2.
```

The proof below gives the exact fidelity and extent formulas, followed by
the Wall-lattice/Minkowski rank argument and a weaker self-contained
fallback.

## 1. Qutrit stabilizer alignment

For an `n`-qutrit state `|psi>` and `0<=r<=n`, define

```text
F_r(psi)=3^(-r/2) max_<Pi> <psi|Pi|psi>,                         (2)
```

where `Pi` ranges over qutrit stabilizer projectors of rank `3^r`.  Thus
`F_0` is the usual stabilizer fidelity.  Call `psi` stabilizer-aligned when

```text
F_r(psi)<=F_0(psi)  for every r.                                (3)
```

The following qutrit lemma is the prime-dimension analogue of Theorem 5 of
Bravyi et al. (arXiv:1808.00128).

**Qutrit alignment lemma.**  If `phi` and `psi` are stabilizer-aligned, then
`phi tensor psi` is stabilizer-aligned and

```text
F_0(phi tensor psi)=F_0(phi)F_0(psi).                            (4)
```

### Proof of the qutrit alignment lemma

The only stabilizer-specific input in the qubit proof is the bipartite normal
form for a stabilizer projector.  The required qutrit normal form follows by
purifying the projector and applying the prime-qudit tripartite local-Clifford
normal form of Looi and Griffiths (arXiv:1107.1761, Theorem 7).

Concretely, up to Clifford unitaries local to a bipartition `A|B`, a qutrit
stabilizer projector is a tensor product of:

```text
local rank-one stabilizer projectors,
I_A or I_B,
sum_(gamma in F_3) |gamma,gamma><gamma,gamma|,
|Phi_3><Phi_3|,  |Phi_3>=3^(-1/2)sum_delta |delta,delta|.
```

Let the respective numbers of `I_A`, `I_B`, correlated classical, and EPR
factors be `a,b,c,d`.  Fixed local rank-one factors can be suppressed.  The
projector has rank `3^r`, where

```text
r=a+b+c,
```

and it is a sum over `alpha in F_3^a`, `beta in F_3^b`, and
`gamma in F_3^c` of the rank-one projectors onto

```text
|Omega_(alpha,beta,gamma)>
 =3^(-d/2) sum_(delta in F_3^d)
   |alpha,gamma,delta>_A |beta,gamma,delta>_B.                   (5)
```

Cauchy--Schwarz applied to (5) gives

```text
|<phi,psi|Omega_(alpha,beta,gamma)>|^2
 <=3^(-d) <phi|Pi^A_(alpha,gamma)|phi>
            <psi|Pi^B_(beta,gamma)|psi>,                        (6)
```

where both projectors on the right have rank `3^d`.  For each fixed
`gamma`, summing the `B` projectors over `beta` gives a stabilizer projector
of rank `3^(b+d)`.  Alignment of `psi` therefore bounds that sum by

```text
3^((b+d)/2) F_0(psi).
```

Summing the remaining `A` projectors over `alpha,gamma` gives a stabilizer
projector of rank `3^(a+c+d)`, so alignment of `phi` bounds it by

```text
3^((a+c+d)/2) F_0(phi).
```

Combining these estimates with the factor `3^(-d)` in (6) yields

```text
<phi,psi|Pi|phi,psi>
 <=3^((a+b+c)/2) F_0(phi)F_0(psi)
 =3^(r/2) F_0(phi)F_0(psi).                                    (7)
```

After the normalization in (2), (7) says

```text
F_r(phi tensor psi)<=F_0(phi)F_0(psi).
```

Taking `r=0`, and using product stabilizer states for the reverse inequality,
proves (4); the same estimate for every `r` proves tensor closure of
alignment.

## 2. The two-copy block is aligned

Put `phi=S tensor S`.  Only `F_0,F_1,F_2` need to be checked.

### Rank one: `F_0(phi)=1/3`

First, the one-qutrit stabilizer fidelity of `S` is `1/2`.  Computational
basis states have squared overlap `0` or `1/2`.  Every other one-qutrit
stabilizer state has three equal-magnitude amplitudes with cube-root phases,
so its overlap with `S` is

```text
(zeta_1-zeta_2)/sqrt(6),  zeta_1,zeta_2 in {1,omega,omega^2},
```

whose squared magnitude is at most `1/2`.

By the prime-qutrit bipartite stabilizer normal form (Looi--Griffiths,
Theorem 6), every pure two-qutrit stabilizer state is either a product state
up to local Cliffords or a maximally entangled state up to local Cliffords.
The product case has squared overlap at most `(1/2)^2=1/4`.  For any
maximally entangled state `|M_U>=(I tensor U)|Phi_3>`, Cauchy--Schwarz gives

```text
|<M_U|S,S>|^2=(1/3)|<S^*|U^dagger|S>|^2<=1/3.                  (8)
```

The standard `|Phi_3>` attains equality because `S` is real.  Hence

```text
F_0(S tensor S)=1/3.                                           (9)
```

### Rank three: `F_1(phi)=1/(2 sqrt(3))`

A rank-three stabilizer projector on two qutrits is an eigenspace projector
of one nonidentity two-qutrit Pauli `P_A tensor P_B`.

If one local factor is the identity, its probability on `S tensor S` is a
one-qutrit Pauli outcome probability and is at most `1/2`.  If both factors
are nonidentity, let `p_j` and `q_j` be their three local outcome
distributions on `S`.  Every outcome eigenstate is a one-qutrit stabilizer
state, so every `p_j,q_j<=1/2`.  The probability of any product-Pauli
eigenvalue is a cyclic convolution, and therefore

```text
sum_j p_j q_(k-j) <= (max_j p_j) sum_j q_(k-j) <=1/2.           (10)
```

The `Z tensor I` eigenspace whose first qutrit is `|1>` attains probability
`1/2`.  Applying (2),

```text
F_1(S tensor S)=3^(-1/2)(1/2)=1/(2 sqrt(3))<1/3.               (11)
```

### Rank nine: `F_2(phi)=1/3`

The only rank-nine projector is the identity, so

```text
F_2(S tensor S)=3^(-1)=1/3.                                   (12)
```

Equations (9)--(12) prove that `S tensor S` is stabilizer-aligned.

## 3. Multiplicativity and the graph-state consequence

Apply the qutrit alignment lemma repeatedly to the aligned block
`S tensor S`.  Equation (9) gives

```text
F_0(S^tensor(2m))=F_0(S tensor S)^m=3^(-m),
```

which proves (1).

For a weighted qutrit graph state `|G_A>` on `N=2m` vertices, the exact
identity in `appendices/QUTRIT_GRAPH_HDET_ISING_REDUCTION.md` says

```text
|T_N(w_A,w_A,w_A)|=2^(N/2)|<G_A|S^tensor N>|.
```

Since graph states are stabilizer states, (1) proves

```text
|T_N(w_A,w_A,w_A)|
 <=2^(N/2) 3^(-N/4)
 =(2/sqrt(3))^(N/2).                                          (13)
```

Disjoint nonzero weighted edges attain equality.  Thus (13) is the exact
sharp hyperdeterminant/Levi-Civita norm within the entire qutrit graph-state
subfamily for every even copy number.

## 4. Exact stabilizer extent

For a normalized state `psi`, define its stabilizer extent by

```text
xi(psi)=min (sum_j |c_j|)^2,
```

where the minimum is over exact stabilizer decompositions
`psi=sum_j c_j |sigma_j>`.  Every such decomposition obeys

```text
1=|<psi|psi>|
 <=sum_j |c_j| |<psi|sigma_j>|
 <=sqrt(F_0(psi)) sum_j |c_j|.
```

Consequently `xi(psi)>=1/F_0(psi)`.  The exact two-copy decomposition in
Theorem 2 of *Stabilizer rank bounds for magic-state orbits*
(arXiv:2605.28586) is

```text
|S>^tensor 2=-(i sqrt(3)/2) omega (|sigma_1>-|sigma_2>),         (14)
```

with normalized stabilizer states `sigma_1,sigma_2`.  Its coefficient
one-norm is `sqrt(3)`.  Tensoring (14) `m` times gives the matching upper
bound, while (1) gives the lower bound.  Therefore

```text
xi(S^tensor(2m))=3^m.                                          (15)
```

## 5. Wall's qutrit Clifford lattice and the linear-over-log rank bound

The stronger rank argument starts from a classical all-copy lattice theorem.
Let `omega=exp(2 pi i/3)`, `O=Z[omega]`, and

```text
theta=sum_(a in F_3) omega^(a^2)=1+2 omega=i sqrt(3).
```

For an `r`-dimensional affine coset `A subset F_3^n` and a quadratic
function `Q:A -> F_3`, Wall defines

```text
[A;Q]=theta^(n-r) sum_(x in A) omega^(Q(x)) |x>.
```

Equation (4.1.1) of G. E. Wall, *On the Clifford Collineation, Transform and
Similarity Groups (IV): An Application to Quadratic Forms*, Nagoya
Mathematical Journal 21 (1962), 199--222, identifies the first principal
lattice `Lambda_n^(1)` as the `O`-span of these vectors.  His Theorem
4.3.1 says that they are precisely its minimal-vector pairs.  The exceptions
at `p=3,5` concern the second principal lattice, not
`Lambda_n^(1)`.

Wall's trace squared norm is twice the physical squared complex norm at
`p=3`.  Every displayed generator has physical squared norm

```text
|theta|^(2(n-r)) |A|=3^n.
```

Consequently the rescaled lattice

```text
M_n=3^(-n/2) Lambda_n^(1)
```

has physical minimum one.  Comparing with the canonical stabilizer form
(18) gives the exact identification

```text
3^(-n/2)[A;Q]=i^(n-r) |sigma_(A,Q)>.                         (W1)
```

Thus every normalized qutrit stabilizer ray has a phase representative in
`M_n`.  Although `i` is not in `Z[omega]`, it is not used as a
`Z[omega]`-scalar and the coefficient ring is not enlarged: `M_n` is a
real rescaling, the vector on the left of (W1) is itself in `M_n`, and
its inverse phase is absorbed into the arbitrary complex coefficient of a
stabilizer decomposition.

### Minkowski Gram determinant

Let `G` be the Gram matrix of `k` complex-linearly independent
normalized qutrit stabilizer states.  Write `tau_j` for their phase
representatives from (W1); this rephasing does not change `det(G)` or its
eigenvalues.  The real
`2k`-dimensional lattice

```text
L=sum_j Z[omega] |tau_j>
```

is a sublattice of `M_n`, hence has minimum at least one.  The coefficient
lattice `Z[omega]^k` has covolume `(sqrt(3)/2)^k`.  The complex-linear
map with the stabilizer states as columns has real volume multiplier
`det(G)`, so, with covolume taken inside the real span of `L`,

```text
covol(L)=(sqrt(3)/2)^k det(G).
```

The open unit ball contains no nonzero lattice point.  Minkowski's
convex-body theorem and `vol(B_(2k))=pi^k/k!` therefore give

```text
det(G)>=(pi/(2 sqrt(3)))^k/k!.                               (W2)
```

Since the positive eigenvalues of `G` sum to `k`, AM--GM applied to all
but the least one gives

```text
lambda_min(G)>=(pi/(2 sqrt(3)))^k/(a_k k!),                  (W3)
a_1=1,
a_k=(k/(k-1))^(k-1)<=e  for k>=2.
```

### Rank to fidelity

If a normalized state `psi` has exact stabilizer rank `k`, collect the
independent columns of a minimum decomposition in `A`.  The projector
`A G^(-1) A^dagger` onto their span gives

```text
1<=lambda_min(G)^(-1) sum_j |<sigma_j|psi>|^2
 <=lambda_min(G)^(-1) k F_0(psi).
```

Together with (W3),

```text
F_0(psi)>=(pi/(2 sqrt(3)))^k/(k a_k k!).                     (W4)
```

For `k_m=chi(S^tensor(2m))`, substitute the exact fidelity (1):

```text
3^m<=k_m a_(k_m) k_m! (2 sqrt(3)/pi)^k_m.                   (W5)
```

Taking logarithms, using `a_k<=e` and `k!<=k^k`, and treating the two
cases `k_m>m` and `k_m<=m` pointwise gives

```text
liminf_(m->infinity) chi(S^tensor(2m)) log(m)/m >= log(3).
```

Computational-basis postselection, as detailed in the fallback argument
below, makes the exact ranks nondecreasing in the copy number.  Hence

```text
chi(S^tensor(t))=Omega(t/log t),
liminf_(t->infinity) chi(S^tensor(t)) log(t)/t >= log(3)/2.   (W6)
```

Wall's lattice-minimum theorem is the classical input and is not claimed as
new. The novelty claim is the combined consequence: use (W1) as the bridge
from Wall's classical minimum theorem to the Minkowski Gram bound, then
combine that bound with the exact Strange fidelity to obtain (W6). Neither
the normalization identity (W1) nor Wall's theorem is presented as a
standalone new result. A source-by-source derivation and finite cross-checks
are in
[`wall_lattice/`](wall_lattice/).

## 6. An elementary fallback exact-rank corollary

The exact fidelity also yields a growing lower bound on the exact qutrit
stabilizer rank.  This requires a qutrit version of the Gram-matrix argument
of Mehraban and Tahmasbi (arXiv:2410.24202, Theorem 1.3).  The argument is
given here because their paper is written for qubits.  It is independent of
Wall's theorem and is retained as a self-contained fallback, but it gives
only the weaker `Omega(log t/log log t)` order.

### Explicit qutrit Gram bound

Define `b_1=1`.  Recursively, for `k>=2`, let

```text
epsilon_k=b_(k-1)/(2k),
b_k=min{b_(k-1)/2,
        k^(1-k) epsilon_k^(2k(k-1))}.                           (16)
```

**Lemma.**  The smallest eigenvalue of the Gram matrix of any linearly
independent family of at most `k` normalized qutrit stabilizer states is at
least `b_k`.

**Proof.**  Induct on `k`, taking `b_k` non-increasing as in (16).  It is
enough to treat a family of exactly `k` states: for `j<k`, apply the `j`-state
case and use `b_j>=b_k`.  For a positive-definite `k`-state Gram matrix `G`,
form a graph on the states by joining `i,j` when
`|G_ij|>=epsilon_k`.

If this graph is disconnected, delete the cross-component entries to obtain
a block-diagonal matrix `B`.  Every block has size less than `k`, so the
induction hypothesis gives `lambda_min(B)>=b_(k-1)`.  The deleted Hermitian
matrix has every absolute row sum below `k epsilon_k=b_(k-1)/2`.  Weyl's
inequality therefore gives

```text
lambda_min(G)>=b_(k-1)/2.                                     (17)
```

Suppose instead that the threshold graph is connected.  Apply one common
Clifford so that one of the states is a computational-basis state.  Every
qutrit stabilizer ray has a canonical expansion (Hostens--Dehaene--De Moor,
Phys. Rev. A 71, 042315 (2005); see also equation (1) of arXiv:2605.28586)

```text
3^(-r/2) sum_(x in A) omega^(Q(x)) |x>,                        (18)
```

where `A` is an affine `F_3` subspace of size `3^r`.  If two such states
have supports of sizes `u<=v`, then

```text
|<sigma|tau>|<=sqrt(u/v).
```

Moving along a path of at most `k-1` threshold edges from the one-point
root support shows that every support has size at most

```text
D=epsilon_k^(-2(k-1)).                                        (19)
```

Independently rephasing the rays conjugates `G` by a diagonal unitary; this
preserves its eigenvalues and determinant as well as every `|G_ij|`.  We may
therefore choose every ray's canonical phase in (18).  Let `R` be diagonal with entries
equal to the square roots of the support sizes, and set `H=R G R`.  Every
entry of `H` is then a finite sum of powers of `omega`; hence `H` has entries
in the Eisenstein integers `Z[omega]`.  It is Hermitian, so `det(H)` is real.
Since `Z[omega] intersect R=Z` and `H` is positive definite,

```text
det(H) is a positive integer, hence det(H)>=1.
```

It follows from (19) that

```text
det(G)=det(H)/det(R)^2>=D^(-k).
```

The eigenvalues of `G` are positive and sum to `k`, so

```text
lambda_min(G)>=det(G)/k^(k-1)
              >=k^(1-k) epsilon_k^(2k(k-1)).                  (20)
```

Equations (17) and (20) give exactly (16), completing the induction.

### Rank lower bound

If a normalized state `psi` has stabilizer rank at most `k`, first prune any
decomposition to `j<=k` linearly independent stabilizer columns.  Let `A`
have those columns and `G=A^dagger A`.  Since `psi` lies in their span,

```text
1=<psi|A G^(-1) A^dagger|psi>
 <=b_k^(-1) ||A^dagger psi||^2
 <=b_k^(-1) k F_0(psi).
```

The same calculation gives `F_0(psi)>=b_j/j>=b_k/k`.  Thus

```text
chi(psi)<=k  implies  F_0(psi)>=b_k/k.                         (21)
```

Combining (21) with (1) gives the completely explicit statement

```text
3^(-m)<b_k/k  implies  chi(S^tensor(2m))>k.                    (22)
```

Writing `L_k=-log b_k`, recurrence (16) gives the exact recursion

```text
L_k=max{L_(k-1)+log 2,
        (k-1)log k+2k(k-1)(L_(k-1)+log(2k))}.                  (23)
```

A direct induction gives the convenient explicit envelope
`L_k<=(64 k^2)^k`.  For all sufficiently large `m`, taking

```text
k=floor(log(m)/(8 log log(m)))
```

makes `L_k+log k<m log 3`; equation (22) therefore proves

```text
chi(S^tensor(2m))=Omega(log(m)/log log(m)).                    (24)
```

The bound holds through all copy numbers, not just the even subsequence.
Apply `I tensor <1|` to the last qutrit of any exact stabilizer decomposition
of `S^tensor(n+1)`.  Every nonzero postselected term is proportional to an
`n`-qutrit stabilizer state, while

```text
(I tensor <1|) S^tensor(n+1)=2^(-1/2) S^tensor(n).
```

Thus `chi(S^tensor(n+1))>=chi(S^tensor(n))`.  Comparison with the largest
even integer at most `t` gives

```text
chi(S^tensor(t))=Omega(log(t)/log log(t))                     (25)
```

as `t` tends to infinity through all positive integers.

This elementary fallback is much weaker than (W6), but it confirms
dimension-independent Gram separation without invoking Wall's
minimum-vector theorem.

For normalized approximants `psi` with
`||psi-S^tensor(2m)||_2<=eta`, the same argument only gives

```text
F_0(psi)<=(3^(-m/2)+eta)^2.
```

The stronger inequality (W4) rules out rank at most `k` when this upper
bound is below
`(pi/(2 sqrt(3)))^k/(k a_k k!)`.  Since this threshold still tends to
zero, neither route establishes a constant-error approximate-rank lower
bound.

## 7. Relation to the qubit Barnes--Wall argument

Kalra and Sinha (Quantum 10, 2179 (2026); arXiv:2503.04101v3) prove a
stronger quantitative fidelity-versus-rank theorem for **qubits** using the
Barnes--Wall lattice.  Their argument depends on the theorem that normalized
qubit stabilizer states are the minimal vectors of a common Barnes--Wall
lattice.  Kliuchnikov and Schoennenbeck (arXiv:2404.17677) explicitly note
that the qutrit analogue lacks the needed tensor-product lattice structure
and that extending their result to qutrits requires a different approach.

Wall's principal odd-prime Clifford lattice supplies that different
all-copy approach; no qutrit tensor-product basis is used in (W1)--(W6).
The Minkowski step follows the geometric template of Kalra--Sinha, while
the qutrit lattice identification and exact Strange fidelity are distinct
inputs.  The constant-error approximate-rank consequence available in the
qubit setting is not claimed here.

## Claim boundary

This proves the sharp bound for all qutrit graph stabilizer states (indeed,
the stronger stabilizer-fidelity statement (1)), exact extent (15), and the
all-copy exact-rank lower bound (W6).  It does **not** prove the same
Levi-Civita norm bound for arbitrary normalized tensors, nor a constant-error
approximate stabilizer-rank lower bound.  The full all-copy Werner--Holevo/
hyperdeterminant conjecture remains open.  Wall's minimum theorem is
classical; the novelty and priority claim are limited to the combination
stated after (W6) and remain pending external review.

## Sources

1. S. Bravyi, D. Browne, P. Calpin, E. Campbell, D. Gosset, and M. Howard,
   *Simulation of quantum circuits by low-rank stabilizer decompositions*,
   Quantum 3, 181 (2019), Theorem 5: <https://arxiv.org/abs/1808.00128>.
2. S. Y. Looi and R. B. Griffiths, *Tripartite Entanglement in Qudit
   Stabilizer States and Application in Quantum Error Correction*, Phys.
   Rev. A 84, 052306 (2011), Theorems 6 and 7:
   <https://arxiv.org/abs/1107.1761>.
3. S. Mehraban and M. Tahmasbi, *Improved Bounds for Testing Low Stabilizer
   Complexity States*, STOC 2025, especially Theorem 1.3 and Section 4:
   <https://arxiv.org/abs/2410.24202>.
4. G. E. Wall, *On the Clifford Collineation, Transform and Similarity
   Groups (IV): An Application to Quadratic Forms*, Nagoya Math. J. 21
   (1962), 199--222:
   <https://doi.org/10.1017/S0027763000023837>.
5. A. R. Kalra and P. Sinha, *Stabilizer Ranks, Barnes Wall Lattices and
   Magic Monotones*, Quantum 10, 2179 (2026):
   <https://quantum-journal.org/papers/q-2026-07-29-2179/>.
6. V. Kliuchnikov and S. Schoennenbeck, *Stabilizer operators and
   Barnes--Wall lattices*: <https://arxiv.org/abs/2404.17677>.
7. F. Labib and V. Russo, *Stabilizer rank bounds for magic-state orbits*,
   Theorem 2 and the Strange-state open problem:
   <https://arxiv.org/abs/2605.28586>.
8. E. Hostens, J. Dehaene, and B. De Moor, *Stabilizer states and Clifford
   operations for systems of arbitrary dimensions and modular arithmetic*,
   Phys. Rev. A 71, 042315 (2005):
   <https://arxiv.org/abs/quant-ph/0408190>.

## Verification and finite-block replay

The default repository command

```bash
python3 verify_all.py
```

runs the finite-block checks below and an integrity/metadata audit of the
archived Wall-lattice outputs. That audit checks the recorded constants,
fields, and the packaged `n=3` basis hash; it does not rerun PARI's exact
bounded enumeration or fpylll's proved-SVP calculation. Those exact
lattice replays are optional, require additional dependencies, and are
documented in `wall_lattice/certificates/README.md`.

Run

```bash
python3 verify/verify_strange_stabilizer_alignment.py
```

The script enumerates all 12 one-qutrit and all 360 two-qutrit pure
stabilizer states in canonical affine-quadratic form, as well as the local
Pauli outcome distributions used for the rank-three calculation.  This
checks the finite two-copy constants; the all-copy conclusion is the
analytic alignment argument above.

For finite-family checks of the quantitative Gram recurrence, run

```bash
python3 verify/verify_qutrit_stabilizer_gram_bound.py
```

It exhausts all independent one-qutrit families and all two-qutrit pairs,
then checks deterministic broad samples of two-qutrit triples and
quadruples, recomputing the smallest candidates at high precision.
