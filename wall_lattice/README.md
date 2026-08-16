# Wall-lattice qutrit Gram bound

This directory records the source mapping, proof details, construction
scripts, and finite certificates behind the Wall-lattice part of the
manuscript.

The original computational question was whether the common-scaled qutrit
stabilizer orbit

```text
Lambda_n = Span_{Z[omega]} { 3^(n/2) e^(i theta_sigma) |sigma> :
                             |sigma> an n-qutrit stabilizer ray }
```

has minimum squared Euclidean norm `3^n`.  Canonical phases are chosen so
that every generator has Eisenstein-integer coordinates.

This question is now settled affirmatively in all dimensions by identifying
`Lambda_n` with G. E. Wall's 1962 first principal odd-prime Clifford lattice.
Wall's Theorem 4.3.1 gives its minimal vectors exactly.  See
`WALL_QUTRIT_LATTICE_RANK_BOUND.md` for the source mapping and the resulting
unconditional `Omega(m/log m)` Strange-state stabilizer-rank theorem.
Wall's theorem is classical, and the normalization identity is the bridge
to normalized stabilizer rays. The novelty claim is only their combined use
with the Minkowski Gram argument and the exact Strange-state fidelity to
obtain the rank consequence.

The finite computations remain useful independent checks.  A nonzero vector
of norm below `3^n` would have been a decisive obstruction to the route.

`build_eisenstein_orbit_lattice.py` enumerates every canonical stabilizer ray
for `n<=3`, constructs the exact underlying integer lattice, and emits a
basis suitable for LLL/BKZ/SVP after the isometric embedding

```text
2 |a+b omega|^2 = a^2+b^2+(a-b)^2.
```

The target squared norm in that integer embedding is `2*3^n`.

Additional scripts:

- `run_fpylll_svp.py`: LLL/BKZ and optional proved SVP;
- `run_pari_exact_short_vector.py`: exact bounded Fincke--Pohst enumeration;
- `search_unit_ray_combinations.py`: GPU falsification search over short
  unit-coefficient combinations (evidence only).

## Default audit versus optional exact replay

The repository's default

```bash
python3 verify_all.py
```

runs `audits/audit_wall_minkowski_rank.py`. This is an integrity and
normalization audit: it checks the archived JSON fields and constants, the
`n=3` basis SHA-256, the complex-to-real covolume identity, and the rank
constant. It does **not** rerun PARI or fpylll and therefore should not be
described as a fresh exact shortest-vector computation.

The optional exact PARI bounded enumerations and fpylll proved-SVP replay
require their separate dependencies and commands. They are documented in
`certificates/README.md`; the archived outputs remain finite cross-checks,
not inputs to Wall's analytic all-copy theorem.
