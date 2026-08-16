# Finite lattice certificates

These files independently check the finite `n <= 3` cases. The all-copy
theorem in `../WALL_QUTRIT_LATTICE_RANK_BOUND.md` does not depend on them.

## What the default suite checks

From the repository root,

```bash
python3 verify_all.py
```

runs the inexpensive Python proof replays and checks the recorded lattice
certificate metadata and selected hashes for internal consistency. It does
**not** invoke PARI/GP or fpylll and therefore does not recompute the finite
shortest-vector calculations. The external-solver replays are optional and
documented below.

## Packaged orbit-lattice bases

`build_eisenstein_orbit_lattice.py` enumerates all canonical qutrit
stabilizer rays and computes a deterministic column Hermite normal form. Its
`.embedded.txt` output is an integer row basis under the isometric embedding

```text
a + b omega -> (a, b, a - b),
```

so embedded squared norm is twice physical complex squared norm. The packaged
bases have these SHA256 hashes:

```text
n=1  4da8d34c496fe3997631fb82c256f4a03b67e5e09f57b4644c53498b98602f5a
n=2  b9b598821cb2a9673a20972a64c6bc79dbd1e327ef321aaf7c7b401f17905f5d
n=3  f1b61779044a21e9abbe443b657366b713d00bc50c81ecceda7949d258fa512c
```

Regenerate them in a temporary directory from the repository root:

```bash
replay_dir="$(mktemp -d)"
python3 wall_lattice/build_eisenstein_orbit_lattice.py \
  --n 1 --output-dir "$replay_dir"
python3 wall_lattice/build_eisenstein_orbit_lattice.py \
  --n 2 --output-dir "$replay_dir"
python3 wall_lattice/build_eisenstein_orbit_lattice.py \
  --n 3 --output-dir "$replay_dir"
shasum -a 256 "$replay_dir"/qutrit_orbit_lattice_n{1,2,3}.embedded.txt
```

The `n=3` HNF is the expensive regeneration step. The accompanying
`qutrit_orbit_lattice_n*.json` files record the ray counts, real ranks,
target norms, and HNF determinants.

## Optional exact PARI replays for `n=1,2`

These commands require the external `gp` executable from PARI/GP; it is not
installed by `requirements.txt`:

```bash
python3 wall_lattice/run_pari_exact_short_vector.py \
  wall_lattice/certificates/qutrit_orbit_lattice_n1.embedded.txt \
  --bound 5 --output /tmp/qutrit_n1_exact_below6.replay.json
python3 wall_lattice/run_pari_exact_short_vector.py \
  wall_lattice/certificates/qutrit_orbit_lattice_n2.embedded.txt \
  --bound 17 --output /tmp/qutrit_n2_exact_below18.replay.json
```

The packaged records report zero nonzero vectors through embedded squared
norm 5 for `n=1` and through 17 for `n=2`. Since the orbit generators have
embedded squared norms 6 and 18 respectively, this certifies exact minima 6
and 18. The historical execution paths in the JSON records are not portable;
their `basis_sha256` fields match the packaged bases listed above.

## Optional proved fpylll replay for `n=3`

The preferred certificate starts directly from the deterministic packaged
HNF basis, rather than from a separately stored BKZ-reduced basis. It requires
fpylll/fplll with proved-SVP strategies; these optional dependencies are not
installed by `requirements.txt`.

From the repository root:

```bash
python3 wall_lattice/run_fpylll_svp.py \
  wall_lattice/certificates/qutrit_orbit_lattice_n3.embedded.txt \
  --target 54 --bkz 20 30 40 --svp \
  --output /tmp/qutrit_n3_svp_from_hnf.replay.json \
  2>&1 | tee /tmp/qutrit_n3_svp_from_hnf.replay.log
```

`qutrit_n3_svp_from_hnf.log` records a rank-54 lattice in ambient dimension
81, input/LLL/BKZ shortest-row norm 54, and

```text
{"stage": "svp-proved", "norm_sq": 54}
```

`qutrit_n3_svp_from_hnf.json` records `svp_method: "proved"`, exact squared
norm 54, and the HNF-basis SHA256
`f1b61779044a21e9abbe443b657366b713d00bc50c81ecceda7949d258fa512c`.
This matches the regenerated orbit-lattice basis and supplies an end-to-end
finite `n=3` check. Replay JSON and logs will not be byte-identical because
the elapsed time and input path vary; compare the basis hash, dimensions,
method, and exact norm.

For comparison, `qutrit_n3_bkz40.basis.txt` is the older BKZ-reduced basis,
with SHA256
`b1b7f5012a186c5421902cae16dc69b481a3a70ffaf2faac883cb033fc0c9eb5`.
Its companion `qutrit_n3_svp_proved_v2.{json,log}` also records proved
squared norm 54. The direct-from-HNF certificate above avoids needing a
separate basis-change provenance record.

## GPU falsification searches

`unit_search_*.json` records exact verification of GPU-screened incumbents
among 367,001,600 random distinct unit-coefficient combinations of 3--8
rays. No norm below 54 was found. These random searches are falsification
evidence only, not nonexistence certificates.
