# Exhaustive four-qutrit cross-check

`verify_strange_n4_exhaustive_gpu.py` independently enumerates all
`7,439,040` pure four-qutrit stabilizer rays in affine-quadratic canonical
form.  It computes every overlap with `S^tensor 4` using integer counts in
the Eisenstein basis and proves within the finite enumeration that

```text
max_sigma |<sigma|S^tensor 4>|^2 = 1/9.
```

The completed run found `1,728` maximizing rays.  Results split by affine
support dimension are recorded in `strange_n4_exhaustive.json`.

The check ran on an NVIDIA A100 rather than the local workstation:

```bash
python3 -m pip install -r requirements-gpu.txt
python3 gpu_checks/verify_strange_n4_exhaustive_gpu.py \
  --device cuda \
  --output gpu_checks/strange_n4_exhaustive.json
```

SHA-256 at the audited run:

```text
20bdccaee3012091f6bf74b1e5b0a5c5fff4127443d0f8f957eb12a162fa1dff  verify_strange_n4_exhaustive_gpu.py
02932b5c460a66c43c4c347e63a76800e86b91505b8f9d8686fd8830f6edfaa7  strange_n4_exhaustive.json
```

This finite enumeration is deliberately redundant.  It does not replace
the analytic all-even-copy alignment proof.
