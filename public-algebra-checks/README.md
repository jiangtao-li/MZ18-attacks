# Selected algebraic checks

This directory contains two standalone, exact-arithmetic checks accompanying the Hessian manuscript:

- `simplex_interpolation_checks.py` checks the rational simplex interpolation identities on finite cases.
- `projection_sz_checks.py` checks a finite-set projection bound on exhaustive and sampled cases.

Both scripts use only Python's standard library. They were run with Python 3.9.6; run them with Python 3.9 or later:

```sh
python3 simplex_interpolation_checks.py
python3 projection_sz_checks.py
```

The finite checks supplement written proofs. They neither implement the Ma--Zhandry multilinear map nor reproduce factor recovery or any application attack. This is a selected algebraic subset of the manuscript's verification code, not the complete experimental artifact.

`CHECKS.txt` records the output from one local run on 2026-12-23. No license has been selected for this package.
