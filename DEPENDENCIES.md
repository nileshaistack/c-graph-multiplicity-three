# Dependencies and reproduction environment

## Runtime

* Python **3.10 or newer**.
* Tested with **Python 3.14.6**.
* No third-party packages.  The generator, verifier, tests, and runner use
  only the Python standard library (`csv`, `json`, `math`, `collections`,
  `fractions`, `pathlib`, `subprocess`, `unittest`).

`requirements.txt` is intentionally empty apart from comments, so

```bash
python3 -m pip install -r requirements.txt
```

is a no-op.

## Determinism

* No randomness, no clocks, no timestamps, no network access in the code.
* The Pell recurrence is deterministic.
* CSV rows are ordered by `j`, then branch (`minus` before `plus`).
* Rational arithmetic uses `fractions.Fraction`; ranks use exact Gaussian
  elimination over `Q`.
* Re-running `python3 run_experiment.py` reproduces the JSON and CSV data
  byte-for-byte.
* `data/SHA256SUMS` records the hashes shipped with the repository.

## Resource use

On the development machine the full command (generate, verify both literal
examples, verify `j=0..100` both roots, and run four tamper tests) takes under
two seconds.  The largest quotient/tridiagonal check is `j=100` (plus root),
whose vertex count has 184 decimal digits; the matrix is only `8×8`, so exact
rational rank remains cheap.  The literal graph/distance/nullity path is used
only for `n=21` and `n=31`; the next family term `j=2` has `n=42021/84911`
and is quotient-only.

## No hidden dependency on a computer-algebra system

The proof in [PROOF.md](PROOF.md) is human-readable algebra.  The code does
not require SymPy, NumPy, or any CAS.  The verification uses integer and
rational arithmetic only.
