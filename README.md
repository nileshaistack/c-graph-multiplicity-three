# Novelty candidate: an infinite eight-block C-graph family with a non-local distance signless Laplacian eigenvalue of multiplicity three.

This repository records and proves candidate claim **C1**:

> There are infinitely many pairwise non-isomorphic connected eight-block
> C-graphs `G` in the stated `(1,4,3)` profile for which `D^Q(G)` has an
> eigenvalue `θ` outside the local exceptional set `T^Q(G)`, with algebraic
> multiplicity exactly three.

The operator, C-graph recurrence, local set, and profile are defined in
[CLAIM.md](CLAIM.md); the proof is in [PROOF.md](PROOF.md); the prior-art check
is in [PRIOR-ART.md](PRIOR-ART.md).

## Status

| Field | Value |
|---|---|
| Mathematical status | **proved in this repository** |
| Literature status | **priority unknown** |
| Conjecture 5.5 status | already refuted by prior work; C1 is not a counterexample to it |
| Disclosure | dated GitHub release; public disclosure, not first-discovery evidence |

Close prior results are identified in [PRIOR-ART.md](PRIOR-ART.md), including
an infinite multiplicity-**two** C-graph family (Gao, 2026) and a
single-graph refutation of Mandal–Manna Conjecture 5.5. No exact prior
statement of the C1 family was found in the checked sources; that is not a
priority claim.

## One-command reproduction

Requires Python 3.10 or newer; no third-party packages.

```bash
python3 run_experiment.py
```

This regenerates the certificates, runs the standalone verifier (a separate
process with its own graph builder, BFS distances, quotient, tridiagonal
matrices, and exact rational ranks), and runs the tamper tests.

Individual commands:

```bash
python3 src/search.py                         # regenerate data/
python3 src/verify.py                         # verify all certificates
python3 -m unittest discover -s tests -v      # altered/missing certificate tests
```

## The construction

For every even `j ≥ 0`, let

```
U_0 = 32,  M_0 = 8,
U_{k+1} = 33 U_k + 136 M_k,
M_{k+1} =  8 U_k +  33 M_k.
```

Put

```
t = (U_j + 19)/17,
q = (5t − 3 ± M_j)/2,          (either sign)
a6 = (q + 2t + 4)/4,
α = (1, 1, t, q, t, t+1, a6, t+1),
θ = (3q + 14t + 8)/2.
```

The seed is `j=0`, `q=2`:

```
α = (1,1,3,2,3,4,3,4),   n = 21,   θ = 28.
```

The second requested example is `j=0`, `q=10`:

```
α = (1,1,3,10,3,4,5,4),  n = 31,   θ = 40.
```

`θ` varies with the family parameter: along either branch it is strictly
increasing and unbounded.  The first terms are:

| `j` | branch | `t` | `q` | `n` | `θ` |
|---:|---|---:|---:|---:|---:|
| 0 | minus | 3 | 2 | 21 | 28 |
| 0 | plus | 3 | 10 | 31 | 40 |
| 2 | minus | 8323 | 3650 | 42021 | 63740 |
| 2 | plus | 8323 | 37962 | 84911 | 115208 |

The proof is in [PROOF.md](PROOF.md).

## What is verified

For the two literal examples, `src/verify.py`:

* builds `C(α)` from the paper's graph recurrence;
* computes the distance matrix by BFS;
* forms `D^Q = diag(Tr) + D`;
* prints the actual local exceptional set `T^Q`;
* checks `θ ∉ T^Q`;
* computes the exact nullity of `D^Q − θI` over `Q`;
* checks three explicit rational null vectors entry by entry;
* cross-checks the quotient matrix and the tridiagonal congruence.

Observed:

```
seed: n=21, theta=28, T^Q={21,24,25,27,29,33}, nullity=3
n=31: n=31, theta=40, T^Q={31,36,39,45,49,51}, nullity=3
```

For further terms, the verifier checks both roots for every even
`j = 0, 2, ..., 100` (102 cases): `θ ∉ T^Q`, cuts `(1,5)`, profile `(1,4,3)`,
three zero block determinants, `nullity(Q−θI)=nullity(T)=3`, `∇=7`, and
strictly increasing vertex counts.  The largest quotient/tridiagonal instance
is `j=100`, plus root, with a 184-digit vertex count; the largest literal
instance is `n=31`.  The next literal term `j=2` has `n=42021` (minus) or
`84911` (plus), too large for dense exact rank here, so it is quotient-only.
These limits are stated, not hidden.

## Files

| Path | Purpose |
|---|---|
| `CLAIM.md` | exact claim, definitions, status fields, credit |
| `PROOF.md` | self-contained proof: integrality, cuts, singularity, `T^Q`, multiplicity, infinitude |
| `PRIOR-ART.md` | four overlap categories, closest sources, search cutoff |
| `src/search.py` | generator for `data/family.csv`, `data/seed.json`, `data/n31.json`, `data/summary.json` |
| `src/verify.py` | standalone verifier (does not import the generator) |
| `data/family.csv` | readable certificates for `j=0..20`, both roots (22 rows) |
| `data/seed.json`, `data/n31.json` | literal graph/distance/nullspace certificates |
| `data/summary.json` | largest checked instances and method limits |
| `tests/test_verifier.py` | altered theta, missing row, altered null vector tests |
| `DEPENDENCIES.md` | Python version and dependency policy |
| `requirements.txt` | intentionally empty (standard library only) |

## Prior art at a glance

* Mandal–Manna, arXiv:2610.08599v1: defines `T^Q`, gives the quotient and
  local decomposition, and records a single graph `C(1,3,1,2)` with a
  non-local multiplicity-two eigenvalue.  Conjecture 5.5 asks for
  `mult ≤ ∇`.
* The trureturing project records a Lean-checked refutation of Conjecture 5.5
  using `C(1,...,1)` (eight singleton blocks), multiplicity two, `∇=1`.  Its
  parameterized matrix identities hold for all `R`, but the native graph
  identification is certified only at `R=2`; its own limits leave the
  infinite native family open.
* Gao (2026) gives the exact C-graph Dilworth formula, an infinite C-graph
  family `C(k,1,...,1)` with non-local multiplicity two, and a general
  cograph family with multiplicity at least `4s−1`.  It does not give an
  infinite C-graph family with non-local multiplicity exactly three.

C1 is distinct from these: it asks for exact three, in an eight-block C-graph,
with the `(1,4,3)` profile, and supplies a Pell-parameterized proof.  The
closest prior results are weaker/overlapping, not an identification of C1.

## Credit

**Experiment and candidate claim:** Nilesh Gosavi.

The construction was recovered from the prior C-graph experiment and
independently re-derived and checked here.  AI assistance (large-language-model
coding, exact symbolic checks, literature search, and drafting) was used under
human direction.  The human author is responsible for the mathematical claims.
The release records public disclosure, not first discovery.

## References

* S. Mandal and P. Manna, *The Distance Laplacian and Distance Signless
  Laplacian Spectra of C-Graphs*, arXiv:2610.08599v1 (2026),
  <https://arxiv.org/abs/2610.08599>.
* P. Manna, S. Mandal and F. C. Tura, *The Spectral Theory of Cographs: A
  Survey, Organized by Graph Matrix*, arXiv:2611.06981v1 (2026),
  <https://arxiv.org/abs/2611.06981>.
* H. Gao, *A Spectral Dichotomy for Dilworth Multiplicity Bounds of the
  Signless Laplacian and Distance Signless Laplacian on C-Graphs and
  Cographs*, Zenodo, DOI 10.5281/zenodo.24566433 (v5.0.0, 2026).
* trureturing, *Refutation of Mandal–Manna Conjecture 5.5*, commit
  `0856874b40e8fee091567ae3ed513c2a7429331d`,
  <http://www.trureturing.org/research/mandal-manna-dq-dilworth/>.
