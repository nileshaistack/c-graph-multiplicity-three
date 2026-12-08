# Novelty candidate: an infinite eight-block C-graph family with a non-local distance signless Laplacian eigenvalue of multiplicity three.

## Candidate claim C1

> **C1.** There are infinitely many pairwise non-isomorphic connected eight-block
> C-graphs `G` in the stated `(1,4,3)` profile for which `D^Q(G)` has an
> eigenvalue `θ` outside the local exceptional set `T^Q(G)`, with algebraic
> multiplicity exactly three.

## Conventions

These are the conventions of Mandal–Manna, *The Distance Laplacian and Distance
Signless Laplacian Spectra of C-Graphs*, arXiv:2610.08599v1 (2026).

### C-graphs

For positive integers `α = (α_1, ..., α_m)` with `m` even,

```
C(α_1) = complement(K_{α_1}),
C(α_1, ..., α_i) = complement( C(α_1, ..., α_{i-1}) ∪ K_{α_i} )   (i ≥ 2).
```

The blocks `B_i` have sizes `α_i`; `n = α_1 + ... + α_m`. The graph is
connected for `m = 8`.

### `D^Q`, transmissions, `T^Q`

Let `D` be the distance matrix, `Tr(v)` the transmission (row sum of `D`), and
`Tr(G) = diag(Tr(v))`. Then

```
D^Q(G) = Tr(G) + D(G).
```

With the paper's *one-based* block index,

```
T^Q(G) = { Tr_i - 1 : i odd,  α_i ≥ 2 }
       ∪ { Tr_i - 2 : i even, α_i ≥ 2 }.
```

`T^Q(G)` is a set. An eigenvalue `θ` is **non-local** if `θ ∉ T^Q(G)`.
The implementation uses zero-based blocks: `i` even corresponds to one-based
odd, so the shifts are `Tr_i - 1` for even `i` and `Tr_i - 2` for odd `i`.

### The `(1,4,3)` profile

For the eight-block family, form the `8 × 8` tridiagonal matrix `T(θ)` that is
congruent to the quotient matrix `Q_{D^Q} - θ I` (defined in
[PROOF.md](PROOF.md)). A **cut** is a zero off-diagonal entry of `T(θ)`.

The **`(1,4,3)` profile** means:

* there are exactly two cuts, after rows 1 and 5 (zero-based);
* the resulting irreducible tridiagonal blocks have sizes `1`, `4`, `3`;
* all three blocks are singular.

This is a profile of `T(θ)`, not a profile of the creation sequence `α`.

## The construction

For every even `j ≥ 0`, define integers `U_j, M_j` by

```
U_0 = 32,  M_0 = 8,
U_{k+1} = 33 U_k + 136 M_k,
M_{k+1} =  8 U_k +  33 M_k.
```

Equivalently, for even `j`, use the two-step form

```
U_{j+2} = 2177 U_j + 8976 M_j,
M_{j+2} =  528 U_j + 2177 M_j.
```

Put

```
t = (U_j + 19)/17,
q = (5t - 3 ± M_j)/2        (either sign),
a6 = (q + 2t + 4)/4,
α = (1, 1, t, q, t, t+1, a6, t+1),
θ = (3q + 14t + 8)/2.
```

`j = 0` gives `t = 3`, `M_0 = 8`, and the two roots `q = 2` and `q = 10`:

| `q` | `α` | `n` | `θ` |
|---:|---|---:|---:|
| 2 | `(1,1,3,2,3,4,3,4)` | 21 | 28 |
| 10 | `(1,1,3,10,3,4,5,4)` | 31 | 40 |

## Does `θ` vary?

**Yes.** `θ` is not a constant. Along either root branch,

```
θ = (43t + 7 ± 3M_j)/4
```

is strictly increasing in `j` and unbounded. The two branches give different
values at every `j ≥ 0` (`θ_+ - θ_- = 3M_j/2 > 0`).

## Status fields

**Mathematical status: proved in this repository.**

The proof is in [PROOF.md](PROOF.md). It proves integrality and positivity,
the exact cuts and `(1,4,3)` profile, `θ ∉ T^Q`, exact multiplicity three,
and strict increase of the vertex counts. The finite certificates are checked
by `src/verify.py`; the two literal examples are rebuilt from the paper's
creation recurrence and its shortest-path distance matrix.

**Literature status: priority unknown.**

Close prior results exist and are recorded in [PRIOR-ART.md](PRIOR-ART.md):
a single-graph multiplicity-two example in Mandal–Manna, an independent
single-graph refutation of their Conjecture 5.5, and an infinite *multiplicity-
two* C-graph family in Gao (2026). No exact prior statement of an infinite
eight-block C-graph family with non-local multiplicity exactly three and this
profile was found in the checked sources. This is **not** a claim of first
discovery: priority remains unknown, and the release records public disclosure
only.

## What is not claimed

* C1 is **not** a counterexample to Mandal–Manna Conjecture 5.5. That
  conjecture is already refuted by prior work. The present family has
  Dilworth number `∇ = 7` (by Gao's exact formula), while the multiplicity is
  three; it does not violate `mult ≤ ∇`.
* The proposed `floor(m/3)+1` upper bound is a separate claim. C1 attains
  multiplicity three at `m = 8`, but does not prove the general bound.
* The full profile classification is a separate claim; C1 proves one profile.
* The tridiagonal congruence is a method, not a conclusion of C1.
* No priority, novelty, or “sharp upper bound” claim is made from the absence
  of a match in a finite literature search.

## Credit and AI assistance

**Experiment and candidate claim:** Nilesh Gosavi.

The construction was recovered from the prior C-graph experiment and
independently re-derived and checked in this repository. AI assistance
(large-language-model coding, exact symbolic checks, literature search, and
drafting) was used under human direction. The human author is responsible for
the mathematical claims. The included generator, verifier, and proof are the
record; the release does not establish first discovery.

## Disclosure record

This file is linked from the dated GitHub release
**“C-graph multiplicity-three claim record v0.1”**. The release is a public
disclosure record, not evidence of priority.
