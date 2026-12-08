# Proof of C1

This file proves the candidate claim recorded in [CLAIM.md](CLAIM.md).  The
statement is about the conventions of Mandal–Manna, arXiv:2610.08599v1.  All
arithmetic below is exact.

## 1. Notation

The graph is

```
G = C(α_1, ..., α_8),        α_i positive integers,
```

with the creation recurrence

```
C(α_1) = complement(K_{α_1}),
C(α_1, ..., α_i) = complement( C(α_1, ..., α_{i-1}) ∪ K_{α_i} ).
```

Use zero-based blocks `B_0, ..., B_7`; block `B_i` has `α_i` vertices.  For
`m = 8`, block `i` is a clique when `i` is even and an independent set when
`i` is odd.  For `i < j`, every vertex of `B_i` is adjacent to every vertex of
`B_j` exactly when `j` is even; otherwise there are no edges between the two
blocks.  This is the parity rule of Mandal–Manna, with the index shifted by
one.

Let

```
δ_i   = 1 if i even, 2 if i odd,          (within-block distance)
f_i   = 1 if i odd,  2 if i even,  i ≥ 1  (distance from an earlier block)
Tr_i  = (α_i−1)δ_i + Σ_{j≠i} α_j f_{max(i,j)}.
```

`Tr_i` is the transmission of every vertex of `B_i`.  The quotient matrix of
`D^Q` on block-constant vectors is

```
Q_{ii} = Tr_i + (α_i−1)δ_i,
Q_{ij} = α_j f_{max(i,j)}          (i ≠ j).
```

For `i = 1, ..., 7` put

```
c_i = Tr_i + (α_i−1)δ_i − α_i f_i,
h_i = (θ − c_i)/α_i.
```

The tridiagonal matrix used below is

```
T_{ii} = d_i,          T_{i−1,i} = T_{i,i−1} = h_i,
d_0 = (Tr_0 + (α_0−1)δ_0 − θ)/α_0 − f_1 − h_1,
d_i = f_i − f_{i+1} − h_i − h_{i+1}          (1 ≤ i ≤ 6),
d_7 = f_7 − h_7.
```

A **cut** is an index `i ∈ {1,...,7}` with `h_i = 0`; it is a zero
off-diagonal of `T`.

The local set is, in the paper's one-based notation,

```
T^Q(G) = { Tr_i − 1 : i odd,  α_i ≥ 2 }
       ∪ { Tr_i − 2 : i even, α_i ≥ 2 }.
```

In zero-based code this is `Tr_i − 1` for even `i` and `Tr_i − 2` for odd
`i`, restricted to `α_i ≥ 2`.

---

## 2. The Pell parameters

For every even `j ≥ 0`, let `U_j, M_j` be defined by

```
U_0 = 32,  M_0 = 8,
U_{k+1} = 33 U_k + 136 M_k,
M_{k+1} =  8 U_k +  33 M_k.
```

Equivalently, stepping by two,

```
U_{j+2} = 2177 U_j + 8976 M_j,
M_{j+2} =  528 U_j + 2177 M_j.
```

### Lemma 2.1 (Pell norm)

`U_j² − 17 M_j² = −64` for every `j ≥ 0`.

Proof.  The one-step matrix has determinant `33² − 8·136 = 1089 − 1088 = 1`,
so it preserves the quadratic form.  The initial value is
`32² − 17·8² = 1024 − 1088 = −64`.  ∎

### Lemma 2.2 (Integrality and positivity)

For every even `j ≥ 0`, with

```
t = (U_j + 19)/17,
q = (5t − 3 ± M_j)/2,
a_6 = (q + 2t + 4)/4,
θ = (3q + 14t + 8)/2,
```

the numbers `t, q, a_6, θ` are positive integers, `t ≥ 3`, and

```
17t² − 38t + 25 = M_j².
```

Proof.

* The one-step matrix is the identity modulo `8`.  Hence
  `(U_j, M_j) ≡ (32, 8) ≡ (0, 0) (mod 8)` for every `j`; in particular `M_j`
  is divisible by `8`.
* Modulo `17`, the one-step matrix is `[[−1,0],[8,−1]]`, so
  `U_{j+1} ≡ −U_j (mod 17)`.  Since `U_0 = 32 ≡ 15 (mod 17)`, every even `j`
  has `U_j ≡ 15 (mod 17)`.  Thus `t` is an integer, and `t ≡ 3 (mod 8)`.
* From Lemma 2.1 and `U_j = 17t − 19`,
  `(17t−19)² − 17M_j² = −64`, which rearranges to
  `17t² − 38t + 25 = M_j²`.
* `t ≥ 3` because `U_j ≥ 32`.
* The quadratic in `q` has sum `5t−3 > 0` and product
  `2(t+2)(t−1) > 0`, so both roots are positive.  Since `t` is odd and `M_j`
  is even, `q` is an integer.  More precisely `q ≡ 2 (mod 4)`.
* Therefore `q + 2t + 4 ≡ 2 + 6 + 4 ≡ 0 (mod 4)`, so `a_6` is an integer,
  and `a_6 > 0`.
* `3q + 14t + 8 ≡ 6 + 42 + 8 ≡ 0 (mod 4)`, so `θ` is an integer.
  ∎

The creation sequence is

```
α = (1, 1, t, q, t, t+1, a_6, t+1).
```

All entries are positive.  Its vertex count is

```
n = 4t + q + a_6 + 4 = (61t + 25 ± 5M_j)/8.        (2.1)
```

The graph is connected: block 1 (zero-based) is joined to block 0, block 3
to all earlier blocks, block 5 to all earlier, and block 7 to all earlier;
blocks 2, 4 and 6 are attached to the following even block.  This is the
standard connectedness of an even-length `C`-graph.

---

## 3. Cuts and the `(1,4,3)` profile

Substitute `α` into the definitions of `c_i` and `h_i`.  Direct expansion
gives

```
c_1 = Tr_1 − 1 = θ,          c_5 = Tr_5 + 2t − (t+1) = θ,
```

so `h_1 = h_5 = 0`.  The remaining `h` entries are

```
h_2 =  2(t−1)/t,
h_3 = −(2q − t − 2)/q,
h_4 = −(q − 2t + 2)/t,
h_6 = −2(q+2)/(q+2t+4),
h_7 =  (q+2t+4)/(4(t+1)).
```

### Lemma 3.1 (Exactly two cuts)

For `t ≥ 3` and either positive root `q`, none of
`h_2, h_3, h_4, h_6, h_7` is zero.  Hence the only cuts are `1` and `5`,
and `T` splits into irreducible blocks

```
rows 0,   rows 1..4,   rows 5..7,
```

of sizes `1, 4, 3`.

Proof.  The zero conditions are:

* `h_2 = 0` forces `t = 1`, excluded.
* `h_3 = 0` forces `q = (t+2)/2`.  Substituting into
  `17t² − 38t + 25 = M²` gives `−t(t+2)/4 = 0`, impossible for `t ≥ 3`.
  (Equivalently, the conic value is `−t(t+2)/4`.)
* `h_4 = 0` forces `q = 2t−2`.  Substitution gives
  `−2(t−1)(2t−3) = 0`, impossible for `t ≥ 3`.
* `h_6 = 0` forces `q = −2`, impossible.
* `h_7 = 0` forces `q + 2t + 4 = 0`, impossible.

The off-diagonals of the three displayed blocks are exactly the nonzero
`h_2, h_3, h_4` and `h_6, h_7`, so each block is irreducible.  ∎

This is the `(1,4,3)` profile of `T(θ)`.

---

## 4. All three blocks are singular

The first block is `1 × 1` with entry `d_0`.  Since `Tr_0 = θ + 1`,
`α_0 = 1`, `f_1 = 1` and `h_1 = 0`,

```
d_0 = (θ+1 − θ) − 1 − 0 = 0.
```

The internal `4 × 4` block has diagonal `d_1, d_2, d_3, d_4` and
off-diagonals `h_2, h_3, h_4`.  A direct expansion of its continuant gives

```
det_internal = −2 (q² − (5t−3)q + 2(t+2)(t−1)) / (q t) = 0,
```

because the numerator is the defining quadratic of `q`.

For the last `3 × 3` block, the entries are

```
h_6 = −2(q+2)/(q+2t+4),
h_7 =  (q+2t+4)/(4(t+1)),
d_5 =  (q−2t)/(q+2t+4),
d_7 = −(q−2t)/(4(t+1)),
d_6 =  1 − h_6 − h_7.
```

Substituting these into

```
det [[d_5,h_6,0],[h_6,d_6,h_7],[0,h_7,d_7]]
= d_5 d_6 d_7 − d_5 h_7² − d_7 h_6²
```

and clearing the nonzero denominator
`16(t+1)²(q+2t+4)²` gives `0` identically.  Hence the last block is
singular.

An irreducible tridiagonal matrix with a zero determinant has nullity exactly
one: its adjugate has a nonzero minor of size `size−1` (the product of the
nonzero off-diagonals), so its rank is `size−1`.  Therefore

```
nullity T = 1 + 1 + 1 = 3.        (4.1)
```

---

## 5. `θ` is outside `T^Q`

The blocks with `α_i ≥ 2` are `i = 2, ..., 7` (blocks 0 and 1 have size
one).  Direct subtraction gives

| `i` | `θ − (local value)` |
|---:|---|
| 2 | `t − 2` |
| 3 | `−q + t + 2` |
| 4 | `−q + t − 2` |
| 5 | `t + 1` |
| 6 | `−(3q + 2t + 8)/4` |
| 7 | `(q + 6t + 8)/4` |

Each is nonzero for `t ≥ 3` and `q > 0`:

* `t−2 > 0`.
* `−q+t+2 = 0` would give `q = t+2`; substituting into the conic gives
  `−(t+2)(2t−3) ≠ 0`.
* `−q+t−2 = 0` would give `q = t−2`; substituting gives
  `−2t² + 11t − 6`, whose discriminant is `73`, not a square; it has no
  integer root (its real roots are between `0` and `1` and between `4` and
  `5`).
* `t+1 > 0`.
* `−(3q+2t+8)/4 < 0` and `(q+6t+8)/4 > 0`.

Hence `θ ∉ T^Q(G)`.  ∎

---

## 6. Multiplicity exactly three

### 6.1 The block decomposition

For each block `i`, let `U_i` be the subspace of vectors supported on `B_i`
with coordinate sum zero, and let `W` be the space of vectors constant on
each block.  Then

```
R^n = (⊕_i U_i) ⊕ W,        dim U_i = α_i − 1,   dim W = 8.
```

A vertex in `B_i` has transmission `Tr_i`; two vertices in `B_i` are at
distance `δ_i`.  The usual twin-vector calculation gives, for `u ∈ U_i`,

```
D^Q u = (Tr_i − δ_i) u.
```

These `Tr_i − δ_i` are exactly the local values collected in `T^Q` (for
blocks with `α_i ≥ 2`; for `α_i = 1`, `U_i = 0`).  Since `θ ∉ T^Q`, a
`θ`-eigenvector of `D^Q` has no `U_i` component.  Therefore

```
mult_{D^Q}(θ) = nullity(Q − θI),        (6.1)
```

where `Q` is the quotient matrix on `W`.

The matrix `Q` is similar to the symmetric matrix

```
W_sym = D^{1/2} Q D^{-1/2},        D = diag(α_0, ..., α_7),
```

so `Q` is diagonalizable over `R` and its nullity is its algebraic
multiplicity.  (Equivalently, `D^Q` is itself real symmetric, so geometric
and algebraic multiplicity agree; (6.1) identifies the quotient part.)

### 6.2 The tridiagonal congruence

Let `B` be the `8 × 8` unit upper bidiagonal matrix

```
B_{ii} = 1,    B_{i,i+1} = −1.
```

A direct multiplication gives

```
T = B (Q − θI) D^{-1} B^T.
```

Equivalently, with `P = B D^{-1/2}` and `W_sym = D^{1/2} Q D^{-1/2}`,

```
T = P (W_sym − θI) P^T.
```

`B` and `D` are invertible, so `T` has the same rank and nullity as
`Q − θI`.  Expanding the two bidiagonal multiplications gives exactly the
tridiagonal entries `d_i` and `h_i` of §1; this also shows `T` is symmetric
tridiagonal.  The cuts at `1` and `5` split `T` into the three irreducible
blocks of §3.

By §4, all three blocks are singular, so by (4.1)

```
nullity(Q − θI) = nullity(T) = 3.
```

By (6.1),

```
mult_{D^Q}(θ) = 3.
```

### 6.3 The three modes, and why no fourth

The null vector of each diagonal block, extended by zero to the other two
blocks, is a null vector of `T`.  The three have disjoint supports, so they
are independent.  Applying the invertible map `D^{-1}B^T` gives three
independent null vectors of `Q − θI`; lifting a block-constant vector to all
vertices of its block gives three independent `θ`-eigenvectors of `D^Q`.
These are the three modes.  In `T` their supports are rows `0`, rows `1..4`
and rows `5..7`; after the invertible change of basis `D^{-1}B^T` the lifted
`Q`-eigenvectors can spread to adjacent blocks.  The exact rational vectors
for the two literal examples are recorded in the JSON certificates, and the
verifier checks them entry by entry.

A fourth independent mode would give `nullity(T) ≥ 4`, contradicting (4.1).
Hence the eigenspace has dimension exactly three, and the algebraic
multiplicity is exactly three.  ∎

The two literal examples are recorded with explicit rational null vectors in
`data/seed.json` and `data/n31.json`; `src/verify.py` checks each recorded
vector entry by entry against `(D^Q − θI)v = 0` and checks that the three are
independent.

---

## 7. Infinitely many pairwise non-isomorphic graphs

There are infinitely many even `j`.  For each even `j`, both roots `q` are
positive integers by Lemma 2.2, so the construction gives at least one graph;
taking both roots gives two.

### Lemma 7.1 (Vertex counts are strictly increasing)

Write `t_j = (U_j+19)/17` and `M_j` as above.  For even `j`:

1. `t_j` is strictly increasing.
2. `n_±(t) = (61t + 25 ± 5M)/8` is strictly increasing in `t` for `t ≥ 3`.
3. `n_-(t_{j+2}) > n_+(t_j)`.

Proof.

1. `U_{j+2} = 2177U_j + 8976M_j > U_j`, so `t_{j+2} > t_j`.
2. Let `M(t) = sqrt(17t²−38t+25)`.  For `t ≥ 3`, `M < √17 t < 5t`, and
   `M' = (17t−19)/M` satisfies `M' < √17 < 5` because
   `(17t−19)² − 17M² = −64 < 0` (equivalently, the difference is `−64`).
   Hence
   ```
   d/dt n_± = (61 ± 5M')/8 > (61 − 25)/8 > 0.
   ```
3. From `U_{j+2} = 2177U_j + 8976M_j > 2177U_j`,
   ```
   t_{j+2} > 2177t_j − 2434 > 100 t_j
   ```
   for `t_j ≥ 3` (the last inequality is `2077t_j > 2434`).  Also
   `n_-(t) > 5t` (using `M < √17 t < 21t/5`) and `n_+(t) < 12t` (using
   `M < 5t`: `n_+ < (61+25)t/8 + 25/8 < 12t` for `t ≥ 3`).  Therefore
   ```
   n_-(t_{j+2}) > 5 t_{j+2} > 500 t_j > 12 t_j > n_+(t_j).
   ```
   ∎

Consequently the vertex counts of the graphs for
`j = 0, 2, 4, ...` and both roots are all distinct.  Graphs with different
vertex counts are non-isomorphic.  This proves the “pairwise non-isomorphic”
part of C1.  (The proof is stronger than needed: the `minus` branch alone is
an infinite pairwise non-isomorphic family.)

### Lemma 7.2 (`θ` varies)

Along either branch,

```
θ = (43t + 7 ± 3M)/4.
```

Its derivative is `(43 ± 3M')/4 > (43 − 15)/4 > 0`, so `θ` is strictly
increasing and unbounded.  The two branches differ by `3M/2 > 0`.  ∎

---

## 8. Verification record

### 8.1 Literal graph, shortest paths, `D^Q`

For the two requested examples

```
α = (1,1,3,2,3,4,3,4),   n = 21,   θ = 28,
α = (1,1,3,10,3,4,5,4),  n = 31,   θ = 40,
```

`src/verify.py`

1. builds `C(α)` from the creation recurrence;
2. computes all distances by BFS;
3. forms `D^Q = diag(Tr) + D`;
4. computes `T^Q` from the one-based block-parity definition;
5. computes `nullity(D^Q − θI)` exactly over `Q`;
6. computes a rational nullspace basis and checks each vector entry by entry;
7. independently computes the quotient `Q`, the tridiagonal `T`, and its
   three block determinants.

Observed:

```
seed: T^Q = {21,24,25,27,29,33},   θ = 28 ∉ T^Q,   nullity = 3
n=31: T^Q = {31,36,39,45,49,51},   θ = 40 ∉ T^Q,   nullity = 3
```

In both cases the literal nullity, the quotient nullity, and the tridiagonal
nullity agree.  The exact null vectors are in the JSON certificates.

### 8.2 Further terms

`src/verify.py` checks both roots for every even `j = 0, 2, ..., 100`
(102 cases).  For each case it checks:

* the recurrence and the Pell norm;
* integrality and positivity of `t, q, a_6, θ, α`;
* `θ ∉ T^Q`;
* exactly the cuts `(1,5)` and profile `(1,4,3)`;
* the first, internal and last block determinants are zero;
* `nullity(Q−θI) = nullity(T) = 3`;
* exact equality of the tridiagonal formula and the quotient congruence;
* `∇ = 7`;
* strictly increasing vertex counts and `θ`.

The largest quotient/tridiagonal instance is `j = 100`, `plus` root:

```
n = 1715679130182424417071425587420793985987900401822789600990764786163161462305601403115474121940861035604982997786262645875851532288670439211352046592922476334718078700709596694738182975
```

The largest literal instance is `j = 0`, `plus` root, `n = 31`.  The next
literal term `j = 2` has `n = 42,021` (minus root) or `84,911` (plus root);
its full `D^Q` is too large for dense exact rank in this environment, so it
is checked only by the quotient/tridiagonal method.  This is a stated limit
of the finite verification, not a gap in the proof.

The readable CSV `data/family.csv` contains `j = 0, ..., 20`, both roots
(22 rows).  `data/summary.json` records the largest checked instance and the
method limits.

### 8.3 What the finite checks do and do not establish

The finite checks are evidence against implementation error.  The universal
statements are proved in §§2–7, not inferred from the 102 cases.  In
particular, no claim is made that `AB`/`j`/`t` bounds are sharp, that the
`floor(m/3)+1` bound is true, or that the profile classification is complete.

---

## 9. Conclusion

For every even `j` and either root `q`:

* `α` is a positive integer creation sequence of a connected eight-block
  C-graph;
* `θ` is an integer outside `T^Q`;
* the `(1,4,3)` profile has three singular blocks;
* the eigenspace of `D^Q` at `θ` has dimension exactly three;
* the vertex counts are strictly increasing, hence the graphs are pairwise
  non-isomorphic.

This proves C1.
