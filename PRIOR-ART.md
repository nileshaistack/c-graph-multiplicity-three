# Prior art

**Search cutoff:** 2026-12-08 (UTC).  **Priority status:** unknown for the
exact C1 statement.

This file distinguishes four possible overlaps:

| | Overlap | Found? | Closest source |
|---|---|---|---|
| (a) | a single graph with non-local multiplicity three | no exact match | Mandal–Manna Example 5.4 (multiplicity two); trureturing (multiplicity two); Gao Theorem 5.9 gives general cographs with at least `4s−1`, not exact and not C-graphs |
| (b) | an infinite family with non-local multiplicity at least two | **yes** | Gao Theorem 3.1: infinite C-graph family with multiplicity two; trureturing has infinite matrix identities, native graph only at `R=2` |
| (c) | an infinite family with non-local multiplicity **exactly three** | no exact C-graph match | Gao Theorem 5.9 gives general cographs with multiplicity at least `4s−1` (at least three at `s=1`), not exact and not C-graphs |
| (d) | an existing theorem that implies the specific C1 family | no | Gao's exact Dilworth formula and C-graph bound constrain but do not imply C1 |

The closest sources are discussed below.  The absence of an exact match in
these sources is **not** a priority claim.

---

## 1. Mandal–Manna: the source paper

**Source.** S. Mandal and P. Manna, *The Distance Laplacian and Distance
Signless Laplacian Spectra of C-Graphs*, arXiv:2610.08599v1, submitted
2026-10-06.  <https://arxiv.org/abs/2610.08599>

**What it establishes.**

* The C-graph recurrence and creation sequence (Section 1).
* The local eigenvalues and the local set `T^Q` (Theorem 4.4 and Section 5):
  `T^Q(G) = {Tr_i−1 : i odd, α_i≥2} ∪ {Tr_i−2 : i even, α_i≥2}`.
* The quotient matrix `Q_{D^Q}` and the exact characteristic-polynomial
  reduction (Theorem 4.3).
* Example 5.4: `G=C(1,3,1,2)`, `θ=8`, `8∉T^Q(G)`, `mult=2`, `∇(G)=2`.
  This is a single graph, not a family.
* Conjecture 5.5 (p. 11): every non-local eigenvalue of `D^Q(G)` satisfies
  `mult ≤ ∇(G)`.

**Overlap.**  Defines the exact operator and local set used in C1.  Supplies
one graph with a non-local repeated eigenvalue, but multiplicity two, not
three, and no infinite family.  It does not imply C1.

**Note.** The paper says the `D^Q` quotient “does not telescope into a
tridiagonal or otherwise directly-invertible structure.”  The tridiagonal
congruence used in C1 is a proof device for the family, not a claim that the
paper's statement is wrong.  It is treated as a separate method claim, not as
a conclusion of C1.

---

## 2. The cograph survey

**Source.** P. Manna, S. Mandal and F. C. Tura, *The Spectral Theory of
Cographs: A Survey, Organized by Graph Matrix*, arXiv:2611.06981v1,
submitted 2026-11-04.  <https://arxiv.org/abs/2611.06981>

**What it establishes.**  Restates Conjecture 5.5 as Conjecture 10.10 and
lists it as an open problem (Open Problem 14.6).  It records Example 5.4
(`C(1,3,1,2)`, multiplicity two) and the quotient structure.  It does not
give an infinite C-graph family with multiplicity three.

**Overlap.**  Same definitions and the single example; no overlap with the
family.

---

## 3. trureturing: the independent Lean refutation

**Source.** trureturing, *Refutation of Mandal–Manna Conjecture 5.5*,
dossier <http://www.trureturing.org/research/mandal-manna-dq-dilworth/>;
proof at commit `0856874b40e8fee091567ae3ed513c2a7429331d`,
`Blueprint/D5/S3/Combinatorics/SpectralGraph/MandalMannaDQDilworthRefutation.md`;
release `b81acbe794c8...`.  Accessed 2026-12-08.

**What it establishes.**

* A Lean-checked refutation of Conjecture 5.5 using the eight-vertex graph
  `C(1,1,1,1,1,1,1,1)`, `θ=8`, `mult≥2`, `∇=1`.  This is a single graph.
* Parameterized shifted-matrix kernel identities and independence for every
  `R≥1`; the native recurrence identification is formalized only at `R=2`
  (source parameter `r=1`).
* An exact checker for the first twelve source-family members, nullity two
  in each.
* Its own stated limits: “Uniform extension beyond this tested range is
  open”; “A full Lean formalization of recurrence-defined native graphs for
  all `r≥1` and exact multiplicity two uniformly is not supplied”; “infinite
  native family open.”

**Overlap.**

* (a) single graph with non-local multiplicity two — not three.
* (b) infinite **matrix** identities, not an infinite **native graph**
  family; the source itself leaves the native extension open.
* (c)/(d) none.

This is the closest *refutation* of the source conjecture, but it does not
produce the C1 family and does not imply it.

---

## 4. Gao: the spectral dichotomy and infinite multiplicity-two family

**Source.** H. Gao, *A Spectral Dichotomy for Dilworth Multiplicity Bounds of
the Signless Laplacian and Distance Signless Laplacian on C-Graphs and
Cographs*, Zenodo, DOI `10.5281/zenodo.24566433`, v5.0.0, 2026-11-27.
<https://doi.org/10.5281/zenodo.24566433>

**What it establishes.**

* **Theorem 2.1 (p. 6):** for a connected C-graph with even `m`,
  `∇(G) = 1 + |{j ≥ 3 : α_j ≥ 2}|`.  For the C1 family this gives `∇=7`.
* **Theorem 3.1 (p. 6):** the infinite C-graph family
  `G_k = C(k,1,...,1)` (`n = 3k+5`, `k≥1`) has `∇=1` and
  `mult_{D^Q(G_k)}(4k+4) = 2`.  This is an infinite native C-graph family with
  non-local multiplicity **two**, and it refutes Conjecture 5.5.
* **Theorem 4.5 (p. 12):** every connected C-graph satisfies
  `mult_{D^Q(G)}(θ) ≤ ∇(G)+1` for `θ∉T^Q(G)`.  This is a repaired upper
  bound, not an existence theorem.
* **Theorem 5.9 (p. 20):** a general connected-cograph family
  `F_s = K_1 ∨ (s·B)` with `∇(F_s)=3s` and
  `mult_{Q(F_s)}(41) ≥ 4s−1`, `mult_{D^Q(F_s)}(θ_s) ≥ 4s−1`.  At `s=1` this
  is at least three, but it is a general cograph, not a C-graph, and the
  statement is “at least,” not “exactly.”

**Overlap.**

* (b) **yes**: Theorem 3.1 is an infinite C-graph family with non-local
  multiplicity at least two (indeed exactly two).  This is the closest prior
  family and it is prior to C1.
* (c) **partial/weaker**: Theorem 5.9 gives an infinite general-cograph
  family with multiplicity at least `4s−1`, but not exact three, not
  C-graphs, and not the eight-block profile.  It does not establish C1.
* (d) **no**: Theorem 2.1 gives `∇=7` for C1, and Theorem 4.5 gives
  `mult ≤ 8`; neither implies the existence or exactness of the family.
* **Important:** because `∇=7`, C1 is **not** a counterexample to Conjecture
  5.5.  The conjecture is already refuted by the multiplicity-two families
  above; C1 is a different, exact-multiplicity-three phenomenon.

---

## 5. Other checked sources

* S. Liu, X. Xue et al., *On the multiplicity of distance signless Laplacian
  eigenvalues of graphs*, Linear and Multilinear Algebra **68** (2020),
  2276–2288, DOI `10.1080/03081087.2019.1578726`.  Characterizes graphs with
  a distance signless Laplacian eigenvalue of multiplicity at least `n−2`;
  not a C-graph family and not multiplicity three.  No overlap with C1.
* arXiv API queries for `"distance signless Laplacian"` plus `multiplicity`,
  `"C-graph"`, and `"Dilworth number"` (cutoff 2026-12-08) returned the
  Mandal–Manna paper, the survey, and unrelated spectral-radius/factor
  papers; no infinite multiplicity-three C-graph construction.
* OpenAlex search returned the Gao paper and the source paper as the
  relevant 2026 items.  Earlier distance-signless papers concern bounds,
  spectra of specific graph families, or multiplicities `n−2`, not this
  family.

---

## 6. Inaccessible sources and search limits

* **MathSciNet / zbMATH:** no subscription/access in this environment; not
  searched.
* **Semantic Scholar API:** returned HTTP 429 during the search.
* **Google Scholar / citation chaining:** not used exhaustively; the search
  was title/abstract/API based, not a full forward-citation closure.
* **Older full texts:** several pre-2020 distance-signless papers were not
  read in full; their abstracts/titles do not indicate a C-graph
  multiplicity-three family, but this is a bounded screen.
* **Cutoff:** 2026-12-08 UTC.  Later work is not covered.

Consequently the literature status is **priority unknown**, not “new” or
“first.”

---

## 7. Separate claims that are not promoted to C1

1. **`floor(m/3)+1` upper bound.**  C1 attains multiplicity three at `m=8`;
   it does not prove a general upper bound.  The bound is a separate
   candidate and is not a conclusion of C1.
2. **Full profile classification.**  C1 proves the `(1,4,3)` profile for this
   family.  It does not classify all `(1,4,3)` witnesses or all profiles.
3. **Tridiagonal method.**  The congruence `T = B(Q−θI)D^{-1}B^T` is the
   proof device used here.  It is not claimed as a new theorem or as a
   replacement for the source's quotient theory.  It is a separate method
   claim.

## 8. Bottom line

The strongest prior statements found are:

* an infinite C-graph family with non-local multiplicity **two** (Gao,
  Theorem 3.1);
* a single graph with non-local multiplicity **two** (Mandal–Manna Example
  5.4; trureturing's `C(1^8)`);
* an infinite general-cograph family with multiplicity **at least**
  `4s−1` (Gao, Theorem 5.9), not exact and not C-graphs.

C1 is stronger in a different direction: exact three, eight-block C-graphs,
the `(1,4,3)` profile, an explicit Pell family, and a proof of the full
eigenspace dimension.  No source found establishes that exact statement.
Priority remains unknown.
