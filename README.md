# Raickwade's weak edge-addition conjecture for property (P)

Armağan Aydoğan (with AI assistance: Claude, Anthropic), December 2026.

## The problem

A graph G on n vertices has **property (P)** if some real symmetric matrix A is nonsingular, has
off-diagonal nonzero pattern exactly E(G) (the diagonal is free), and has diag(A⁻¹) = 0.
Equivalently, every (n−1)×(n−1) principal submatrix of A is singular.

P. Raickwade, *Graph operations preserving property (P)*, arXiv:2612.24884 (Dec 2026):

* **Conjecture 2 (PR).** If G is not complete and has (P), then G+e has (P) for *every* non-edge e.
  This is **false**: see the Lean 4 counterexample at
  [samoluka/parter-counterexample](https://github.com/samoluka/parter-counterexample), and also
  [trureturing #44857](https://github.com/the-omega-institute/trureturing/issues/44857) and the
  Conjecture Lab preprint ([Addes4/conjecture-lab PR #13](https://github.com/Addes4/conjecture-lab/pull/13)).
* **Conjecture 3 (weak PR).** If G is not complete and has (P), then G+e has (P) for *some* non-edge e.
  As of 19 Dec 2026 we know of no proof or disproof. The Conjecture Lab preprint states explicitly that
  it does not settle it.

## Results

1. **Theorem A (matching deficiency at most 2).** Weak PR holds for every graph whose maximum matching
   misses at most two vertices.
2. **Theorem B (book factors).** Let B_k = K₂ ∨ kK₁ be the book with k pages (B₀ = K₂, B₁ = K₃).
   Every graph with a spanning subgraph whose components are books has (P), and so does every spanning
   supergraph of it. Hence weak PR holds for every graph that is at most one edge away from a book factor.
   This extends the theorem of Arunkumar–Jerisha (arXiv:2608.02107; perfect matching ⇒ (P)).
3. **Theorem C (computer-assisted).** Weak PR holds for **every graph on at most 11 vertices**.
   `verify.py` re-checks n ≤ 10 from scratch in about 10 minutes (networkx, mpmath, nauty).
   `verify11.py` re-checks n = 11 in about 7 minutes on 2 cores (adds gcc and python-flint):
   1 006 700 565 connected graphs, of which 413 305 have deficiency ≥ 3.

We checked the literature and GitHub on 19 Dec 2026 and did not find Theorems A–C elsewhere.
Related but different: arXiv:2608.10661 proves that joins and lexicographic products of (P)-graphs
with at least 3 vertices have (P); its sides must themselves have (P), so books are not covered. Please tell
us if we missed something.

## Proofs

Write X = A⁻¹. A witness A is **strong** if no nonzero symmetric Z, zero on the diagonal and on E(G),
makes AZA diagonal. Equivalently, the linear map H ↦ diag(XHX) is onto ℝⁿ, where H ranges over symmetric
matrices supported on the diagonal and E(G). (If y is orthogonal to the image, then Z = X diag(y) X is
such a matrix, and diag(y) = AZA.)

**Lemma 1 (supergraph lemma).** If G has a strong witness, then every spanning supergraph of G has a
strong witness.
*Proof.* Perturb A by a free diagonal, by the edge entries, and by ε times the new edges. The map
(parameters) ↦ diag(A⁻¹) has an onto derivative in the old parameters. By the implicit function theorem,
for every small ε ≠ 0 there is a solution near A. It is nonsingular, keeps every old edge nonzero, and
has entry ε ≠ 0 on each new edge. Strength is an open condition, so the new witness is strong. ∎

**Lemma 2.** The following are strong witnesses:
- a perfect-matching permutation matrix;
- (J−I)⁻¹ for K_r (r ≥ 2);
- direct sums of strong witnesses.

*Proof.* For a permutation P, PZP diagonal with zero diagonal forces Z = 0. K_r has no non-edges.
For direct sums, the off-diagonal block A₁Z₁₂A₂ = 0 forces Z₁₂ = 0. ∎

**Lemma 3 (books).** For k ≠ 2, the following matrix is a strong witness for B_k:
- each page vertex has diagonal entry 1 and both of its hub edges equal to 1;
- the hubs a, b have diagonal entries k, and A_ab = k − 2.

Its inverse is X = [[I − J, J/2], [J/2, [[0, −½], [−½, 0]]]], so diag X = 0, and det A = −4.
B₂ = K₄ − e contains 2K₂, so it is strong by Lemmas 1 and 2.
*Proof of strength.* Take D = diag(δ₁, …, δ_k, ε_a, ε_b) with XDX zero on the diagonal, and set
σ = Σδ. The hub rows give ε_a = ε_b = −σ. The page rows give δ_v = σ/2. Summing, σ(1 − k/2) = 0, so
D = 0 for k ≠ 2. ∎
(The witness is checked exactly in `checks/book_witness.py`.)

**Theorem B** follows from Lemmas 1–3.

**Theorem A.** Let G be non-complete with (P), and let M be a maximum matching. G has no isolated vertex:
a zero row would give X_uu = 1/A_uu ≠ 0.
- If M is perfect, then G+e has a K₂-factor for every non-edge e.
- If M misses exactly u and v, then uv is not an edge, and G+uv has a perfect matching.
- If M misses exactly w, then w has a neighbour b, which is matched to some a. If wa is not an edge,
  G+wa has the factor M − ab + triangle{w,a,b}. If wa is an edge, G already has it, and any non-edge works.

Each case ends with a factor of K₂'s and K₃'s, so Theorem B applies. ∎

**Reduction to connected graphs.** G has (P) iff every component does, because S(G) is block diagonal.
If some component C is not complete, apply weak PR to C. If every component is complete, each has order
≥ 2 and G is strong (Lemma 2), so Lemma 1 applies.


**Corollary (infinite classes).** Weak PR holds for every graph G with (P) in which every
non-complete component has a matching missing at most two vertices. By the component reduction,
Theorem A applies to such a component. In particular, weak PR holds for:
- graphs with a Hamiltonian path in each component;
- claw-free graphs (Sumner, Las Vergnas: a connected claw-free graph has a matching missing at most one
  vertex);
- vertex-transitive graphs (a connected vertex-transitive graph has a matching missing at most one
  vertex);
- graphs with minimum degree ≥ n/2 (Dirac);
- 2-edge-connected cubic graphs (Petersen).

**Lemmas used to rule out (P)**:
- isolated vertex (above);
- antenna: two pendant vertices u₁, u₂ on one host h. For a pendant u, (AX)_{uu} = A_uh X_hu = 1 and
  (AX)_{uh} = A_uu X_uh = 0, so A_uu = 0. Then rows u₁ and u₂ of A are both multiples of e_h, so A is
  singular;
- pendant reduction: if u is pendant with host h, then G has (P) iff G − {u, h} has (P)
  (Raickwade, Thm 2.2);
- a bipartite component with unequal sides has no (P) (arXiv:2512.10590, Thm 2.3).


**Weight lemmas (used by `obstruction.py` for n = 11).** For a witness A with X = A⁻¹, put
w_uv = A_uv X_uv on edges.
- **W1.** Σ_{u∼v} w_vu = 1 at every vertex v, because (AX)_vv = 1 and X_vv = 0.
- **W2 (pages).** Let T be the set of vertices whose neighbourhood is exactly {a, b}. For v ∈ T,
  write d = A_vv, u = A_va, t = A_vb. Then (AX)_va = 0 and (AX)_vb = 0 give d·X_va = −t·X_ab and
  d·X_vb = −u·X_ab. So exactly one of the following holds:
  - (i) X_ab ≠ 0. Then every v ∈ T has d ≠ 0 and w_va = w_vb = 1/2. If ab is an edge, then w_ab ≠ 0.
  - (ii) X_ab = 0. Then every v ∈ T has d = 0, so row v of A is u·e_a + t·e_b. Hence |T| ≤ 2 and
    w_ab = 0. If |T| = 2, the two rows determine rows a and b of X: they are supported on T, so
    w_ax = w_bx = 0 for every x ∉ T.

  For |T| ≥ 3 only (i) is possible. (This is the half-weight lemma of the Conjecture Lab preprint.)
- **W3 (page elimination).** If |T| ≥ 3, eliminate T by a Schur complement. Each page has d ≠ 0, so
  this is possible. The result M is a witness for G − T with its ab entry changed to
  A_ab + |T|/(2X_ab), and M⁻¹ equals X on the remaining vertices. So, if ab is not an edge, G − T + ab
  has a witness with the same weights and with w_ab = |T|/2. If ab is an edge, then either G − T has a
  witness with w′_ab = w_ab + |T|/2 ≠ 0, or G − T − ab has one and w_ab = −|T|/2.
- **W4 (pendant).** If u is a pendant vertex with host h, then A_uu = 0 and row h of X is zero except
  for X_hu. Hence the restriction of A to G − {u, h} is a witness with inverse X[G−{u,h}], so all
  weights there are unchanged.

`obstructed(G)` applies W3 and W4 recursively and branches on W2. It reports "no (P)" only when every
branch makes the exact rational linear system W1, with its forced and nonzero conditions, infeasible.
As a sanity check, it never fires on any of the 8 710 graphs certified to have (P) (it must not), and it
does reprove that the 10-vertex PR counterexample G + x₁x₂ lacks (P).

**Theorem C (method).** By the reduction and Theorem A, only connected graphs with matching deficiency
≥ 3 remain. `verify.py` generates all connected graphs on 3–10 vertices with nauty (11 716 571 graphs
for n = 10). For each one with deficiency ≥ 3 it establishes one of the following:
- **BOOK**: G or G+e has a book factor;
- **NO-P**: pendant reductions end in an isolated vertex, an antenna, or an unbalanced bipartite
  component;
- **CERT**: a stored witness for G+e, proved by a Krawczyk interval test (60 digits, box radius 1e-30)
  on the square system A(y)X − I = 0, diag X = 0. Here n entries y of A are unknowns and the others are
  fixed exact numbers. The test also checks that no edge entry can vanish.

| n | connected | deficiency ≤ 2 | BOOK | NO-P | CERT |
|---|---|---|---|---|---|
| 3–8 | 12 111 | 12 056 | 13 | 42 | 0 |
| 9 | 261 080 | 259 563 | 798 | 702 | 17 |
| 10 | 11 716 571 | 11 713 899 | 634 | 2 000 | 38 |
| 11 | 1 006 700 565 | 1 006 287 260 | 74 619 | 329 705 + 1 382 (weight lemmas) | 7 599 |

(The full per-n output is in `verify10.log`.)


## Page surgery: two more general theorems

A **page** is a vertex v with N(v) = {a, b}. Let A be a witness and X = A⁻¹. By W2, A_vv ≠ 0 if and
only if X_ab ≠ 0. In that case v can be eliminated by a Schur complement: M = A[V−v] − m mᵀ/A_vv is
a witness pattern on G − v with M⁻¹ = X[V−v]. M differs from A only in the {a, b} block, and
M_ab = A_ab + 1/(2X_ab).

**Theorem T (twin pages).** Let u ≠ v be non-adjacent pages with the same neighbourhood {a, b}, and
suppose some witness has X_ab ≠ 0. Then G + uv has (P). In particular this holds whenever at least
three vertices have neighbourhood exactly {a, b}.

*Proof.* Eliminate u and v. This gives M on G − {u, v} with M⁻¹ = X[H] and M_ab = A_ab + 1/x, where
x = X_ab. Re-attach u and v as an adjacent pair: the pair block is x·P with P = [[12, −7], [−7, −6]],
and the pair-to-{a, b} block is c = [[3, −2], [1, 3]] (rows u, v; columns a, b). Put
A′ = [[M + cᵀ(xP)⁻¹c, cᵀ], [c, xP]]. Then:
- A′⁻¹[H] = M⁻¹ = X[H], which has zero diagonal;
- the pair block of A′⁻¹ is (xP)⁻¹(xP + x·cJcᵀ)(xP)⁻¹ with J = [[0, 1], [1, 0]], whose diagonal is
  zero (checked exactly);
- (cᵀP⁻¹c)_ab = −1, so the ab entry of A′ is A_ab + 1/x − 1/x = A_ab;
- det A′ = det(xP)·det M ≠ 0.

So A′ has pattern G + uv and is a witness. For three or more pages, W2 gives X_ab ≠ 0. ∎

**Theorem S (one page and a common neighbour).** Let v be a page with N(v) = {a, b}, let some
witness have X_ab ≠ 0, and let w ≠ v be a common neighbour of a and b with vw ∉ E. If ab ∈ E, or if
X_aw·X_bw ≠ 0, then G + vw has (P).

*Proof.* Eliminate v. Re-attach it with entries u, t, z on a, b, w and diagonal d′ = −mᵀX[H]m. Then
A′⁻¹[H] = X[H] and (A′⁻¹)_vv = (d′ + mᵀXm)/d′² = 0. The new H-block is M + mmᵀ/d′. It changes only the
entries ab, aw, bw (aw and bw are edges, so they stay nonzero for small z):
- If ab ∈ E, let z → 0. Then d′ → −2utX_ab ≠ 0, and the ab entry tends to A_ab ≠ 0.
- If ab ∉ E, choose u/t = −X_bw/X_aw. This makes d′ = −2utX_ab exactly, so the ab entry is exactly
  A_ab + 1/(2X_ab) − 1/(2X_ab) = 0. ∎


**Theorem F (twin pages, without the X_ab ≠ 0 assumption).** Let G be non-complete with (P), and let
u, v be non-adjacent vertices with N(u) = N(v) = {a, b}. If weak PR holds for all graphs with fewer
vertices, then it holds for G. Two consequences:
- a minimal counterexample to weak PR has no two vertices with the same 2-element neighbourhood;
- with Theorem C, weak PR holds for every graph on at most 15 vertices that has such a pair.

*Proof.* Take any witness A.
- If X_ab ≠ 0, Theorem T applies.
- If X_ab = 0, then by W2 A_uu = A_vv = 0 and rows u, v of A are supported on {a, b}. Their 2×2 block
  C is invertible, because A is. Order the vertices as u, v, a, b, then H = G − {u, v, a, b}. The block
  of A on {u, v, a, b} is K = [[0, C], [Cᵀ, Q]], and K⁻¹ = [[−C⁻ᵀQC⁻¹, C⁻ᵀ], [C⁻¹, 0]] has zero
  {a, b} block. The rows of u and v vanish on H, so the Schur complement of K is exactly A[H]. Hence
  A[H] is a witness for H.

  Conversely, let M be any witness for a graph H′ on V(H). Choose a generic invertible C, any supports
  and nonzero values for the rows α, β of a and b into H, and any A_ab. Then
  A = [[K, (0; α; β)], [·, M]] has Schur complement M, so A⁻¹[H] = M⁻¹ is hollow. The {a, b} block of
  A⁻¹ is 0. The {u, v} block is C⁻ᵀ(R − Q)C⁻¹ with R = (α; β)M⁻¹(α; β)ᵀ, and its diagonal vanishes
  for the A_aa, A_bb solving a 2×2 linear system with matrix [[p², r²], [q², s²]], where
  C⁻¹ = [[p, q], [r, s]]. This system is nonsingular for generic C.

  This gives (P) for:
  - G + ab, if ab ∉ E (take A_ab ≠ 0);
  - G + ax, if x ∈ H and ax ∉ E (take α_x ≠ 0), and likewise G + bx;
  - G + f, if a and b are adjacent to everything and H is not complete. Here H has (P) (witness
    A[H]); by hypothesis some H + f has (P); glue it back.

  If a and b are adjacent to everything and H is complete or has one vertex, then G already has a book
  factor (spine ab with pages u and v, plus H as a clique or as a third page). ∎

**Lemma E (one page with X_ab = 0).** Let v be a page with N(v) = {a, b}, at a witness with A_vv = 0.
Write u = A_va and t = A_vb, and let D = w_va − w_vb.
- (E1) If ab ∉ E and D ≠ 0, then G + ab has (P).
- (E2) If y ∈ N(b) ∖ N[a], y ≠ v, and D ≠ 0 or X_by ≠ 0, then G + ay has (P). The same holds with a
  and b swapped.

*Proof.* Pivot on {v, a}; its block [[0, u], [u, A_aa]] is invertible. The Schur complement is
M = A[H] + (A_aa t²/u²) e_b e_bᵀ − (t/u)(e_b αᵀ + α e_bᵀ), where α is row a on H = V ∖ {v, a}.
Change α to α′ = α + ε e_y (or + ε e_b for E1), and change row b of A[H] so that M is unchanged.
The b–y entry becomes A_by + (t/u)ε, and the bb entry is adjusted. Then A′⁻¹[H] = X[H], and
(A′⁻¹)_aa = (t/u)² X_bb = 0. Finally, (A′⁻¹)_vv = 0 is equivalent to
A′_aa · (1 + 2(t/u)(Xα′)_b) = α′ᵀXα′, and 1 + 2(t/u)(Xα)_b = w_va − w_vb = D. So it is solvable for
small ε ≠ 0 under the stated conditions. ∎

*Numerical reach (n = 11, 4 636 graphs with (P), deficiency ≥ 3, not one edge from a book factor and
without three equal pages).* At a numerically found witness, Theorem S applies to all but 154 graphs.
Of these, 97 are covered by Raickwade's pendant lemma and 54 more by S at another witness.
Three graphs remain, each with single pages whose hubs have no other common neighbour. (Theorem C
covers them by certificates.)


**Where a complete proof stands (19 Dec 2026).** A minimal counterexample to weak PR:
- has at least 12 vertices (Theorem C);
- has minimum degree ≥ 2 (pendant lemma and induction);
- has no two vertices with the same 2-element neighbourhood (Theorem F);
- has matching deficiency ≥ 3 (Theorem A);
- is rigid, i.e. has no strong witness (Lemma 1).

Single pages are mostly handled by Theorem S and Lemma E. The open part is graphs with no pages.
Up to 11 vertices, every such graph with deficiency ≥ 3 is one edge away from a book factor. On 13–14
vertices this fails: for example `LA?~ER_UE_L?Y?`, `LO@\SrOM@oX?i?` and `LCQrU_w[@oT?U?` have minimum
degree 3, deficiency ≥ 3 and (numerically) (P), but no book factor even after adding one edge.
Numerically they have strong witnesses, so weak PR holds for them by Lemma 1. A proof would need a
combinatorial criterion for strength that goes beyond books.


**A reduction, and what the SSP literature does and does not give.** Our strong witnesses are the
analogue of the strong spectral property (SSP) in the inverse eigenvalue problem of a graph
(Barrett–Fallat–Hall–Hogben–Lin–Shader 2017). Lemma 1 is the analogue of their supergraph lemma.
The Matrix Liberation Lemma (arXiv:1708.00064 §7; liberation sets: Lin–Oblak–Šmigoc,
arXiv:2302.01670) transfers word for word to (P). For a single added edge, though, its hypothesis
forces the witness to be strong already, so it gives nothing beyond Lemma 1 for weak PR.

Numerically, every (P)-graph with minimum degree ≥ 3 that we tested is strong: 600 random graphs on
8–12 vertices, and all 111 connected cubic graphs on 6–12 vertices. Every rigid graph we have seen
contains a vertex of degree ≤ 2. If this holds in general ("minimum degree ≥ 3 and (P) ⇒ strong"),
then by Lemma 1, the pendant lemma and Theorem F, a minimal counterexample would have a single page
not covered by Theorem S or Lemma E.



**Lemma E′ (isolated pages with X_ab = 0, closed).** Let v be a page on {a, b} with
N(a) ∩ N(b) = {v}, and let some witness have A_vv = 0. Then G + ab, G + ay or G + bz has (P) for
some y ∈ N(b), z ∈ N(a). (The only exception is a K₃ component, which the component reduction
handles.)

*Proof.* Pivoting on {v, a} gives X_ax = −(t/u)·X_bx for every x ≠ v, a; in particular X_ab = 0, so
w_ab = 0.
- If D = w_va − w_vb ≠ 0, Lemma E gives G + ab (when ab ∉ E) or G + ay for any y ∈ N(b) ∖ {a, v}.
  If no such y exists, it gives G + bz for z ∈ N(a) ∖ {b, v}. If neither exists, {v, a, b} is a K₃
  component.
- If D = 0, then w_va = 1/2. Suppose Lemma E fails in both directions. Then X_by = 0 for every
  y ∈ N(b) ∖ {a, v}, and X_az = 0 for every z ∈ N(a) ∖ {b, v}. Since the page is isolated, these are
  all the other neighbours of a and b, so every weight at a vanishes except w_av = 1/2 and w_ab = 0.
  W1 at a then says 1/2 = 1, a contradiction. ∎

Remaining for single pages: (i) X_ab ≠ 0 with no usable common neighbour; (ii) X_ab = 0 with common
neighbours, D = 0 and the relevant X_by = 0.

**Twins of higher degree (new, 19 Dec evening).** Rigid (P)-graphs with minimum degree ≥ 3 do exist
numerically, for example `Ms\r_?`?Oa?F?M?M?` (14 vertices). They come from classes of more than r
vertices that all have the same r-element neighbourhood N, the degree-r analogue of pages. The twin
surgery of Theorem T generalizes as follows. Eliminate two non-adjacent twins u, v (needs
A_uu, A_vv ≠ 0). Re-attach them as an adjacent pair with rows Y (2×r, scaled by the pair block) and
pair block P = Q⁻¹ with Q = [[−y₁ᵀX_N y₁, σ], [σ, −y₂ᵀX_N y₂]]. This makes the pair block of the
inverse hollow. The N-block stays the same off the diagonal iff W(Y) = YᵀQ⁻¹Y has the same
off-diagonal entries as the old contribution W₀.
- **Identity.** ⟨W, X_N⟩ = −2 − 2σ(σ + y₁ᵀX_N y₂)/det Q. Since ⟨W₀, X_N⟩ = −2, a solution with
  σ ≠ 0 must have σ = −y₁ᵀX_N y₂. With this choice one off-diagonal equation becomes automatic.
- **Count.** Rows of Y can be rescaled freely, which leaves 2r − 2 unknowns against r(r−1)/2 − 1
  equations:
  - r = 2: no equations, so every Y with σ ≠ 0 works. This is why Theorem T needs no further
    condition.
  - r = 3: a 2-parameter family.
  - r = 4: a 1-parameter family.
  - r ≥ 5: overdetermined.
- **Status.** For the 14-vertex rigid example the r = 3 construction was carried out numerically, and
  G + uv gets a witness (diagonal of the inverse < 1e-15, exact pattern G + uv). A proof that real
  solutions with σ ≠ 0 always exist for r = 3, 4 is still missing.


**Theorem T3 (degree-3 twins, closed form).** Let u, v be non-adjacent with N(u) = N(v) = N,
|N| = 3. Take a witness A with A_uu·A_vv ≠ 0 and X_N := X[N, N] nonsingular. Let
W₀ = m_u m_uᵀ/A_uu + m_v m_vᵀ/A_vv, where m_u, m_v are the rows of u, v on N. Let
B = W₀ + X_N⁻¹, and suppose its off-diagonal entries B₁₂, B₁₃, B₂₃ are all nonzero. Then G + uv has
(P), except possibly in the non-generic case below where n is parallel to a coordinate vector.

*Proof.*
1. Choose the plane U = n⊥ in ℝ³ and rows Y (2×3) spanning U with y₁ᵀX_N y₂ ≠ 0. Set Q = −Y X_N Yᵀ,
   pair block P = Q⁻¹ and C = PY. Since Q has diagonal −yᵢᵀX_N yᵢ, the pair block of the inverse is
   hollow.
2. For a plane U = n⊥, Yᵀ(YX_N Yᵀ)⁻¹Y = X_N⁻¹ − ppᵀ/(nᵀp) with p = X_N⁻¹n. So the new contribution is
   W = −X_N⁻¹ + ppᵀ/c, where c = pᵀX_N p.
3. Matching the off-diagonal entries of W₀ means p_i p_j = c·B_ij. With s = sign(B₁₂B₁₃B₂₃), this has
   the real solution p_i² = s·B_ij·B_ik/B_jk (signs chosen to match).
4. Consistency c = pᵀX_N p follows from 2Σ_{i<j} x_ij B_ij = 1. Each twin gives ⟨m mᵀ/A_ww, X_N⟩ = −1,
   so the W₀ part contributes −2; and ⟨X_N⁻¹, X_N⟩ = 3 with X_N hollow.
5. Put n = X_N p. A generic choice of basis makes every entry of C nonzero, unless n is parallel to a
   coordinate vector.
6. The new N-block equals the old one off the diagonal. A′⁻¹ agrees with X off the pair, and the
   determinant factorizes, so A′ is a witness for G + uv. ∎

Checked numerically on 27 of 28 rigid minimum-degree-3 examples (`checks/twin3_closed_form.py`).
In the 28th the twins have A_uu = 0, which is the degree-3 analogue of case (ii).


**Whole-class twin surgery (any degree r, including r ≥ 5).** Let T be a class of k twins with common
neighbourhood N, |N| = r, and let A be a witness with A_ww ≠ 0 for all w ∈ T. Write
f(y) = −yyᵀ/(yᵀX_N y). Eliminating T contributes W₀ = Σ_{w∈T} f(y_w) to the N-block, with
y_w = m_w/A_ww.

*Reduction.* Suppose there are vectors b_w (w ∈ T) with offdiag Σ f(b_w) = offdiag W₀ and
b_uᵀX_N b_v = 0 for two twins u, v. Then G + uv has (P). Re-attach every w ≠ u, v as a separate
vertex: row b_w/q_w, diagonal 1/q_w, where q_w = −b_wᵀX_N b_w. Re-attach u, v as an adjacent pair
with rows spanning U = span(b_u, b_v) in a basis that is not X-orthogonal (e.g. b_u ± b_v), with pair
block (−Y X_N Yᵀ)⁻¹. For an X-orthogonal basis of U, f(b_u) + f(b_v) = −Yᵀ(YX_NYᵀ)⁻¹Y, so the
N-block is unchanged off the diagonal and every re-attached block of the inverse is hollow.

*Existence, definite case.* Suppose all A_ww (w ∈ T) have the same sign; normalize so that
E = −sign(A_ww)·I = I. Put c_w = y_w/√|q_w|, C₀ = [c_w], G₀ = C₀ᵀX_N C₀ (diagonal 1, trace k,
rank ≤ r < k). Then b_w = C₀o_w works for any orthonormal basis (o_w) such that F = G₀ − I has
zero diagonal and o_uᵀFo_v = 0.
- Take (o_u, o_v) spanning a totally isotropic plane of F. Such a plane exists iff
  min(n₊, n₋) + n₀ ≥ 2 for the inertia of F. Here n₋ ≥ k − r because G₀ has rank ≤ r.
- The orthogonal complement then has tr F = 0, so it has an orthonormal basis with zero F-diagonal
  (classical).
- Hence, in the definite case with k ≥ r + 2 and G₀ having two eigenvalues ≥ 1, the surgery exists
  (up to the generic nonvanishing of entries).

The indefinite case (mixed signs of A_ww, which is typical) needs an indefinite analogue of this
Schur–Horn-type step and is open.

*Numerics.* All 34 rigid examples we found were repaired by solving for the b_w by least squares,
with an exact pattern G + uv and diagonal of the inverse below 1e-9: 28 with r = 3, 3 with r = 4
(18 vertices) and 3 with r = 5 (22 vertices). See `checks/twin_class_surgery.py`.


**What remains, sharpened (19 Dec, evening).**
- Rigid (P)-graphs without false twins exist in large numbers (about 1 900 found among 400 000 random
  twin-free (P)-graphs on 7–12 vertices). All of them have matching deficiency ≤ 2, so Theorem A
  covers them.
- Rigid, twin-free graphs with deficiency ≥ 3 also exist, e.g. `N?@XqR?WB_F_E?g?@?_`. The examples
  we found all contain single pages, and Theorem S applies to them.
- *Toolkit coverage.* We collected 117 rigid graphs on up to 16 vertices with deficiency ≥ 3 that
  are not one edge away from a book factor (`checks/hard_rigid_pool.g6`). At a numerically found
  witness, every one of them is covered: 109 by Theorem T, 8 by Theorem S. On a broader pool of 336
  rigid graphs, Theorem B covers 314, Theorem T 15, Theorem S 1, and whole-class surgery the remaining
  6 (`checks/toolkit_coverage.py`).
- So the open step is structural: show that every rigid (P)-graph with deficiency ≥ 3 has, at some
  witness, a page or twin class where one of T, F, S, E or the class surgery applies. Then close the
  indefinite case of the class surgery. Note that the indefinite analogue of "a traceless form has an
  orthonormal basis with zero diagonal" is false (E = diag(1, −1), F = I), so that step must use the
  freedom in the N-diagonal.

## Further observations (not used above)

- A rigid graph with deficiency 3 exists (9 vertices). So "deficiency ≥ 3 ⇒ strong" is false, and
  Theorem A cannot simply be pushed further.
- **Lemma D.** If some witness has X∘X (entrywise square) nonsingular, then G+e has (P) for every
  non-edge e. (Apply the implicit function theorem in the diagonal entries alone.)
- **Bifurcation criterion.** Let V_G be the set of witnesses. At a witness where V_G is a manifold of
  dimension N − rank J, G+e has (P) if the rigidity certificate entry Z_e has a regular zero on V_G.
  (Proof: Lyapunov–Schmidt reduction.) This criterion predicts exactly which edges fail in the
  10-vertex PR counterexample.
- A numerical search over 466 rigid graphs on about 12 vertices found no counterexample to weak PR.

## Files

- `verify.py`: full computer-assisted check for n ≤ 10.
- `certificates/edge_certificates.json`: 65 witnesses for G+e (pattern, free coordinates, 60-digit
  values).
- `checks/book_witness.py`: exact check of the book witnesses.
- `verify10.log`: output of `python3 verify.py 10`.
- `verify11.py`, `obstruction.py`, `deffilt.c`: the n = 11 check.
- `certificates/edge_certificates_n11.json.gz`: 8 744 ball-arithmetic certificates for n = 11.
- `verify11.log`: output of `python3 verify11.py`.

## Further partial results (Dec 2026)

See [PARTIAL_RESULTS_2.md](PARTIAL_RESULTS_2.md): cut-vertex and 2-separation reductions, split-graph strength theorem, contraction-lift and page-splitting lemmas, vertex re-attachment lemmas (UG', UG*, Z0-local), the twin step as an indefinite Schur-Horn problem, and an exhaustive numerical check on 12 vertices. The conjecture remains open.
