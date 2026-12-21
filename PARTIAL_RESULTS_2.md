# Weak edge-addition for property (P): further partial results (Dec 2026)

This note continues the README. It records lemmas proved after commit `994fad8`, a numerical
exhaustive check on 12 vertices, and a precise statement of what is still open.
**The weak edge-addition conjecture (Raickwade, arXiv:2612.24884, Conjecture 3) is NOT solved here.**
Every statement below is labelled **[proved]**, **[numerical]** or **[open]**.

Notation as in the README: a *witness* is a nonsingular symmetric `A` with off-diagonal pattern
exactly `E(G)` (free diagonal) and `X = A^{-1}` hollow. Weights `w_uv = A_uv X_uv`; W1: `sum_v w_uv = 1`.
A graph is *strong* if some witness has onto Jacobian (then every `G+e` has (P), Lemma 1).
A *page* is a vertex of degree 2.

---

## 1. Reductions of a minimal counterexample

**Lemma CV (cut vertex) [proved].** Let `x` be a cut vertex and `G - x = Q ⊔ R` (unions of components).
Then `G` has (P) iff [`G[Q]` and `G[R ∪ x]` have (P)] or [`G[R]` and `G[Q ∪ x]` have (P)].

*Proof.* `X_xx = 0` gives `det A[V-x] = det A[Q]·det A[R] = 0`. If `A[Q]` is invertible, the Schur
complement onto `R ∪ x` changes only `A_xx`, so `G[R ∪ x]` has (P); and since `X_xx = 0`,
`X[Q] = A[Q]^{-1}`, so `G[Q]` has (P). Conversely, glue witnesses `N` of `G[Q]` and `M` of `G[R∪x]`
with `A_xx = M_xx + b^T N^{-1} b`. ∎

*Consequence.* Weak PR passes through cut vertices: induct on the non-complete side; if both sides are
complete, both are strong and so is `G`. **A minimal counterexample is 2-connected.**

**Lemma 2S (2-separations) [proved].** Let `{x,y}` separate `G` into sides `G_i = G[Q_i ∪ {x,y}]`,
`i = 1..k`, and let `ξ = X_xy`. Then `ξ ≠ 0` iff all `A[Q_i]` are invertible. In that case each side
has a witness `W_i` (the `xy` entry may vanish) whose inverse is `[[X[Q_i], ·], [·, ξJ]]`, with
`J = [[0,1],[1,0]]`. Conversely, witnesses of the sides can be scaled to a common `ξ` and glued by
`A[{x,y}] = Σ_i W_i[{x,y}] − (k−1) ξ^{-1} J`. Weight rule: `w_xy(G) = Σ_i w_xy(W_i) − (k−1)`.

Pages are the case of a `K3` side, whose weight is locked at `1/2`. If `xy ∉ E` and some side's
`w_xy` is not locally constant, then `G+xy` has (P).

**Simplicial independent sets [proved].** Let `I` be independent, every `N(u)` (`u ∈ I`) a clique of
size ≥ 2, and suppose some witness has all `A_uu ≠ 0`. Then eliminating `I` gives a witness of (a spanning
subgraph of) `G − I`. `G` is strong there iff `G − I` is, and witnesses of `G − I` extend back (generic
for `|N(u)| ≥ 3`). So weak PR for `G` reduces to `G − I`.

## 2. Independent-set parametrisation and split graphs

Let `I` be independent, `S = V \ I`, all `A_uu ≠ 0` (`u ∈ I`). Witnesses correspond to pairs
(`Ξ` hollow invertible `S×S`, `r_u ∈ R^{N(u)}`) with

    A[S] = Ξ^{-1} − Σ_u r_u r_u^T / (r_u^T Ξ r_u),    A_uu = −r_u^T Ξ r_u,

subject to `A[S]` vanishing on the non-edges `F` of `G[S]`. **[proved]**

**Theorem (split graphs) [proved].** If `S` is a clique with `|S| ≥ 2`, `I` is independent and every
`u ∈ I` has ≥ 2 neighbours in `S`, then `G` has (P) and is strong. (Caveat: with `|S| = 2`, two
degree-2 satellites force `A_ab = 0`, which is the book `B_2`; this is the only lock.) This generalises the
book theorem. Any graph with a spanning *split factor* (blocks = clique core of size ≥ 2 plus satellites with ≥ 2
core neighbours) is strong.

**Terracini criterion [proved].** If, in this parametrisation, the tangent spaces of
`π_u(r) = r r^T/(r^T Ξ r)` restricted to `F` (`u ∈ I`) span `R^F`, then `G` is strong.

## 3. Pages (degree-2 vertices)

Let `v` be a page on `{a,b}`, `N_a = N(a) \ {v}`, `N_b = N(b) \ {v}`, and `C = (G − v)/ab` (merge `a,b`).

- **Case (ii) pages [proved, modulo induction].** If some witness has `A_vv = 0`, weak PR for `G`
  follows from weak PR for smaller graphs (expansion family; Lemmas E1/E2; GL₂ mixing for true twins
  plus the pendant lemma).
- **Lemma CL (contraction lift) [proved; checked 88902/88903 numerically].** Suppose `C` has a witness
  `M` with `Y = M^{-1}`. Then:
  - if `Y_ck ≠ 0` for some `k ∈ N_b \ N_a`, `G + ak` has (P);
  - if `Y_ck ≠ 0` for some `k ∈ N_a \ N_b`, `G + bk` has (P);
  - otherwise `G` has a case-(ii) witness at `v`.

  W1 at `c` guarantees one of these. This uses an explicit pivot construction:
  `κ = t/u`, `α_x = −M_cx/κ`, `A_aa = α^T Y α / D`, with `D = 1 − 2Σ_{x∈N_a} w_cx + 2κ Y_ck α_k`.
- **Lemma PS (page splitting preserves strength) [proved].** For the case-(ii) witnesses built from `M`, if
  `D ≠ 0` and `M` is a strong witness of `C`, the result is a strong witness of `G`. The key identity is
  `X_av² − κ² X_bv² = D/u²`.
- **ρ-family [proved].** For a case-(i) page, fixing the reduced witness and varying `ρ = A_va/A_vb`
  gives an explicit curve of witnesses. Along it the certificate space is constant and `Z_vk` is linear in `ρ`.
- **Remaining page case [open].** Every witness has `A_vv ≠ 0`, `C` lacks (P), and the weight `w_ab` of
  `G − v + ab` is locked at `1/2` on a whole witness component.

## 4. Re-attaching one vertex

Let `u` have `A_uu ≠ 0`, `Y = X[N(u), N(u)]`, and let `F_u` be the graph of non-adjacent pairs inside
`N(u)`. Re-attaching `u` with a new row `r'` keeps all of `X[V − u]` fixed and changes `A[N(u)]` by
`π(r) − π(r')`.

**Lemma UG′ [proved].** Suppose:
- (i) every component of `F_u` is a tree or contains exactly one cycle, which is odd; and
- (ii) some tree component `T` (possibly a single vertex) has `Σ_{a∈T} σ_a w_ua ≠ 0`, where `σ = ±1`
  is the bipartition sign.

Then `G + f` has (P) for **every** `f ∈ F_u`.

(The image of `dπ` is `{w r^T + r w^T : r^T Y w = 0}`. Substituting `w = r∘z` turns the rank condition
into a signless-incidence condition; the hyperplane weights are `−A_uu w_ua`.) For a page, (ii) reads
`w_ua ≠ w_ub`; case (i) fails it, which is the "page lock".

**Lemma UG\* [proved for |F_u| = 1].** If `deg u ≥ 3`, `N(u)` has exactly one non-adjacent pair `{a,b}`,
and `X` is not identically zero on the adjacent pairs inside `N(u)`, then `G + ab` has (P). (Here `π_ab` is a
non-constant rational function, so no balance condition is needed.) For general `F_u`, every even closed
walk in `F_u` gives the identity `Π_{alternate edges} π_e = Π_{other edges} π_e`, which explains condition (i).

**Lemma Z0-local [proved].** If `uw ∉ E`, `A_uu ≠ 0`, `X_uw = 0`, and `w` is adjacent to all of `N(u)`, then
`G + uw` has (P).

## 5. Twin classes

**Lemma T [proved, earlier].** If false twins `u,v` have `X_uv = 0` at a witness (and `(A_uu, A_vv) ≠ (0,0)`),
then `G + uv` has (P).

**Reformulation [proved].** For a twin class with `k` members, write the class contribution as `C E C^T`
with `c_w^T Y c_w = −ε_w`. Mixing the twins by `O` with `O E O^T = E` leaves `A` unchanged off the class.
Put `F = C^T Y C + E`, which is hollow. The mixed configuration is a witness iff `diag(O^T F O) = 0`, and it
gives `X_uv = 0` iff additionally `(O^T F O)_uv = 0`. So the twin step is an **indefinite Schur–Horn
problem**: find `O ∈ O(E)` with `O^T F O` hollow and one zero off-diagonal entry.

- *Solved sub-case:* four twins of the same sign whose `4×4` block has inertia `(2,2)` (totally
  isotropic plane).
- *Open:* three same-sign twins, and mixed signs.

## 6. Numerics (evidence, not proof)

- **n = 12, exhaustive [numerical].** We enumerated every 2-connected graph with matching deficiency
  ≥ 3, minimum degree ≥ 2 and no twin pages, via Gallai–Edmonds structure. Two independent
  enumerators agree on **28 732** graphs, and the enumeration was cross-checked against 6 541 random
  structured samples. Of these:

  | Outcome | Graphs |
  |---|---|
  | book factor | 11 147 |
  | no (P), proved | 561 |
  | strong | 16 998 |
  | rigid | 26 |

  All 26 rigid graphs have an edge `e` with `G+e` ∈ (P). Combined with the reductions (Theorem A,
  Lemma CV, Theorem F, the pendant lemma), weak PR holds numerically for `n ≤ 12`; it holds for `n ≤ 11`
  by certificates (Theorem C).
- **Rigid pool coverage.** Every one of the 477 known rigid graphs (`hard_pool`, `allrig`, a page-heavy
  sample up to 16 vertices) is covered at some witness by a proved local lemma:

  | Lemma | Graphs |
  |---|---|
  | UG′ | 345 |
  | Theorem S | 51 |
  | case (ii) | 45 |
  | CL | 16 |
  | Lemma T at a numerically found `X_uv = 0` witness | 20 |

- **No rigid example found.** No rigid graph with minimum degree ≥ 3 that is 3-connected and twin-free
  turned up among ≈ 600 000 random (P)-graphs. Graphs with no vertex satisfying UG′(i): 8 496/8 496 strong.

## 7. What is open

A complete proof needs three statements, all strongly supported numerically:

1. **Page lock.** A page whose contraction `C` lacks (P) cannot have `w_ab ≡ 1/2` on a whole witness
   component (or such a graph has another good edge).
2. **Twin zero.** In every twin class some witness has `X_uv = 0` for a twin pair (the indefinite
   Schur–Horn problem of §5).
3. **Structure.** Every rigid (P)-graph without pages or twins has, at some witness, a vertex satisfying
   UG′ (or another listed lemma).

All three fail to yield to local (single-witness) arguments: the common obstruction is a relation that
holds on an entire component of the witness variety ("lock"). A global argument appears necessary.

## Literature checked (no overlap with weak PR)

- arXiv:2608.09869 — bipartite Parter graphs, cycle rank. Bridge lemma; joining two Parter graphs by an
  edge gives a Parter graph.
- arXiv:2608.02107 — P-vertex covering number; implicit-function block construction.
- NSSD papers (Sciriha et al.) — these also require `A_ii = 0`, so the problem is different.
- Krein-space J-frames (Giribet, Maestripieri, Martínez Pería, Massey); Schur–Horn with prescribed frame
  operator (Antezana, Massey, Ruiz, Stojanoff) — relevant to §5, but they do not cover the zero-diagonal
  indefinite case.

## Files

`checks2/` holds the scripts behind §6:

| Script | Purpose |
|---|---|
| `enum2.py` | Gallai–Edmonds enumerator |
| `proc.py` | P / strength / weak-PR test |
| `lemU2.py` | UG′ test |
| `cl.py` | CL construction check |
| `cutv.py` | cut-vertex gluing check |
| `sep2.py` | 2-separation gluing check |
| `splitstrong.py` | PS check |

`checks2/enum12_summary.txt` gives the outcome counts.
