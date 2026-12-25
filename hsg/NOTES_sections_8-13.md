## 8. The 4×4 case (2026-12-25) — reduced to one explicit inequality, not yet proved

**Theorem F (rank reduction; proved here).** ||T||_F^2 = Tr(G_A M G_B M^T) depends only on the Gram
matrices and is bilinear in them. A bilinear function on a product of compact convex sets attains its
maximum at a pair of extreme points. Extreme points of the set of n×n correlation matrices have rank r
with r(r+1)/2 <= n. Hence in (S) one may take u_x in R^r, v_y in R^s with r(r+1)/2 <= n and
s(s+1)/2 <= m. **For n, m <= 5 both sets of vectors can be taken planar**, in general dimension is
about sqrt(2n). (The two planes are unrelated; only the Gram matrices matter.)

**Facet reduction.** For fixed vectors the left side is convex in M, so only facets of the 4×4 local
correlation polytope matter. `facets44.py` (1,500 linear programmes with random objectives, each
vertex verified as a facet in exact integer arithmetic) found three classes up to symmetry:

| Class | Representative | beta | Status |
|---|---|---|---|
| trivial | a single entry | 1 | immediate |
| CHSH | [[1,1],[1,-1]] padded with zeros | 2 | identity (Proposition C) |
| new | M* = [[2,1,1,0],[1,-1,-1,1],[1,-1,-1,-1],[0,1,-1,0]] | 6 | **open** |

Completeness of this list is **not proved here** (random sampling; a second run did not complete).
It needs an exact enumeration or a published reference.

**So the 4×4 case is equivalent to:** for all angles a_1..a_4, b_1..b_4,

    sum_{x,x',y,y'} M*_xy M*_x'y' cos(a_x - a_x') cos(b_y - b_y')  <=  36.

**Evidence for it.** `mstar_grid.py`: for Alice's angles on a grid (0, a2, a3, a4), the inner maximum
over all of Bob's correlation matrices is computed by a semidefinite programme.
Step 20°: 729 points; step 10°: 5,832 points. Maximum 36.00000000 in both, no point above 36 + 1e-6.
`facet_max.py`: 800 ascent runs (dimension 2 and 4), maximum ratio 1.0000000000.
Equality is attained at classical points (all vectors parallel), so there is no strict slack.

**Certificates tried.**
- `sdp_cert.py` (first-level dual certificate: Alice's multiplier affine in Bob's Gram matrix, plus the
  partial-transpose freedom). Bound equals beta^2 to 8 digits for CHSH, for [[1,1,1],[1,1,-1],[1,-1,0]]
  and for 6 random 4×4 matrices. **For M* it gives 42.4678, not 36.** So this level does not prove M*.
- `sdp_planar.py` (complex planar moment matrix with the z w and z conj(w) blocks): the same 42.4678.
- An earlier version without the antisymmetric freedom gave only the Tsirelson-type bound (8 for CHSH);
  kept as a recorded mistake.

**What is missing for an exact 4×4 proof.**
1. Completeness of the facet list.
2. An exact certificate for M*: a higher-level sum-of-squares certificate, or a rigorous
   branch-and-bound over three angles with exact local analysis at the classical maximisers.

## 9. Correction: the 4×4 facet list is known and has FOUR classes (25 Dec 2026)

**Correction to §8.** Sampling (facets44.py) found three facet classes and I wrote that completeness was unproved.
The classification is in the literature: Avis, Imai, Ito, arXiv:quant-ph/0605148, Theorem 9 (cdd + nauty):
trivial, CHSH, and two inequalities due to Gisin. My sampling missed one of them. (Read via the arXiv HTML version
by a sub-agent; the equation numbers (3),(4) were not visible there, the two coefficient tables were.)

**Independent verification (hsg/facets44_exact.py, exact rational cddlib, output hsg/out/facets44_exact.txt).**
128 vertices, 27,968 facets, no equalities; under row/column permutations, sign flips and transpose exactly 4 classes:

| class | β | facets | tight (s,t) pairs |
|---|---|---|---|
| trivial | 1 | 32 | 128 |
| CHSH | 2 | 288 | 128 |
| Gisin II = M* of §8 | 6 | 18,432 | 48 |
| Gisin I = [[-2,2,1,1],[1,2,-2,-1],[1,1,2,-2],[2,1,1,2]] | 10 | 9,216 | 32 |

hsg/gisin_check.py: both Gisin matrices have affine rank 16 on their tight vertices (sympy, exact).
The β=10 class found by enumeration is equivalent to the paper's table (checked by brute force over the symmetry group).
The sampler missed Gisin I: it is 9,216 of 27,968 facets, but seed 1 hit it 0 times in 1,500 — facets are hit in proportion
to their normal-cone volume, not their number. Lesson: sampling is not enumeration.

**So 4×4 ⇔ two inequalities** (planar vectors, Theorem F): (S) for Gisin I (β=10) and Gisin II (β=6).

**Evidence for Gisin I.** facet_max.py, 300 restarts each for r=2,3,4: max ratio 1.0000000000, none above.

**Bob eliminated (exact reformulation).** With W=diag(c,s), c²+s²=1, k=c²−s², z_y=Σ_x M_xy e^{i a_x}:
 sup ‖T‖_F = sup_{a,k} G(a,k),  G = Σ_y sqrt((|z_y|² + k Re z_y²)/2) = Σ_y ‖Σ_x M_xy g_x‖, g_x=(c cos a_x, s sin a_x).
G is concave in k, and jointly convex in (g_1..g_n) (so on any product of convex sets containing the g_x the maximum is at vertices —
a rigorous bounding device for branch-and-bound).

**Profile Φ(k)=max_a G (hsg/profile_k.py, floating point, 60 Nelder–Mead starts per k).**
Unlike CHSH (Φ≡2), both Gisin facets are STRICT for k<1:
 Gisin II: Φ(0)=5.773502692 (=10/√3), Φ(.6)=5.9117, Φ(.9)=5.9804, Φ(.99)=5.99824, Φ(.999)=5.999830, Φ(1)=6.
 Gisin I : Φ(0)=9.555820661, Φ(.6)=9.6204, Φ(.9)=9.8652, Φ(.99)=9.98665, Φ(.999)=9.998667, Φ(1)=10.
The gap is linear in 1−k near k=1 (slopes ≈0.17 and ≈1.33).

**Thin-ellipse limit (derived by hand, checked numerically; hsg/limit_L.py).** Near a classical maximiser ε, a_x=(0|π)+sα_x:
 β − G = s² L(α) + O(s⁴),  L = ½[Σ_x γ_x(1+α_x²) − Σ_{y∈Z} |Σ_x M_xy ε_x (1+iα_x)²|],
Z = zero columns of M^Tε, γ_x = ε_x Σ_{y∉Z} sign((M^Tε)_y) M_xy.
 Gisin I: all 8 tight ε have finite minimisers with rational α (entries ±1, ±1/2, ±1/3), min L = 8/3 or 3; predicted slope 4/3 = observed 1.333. Clean, nondegenerate.
 Gisin II: min L = 2/3 or 1 is approached only as some α→∞ (γ_x=0 for a row: tight EDGES of the cube), predicted 1/3 ≠ observed 0.17:
 the true near-maximisers have one Alice angle generic (e.g. 97.6° at k=.999). The local analysis for Gisin II needs a second regime. NOT done.

**Certificates tried, all fail (floating point, Clarabel).** hsg/sos_tri.py: Lasserre relaxation of the trilinear form
F=Σ M_xy(cos t cos a_x cos θ_y + sin t sin a_x sin θ_y) ≤ β, Laurent monomials of degree ≤2 in 9 unimodular variables, 4 symmetry blocks:
CHSH 2.00000000 ✓., 3×3 example 3.99999948 ✓ (inaccurate status), **Gisin I 10.56506 (β=10), Gisin II 6.51673 (β=6)** — the same value as the
first-level bound of §8 (6.51673² = 42.4678). An enlarged basis (degree 2 plus all z_t z_a z_θ products) was too slow even at 3×3 and was stopped; no result.

**Plan for an exact proof (not done).** Rigorous branch-and-bound on G over (a_1..a_4, t) using the convexity device above with interval arithmetic
for s ≥ s0, plus an analytic lemma for s < s0 (Gisin I: L(α) ≥ 8/3 with explicit O(s⁴) remainder; Gisin II: two regimes). Estimated as days of work, not hours;
cost not yet measured.

## 10. Exact proofs: Gisin I proved; Gisin II proved except a thin sliver (25 Dec 2026)

Notation: W = diag(c,s), τ = c², σ = s² = 1−τ, X = cos a, Y = sin a, P = MᵀX, Q = MᵀY,
G(a,τ) = Σ_y sqrt(τP_y² + σQ_y²) = sup over Bob of ‖Σ M u vᵀ‖_F for planar Alice angles a.  (S) for M ⇔ G ≤ β for all a, τ∈[0,1].
Symmetries: (c,s,a)→(s,c,a+90°) so τ ≥ 1/2 suffices; a→a+180°.

### 10.1 The bound-6 slope discrepancy — resolved
Gisin II has whole FACES of classical maximisers at σ=0: N(X)=‖MᵀX‖₁ = 6 on the 2-faces {X₂=X₃=±1} (X₁,X₄ free) and the edges
{X₁=±1, X₂=−X₃=±1} (X₄ free). My vertex-only expansion (limit_L.py) gave slope 1/3; the edge expansion (limit_L2.py) has infimum
L = 1/3, i.e. slope 1/6 in (1−k), approached as a second angle leaves the vertex scale. Measured (profile_k.py, 150 starts):
(β−Φ)/(1−k) = 0.16765, 0.16698, 0.16677 at 1−k = 1e-4, 1e-5, 1e-6 → 1/6. The earlier "0.17" was simply not yet at the limit.
Gisin I also has tight edges but its minima are at the vertex scale (8/3 and 3), which is why its prediction matched at once.
(An intermediate version of limit_L2.py treated pairs of tight vertices as tight edges even when a column changes sign in between;
fixed — a convex function equal to β at both ends can dip in the middle.)

### 10.2 Rigorous branch-and-bound for τ ∈ [1/2, 1−σ₀]  (hsg/bnb_iv.c; independent: hsg/verify_iv.py main)
Bounding device (new): for fixed τ, G is jointly convex in the unit vectors e(a_x) (sum of norms of linear maps). An arc of the circle
lies in the triangle (two endpoints, intersection of the two tangents), so max over a box ≤ max over 3⁴ = 81 vertex combinations.
For a fixed vertex combination each term is concave in τ, so G(τ) ≤ G(τ_mid) + |ΣdG/dτ|·h (tangent line). No trigonometric functions:
unit vectors are rational points R^k((1−q²)/(1+q²), 2q/(1+q²)), q a double. Interval arithmetic = IEEE double, each operation widened by one ulp.
Sanity: on CHSH (where G ≡ β on a continuum) both programs correctly fail to terminate/prove.
Benchmark first (hsg/bnb_bench.py, floating point): 31,066 boxes (Gisin I) and 5,093,168 boxes (Gisin II) for σ₀=1e-4, under a minute — far
cheaper than my earlier "days" estimate, so I went straight to the rigorous version.
Results of bnb_iv (8 threads; hsg/out/bnb_iv_runs.txt, proof_G1.txt), all "PROVED":
 Gisin I : σ₀=1e-4: 79,788 boxes 0.6 s; 1e-6: 240,392 boxes 1.8 s; 1e-8: 766,040 boxes 6.4 s; 1e-10: 2,606,400 boxes 21.8 s.
 Gisin II: σ₀=1e-3: 1,935,016 boxes; 1e-4: 16,941,096 boxes 123 s; 1e-5: 157,338,888 boxes 1,404 s. (×~9 per decade: the 2-faces.)

### 10.3 Thin-ellipse lemma for σ ∈ [0, σ₁]  (hsg/lemma_iv.c; independent: hsg/verify_iv.py lemma)
For any column z set aside (or none), with the other columns nonzero, c₀ ≤ sqrt(1−σ₁):
 R0 = β − Σ_{y≠z}|P_y|,  R1 = ½Σ_{y≠z}|P_y| − Σ_{y≠z} Q_y²/(2c₀|P_y|).
Using sqrt(c²P²+σQ²) ≤ c|P| + σQ²/(2c|P|) and c ≤ 1−σ/2:  G ≤ β − R0 − σR1 + sqrt(P_z² + σQ_z²).
Since N(X) ≤ β gives R0 ≥ |P_z|, the claim G ≤ β follows from R1 ≥ 0 and 2·R0·R1 ≥ Q_z² (square both sides). This is s-free.
At a tight vertex ε with p_z = 0: R0 = 2Σγ_x u_x exactly (u = q²/(1+q²)) and Cauchy–Schwarz gives Q_z² ≤ 2·S·R0,
S = Σ_x m_x²/(γ_x(1+q_x²)) ≤ mᵀΓ⁻¹m; so R1 ≥ S certifies a whole neighbourhood of the maximiser, where interval arithmetic alone cannot.
(For Gisin I: mᵀΓ⁻¹m = 4 or 14/3 < β/2 = 5; and ½(β − mᵀΓ⁻¹m) = 3 or 8/3 are exactly the limits found in §9.)
Certificates per box: A (N + s₀Σ|Q| ≤ β), B (no column set aside, R1 ≥ 0), C (tight-vertex Cauchy–Schwarz), C′ (generic, R0 > 0).
ERROR FOUND AND FIXED on the way: a first version merged several set-aside columns with Minkowski's inequality in the wrong direction;
the sampling test (lemma_test.py) passed anyway because the inequality is true. The proved programs set aside at most ONE column.
Results: Gisin I, σ₁ = 1e-4: PROVED, 1,329,130 splits; certified boxes A 901,664, B 169,102, C 51,040, C′ 209,372. Also σ₁ = 1e-3 PROVED; σ₁ = 1e-2 fails (lemma too lossy there).
Gisin II: the one-column lemma does NOT terminate (two zero columns at vertices, faces with nested scales). Stopped; no result.

### 10.4 THEOREM (computer-assisted): (S) holds for Gisin I, i.e. ‖Σ M_xy u_x v_yᵀ‖_F ≤ 10 for all unit vectors in the plane.
Proof = §10.2 with σ₀ = 1e-6 (τ ≤ 1−1e-6) + §10.3 with σ₁ = 1e-4 (the ranges overlap) + symmetry τ ↔ 1−τ.
Independent verification: verify_iv.py (Python/numpy, own interval class, different charts, breadth-first, different split rule; reads nothing from the C runs):
 lemma σ₁=1e-4: PROVED, 2,668,792 boxes; main σ₀=1e-5: PROVED, 115,132 boxes, largest leaf bound 9.999999908738383. (hsg/out/verify_iv_G1.txt)
What "proved" rests on: IEEE-754 correct rounding of + − × ÷ sqrt on this CPU/compiler (clang, -ffp-contract=off) and in numpy; my code; the hand
derivations above. NOT formalised in a proof assistant; nobody else has checked it.

### 10.5 Status of 4×4
(S) for 4×4 ⇔ Gisin I and Gisin II (§9: planar reduction, facet reduction, exact enumeration matching Avis–Imai–Ito Thm 9).
 Gisin I: PROVED (§10.4).  Gisin II: PROVED for σ ∈ [1e-5, 1−1e-5]; OPEN for σ < 1e-5 (W within 1e-5 of rank one), where numerics show a positive margin (≥ σ/3).
Plan for the sliver: the 2-face {X₂=X₃=−1}: column 4 handled exactly — with A=u₂+u₃, B=u₂−u₃: Q₄² ≤ 4(A+sqrt(A²−B²)), R0 = 6A, P₄ = 2B ⇒
Q₄²/(2(R0+sqrt(R0²−P₄²))) ≤ 1/3 for ALL scales (hand-proved); R1 ≥ 2/3 on the face. Missing: neighbourhoods of the face boundary (X₁=±1 edge and
corners) where two columns vanish at different scales, and the other tight edges. Tangent-line shares per column (any σ*_z) give valid certificates; needs
a blow-up branch-and-bound in ratio coordinates. Not done.

### 10.6 Proposition G (new constant when one party's vectors are low-dimensional) — proved by hand, sanity-checked (hsg/propG_check.py)
If Alice's vectors lie in R^r, then ‖T‖_F ≤ sqrt(k_r)·β with k_r = (π/r)(Γ((r+1)/2)/Γ(r/2))²:  sqrt(k_2) = π/(2√2) ≈ 1.1107, sqrt(k_3) = 2/√3 ≈ 1.1547, sqrt(k_4) ≈ 1.1781, → sqrt(π/2).
Proof: ‖T‖_F² = max_{G_B} Tr(Mᵀ G_A M G_B) is monotone in G_A (PSD order). For s_x = sign⟨u_x,γ⟩, γ uniform on S^{r−1}: E[ssᵀ] = (2/π)arcsin[G_A], whose
expansion in zonal harmonics has nonnegative coefficients and degree-1 coefficient r(E|γ₁|)² = 1/k_r, so G_A ⪯ k_r E[ssᵀ]. Then
‖T‖_F² ≤ k_r E max_{G_B} Tr(Mᵀ s sᵀ M G_B) = k_r E‖Mᵀs‖₁² ≤ k_r β².  (r→∞ is the √(π/2) of Wu's Prop. 2(ii).)
With Theorem F (extreme Gram matrices have rank r with r(r+1)/2 ≤ n): min(n,m) ≤ 5 ⇒ constant π/(2√2) ≈ 1.1107; min(n,m) ≤ 9 ⇒ 2/√3; min(n,m) ≤ 14 ⇒ 1.1781.
Novelty NOT checked (it is the rank-r little Grothendieck inequality combined with Theorem F; the ingredients are classical).
Check: 2,000 random vector sets per r: min eigenvalue of k_r(2/π)arcsin(G)−G ≥ 1.2e-6 > 0; with 0.98·k_r it is negative for r = 2,3,4.

### 10.7 Negative results this round
* The "vector-valued" strengthening (find a distribution π on product sign functions with E[F⊗F] ⪰ G_A⊗G_B) is FALSE: traces force equality, which would put G_A in the cut polytope.
* Translation-invariant second-moment argument on both sides gives only π²/8 ≈ 1.2337 (worse than Prop. G).
* The tangent-at-σ₀ concavity trick cannot close the thin region (intercept exceeds β by ~ s₀|Q|/2 near vertices).

## 11. Gisin II thin region proved; 4×4 complete (computer-assisted); audit; novelty (25 Dec 2026)

### 11.1 Tight faces (hsg/tight_faces.py, exact)
At σ=0, G = N(X) = ‖MᵀX‖₁ on the cube. A face of the cube (pattern in {+1,−1,0}ⁿ, 0 = free) is TIGHT if N ≡ β on it
(⇔ N = β at its centre and at its vertices, by convexity). Gisin II: 25 tight faces up to global sign (8 vertices, 14 edges, 3 two-faces;
all 16 sign vectors are maximisers). Gisin I: 16 (8 vertices, 8 edges).
For a tight face Φ with pinned set T (signs ε_T) and free set F:
 type-II columns: identically zero on Φ (then M_xy = 0 for x∈F and Σ_T M_xy ε_x = 0);
 type-I columns: the others; each has a constant sign sig_y on the relative interior (a sum of |affine| that is constant forces each term affine);
 γ_x := ε_x Σ_{y∈I} sig_y M_xy for x∈T. Then Σ_I sig_y P_y = β − 2Σ_T γ_x u_x for ALL X (it is affine in X, equals β on Φ, so its
 coefficients on free coordinates vanish), where X_x = ε_x(1−2u_x), u_x = q_x²/(1+q_x²). Also γ_x ≥ 0 (move X_x alone: N ≤ β).

### 11.2 Face certificate (exact, valid for every σ∈[0,1])
Chart: X_x = ε_x(1−2u_x), Y_x = ε_x w_x, w = 2q/(1+q²), q∈[−1,1]; note w² = 4u(1−u) ≤ 4u.
If at a point (i) the chart signs agree with Φ on T, (ii) every type-I column has sign sig_y, and (iii)
   R1 := Σ_{y∈I} (|P_y|/2 − Q_y²/(2|P_y|)) ≥ ρ_Φ,
then G(a,σ) ≤ β for all σ∈[0,1]. Proof. Each f_y(σ) = sqrt((1−σ)P_y²+σQ_y²) is concave in σ (square root of an affine function), so
f_y(σ) ≤ f_y(0) + σ f_y′(0) = |P_y| + σ(Q_y²−P_y²)/(2|P_y|) for y∈I. Summing and using 11.1: Σ_I f_y ≤ β − R0 − σR1, R0 := 2Σ_Tγ_xu_x.
For y∈II: f_y ≤ sqrt(P_y²+σQ_y²), with P_y = −2Σ_T m_xy u_x, Q_y = Σ_T m_xy w_x (m_xy = M_xy ε_x; pinned coordinates only).
MODEL INEQUALITY for Φ with constant ρ_Φ:   Σ_{y∈II} sqrt(P_y²+σQ_y²) ≤ R0 + σρ_Φ   for all q_T and all σ ≥ 0.   Then G ≤ β − σ(R1−ρ_Φ) ≤ β. ∎
(For II = ∅ take ρ_Φ = 0: the certificate is just R1 ≥ 0.)

### 11.3 Model inequalities (hsg/models.py; rigorous interval branch-and-bound on a sphere)
The left side is convex in each w_x and |w_x| ≤ 2√u_x, so it suffices to take w_x = 2z_x, u_x = z_x², z∈R^T (any signs). Dividing by 2:
   Σ_{y∈II} sqrt((m_y·z²)² + σ(m_y·z)²) ≤ Σ_T γ_x z_x² + σρ/2   ∀z, σ ≥ 0.        (z² = coordinatewise squares)
Homogeneous under z→λz, σ→λ²σ. Coordinates outside the support of all type-II columns only increase the right side (γ ≥ 0): drop them.
One column, intercept a ≥ |P|: sqrt(P²+σQ²) ≤ a+σb ∀σ≥0 ⇔ Q² ≤ 2b(a+sqrt(a²−P²)) (square; the quadratic in σ is ≥0 iff 2ab ≥ Q² or its discriminant ≤ 0).
 single column (needs γ_x ≥ |m_x|): a = Σγz², ρ = sup_z Q²/(a + sqrt((a−P)(a+P))).
 two columns, one of them e_j − e_i ("pair"): give the pair the intercept k(z_i²+z_j²), k∈{1, 9/8, …, 3}; then its b ≤ 1/(2k), because
   a²−P² = k²(z_i²+z_j²)² − (z_j²−z_i²)² ≥ 4k²z_i²z_j², so a+sqrt(a²−P²) ≥ k(|z_i|+|z_j|)² ≥ k(z_j−z_i)²  (or its exact value where computable);
   the other column gets a = Σγz² − k(z_i²+z_j²) and needs a ≥ |P| on the box, checked as a∓P ≥ 0 (linear forms in z² with exact coefficients).
   ρ ≤ sup_z min_k [ρ_other(k) + ρ_pair(k)].
Why the family in k is needed: the pair column lives at the scale of (z_i,z_j), the other at the scale of all coordinates; a fixed split gives 3 > 8/3.
PROVED constants (models.py output): single γ=(3,3), m=(−1,1): ρ ≤ 0.38 (26 boxes; exact value 1/3 by hand);
 single γ=(3,1,1,1), m=(1,1,−1,−1): ρ ≤ 2.04 (16,996 boxes); pair γ=(2,2,2), m=(2,−1,−1): ρ ≤ 2.38 (5,483 boxes);
 pair γ=(1,2,2,1), m=(1,−1,−1,1): ρ ≤ 2.38 (315,092 boxes). Floating-point estimates of the sups: 0.3333, 1.9998, 2.336, 2.334.
(Margins: near the corresponding faces R1 ≈ 2/3, 3, 8/3, 3.)
Bug found and fixed: a rounded-down lower bound of an exactly-nonnegative form came out as −5e-324 and blocked the proof; now clamped at 0 when all coefficients are ≥ 0.

### 11.4 The thin-region program (hsg/lemma2.py) and result
Per box of q (8 charts, ε₁=+1): certificate A (σ ≤ σ₁ only): N + Σ_y min(s₀|Q_y|, σ₁·max(0, Q_y²/(2|P_y|) − |P_y|/2)) ≤ β;
FACE (11.2) for every tight face compatible with the chart; C1 (one column set aside, §10.3 without the c₀ approximation).
RESULT (hsg/out/lemma2_G2.txt): Gisin II, σ₁ = 2e-5: PROVED; 64,093,392 boxes examined; split 32,046,632; certified A 24,738,492, FACE 6,807,928, C1 500,340; 117 s.
Failed first attempt: with certificate A = N + s₀Σ|Q| only, the search did not finish (7.2M open boxes at width 1/64, all at generic points with N within ~1% of β);
the per-column minimum fixed it.

### 11.5 THEOREM (computer-assisted). (S) holds for Gisin II (β = 6), hence — with §9, §10.4 — for ALL real 4×4 matrices M:
   ‖Σ_xy M_xy u_x v_yᵀ‖_F ≤ max_{s,t=±1} sᵀMt   for all unit vectors u_1..u_4, v_1..v_4 (any dimension).
Chain: Theorem F (planar suffices for n,m ≤ 5) → facet reduction → 4 facet classes (exact enumeration; Avis–Imai–Ito Thm 9; auditor's adjacency check)
→ trivial (immediate), CHSH (identity), Gisin I (§10.4), Gisin II (bnb_iv σ₀=1e-5 [157,338,888 boxes] + lemma2 σ₁=2e-5 + symmetry).
By Theorem B (n×N reduces to n×2^(n−1)) this does NOT yet give 4×N: that needs 4×8 facets.
Status of verification: see 11.7. Not formalised; not externally reviewed.

### 11.6 Independent audit of §8–§10 (separate agent, own code; 25 Dec 2026) — no ERROR found
* Facet completeness re-verified by adjacency decomposition (ridges: trivial 684, CHSH 1,572, Gisin II 39, Gisin I 16; no new class).
* bnb_iv.c, lemma_iv.c, verify_iv.py read line by line; C runs reproduced (identical box counts for bnb; lemma certificate counts differ by 4 because the s₀ argument
  of my recorded run — 1.0000001e-2 — was not written down; totals agree).
* GAP (repaired): certificate C replaces Σ_{m_x≠0}γ_xu_x by Σ_x γ_xu_x, which needs γ_x ≥ 0 for rows with m_x = 0. True: at a tight vertex, moving X_x alone gives
  N = β − 2γ_xu + 2|m_x|u ≤ β, so γ_x ≥ |m_x| ≥ 0. (This line is now part of the proof; it also shows C can never fire for Gisin II, where mᵀΓ⁻¹m = 10/3 > 3.)
* NITs: "sup over Bob for fixed a" in §10 should say the joint supremum over (a,τ); "‖T‖_F² = max_{G_B}" should be "≤"; the C programs do not check that all
  threads started (irrelevant to the recorded runs: examined = 2·leaves − 2048 holds); asserts would be disabled under python -O; the facet-reduction sentence should
  spell out the polar-body argument (f a seminorm, β the support function of a full-dimensional symmetric polytope).
* Falsification attempts: 40M random points, 40M multi-scale thin-ellipse points, 3,000 BFGS and 2,000 Nelder–Mead runs per matrix, 6,000 points at 80 digits: no violation.
* Caveat stated by the auditor: verify_iv.py is an independent IMPLEMENTATION, not an independent proof — it shares the hand derivations.

### 11.7 Novelty of Proposition G (separate agent, web search; 25 Dec 2026)
KNOWN INGREDIENT: the PSD domination G ⪯ k_r E[ssᵀ] with exactly k_r = πγ(r)/2 is Lemma 1 of Briët, de Oliveira Filho, Vallentin, "The positive semidefinite
Grothendieck problem with rank constraint", ICALP 2010 (arXiv:0910.5765), and is sharp (Briët–Buhrman–Toner, arXiv:0901.2009, Thm 3). A withdrawn arXiv:2106.11290
(Hildebrand) notes the rank-dependent Nesterov bound was already theirs. The extreme-rank bound is Li–Tam / Grone–Pierce–Watkins.
APPARENTLY NEW: applying it to Wu's Eq. (21) with the extreme-rank bound (constant π/(2√2) for min(n,m) ≤ 5, 2/√3 for ≤ 9). It must be presented as a corollary with
full credit to Briët et al., not as a new inequality. NOTE: for min(n,m) = 4 it is superseded by 11.5 (constant 1 when both are 4; Wu had ≤ 3).
For (S) itself with n,m ≥ 4: no proof, counterexample or partial result found (arXiv listing: v2 of 14 Dec 2026, no v3; 1 unrelated citation; the public Lean target
is still undecided with no proof PRs). Not checked: Google Scholar "cited by", full Zenodo/MathOverflow search, several primary sources.

## 12. The 4×N case: (S) for min(n,m) ≤ 4 (computer-assisted; verification in progress) (25 Dec 2026)

### 12.1 Finite reduction of 4×N (hsg/rays4.py, exact arithmetic) — refines Theorem B
Fix n = 4 Alice vectors and W. h_E(m) := ‖Wᵀ Σ_x m_x u_x‖ is a seminorm on R⁴. (S) for all N, M, v reads: for every finite family of columns m_y,
   Σ_y h_E(m_y) ≤ max_a Σ_y |⟨a, m_y⟩|   (a over the 8 sign patterns up to sign).
The 8 hyperplanes a^⊥ cut R⁴ into pointed polyhedral cones; on each cone every |⟨a,·⟩| is linear. Write m_y = Σ_j t_yj r_j (t ≥ 0) over the extreme rays r_j of its cone:
h_E(m_y) ≤ Σ_j t_yj h_E(r_j) (convexity, homogeneity) and |⟨a,m_y⟩| = Σ_j t_yj |⟨a,r_j⟩|. So it suffices to take columns μ_j r_j, μ ≥ 0, r_j ranging over the RAYS.
Rays = lines orthogonal to three independent sign patterns: exactly 20 up to sign: the 12 vectors e_i ± e_j and the 8 sign patterns.
For fixed E the inequality Σ_j μ_j h_E(r_j) ≤ max_a (Aμ)_a, A_aj = |⟨a,r_j⟩|, is linear in μ on the polytope Π = {μ ≥ 0, Aμ ≤ 1} (bounded), so it only needs the VERTICES of Π.
cddlib (exact): Π has 988 vertices (987 nonzero); up to row permutations/sign flips (column order/sign irrelevant) the matrices M_μ = [μ_j r_j] form 26 classes
(hsg/out/rays4_classes.json): 2 with one column, 4 with two, 3 with three, 5 with four, 2 with five, 4 with six, 4 with seven, 2 with eight columns; β from 2 to 16.
⇒ (S) for ALL 4×N matrices ⇔ (S) for these 26 matrices (Alice planar by Theorem F; Bob arbitrary).
Remark: columns of the Gisin facets are not all rays (e.g. (2,1,1,0) = (1,1,0,0)+(1,0,1,0)); the 4×4 facets are implied by the ray matrices.

### 12.2 General model prover (hsg/models2.py)
Faces of these matrices can have three type-II columns, so models.py (≤ 2 columns, one a pair) is replaced by a general recursive prover. Model(γ, cols), γ_x ≥ Σ_y|m_xy|,
P_y = m_y·t, Q_y = m_y·z, t = z², R = γ·t, S = R − Σ|P_y| ≥ 0. Certificates per box of directions:
 (i) shares a_y = |P_y| + θ_y S (θ ≥ 0, Σθ ≤ 1; any choice valid): ρ ≤ Σ_y Q_y²/(a_y + sqrt(θ_yS(2|P_y| + θ_yS)));
 (ii) nesting: OUTER columns with definite sign s_y take a_y = |P_y| (cost Q_y²/|P_y| each); the NESTED columns face Model(γ − Σ_outer s_y m_y, nested), proved recursively:
      ρ ≤ Σ_outer Q_y²/|P_y| + ρ(sub-model). (γ′ = γ − Σ s_y m_y satisfies γ′·t = R − Σ_outer|P_y| and γ′_x ≥ Σ_nested |m_xy|.)
Targets: floating-point estimate + 0.04 (0.01 for nested), raised in steps of 0.03 if the search gets stuck (a larger constant is weaker but valid).
Re-proves the four §11.3 constants (0.38, 2.04, 2.39, 2.39). lemma2.py now calls models2.constant for every face.
lemma2.py also gained certificate FA: with a face's type-I signs fixed on the box, N = β − R0 + Σ_II|P_y| exactly, so G ≤ β if R0 − Σ_II|P_y| ≥ ex
(ex as in A). This removes the dependence on free coordinates: Gisin II thin region now takes 487,384 boxes (3 s) instead of 64,093,392.

### 12.3 Results for the 26 classes (hsg/run4N.py; outputs in hsg/out/4N/)
Main region, bnb_ivm (bnb_iv generalised to 4×NC; now refuses to print PROVED unless all initial boxes were processed), σ₀ = 1e-3:
 PROVED for 23 classes; FAILS (as it must) for classes 02, 05, 07, which are CHSH-type with G ≡ β on a continuum. Those have ≤ 3 columns.
Classes with ≤ 3 columns (00–08): (S) holds by Wu's Prop. 2(iii) (min(n,m) ≤ 3: Barahona–Mahjoub facets + the CHSH identity). Not re-proved here.
Classes with ≥ 4 columns (09–25), thin region, lemma2: PROVED with σ₁ = 2e-3 for all except class 14; class 14: PROVED with σ₁ = 2e-4, and main region PROVED with σ₀ = 1e-4
(39,877,128 boxes, 329 s). Box counts per class in hsg/out/4N/summary_*.txt (largest: class 15 thin 542,784; class 16 thin 553,348; class 14 main 4,306,064 at 1e-3).
Failures on the way (recorded): lemma2 without FA did not finish on class 14; a nested sub-model's +0.04 slack made a parent target unprovable (fixed by the retry rule).

### 12.4 THEOREM (computer-assisted; my programs only so far). For every real 4×N matrix M and all unit vectors,
   ‖Σ_xy M_xy u_x v_yᵀ‖_F ≤ max_{s,t=±1} sᵀMt.   Hence (S) holds whenever min(n,m) ≤ 4 (Wu: ≤ 3).
Equivalently (Wu Prop. 2(v), Theorem A): a two-qubit state with correlation tensor diag(c,s), c²+s² ≤ 1, gives LOCAL correlations whenever one party has at most 4
planar settings (the other any number).
Status: proved by bnb_ivm + lemma2 + models2 (single implementation for the general model prover and for the 4×N classes) — independent verification pending (12.5).

### 12.5 Independent verification of §11 and §12 (two separate agents, own code; files in hsg/indep/ and hsg/indep4N/) — no ERROR found
Gisin II thin region (σ ≤ 2e-5): re-derived §11.1–11.4 (all CONFIRMED) and re-proved with its own C programs (own interval header, different chart z = sin(θ/2),
own model constants 0.375, 2.0625, 2.375, 2.375): PROVED, 92,442,840 boxes. Falsification attempts on the model inequalities (30M samples each) and the certificates
(224,553,252 + 77,979,244 pointwise tests): 0 violations.
4×N (second agent; did not read my implementations):
* Reduction §12.1 re-derived (CONFIRMED) and recomputed with its OWN exact integer double-description code: 20 rays, 988 vertices, 26 classes — identical to rays4_classes.json.
* Classes 00–08 (≤ 3 columns): each has an exact decomposition M = Σλ_kF_k into trivial and CHSH matrices with Σλ_kβ(F_k) = β(M), so (S) follows from the seminorm
  property and the CHSH identity alone (hsg/indep4N/compare_out.txt). The citation of Wu's Prop. 2(iii) is therefore not needed for the 4×N theorem.
* Classes 09–25: thin region PROVED for σ ≤ 2e-3 for all 17 (own recursive model prover: 45 face models, 118 with sub-models; own thin program), and main region
  PROVED for τ ∈ [1/2, 0.999] for all 17 (own program). Box counts per class in hsg/indep4N/thin_summary_2e-3.txt and main_summary_0.999.txt.
* Mutation test: with the claim tightened to β − 0.9·gap the main program still proves classes 9, 19, 25, and with β − 1.1·gap it refuses (as it should).
* Falsification on all 26 matrices: 52M random points, 52M thin-ellipse points, 7,800 optimisation runs, 10.4M evaluations with random vectors in dimensions 2–5: none above β (max 3.6e-15).
My own cross-checks: verify_iv.py main (Python) PROVED τ ≤ 0.999 for all 17 classes (hsg/out/4N/summary_verifymain_*.txt) and for Gisin II (1,460,680 boxes);
lemma2 σ₁ = 2e-3 PROVED for all 17 classes incl. class 14 (156,672,736 boxes with LEMMA2_MAXOPEN=4e7; the verifier needed only 10,883,784) and for Gisin II (2,446,784 boxes).
So every one of the 17 classes now has ≥ 2 independent rigorous proofs of both regions, with overlapping ranges.

CORRECTIONS from this verification:
* **"exact rational cddlib" was WRONG.** The installed pycddlib-standalone has no GMP build: it converts Fractions to floats. This affects facets44_exact.py (§9) and
  rays4.py (§12.1). Consequences: (a) the 988 vertices/26 classes are confirmed by the verifier's exact integer enumeration, and every class matrix's β is recomputed
  exactly by each prover, so §12 stands; (b) the 4×4 facet list (27,968 facets, 4 classes) is a floating-point enumeration, corroborated by Avis–Imai–Ito Thm 9, by the
  exact rank check of the class representatives, and by the first auditor's adjacency check — but it is NO LONGER NEEDED: the 4×4 case follows from the 4×N theorem.
* Faces can have up to FOUR type-II columns (classes 22, 24), not three as §12.2 said; models2.py handles any number.
* §12.3 said class 14's thin region was only proved to 2e-4; it is proved to 2e-3 by both programs.

### 12.6 What the 4×N theorem rests on (unchanged caveats)
(1) the extreme-rank theorem for correlation matrices (Li–Tam; Grone–Pierce–Watkins) — cited, not re-proved; (2) IEEE-754 correct rounding on this machine;
(3) the hand derivations of §10–§12, re-derived by three separate agents but all within this project; (4) the programs. Not formalised in a proof assistant; not seen by anyone outside.

### 12.7 Toward n ≥ 5 (not done)
The reduction of §12.1 works for any n: rays of the sign-pattern arrangement (hsg/rays_n.py: n=3: 6 rays; n=4: 20; n=5: 140 of three types) and vertices of Π.
For n = 5 Theorem F still gives planar Alice vectors. A floating-point cddlib enumeration of the vertices of Π for n = 5 did NOT finish in 15 minutes (stopped; no count).
It needs a symmetry-aware enumeration (group of order 3,840); number of classes and total cost unknown. For n ≥ 6 Alice's vectors are no longer planar (rank 3).

## 13. Manuscript; structure of the 26 classes: CHSH-implied classes and five atoms (25–26 Dec 2026)

### 13.1 Manuscript
paper/hsg4N.tex (+ tables generated by paper/make_tables.py from the recorded outputs; Table 2 re-verified exactly on generation). No LaTeX compiler on this machine:
the source is checked structurally only (balanced braces/environments, references, citations) and by an independent referee agent. NOT compiled.

### 13.2 Elementary implications (new, exact)
If B satisfies (S) then so does any F obtained from a row-symmetric image of B by adding columns (with signs) into common columns (triangle inequality for h).
So M satisfies (S) whenever M = Σλ_kF_k entrywise with Σλ_kβ(B_k) = β(M). LP dual: max ⟨M,Z⟩ over {Z : Σ_j max_y|⟨b′_j,z_y⟩| ≤ β(B) for all base B and row images B′} equals β(M).
* hsg/chsh_lp.py (base = trivial + CHSH; dual rationalised and verified exactly): classes 0–13 (all with ≤ 4 columns) ARE implied by CHSH; classes 14–25 are NOT
  (CHSH-relaxation maxima 22/3, 10, 28/3, 16, 14, 12, 34/3, 28/3, 14, 20, 12, 16 against β = 6, 8, 8, 14, 12, 10, 10, 8, 12, 16, 10, 12).
  So the earlier computer proofs of classes 9–13 were unnecessary (they are kept as checks). Example: class 11 is the 8-cycle (chained inequality) = sum of three CHSH matrices.
* hsg/implied_exact.py (exact rational certificates in hsg/out/implied_certificates.json, all VERIFIED): classes 16, 17, 18, 19, 20, 22, 23 follow from the FIVE ATOMS
  14, 15, 21, 24, 25 and CHSH (2–3 terms each).
* hsg/implied.py (floating point): each of the five atoms is irreducible — not implied by CHSH and the other eleven hard classes (LP values 7, 9, 26/3, 32/3, 64/5).
⇒ (S) for all 4×N matrices ⇔ five explicit inequalities for points g_x = Wᵀu_x (listed in the manuscript, Section 5), e.g.
  atom 25:  Σ over the 8 sign patterns ε of ‖g_1 + ε_2g_2 + ε_3g_3 + ε_4g_4‖ ≤ 12   (a vector-valued Khintchine-type inequality; equality for rank-one W, equal vectors).
All twelve hard classes were proved by computer anyway, so seven of the computer proofs are now redundant cross-checks.
Tried and failed: a quick analytic proof of atom 25 by Cauchy–Schwarz on Bob's side gives 16, not 12.

### 13.3 5×N reconnaissance (sampling, floating point; NOT enumeration)
hsg/pi_sample.py: LP with random objectives over Π_n, vertices verified exactly, classified under signed row permutations.
Calibration n = 4: 6,000 samples find 22 of the 26 classes. n = 5 (140 rays): the number of distinct classes grows linearly with the number of samples
(2,098 after 3,600; 3,098 after 5,400) — the vertex classes of Π_5 are far too many to treat one by one. The atoms idea (13.2) is therefore the route for n = 5: see 13.4.

### 13.4 5×N atom reconnaissance — stopped (priority: the 4×N manuscript)
hsg/implied5.py on 150 sampled 5-row extreme matrices (of 3,419 classes found in 6,000 samples; 3,258 seen once): only 12 are implied by CHSH and the five 4-row atoms;
138 are not (LP value/β: median 1.083, max 1.127). Adding the first hypothetical 5-row atom removed only one of them. The greedy count was stopped after one step
(about 9 minutes per step); no estimate of the number of 5-row atoms was obtained. Reading: n = 5 is not a small extension of n = 4.
