# Referee 2: is the flag-space proof right?

**28 December 2026.** A fresh agent, given referee 1's part 3 and asked to break it. I wrote my own code from the eleven-dimensional equations and used none of referee 1's matrices. No specialist has checked this.

## Verdict

**The proof holds, and its one weak step is now closed.** Referee 1 fitted the key formula and tested it. I computed the same determinant symbolically, with no fitting, and got exactly the same formula.

| Step | Ruling |
| --- | --- |
| (a) The rational curve covers every solution | **PROVED** |
| (b) 15 physical modes in the 8, as 12 + 3, at every point | **PROVED** |
| (c) The formula for ρ(u) | **PROVED WITH COMPUTER ALGEBRA** |
| (d) ρ is never zero, so there's always a mode below −4 | **PROVED WITH COMPUTER ALGEBRA**. It no longer needs Sturm's root count |
| (e) The margin: always a mode below −4.45 | **PROVED WITH COMPUTER ALGEBRA**. The best possible margin is −4.45276 (NUMERICAL) |
| (f) λ = 9 − √33 and m²L² = 30 − 6√33 | **PROVED WITH COMPUTER ALGEBRA**, two ways |
| (g) "The three-scalar potential in 2610.08939 leaves out a fourth singlet" | **True, but it needs fairer wording.** The paper never gives a mass at (2, 2) |

## What needs changing

1. **The remark about 2610.08939 needs its context.** See part g. The omission is real, but it doesn't change any claim the paper makes about its dark bubble points.
2. **"Fitted and tested" is out of date.** Referee 1's text and the README can now say the formula is computed exactly. The chance-of-error argument isn't needed.
3. **"If the number of modes jumps at a special point, continuity carries the result across" isn't needed.** The number never jumps.
4. **"A match, not a derivation" at (4, 4) is out of date.** The mass 40 − 8√33 is now an exact root there.
5. **Don't call this a hand proof.** The determinant has 35,460 terms. A person can check the argument and the final sign test, but not the determinant.

I found no error in referee 1's mathematics in part 3.

## The theorem

**Setting.** Eleven-dimensional supergravity on AdS5 × SU(3)/U(1)², with an SU(3)-invariant metric and four-form flux. The metric is A1, A2, A3 on the three root planes. The flux is G = *(f1 j1 + f2 j2 + f3 j3) with f1 + f2 + f3 = 0. This is the family in section 3 of [2610.08939](https://arxiv.org/abs/2610.08939), with A_i its α_i². L is the AdS5 radius and −4 is the stability bound on m²L².

**Theorem.** Every such solution has a scalar in the adjoint (the 8) of SU(3) with m²L² < −4.45. So every one breaks the bound and is unstable.

## The proof

### Step 1. The solutions form a rational curve

The Einstein equations are linear in f1², f2² and f1f2. Solving them leaves one condition, f1² f2² = (f1f2)², which is the paper's Σ = 0. It depends only on e1, e2, e3, the symmetric functions of the A_i. Scale so that e1 = 1.

Put e3 = t(5 − 22e2). Then Σ is (5 − 22e2)²/9 times

4(1728t² + 80t + 1) e2 − (1620t² + 76t + 1).

The first bracket has negative discriminant, so it's never zero, and each t gives exactly one e2. If 5 − 22e2 = 0, then Σ = 0 forces e3 = 0, which isn't a metric. So **every solution has exactly one t**. With t = −(u − 26)/27(u − 48), a one-to-one change of variable:

- e2 = (u² − 8u + 720) / 4(u² + 512)
- e3 = (u − 26)(u² − 88u + 2800) / 54(u − 48)(u² + 512).

The A_i are the roots of x³ − x² + e2 x − e3. Its discriminant is

4(u − 26)² (u − 8)(u² − 72u + 800)(3u² + 20u + 1808) / 27(u − 48)²(u² + 512)³.

The last two quadratics are always positive. Three positive roots need this to be at least zero, with e3 > 0. That leaves exactly

**8 ≤ u ≤ 36 − 4√31 ≈ 13.729, and u ≥ 36 + 4√31 ≈ 58.271, including u = ∞.**

**The fluxes are real on both.** Σ f_a²/A_a² = 2(8e2 − 1)/e3 is positive, because 8e2 > 1 for every u. By symmetry, f1² f2² = (f1f2)² ≥ 0 holds for every pair of the f_a², so no two have opposite signs. Since their weighted sum is positive, none is negative.

| Point | u |
| --- | --- |
| (2, 2), Kähler-Einstein | 8 |
| Corner of the curved triangle, (1, 5.784) up to symmetry | 36 − 4√31 |
| (4.627, 4.627) on the boomerang | 36 + 4√31 |
| p2 = (3.55091, 6.34568) | 59.2867 |
| p1 = (2.87736, 6.65331) | 385.968 |
| (4, 4) | ∞ |

The six orderings of the A_i give the paper's four components. The first piece makes the triangle and the second makes the three boomerangs. A single flux f_a vanishes at the two ends 36 ± 4√31 and once inside the second piece, near u = 87. Nothing below divides by a flux.

### Step 2. The modes

Use h_μν = −⅓ g_μν h φ, h_mn φ and c_mnp φ, where φ is a function on AdS5 and h = h^m_m. The linear equations are

- m² h_mn = −∇²h_mn + 2∇^p∇_(m h_n)p + ⅔∇_m∇_n h − 2δS_mn
- m² c_npq = −∇^m[(dc)_mnpq − ⅓h G_mnpq − (h acting on each index of G)]
- ∇^m h_mn + ⅓∇_n h = (1/6) c^pqr G_npqr and ∇^m c_mnp = 0,

with S_mn = (1/12)G_mpqr G_n^pqr − (1/144)g_mn G². I derived these again and they agree with referee 1 and the blind agent. The Chern-Simons term drops out because its variation has too many internal legs.

**No mode is a gauge artefact.** Keeping this form needs ξ_μ = χ∇_μφ and ξ_m = −∇_mχ φ, with χ∇_μ∇_νφ proportional to g_μν φ. If χ depends on the internal space, φ must obey ∇_μ∇_νφ = g_μν φ/L². That's a finite set of functions, not a whole field, and it has m²L² = 5. If χ is constant or zero, or in the three-form's own gauge freedom, h_mn and c_mnp don't change. So nothing below the bound can be gauge, at any point on the curve.

**The count.** In the 8, the invariant 0-, 1-, 2- and 3-forms and symmetric tensors number 2, 6, 12, 16 and 12. There's no harmonic form in the 8, since harmonic forms are SU(3)-invariant.

- So the ranks of d are 2, 4 and 8 for any metric, and there are 16 − 8 = 8 co-closed three-forms.
- The first constraint has rank 5 on the metric part. Conjugation splits this as 3 + 2. The rank-3 part has a minor 280/9A1A2A3. The rank-2 part has three minors proportional to A1 − A2 − A3, A1 − A2 + A3 and A1 + A2 − A3, which can't all vanish. The lost sixth condition is the Killing vector.
- That leaves 8 + 12 − 5 = 15 modes, **12 of one conjugation parity and 3 of the other, for all positive sizes and any fluxes**. Nothing changes where sizes coincide or a flux vanishes.

**Every m² is real.** Let N = |h_mn|² + ⅓h² + ⅓|c|², which is positive on real fields. On the 12 modes, the operator is symmetric with respect to N and keeps the constraints. It also satisfies the one Einstein equation we didn't use. All three are exact identities on the curve, checked by polynomial division ([referee-2-matrix.py](referee-2-matrix.py)).

### Step 3. The determinant

Solving the constraints on the 12 modes needs only constants and products of the A_i as pivots. It gives an explicit 12 × 12 matrix, polynomial in f1, f2, A_i and 1/A_i. Define

ρ_s = product over the 12 modes of (s + m²L²/4).

[referee-2-rho.py](referee-2-rho.py) expands this in A1, A2, A3, f1 and f2. It then puts in the solved fluxes and reduces modulo the cubic of step 1, with u kept as a symbol. **All dependence on the individual A_i cancels exactly.** What's left is

ρ_1(u) = −(u² + 512) P(u) / (u − 48)⁷ (u² − 16u + 928)¹²,

where P has degree 29 and whole-number coefficients. It equals referee 1's stored polynomial as an identity in u. The same holds for his formula at s = 4.45/4.

### Step 4. The sign

Here's a check anyone can do on the final polynomial. Take the whole numerator, −(u² + 512)P(u).

- Put u = 58 + y. **All 32 coefficients are negative**, so it's negative for u ≥ 58. The denominator is positive there.
- Put u = (8 + 14y)/(1 + y) and multiply by (1 + y)³¹. **All 32 coefficients are positive**, so it's positive for 8 ≤ u ≤ 14. The denominator is negative there.

So ρ_1 < 0 on both pieces, ends included. At u = 8 it's −17,107,200. As u → ∞ it tends to −6,722,448,425, so nothing goes wrong at (4, 4) either. A negative product of 12 real numbers has an odd number of negative factors, so some m²L² is below −4.

**The same two sign patterns hold for s = 4.45/4.** So some m²L² is below −4.45. ∎

## The exact masses

[referee-2-curve.py](referee-2-curve.py) finds the full polynomial whose roots are the 12 values x = m²L².

- **At (2, 2):** x(x − 16)(x − 20)(x − 32)(x − 40)(x − 56)(x² − 60x − 288)(x² − 48x + 48)(x² − 28x + 64). The lowest root is **30 − 6√33 = −4.46738**. This doesn't use the formula in 0810.2707.
- **As a check through 0810.2707:** the co-closed primitive (1,1)-forms in the 8 have Laplacian/c² with polynomial (λ − 8)(λ − 12)(λ² − 18λ + 48). So λ = 9 ± √33. As (2√33 − 4)² = 16λ + 4 at the lower root, the paper's formula gives the same mass.
- **At (4, 4):** (x − 72)(x − 40)²(x − 24)³(x − 16)²(x² − 80x − 512)(x² − 56x + 256). The lowest root is **40 − 8√33 = −5.95650**.

## Comparison with the blind agent's code

At 30 values of u, 16 on the first piece and 14 on the second:

- all 15 masses agree with [blind-spectrum.py](blind-spectrum.py) to 9 × 10⁻¹¹
- the product of my 12 factors agrees with the formula to one part in 10¹¹
- exactly one mode is below −4 at every point. That it's only one is NUMERICAL.

**The margin is nearly the best possible.** The lowest mode comes closest to the bound at u = 9.6002, or s = (1.3986, 3.2017). There it's −4.45276, which matches the blind agent's −4.4528.

## (g) The fourth uniform mode

**The physics is right.** The invariant three-form ψ̃ gives a fourth SU(3)-singlet. In the exact 4 × 4 matrix it mixes with the three sizes through terms like 8f1/A2A3, so it can't be dropped when there's flux. I put the paper's own potential and field-space metric into code:

| Point | Paper's three scalars | True four |
| --- | --- | --- |
| (2, 2) | −12, 8, 24 | −4, 8, 24, 36 |
| (4, 4) | 8, 13.65, 28.12 | 8, 8, 24, 48 |
| p1 | 1.96, 14.35, 31.54 | 1.95, 8.27, 25.30, 55.37 |
| p2 | 2.39, 18.93, 41.15 | 2.11, 18.43, 27.87, 50.57 |

**What the paper says** (section 3, "Comments on perturbative stability"):

- "we now use the scalar potential from dimensional reduction to determine the masses of the three scalar modes"
- "Focussing on the instability region of the upper-right boomerang"
- "a more complete study of the perturbative spectrum would require carrying out a full KK reduction".

It never mentions the fourth singlet, and never calls the three-scalar model a consistent truncation. It isn't one: moving the sizes at fixed flux numbers pushes on ψ̃. Using the flux numbers with a harmonic G amounts to holding ψ̃ at the minimum of its potential. That's fine for finding solutions, but it shifts the masses.

**So it's neither our misreading nor a deliberate truncation that they explain.** But −12 is our number, not theirs. They discuss masses only near the boomerang.

**Their conclusions there survive:**

- ψ̃ has a positive mass term. So the two calculations have the same number of negative and zero modes. Their massless points and their "masses squared are positive" stretch are right, and p1 and p2 are inside it.
- "Not all solutions satisfy the BF-bound there" is right too. The true uniform mode is below −4 for u between 64.70 and 161.50.
- When the lowest mode is negative, their method always puts it too low. So it exaggerates instability and can't hide it.

**One sentence of theirs is too broad.** The discussion says "such zero-mode instabilities are absent in the flag manifold construction". By their own section 3, that can only mean the part of the boomerang near p1 and p2. *[Added 28 December 2026: this cuts the sentence short. It goes on "but a full KK analysis would of course be needed to establish this rigorously", so the authors were careful about it, and "too broad" is unfair to them.]*

**Suggested wording for us:** "The paper's three-scalar potential doesn't include a fourth uniform mode, from the three-form, which mixes with the sizes. This changes the masses but not their signs, so the paper's conclusions near p1 and p2 stand. Used at (2, 2), which the paper doesn't do, it would give −12 instead of −4."

**Two slips in the paper, neither of which affects its results:**

- A footnote puts the Kähler-Einstein points on the boomerangs. They're on the curved triangle. The blind agent is right about this.
- The polynomial for p1 and p2 should start with +2584, not −2584. As printed it has no root near 6. With the sign changed it gives the paper's own p1 and p2.

## What rests on what

- **Exact:** steps 1 to 4 and all the closed-form masses.
- **On a computer:** the matrix, the determinant and the reduction. My code and referee 1's agree on the final formula, with different bases and different methods. The library python-flint does the polynomial arithmetic in both.
- **Shared by all three agents:** the linear equations in step 2 and the choice of gauge. We each derived them, and they pass the exact checks above. At (2, 2) they also match 0810.2707.
- **Not covered:** solutions that aren't SU(3)-invariant, the wall of the dark bubble, and corrections to supergravity.

**To rerun:** `referee-2-operator.py` and `referee-2-matrix.py` take a second each and need only Python. `referee-2-curve.py` takes under a minute. `referee-2-rho.py 1` and `referee-2-rho.py 89/80` take about 90 seconds each.

## What this leaves open

- Is there a short proof, with one trial vibration that works along the whole curve? It would show why the 8 always fails, and might carry over to spaces nobody has checked.
