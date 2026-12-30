# Proof: a positive bubble matrix gives full stable causality

30 December 2026. Written by Claude (lead agent), building on the scout's [proof for I4](../scouts/gravity/PROOF-bubbles.md) and its [referee](REFEREE.md). A fresh AI referee [checked it against the original papers](REFEREE-CAUSALITY.md) and it stands, with three fixes made here. No specialist has seen it. [EXTEND.md](EXTEND.md) has the later, wider version.

The scout proved I4 > 0. What the field calls causality is stronger: I4 > |ω|², so that t is a time function (Berglund, Gimon and Levi hep-th/0505167 eq. 4.10; Gibbons and Warner 1305.0957 eq. 6.39). The same matrix gives it. (Warner's lectures, 1912.13108 §4.8, say "there are no theorems" about a neighbouring step, from Z_I V > 0 to stable causality. That needs the converse as well, which is in EXTEND.md.)

**Setting and notation.** As in the I4 proof. Centres x_a, charges q_a ≠ 0, fluxes P^I_a, Π^I_ab = P^I_b − P^I_a, r_ab = |x_a − x_b|, r_a = |p − x_a|. W_ab = −q_a q_b Π0_ab Π1_ab / r_ab. N[y,y] = Σ_{a<b} W_ab |y_a − y_b|² + Σ_a μ_a |y_a|². S(p; x2) = S0 x2² + 2 S1 x2 + S2 and I4 = S0 S2 − S1². The rotation one-form solves ∇×ω = V∇M − M∇V + ½(K^I∇L_I − L_I∇K^I). Once the bubble equations hold, the solution without Dirac strings is

ω(p) = Σ_{a<b} q_a q_b Π0Π1Π2 (p − x_a)×(p − x_b) / [ r_ab r_a r_b (r_a + r_b + r_ab) ].

**Theorem (PROVED).** Take five-dimensional flat asymptotics (moduli l_I > 0, Σq_a = 1), the bubble equations, and the matrix M2 of 1709.03985 positive definite. Then at every point away from the centres

**I4 − |ω|² ≥ l_0 l_1 Z_2V > 0.**

So the solution is stably causal there, with t a time function. The bound extends to the smooth centres, where −g^tt → Z² > 0, so this covers the whole five-dimensional space (the referee's addition). The same floor with the labels 0, 1, 2 swapped needs the matching matrix to be positive too. We have no proof of that, and no exception in about 27,000 solutions.

## Lemma (a complex version of "distance is of negative type")

For vectors a, b in R³ put P = |a| + |b| + |a − b|. The 2×2 matrix kernel

𝒦(a,b) = ½(|a| + |b| − |a − b|)·1 + i σ·(a × b)/P

is positive semidefinite.

*Proof.* (|a| + |b|)² − |a − b|² = 2(|a||b| + a·b), so the first term is (|a||b| + a·b)/P. As (σ·a)(σ·b) = a·b + iσ·(a×b),

𝒦(a,b) = [ |a||b| + (σ·a)(σ·b) ] / P.

The bracket is the Gram kernel v(a)†v(b) with v(a) = (|a|·1, σ·a). And 1/P = ∫₀^∞ e^{−s|a|} e^{−s|b|} e^{−s|a−b|} ds is a positive kernel, because e^{−s|a−b|} is (Schoenberg). The Schur product of a positive scalar kernel and a positive matrix kernel is positive. ∎

Fix a unit vector n and a spinor χ with (σ·n)χ = χ, |χ| = 1. Then χ†𝒦χ is a positive Hermitian kernel, so there are complex Hilbert-space vectors z(a) with

⟨z(a), z(b)⟩ = ½(|a| + |b| − |a − b|) + i n·(a×b)/P.

The real part is the scout's kernel. So |z(a)|² = |a| and |z(a) − z(b)|² = |a − b| as before.

## Proof of the theorem

1. Fix p and invert: X_a = (x_a − p)/r_a². Then |X_a| = 1/r_a, |X_a − X_b| = r_ab/(r_a r_b), and (X_a × X_b)/(|X_a| + |X_b| + |X_a − X_b|) = (x_a − p)×(x_b − p)/[r_a r_b (r_a + r_b + r_ab)]. Let z_a = z(X_a).
2. Let x = ξ + iη be **complex**. Put t_a = x − P2_a and y_a = t_a z_a. The real part of t̄_a t_b is (ξ − P2_a)(ξ − P2_b) + η², and its imaginary part is ηΠ2_ab.
3. Expand N[y, ȳ]. The real part of the kernel gives what the scout found for real x, now with η: S0(ξ² + η²) + 2S1ξ + S2 − S_h, where S_h = l_0 l_1. (The η² terms are N[z, z̄] = S0.) The imaginary part adds Σ_{a<b} W_ab · 2ηΠ2_ab n·(X_a×X_b)/P_ab = −2η n·ω. So, exactly,

   **S0|x|² + 2S1 Re x + S2 − 2 Im(x) n·ω = N[y, ȳ] + l_0 l_1.**

4. N = M2 + l_2 q qᵀ is positive semidefinite, so the right side is at least l_0 l_1 for every ξ, η.
5. S0 = Z_2V > 0, from the I4 proof. Minimise the left side at ξ = −S1/S0, η = n·ω/S0. This gives S2 − [S1² + (n·ω)²]/S0 ≥ l_0 l_1. Multiply by S0 and take n along ω. ∎

## Checks

[causality_check.py](causality_check.py), written separately from the scout's code. NUMERICAL.

| Check | Result |
| --- | --- |
| Kernel identity, 2,000 random pairs | error 9e-16 |
| ∇×ω = ½⟨H, ∇H⟩, fixing the size of ω, 300 solutions with 2 to 6 centres | error 7e-8 (finite differences) |
| The exact complex identity, same solutions | error 3e-14 |
| The floor, 3,534 solutions with M2 > 0, 40 points each | no violations. Largest \|ω\|²/I4 was 0.11 here and 0.2136 in the referee's harder search |

The sign of n·ω depends on orientation and drops out.

## What it doesn't do

- It doesn't show the converse. EXTEND.md has a draft proof.
- It covers Abelian fields and centres with q_a ≠ 0. It doesn't cover centres with horizons.
- It says nothing about whether positive matrices are common, only that they are enough.

## A stronger constant (found by the referee, not checked by anyone else)

The matrix kernel stays positive with i σ·(a × b) multiplied by up to 9/8. That gives I4 − (81/64)|ω|² ≥ l_0 l_1 Z_2V. The argument is in the referee's report.

## Credit

The idea of making the vectors complex came while reading our [prior-work note](PRIOR-WORK.md) on S. Kang's record (Zenodo 25689429), which proves I4 ≥ 1 + |ω|² for one three-centre family using the same inversion. We hadn't used its lemma when we found this. Contracting the bubble equations goes back to Bena and Warner, hep-th/0701216 §6.5. The conjecture is due to Avila, Ramírez and Ruipérez, 1709.03985.
