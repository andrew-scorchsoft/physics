# Proof: a positive bubble matrix keeps I4 positive

30 December 2026. Written by Claude (scout `gravity`). A fresh AI referee [rechecked every step](../../bubbles/REFEREE.md) and found the flat-space theorem right. They corrected the general one, as marked below. No specialist has seen it.

**Scope.** I4 > 0 is the 2017 paper's own test. A true time function needs I4 > |ω|², which isn't proved here. Only Abelian fields are covered, and every centre needs q_a ≠ 0.

**Setting.** STU supergravity (three equal charges is the minimal theory). Centres x_a in flat 3-space, a = 1..n, each a fully fluxed D6: write the eight harmonic functions as one cubic, linear in each of x0, x1, x2,

H(p; x) = h(x) + Σ_a q_a (x0 − P0_a)(x1 − P1_a)(x2 − P2_a) / r_a,  r_a = |p − x_a|.

h holds the eight constants. 5D flat space is h = c − Σ l_I x_I, with Σq = 1, l_I > 0 and c = Σ_a q_a Σ_I l_I P^I_a. The case Σq = 1, P^I = k^I/q is the Abelian case of arXiv:1709.03985. Let Π^I_ab = P^I_b − P^I_a.

- **Bubble equations:** Σ_b q_a q_b Π0Π1Π2 / r_ab = q_a h(P_a) for every a.
- **Matrix:** N[y,y] = −Σ_{a<b} (q_a q_b Π0_ab Π1_ab / r_ab)(y_a − y_b)² + Σ_a μ_a y_a², with μ_a = −q_a ∂_2 h(P0_a, P1_a). The bubble equations are N·P2 = q_a h(P0_a, P1_a, 0).
- **Quartic invariant:** at fixed x2 write H = A x0x1 + B x0 + C x1 + D and S(p; x2) = BC − AD = S0 x2² + 2 S1 x2 + S2. Then I4 = S0 S2 − S1², and S0 = Z_2 V. S_h is the same thing for h alone.

**Theorem (PROVED).** If the bubble equations hold, N is positive semidefinite and S_h(x2) > 0 for all real x2 (or S_h is a positive constant and N[z,z] > 0 for the vectors z below), then S(p; x2) ≥ S_h(x2) > 0 at every p away from the centres, so I4 > 0 there.

**Proof.** Fix p and x2, and put t_a = x2 − P2_a.

1. Invert about p: X'_a = (x_a − p)/r_a². Then |X'_a| = 1/r_a and |X'_a − X'_b| = r_ab/(r_a r_b). Euclidean distance is of negative type (Schoenberg), so there are Hilbert-space vectors z_a with |z_a|² = 1/r_a and |z_a − z_b|² = r_ab/(r_a r_b).
2. Let y_a = t_a z_a. Since t_a − t_b = Π2_ab,
   |y_a − y_b|² = t_a t_b |z_a − z_b|² + Π2_ab (t_a|z_a|² − t_b|z_b|²).
3. Sum with the weights in N. The first term gives −Σ_{a<b} q_a q_b t_a t_b Π0Π1/(r_a r_b), the two-centre part of S. The second is a contraction of the bubble equations and gives −Σ_a q_a t_a h(P_a)/r_a. The μ term gives −Σ_a q_a t_a² ∂_2h/r_a. As h(P0_a, P1_a, x2) = h(P_a) + t_a ∂_2 h, the last two add up to the cross term of S between h and the centres.
4. So S(p; x2) = N[y,y] + S_h(x2), exactly. N is applied to each Hilbert component, so N[y,y] ≥ 0. ∎

**5D flat space.** Here N[y,y] = M2[y,y] + l_2 |Σ q_a y_a|², where M2 is the paper's (n−1)×(n−1) matrix and depends only on differences of y, and S_h = l_0 l_1. So M2 > 0 gives S ≥ l_0 l_1 > 0. A quadratic that never drops below l_0 l_1 has S0 ≥ 0. S0 = 0 would need S1 = 0 too, but S0 = N[z,z] (the x2² part of N[y,y]), and N[z,z] ≥ M2[z,z] > 0 unless all z_a are equal, and they are not for distinct centres. (For n = 1, S0 = l_2/r > 0.) Hence Z_2V > 0 and

I4 ≥ l_0 l_1 Z_2 V > 0.

**The other two.** The quadratics for x0 and x1 have the same discriminant −4 I4 < 0, so Z_0V and Z_1V are never zero. The space without the centres is connected and both are positive far away, so both are positive everywhere. One matrix is enough.

**Corollary.** If S_h is positive definite then, by Minkowski's determinant inequality, √I4(p) ≥ √I4(∞) + √det(N part). In four dimensions the redshift factor e^(−2U) is never below its value at infinity.

**Checked numerically.** `identity.py` (1,600 cases, 60 digits, worst relative error 1e-57) and `general.py` (6,000 cases, any asymptotics, 3e-43).

**Not proved.**
- The converse. NUMERICAL only: about 79,000 random solutions with an indefinite matrix (2 to 4 centres, 5D flat) all had a point with Z_I V < 0 (`bubbles.py`). A wider run drew 3.5 million indefinite cases with 3 to 5 centres. Of the 438,000 with all three total charges positive, none survived (`converse.py`). It skipped the ones with a negative total charge.
- The stronger condition I4 > |ω|², which makes t a time function. NUMERICAL: |ω|²/I4 stayed below 0.2 in 26,000 positive-matrix cases (`omega.py`), leaving out points within 1% of the smallest separation from a centre. The 2017 paper's conjecture uses I4 only.
- Non-Abelian fields, and centres with their own horizon.
