# Proof: gravity that can't entangle, with a relativistic average law, makes the vacuum glow without limit, at first order

**27 December 2026. AI work. Refereed twice by AI agents. No specialist has checked it.** The [first referee](REFEREE.md) and the [second](REFEREE-2.md) both say that it stands with changes. A [blind solver](blind/REPORT.md) reached the same theorem from the question alone. The second referee's wording repairs are in, and [listed at the end](#8-what-changed-since-the-second-referee). They add no new mathematics.

| Part | Label |
| --- | --- |
| Section 2: the four-rate lemma | PROVED at first order. **KNOWN for two qubits and for two oscillators.** For general systems it's the same short argument |
| Section 3: the lemma for fields | PROVED at first order, given the setting. Refereed |
| Section 4: the least glow, and the main theorem | PROVED at first order, given the setting. Refereed |
| Section 5: which assumptions do the work, with counterexamples | PROVED at first order. The totals in 5.2 are NUMERICAL |
| Section 6: an exact inequality | **KNOWN mathematics.** Its use here isn't ours either: the blind solver found it |
| The theorem with kicks that act on both species at once | **FALSE without causality** ([joint-kicks](joint-kicks/PROOF.md), section 3). Open with it |

Units hbar = c = 1. Signature (-,+,+,+). For timelike P, s = -P² > 0. "Future" means positive energy. G_i below is always a rate, never Newton's constant.

## 1. Setting

1. **Matter.** Flat space. Two species, 1 and 2, with state spaces H_1 and H_2. Apart from gravity they don't interact with each other. Each is a relativistic quantum field theory with a vacuum. (Light and electrons do interact, through electromagnetism. We ignore that.) T_1(x), T_2(x) are their local stress tensors, or any other local sources.
2. **Gravity's effect is linear in the state and weak.** Switch gravity on smoothly inside a large box of space and time. In the interaction picture the state then changes by rho → rho + ε L_box(rho) + o(ε). Pull, drag and noise are all in L. *Why a box:* in endless space, any steady glow makes the chance that nothing has happened zero, however small ε is. Then there's no such expansion. We assume that the expansion holds in the box for the vacuum and for the packets of section 3, if the rate is finite.
3. **Apart from the box, L doesn't change under shifts in space and time.** Memory is allowed.
4. **Kicks act on one species at a time, through T_i.** That is,

   L(rho) = Σ_ij ∫∫ M_ij(x-y) T_i(x) rho T_j(y) - K rho - rho K⁺.

   The part of K that links the species is -i times a direct force plus whatever keeps the total chance at one. Noise in 1 and 2 may be tied together, or tied to anything else. *No classical record is assumed.* (Section 4 lets the noise use other operators too.)
5. **Outputs are positive.** We don't even need complete positivity.
6. **Gravity can't entangle.** For every product of pure states psi_1 ⊗ psi_2, the output in the box has a positive partial transpose (PPT) at order ε. This is weaker than asking for a separable output, so it's the fair choice: any theory that never entangles obeys it. *No helper systems are used.* Allowing them would only make the assumption stronger.
7. **The average law.** Species i feels the average field phi_i = Σ_j F_ij * T_j. F_12 and F_21 are the pulls between species. F_11 and F_22 are each species' effect on itself, and their imaginary parts are the **drag**, D_i(P) = Im F_ii(P).
8. **Pair strengths.** T_1 and T_2 can both make states of the same spin from the vacuum, with strengths R_1(s) and R_2(s) that are smooth and positive on one common range of s. For free particles that's any range above both thresholds. For interacting matter, stay clear of new thresholds and stable particles.

**Relativistic and causal** means this. F_12, F_21 and D_i keep the same form in every frame, so for timelike P each splits into spin parts that depend on s alone. The pulls vanish outside the source's future light cone, and grow no faster than a power. This is the glow result's [definition](../glow/PROOF.md#1-setting).

**Names for the rates.** At future timelike P, for one direction e in spin space, G_i(P) is the strength with which kicks add momentum P to species i ("emission"). A_i(P) is the strength with which they remove it ("absorption"). So G_i(P) = M_ii(P), A_i(P) = M_ii(-P) and

  **A_i - G_i = 2 D_i.**  (1)

## 2. The four-rate lemma

**Which numbers matter.** Split the cross noise in position space into real and imaginary parts, M_12 = n + iq, and let h be the direct force, H = ε ∫∫ h(x-y) T_1(x) T_2(y). Keeping the total chance at one fixes K's cross part to be (n + ih) T_1 T_2. Work out the average of any O_2, then any O_1:

  change in <O_2> = i(h+q) <T_1 [T_2, O_2]>, change in <O_1> = i(h-q) <T_2 [T_1, O_1]>.

So, in momentum space, **h + q = -F_21*, h - q = -F_12.** The shared noise n never shows up in the average law.

**Lemma 1 (PROVED at first order).** At each future timelike P in the common range, and for each spin direction,

  positivity: |n + iq|² <= G_1 G_2 and |n - iq|² <= A_1 A_2
  no entangling: |n - ih|² <= A_1 G_2 and |n + ih|² <= G_1 A_2.  (2)

*Proof.* Take normalised states psi_1, a in H_1 at right angles, and psi_2, b in H_2 at right angles. Start in psi_1 ⊗ psi_2.

- *No entangling.* Test the partly transposed output on v = alpha a⊗psi_2* + beta psi_1⊗b*. The input gives v no weight at order ε⁰, so the order ε part must be >= 0. Its diagonal entries are the chances Gamma(psi_1→a) and Gamma(psi_2→b). Its off-diagonal entry is <a b| L(rho) |psi_1 psi_2>. The kicks don't contribute to that, since each changes one species only. What's left is -<a b|K|psi_1 psi_2>. A 2 x 2 matrix is positive only if

  |<a b|K|psi_1 psi_2>|² <= Gamma(psi_1→a) Gamma(psi_2→b).  (3)

  For the first inequality, let psi_1 be a pair of momentum P, a the vacuum, psi_2 the vacuum and b a pair of momentum P. Then Gamma(psi_1→a) is an absorption and Gamma(psi_2→b) an emission. For the second, swap the species.
- *Positivity.* Test the output itself on alpha a⊗psi_2 + beta psi_1⊗b. The off-diagonal entry is now the shared noise M_12. Use vacuum to pairs in both, then pairs to vacuum in both. ∎

**Corollary (PROVED).** Subtract to remove n. For every shared noise,

  **|F_21| <= sqrt(G_2) (sqrt(A_1) + sqrt(G_1)), |F_12| <= sqrt(G_1) (sqrt(A_2) + sqrt(G_2)).**  (4)

It's two bounds of a known kind, added. In words: *if 1 pushes 2, then 2 must sometimes gain energy at random.* At a timelike P, the rate G_2 can be small only if 1 is strongly damped or strongly kicked.

**Drag doesn't lower noise in general.** (4) limits only the kicks that *add* energy. Take a real two-way pull F and drag D. The least G is sqrt(D² + F²) - D, which falls with drag. But the total noise, (G + A)/2 = sqrt(D² + F²), *rises*. Angeli's thesis ([hdl 11368/3150118](https://arts.units.it/handle/11368/3150118), B.19 and the text after it) finds that two masses on springs need more noise when there's drag. There's no conflict, for two reasons. They count total noise. And a spring-like coupling x_1 x_2 can also excite both masses at once, starting from their ground states, which is their test state. That needs |h|² <= G_1 G_2, which drag doesn't touch. In a field, shift invariance forbids it: K can't make a pair in each species from the vacuum. `repairs.py` checks both points.

**What's KNOWN here.** For two qubits, Benatti, Gebbia and Pisoni ([2305.05008](https://arxiv.org/abs/2305.05008), equation 31) have the no-entangling half in full. Entanglement starts from a product state "if and only if" <u|A|u><v|Cᵀ|v> < |<u|Re(B) + iH⁽¹²⁾|v>|². A and C are each qubit's own noise, B the shared noise and H⁽¹²⁾ the direct force. They credit a 2005 review by Benatti and Floreanini, which we haven't opened. The test vector is already in Benatti, Floreanini and Piani ([quant-ph/0307052](https://arxiv.org/abs/quant-ph/0307052), equations 12, 15 and 24), with the direct force left out after equation 13. Angeli and Carlesso ([2501.16253](https://arxiv.org/abs/2501.16253), equation 4) have the matrix with n ± ih off the diagonal, for oscillators. They prove that its positivity is enough, and that it's needed when force and noise involve positions only (their conditions 1 and 2). They also say that failing it is "not, in general, indicative" of entangling. Here it is, because (3) names the state. Mari, Zippilli and Vitali ([2504.05998](https://arxiv.org/abs/2504.05998)) have the threshold for two oscillators that swap energy. Equation 13 is the equal case, lambda² > gamma² N(N+1). **Their supplement, equations S.25 and S.33, has the unequal case too:** lambda² > gamma_1 gamma_2 N_2 (N_1 + 1), which is F² > G_2 A_1. Theirs is about a light channel being entanglement-breaking, not about a short step.

**Three things to notice.**

- **The vacuum alone tells you nothing.** From the vacuum both species can only gain energy, and K's cross part conserves it. So (3) with both in the vacuum is empty. The assumption must hold for *excited* inputs, such as a colliding pair of photons, next to an empty electron field.
- **A cold common bath fails.** Pure friction has h = 0 and could have G = 0. Then (2) needs n = 0, and positivity needs n = -iq. So q = 0, and there's no pull. A cold shared bath leaves the vacuum dark, but entangles excited matter.
- **The same noise on both always fails.** If one real record feeds both species with the same noise N, then n = G_i = A_i = N, and (2) reads N² + h² <= N². So it entangles some input at first order, however loud it is. This is the known surprise that a classical model can entangle ([2411.02287](https://arxiv.org/abs/2411.02287), and Angeli and Carlesso). So the [glow result](../glow/PROOF.md) and this one cover different theories.

`four_rates.py` tests (2) as an exact rule on 1500 random few-level systems that aren't oscillators, with random product inputs and the ones in the proof. It's never wrong. It also rebuilds an edge case (n = q = 0) from product operations, so there (2) is enough as well as needed. We haven't shown that in general.

## 3. From one kick to a field

T(P) isn't an oscillator, and a steady rate can't be expanded in endless space. This order of limits deals with both.

1. **Box first.** Multiply every kernel by f(x) f(y), with f smooth, 1 inside the box and 0 far away. Suppose that the rate is finite and can be expanded, as item 2 of section 1 says. Let ε → 0 at fixed box. The test vectors have exactly zero weight in the input, so (3) and its partner hold with the boxed kernels.
2. **Packets.** Choose a patch A of momenta with its closure inside the future cone and the common range, so that the totals are finite. Let a = ∫ phi_1(x) e·T_1(x)|0>, where phi_1's momenta lie in A and e is a direction in spin space, at rest with P. Take b likewise for species 2. In momentum, <a|T_1|0> is phi_1* R_1. It's smooth because R_1 is, so the packet fades fast in space and in time. T is Hermitian, so <0|T_1|a> is its conjugate: *the same packet describes emission and absorption.* The packets carry a factor R_i, which is smooth and positive, so we divide it out. a is exactly at right angles to the vacuum, because A doesn't contain P = 0.
3. **Then let the box grow.** The packets fade before they reach its walls, so f drops out.
4. **Patches.** Each chance is >= 0 for every packet in A. A linear form that's >= 0 on every smooth function >= 0 is a measure. So G_i and A_i are measures on A, for each direction e. Now take any smooth psi inside A with |psi| <= 1. Write it as phi_1 phi_2*, with |phi_1|² <= |psi| and |phi_2|² as close as we like to |psi|. Then (3) and its partner bound the pull, the direct force and the shared noise, smeared with psi, by the measures of A. Subtract as in section 2, and take the best psi:

  **|F_21|(A) <= sqrt(G_2(A)) [sqrt(A_1(A)) + sqrt(G_1(A))], A_1(A) - G_1(A) = 2 D_1(A).**  (4')

  |F_21|(A) is the total size of F_21 on the patch. *Spikes in the noise are allowed.*
5. **The rate.** From the vacuum, species i gains total momentum in d⁴P at a rate per unit volume and time of Tr[G_i(P) R_i(P)] d⁴P/(2 pi)⁴. The vacuum is relativistic, so R_i is a number R_i^j(s) for each spin j. No mixing between directions enters.

**What's simpler than before.** The first version used the Bochner-Schwartz, F. and M. Riesz and Privalov theorems. The referee pointed out that Riesz was used where its usual form doesn't apply. None of them is needed now. The patch idea is the [blind solver's](blind/REPORT.md) (step 3). **What's assumed instead:** the box, the expansion in it, no entangling in it, and smooth strengths on one common range.

`field.py` checks this on a small field: two scalars on a ring, T = :chi²:, 49 states, a finite time window and memory. With the least noise that (2) allows, no input entangles. With 0.8 of it, a pair next to a vacuum does. The vacuum next to a vacuum never does.

## 4. The main theorem

*In one line: the glow can't be both finite and first order in gravity's strength.*

**Lemma 2 (PROVED).** For either sign of D_1,

  **G_1 + G_2 >= sqrt(D_1² + |F_21|²) - D_1,**  (5)

which is more than 0 if F_21 ≠ 0.

*Proof.* Let a = sqrt(A_1) + sqrt(G_1). If F_21 ≠ 0 then a > 0, by (4). Since A_1 - G_1 = 2D_1, we have sqrt(A_1) - sqrt(G_1) = 2D_1/a. So sqrt(G_1) = a/2 - D_1/a, and G_1 = a²/4 - D_1 + D_1²/a². By (4), G_2 >= |F_21|²/a². Add them:

  G_1 + G_2 >= a²/4 + (D_1² + |F_21|²)/a² - D_1.

For positive x and y, x + y >= 2 sqrt(xy). With x = a²/4, that's (5). ∎

The referee found this form, and we checked the proof line by line. It replaces a bound that was 2 to 4 times weaker for D_1 >= 0. By brute force it's reached to six figures for a one-way pull with D_2 = 0 (`floor.py`). So it's the best that (2) gives, if only F_21 and D_1 are known. It uses only (4), so it holds for patches too, with (4') in place of (4).

**A two-way pull.** Suppose F_12 = F_21 = F and D_1 = D_2 = Im F >= 0, as for one field that treats both alike. Then

  (G_1 + G_2)/2 >= |F| - Im F if |F| >= 2 Im F, and >= |F|²/(4 Im F) otherwise.  (6)

*Proof (PROVED).* Let g be the mean, D = Im F and R = Re F. Then h = -R and iq = -D. Positivity gives |n - D| <= g. Adding the two lines of "no entangling" gives |n|² + R² <= g² + 2Dg. If g >= D we're left with g² + 2Dg >= R², the first case. If g < D then |n| >= D - g, which gives 4Dg >= D² + R². The switch is at R² = 3D². ∎

`floor.py` reaches (6) by brute force to 1 part in 10¹¹. The first case is the glow result's own floor. *The second is new to us: pure friction, F = i|F|, was dark there, and here it must glow at |F|/4.*

**Theorem (PROVED at first order. Refereed).** Take the setting in section 1. Suppose that, in one spin part j,

- the pull F_21 is causal, relativistic and not zero
- the drag D_1 on the species that pushes is relativistic
- both species have smooth, positive pair strengths on a common range of s.

**Then no such theory makes matter from the vacuum at a finite rate,** summed over both species, **if that rate can be expanded to first order in ε, as assumption 2 says.** A rate that goes as the square root of ε, say, isn't ruled out.

*Proof.*

- *The pull reaches the range.* F_21's spin-j part f(z), z = P², is analytic away from z <= 0, because it's causal and relativistic. If its edge value on the cut were zero over a whole stretch of s, we could join f to zero across that stretch, and the joined function would be analytic. It would then be zero everywhere. So F_21 isn't zero on the common range.
- *One patch.* Choose a small patch A there with c = |F_21|(A) > 0. Let R_1 and R_2 be at least r > 0 on it. The noise totals on A are finite, so by (4') F_21 is a measure there, and c is finite too.
- *Every boost of it.* There are endlessly many boosts L_n whose patches L_n A don't overlap. F_21 and D_1 are relativistic, and are plain numbers in spin space. So |F_21|(L_n A) = c and D_1(L_n A) = D_1(A) for every n. By (4') and (5), each patch glows at a rate of at least r [sqrt(D_1(A)² + c²) - D_1(A)]/(2 pi)⁴. That's the same positive number every time. The sum is infinite, which contradicts a finite rate. ∎

*Why chances are enough.* (3) bounds the chance of ending in one packet. Packets from patches that don't overlap are orthogonal, so these chances add up to at most the chance that anything is made. Infinite chance means infinite number and energy. Rare, huge bursts can get round the inequality in section 6, but not this one.

The noise may have any frame, any spikes, and any ties between species.

**The size.** Suppose F_21 and D_1 are ordinary functions of s, as Einstein's pull is for s > 0. Then (5) holds at each P, and the rate is at least

  ∫ d⁴P/(2 pi)⁴ (2j+1) r(s) [sqrt(D_1² + |F_21|²) - D_1], r = the smaller of R_1^j and R_2^j.  (7)

The integrand depends on s alone. d⁴P = (ds/2) d³k/P⁰, and the integral of d³k/P⁰ at fixed s is infinite.

**For free particles that last condition costs nothing.** If T's spin-j part made nothing from the vacuum, it would be zero (Reeh and Schlieder), and there'd be no pull in it. Light has spin 2 only, with total strength s²/(8 pi) over five directions.

**So at order G there are no exceptions left.** Pure friction, the tuned mixes of spin 2 and spin 0, and pulls trusted only at static range were gaps in the glow result at order G. Order G² was needed there. Here (4) uses |F|, not Re F, and works spin by spin. So we didn't attempt order G². It would still be needed for a *size* that relies only on static tests.

**A version with a cut-off.** Everything holds P by P. If "can't entangle" is assumed only for inputs with total energy up to E, the rate is still at least

  ∫ ds/(2 pi)³ (1/2) (2j+1) r(s) [ ... ] x [E sqrt(E² - s) - s arcosh(E/sqrt(s))],

with the same [ ... ] as in (7).

**With Einstein's pull and no drag,** (2) gives G_1 G_2 >= |F|², so the sum of the two rates is at least 2 (8 pi G_N/s) sqrt(S_1 S_2), where S_i is species i's total spin-2 strength. If both were like light that's G_N s each, the glow result's figure. **But light alone has no floor.** It can be quiet if the other species is loud. So the glow result's 0.7 MeV doesn't carry over as it stands.

**Noise through other operators.** Let kicks use any local operators O_i^α of one species at a time, T_i included. The proof changes little. In (4), the shared noise n^{αβ} cancels again, for every pair of operators. F_21 becomes the total pull between the two chosen states, through every operator. G_1 and A_1 become total rates between the vacuum and the state a. Their difference is the total drag on a. **All of these must be relativistic, not just the response to T.** A hidden drag on some other operator that picks a frame is section 5.2 in another form. If T has several parts of the same spin, F is a matrix, and we pick one direction in it.

## 5. What each assumption does

| Drop this | What then | Label |
| --- | --- | --- |
| Causality, or T being local | **Dark, can't entangle, and the same in every frame at first order.** See 5.1 | PROVED, first order |
| Drag that's relativistic, on *both* species | **Finite glow, with the pull still exactly relativistic.** See 5.2 | PROVED, first order; the total is NUMERICAL |
| Drag that's relativistic, on one species only, two-way pull | Still infinite. Use (5) with the species swapped | PROVED |
| "Can't entangle" for excited matter | A cold common bath: dark | PROVED |
| A pull that isn't zero | Drag alone can be dark | KNOWN (see [SEARCH.md](SEARCH.md)) |
| Linear in the state, or subtracting the vacuum by hand | Nothing here applies | |
| Kicks on one species at a time | Finite glow, in a model that isn't shown to be causal. See 5.3 | PROVED for separate packets |

### 5.1 The best counterexample: gravity that acts only on particles already there

Write T_i = S_i + (the part that makes or absorbs pairs), for a *free* massive field. S_i only scatters particles. The split is the same in every frame. Let gravity use S_i in place of T_i, with a direct force F(P²) S_1 S_2 and noise M_ii = |F(P²)|, at spacelike P. Then:

- *The vacuum is exactly untouched.* S_i|0> = 0.
- *It can't entangle.* n = q = 0 and G_1 A_2 = A_1 G_2 = h². The step is a mixture of product operations (`four_rates.py`).
- *At first order it's the same in every frame, noise included.* If F falls fast enough at large Q, one particle is kicked at a finite rate, the same in its own frame at any speed. (`particle_only.py`: 5.37 at momenta 0, m and 5m, for F = 1/(Q²(1 + Q²)²).)
- *Slow masses feel exactly the pull you choose.*

**The price is causality.** S_i(x) isn't local. Its commutator with S_i(y), or with an ordinary local field at y, doesn't vanish outside the light cone. It carries the vacuum correlation of the field between x and y. So a disturbance leaks out, with a tail that falls as exp(-m r) times a power of r. That's about one Compton wavelength, 4 x 10⁻¹³ m for an electron. For massless matter the tail is a power.

**Is it really relativistic? Only shown at first order.** Diósi ([2206.05701](https://arxiv.org/abs/2206.05701)) takes apart a similar idea of Poulin's, with memoryless noise built from the positive- and negative-frequency parts of a field. They show that it isn't Lorentz invariant, "undermined by the non-locality" of those parts. Here's how far that reaches us.

- *Their direct disproof doesn't.* Poulin's jumps use the field's momentum pi, which isn't a scalar. So a particle of energy E decays at a rate that grows as E, where time dilation needs 1/E. S_i is a scalar, or a proper tensor. Its kick rate times E is the same at every speed, as above.
- *Their general argument reaches further.* If the state decays step by step, two observers' "states now" differ by some decay, so no unitary boost links them (their section III and figure 1). That bites on any step-by-step version of ours. It doesn't bite on one map from before the box to after it, which is all we claim.
- *At first order the whole map can be covariant (PROVED).* S_1 and S_2 commute, so the direct force needs no time order. For the noise, choose K = (1/2) ∫∫ M(x-y) S(y) S(x), with no time order either. Every piece is then a scalar kernel times scalar operators, so a boost of the input just boosts the output, in a boosted box.
- *That is a choice.* Build the step from noise acting moment by moment, and K comes out time-ordered. The difference is a one-species term with M(x-y) [S(x), S(y)], which doesn't vanish outside the light cone. **So a frame does get in, even at first order,** as a shift in a particle's energy. In a model with one space dimension, energy times shift is 0.279, 0.452 and 0.278 at momenta 0, m and 3m (NUMERICAL, `repairs.py`). A scalar shift would be constant. It doesn't touch the vacuum, the rates or the pull between species, and a one-species term of our own choosing cancels it.
- *Beyond first order,* the steps themselves have to be put in order, and S(x) and S(y) don't commute outside the light cone. We have no covariant version. **Whether one exists is open.** Weinberg's warning about locality, which Diósi cites, suggests not.

**The idea isn't ours alone.** Coupling only to what leaves the vacuum alone, at the cost of a leak over 1/m, is Poulin's for decay. Diósi grants that such a leak can be "a bearable anomaly" in some theories. We found no earlier use for gravity that can't entangle ([search](SEARCH-FINAL.md)).

**So the theorem rests on causality at distances shorter than a Compton wavelength.** No lab test of entanglement comes near that. Pulling only between spacelike momenta is the same loophole: a pull that's causal can't do it, since f(z) would vanish on the cut.

### 5.2 Drag with a frame

Take F_12 = F_21 = F, real, and local drag with an odd number of time derivatives in one frame, D_i = c w⁵. It's a contact term, so it's causal. Let

  G_i(P) = sqrt(D² + F²) - D, n = q = 0,

at every P off the light cone. Then G_1 A_2 = F², so (2) holds, and the step is a mixture of product operations. At high boost G ≈ F²/(2 c w⁵). The sum over boosts at fixed s is finite once drag grows faster than w². With w⁵ the sum over s is finite as well. For F = 1/s and the spin-2 strength s², what's left falls as s^(-3/2).

(On the light cone itself, a 1/P² pull has a friction part. Add uncorrelated noise of the same size there. It makes no massive pairs.)

`floor.py`, at s = 5 m² and F = 1/s, with momenta up to K:

| K/m | No drag | Relativistic drag, 50 F | Drag 0.01 w⁵ on both | Drag 0.01 w⁵ on one |
| ---: | ---: | ---: | ---: | ---: |
| 10 | 115 | 1.15 | 0.432 | 115 |
| 100 | 1.25 x 10⁴ | 125 | **0.440** | 1.25 x 10⁴ |
| 300 | 1.13 x 10⁵ | 1.13 x 10³ | **0.440** | 1.13 x 10⁵ |

Over all pairs with s > 4 m², c = 0.01 and strength s², the total is 123 in the same units. The referee got the same with separate code.

**So the frame has to sit in the average law, but it can sit in the drag alone.** The pull may stay Einstein's at every boost, if both species feel a drag that grows with speed. The headline has to say "pull *and* drag".

**These examples hold at first order only.**

- *Drag as w⁵ isn't stable.* Keep a drag e w⁵ on an oscillator exactly. With x ~ exp(pt), it obeys p² + e p⁵ + w_0² = 0. For small e there's a pair of roots at p = e^(-1/3) exp(±i pi/3). They grow at the rate e^(-1/3)/2. That's a runaway, like the one in radiation reaction, only worse.
- *A gentler drag works too.* The referee's example is D = c w^(3/2) (1 + k²)². It comes from a delayed response at one point, so it's causal at first order. Its equation is p² + e p^(3/2) + w_0² = 0, with e >= 0 at each k. For p = r exp(it) with 0 < t <= pi/2, every term has an imaginary part >= 0, and sin(3t/2) > 0. At t = 0 every term is positive. So no root grows, at any k, in its own frame. The total glow is finite: about 1,015 for c = 0.01.
- **Whether a sound theory of this kind exists is open.** Nobody has shown that the gentler drag stays causal, or stable in a moving frame, once it's kept exactly.
- *For real stress tensors,* T^ab T_ab has no fixed sign at spacelike P. Use drag built from the sum of squares |T_ab|² in the special frame. At timelike P that sum is at least the usual spin-space length. So the drag is at least d = c w⁵ in every direction, and G = sqrt(d² + |F|²) - d still satisfies (2), with |F| the largest size of the pull.

### 5.3 Kicks on both species at once

Suppose a kick is a joint operation, such as "a flash happens where species 2 is, and pushes species 1". Then the noise on 1 in the presence of matter can differ from the noise in the vacuum, and (3) says nothing about the vacuum directly. If the kicks are local operators, the vacuum can't be exactly dark: by the Reeh-Schlieder theorem, a local operator that leaves the vacuum alone is just a number (PROVED).

For slow matter such models exist. Tilloy's flashes ([1709.03809](https://arxiv.org/abs/1709.03809), equations 7 to 9) each act on one particle and then push all the others. Carney and Taylor ([2301.08378](https://arxiv.org/abs/2301.08378)) build a version of any potential in which "the interaction generates no entanglement". Neither is relativistic. **For relativistic matter the theorem fails if joint kicks are allowed and nothing else is asked.** [Rare, violent flashes](joint-kicks/PROOF.md) keep the pull and the pusher's drag relativistic, can't entangle, and make a finite glow. They act on whole packets, and nobody has shown that the average law can be causal. **Whether a causal version exists is open.** This is the largest gap.

- *What's refereed.* The second referee checked the flash example for separate packets. They also sketch a version for free fields, unchanged by shifts, with a pull that's linear for every input. **That version is unrefereed,** and we don't rely on it.
- *What it breaks.* Section 5.1 is dark because its pull vanishes at timelike P. The flashes have a pull there. So they break the second half of the proof, "a relativistic pull on one patch, plus relativistic drag, means infinite glow". That half needs one-species kicks.
- *What survives.* [joint-kicks](joint-kicks/PROOF.md) has an exact lower bound on the glow for such kicks, under stronger assumptions.

### 5.4 Is it physical that Einstein's response is real at timelike P?

It's a real feature of the average law, not an artefact. Im F is the drag: the energy that an oscillating source loses to the field. Einstein's field can carry energy away only at s = 0, as gravitational waves. So a source that oscillates with s > 0 loses none. At higher orders in Newton's constant, Im F needn't be zero, because the field can make pairs.

**The theorem doesn't need it.** Any relativistic Im F will do, pure friction included. Being real only fixes the size: with no drag the two emission rates multiply to at least |F|². It hasn't been tested. All tests of the static pull are at spacelike P.

## 6. An exact inequality, with no small coupling

The [blind solver](blind/REPORT.md) (step 4) found a second route. Start species 1 in the vacuum. Let E* take each observable X of species 1 at the end to the matching observable of species 2 at the start. *Allow a helper system beside species 2 that gravity doesn't touch,* and suppose that species 1 never ends up entangled with it. Then

  **E*(X) E*(X)⁺ <= E*(X⁺X) for every X.**  (8)

*Why.* No entangling makes E* followed by a transpose completely positive. The usual Schwarz inequality for that map, transposed back, is (8). ∎ `repairs.py` finds no failure on 1957 random maps with a positive partial transpose.

**The mathematics is KNOWN.** Størmer ([0904.0103](https://arxiv.org/abs/0904.0103), proof of Lemma 5) has psi(x*x) >= psi(x)psi(x)* for unital maps that are "2-copositive", which is a weaker condition than ours. Rahaman, Jaques and Paulsen ([1801.05542](https://arxiv.org/abs/1801.05542), proof of Theorem 3.2) have the same inequality inside a 2 x 2 matrix. We opened both. The searchers found no earlier use of it to bound a glow.

**What it adds.** Let X destroy one packet of species 1, so X|0> = 0. Then

  <X⁺X>, from the vacuum, >= || E*(X)⁺ |0> ||².

If X = |0><a|, the left side is the chance of finding the packet. If X is a field operator such as ab, it's the average number of *pairs*, roughly the average of N², not N.

The right side is set by how species 1's average answers to species 2. *A receiver that answers must sometimes answer when nothing is there.* This needs no weak coupling, no list of operators and no word about noise or drag.

**What it costs.**

- *It needs the helper.* A plain swap never entangles a product of pure states and leaves the vacuum dark, yet it breaks (8). So (8) doesn't follow from assumption 6. A short step doesn't need the helper: excited inputs do the job in section 2.
- *It's second order in the pull,* where (4) is first order.
- **It doesn't show that the receiver glows without limit.** At first order, a loud source can leave it with a finite total. Beyond that, "the same exact response for every boosted packet" isn't enough either. For X = |0><a| it's impossible, since the squares add up to at most 1. For X = ab it makes the average of N² infinite, but N can stay finite for bosons ([joint-kicks](joint-kicks/PROOF.md), section 3). Fermions, or bosons with one more condition, do glow without limit (section 4 there). Count packets per unit of space, not space-time.

An earlier version said that a uniform exact response does give an infinite number for the receiver. For bosons that's FALSE. The [blind report](blind/REPORT.md), step 4, and the [first referee](REFEREE.md) say the same thing, and the second referee's verdict replaces theirs.

## 7. Weakest steps

1. **Assumption 4.** Kicks act on one species at a time, through local operators. Sections 5.1 and 5.3 show that both halves matter: drop either one, and a finite or dark vacuum is possible, though neither example is shown to be causal.
2. **"The average law" includes self-drag.** That's a choice. Someone who means only the pull between species can escape through 5.2.
3. **First order only.** "Infinite" means that a finite rate and a first-order expansion can't both hold. If drag isn't small like the pull, the glow first shows up at order F²/D instead.
4. **The box.** We assume that the expansion holds inside it, and that gravity still can't entangle there. Switching gravity on and off could in principle spoil that.

## 8. What changed since the second referee

The [second referee](REFEREE-2.md) read everything that changed after the first. We used their repair text. **Only these lines are new since then, and nobody has reread them in place:**

1. Section 3, items 1 and 2: finite totals on a patch, and dividing out R_i.
2. Section 4: the summary line, "if that rate can be expanded to first order", why F_21 is a measure on A, and "why chances are enough".
3. Section 5.1: the bullet on Diósi's general argument.
4. Section 5.3, and the table rows on joint kicks.
5. Section 6: "<X⁺X>" in place of "chance", and the last bullet, which was FALSE.

The referee also offers three new arguments of their own: a form of the theorem that needs no expansion for the vacuum as a whole, the free-field flash model, and a weaker condition for bosons. **Nobody has refereed those, and nothing here uses them.** Nobody has searched for earlier work on the joint-kick results.

Scripts: `four_rates.py`, `field.py`, `floor.py`, `particle_only.py`, `repairs.py` and the older `two_modes.py`. They take about a minute in all. `outputs.txt` holds the last run.
