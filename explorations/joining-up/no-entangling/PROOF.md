# Proof: gravity that can't entangle, with a relativistic average law, makes the vacuum glow without limit

**27 December 2026. AI work. NOT YET REFEREED. No specialist has checked it.**

| Part | Label |
| --- | --- |
| Section 2: the four-rate lemma | PROVED at first order. **The method is KNOWN** (Benatti, Floreanini and Piani; Angeli and Carlesso). The two-oscillator thresholds are KNOWN (Mari, Zippilli and Vitali) |
| Section 3: the lemma for fields | PROVED at first order, given the setting |
| Section 4: the least glow, and the main theorem | PROVED at first order, given the setting |
| Section 5: which assumptions do the work, with counterexamples | PROVED at first order. The finite total in 5.2 and the kick rate in 5.1 are NUMERICAL |
| Kicks that act on both species at once | **Open** |

Units hbar = c = 1. Signature (-,+,+,+). For timelike P, s = -P² > 0. "Future" means positive energy. G_i below is always a rate, never Newton's constant.

## 1. Setting

1. **Matter.** Flat space. Two species, 1 and 2, with state spaces H_1 and H_2. Apart from gravity they don't interact with each other. Each is a relativistic quantum field theory with a vacuum. (Light and electrons do interact, through electromagnetism. We ignore that.) T_1(x), T_2(x) are their local stress tensors, or any other local sources.
2. **Gravity's effect is linear in the state and weak.** Over a finite time tau, in the interaction picture, the state changes by rho → rho + ε L_tau(rho) + o(ε). Pull, drag and noise are all in L. We need the o(ε) only for single matrix elements, on states made by smeared T from the vacuum.
3. **L doesn't change under shifts in space and time.** Memory is allowed.
4. **Kicks act on one species at a time, through T_i.** That is,

   L(rho) = Σ_ij ∫∫ M_ij(x-y) T_i(x) rho T_j(y) - K rho - rho K⁺.

   The part of K that links the species is -i times a direct force plus whatever keeps the total chance at one. Noise in 1 and 2 may be tied together, or tied to anything else. *No classical record is assumed.* (Section 4 lets the noise use other operators too.)
5. **Outputs are positive.** We don't even need complete positivity.
6. **Gravity can't entangle.** For every product of pure states psi_1 ⊗ psi_2, the output has a positive partial transpose (PPT) at order ε. This is weaker than asking for a separable output, so it's the fair choice: any theory that never entangles obeys it. *No helper systems are used.* Allowing them would only make the assumption stronger.
7. **The average law.** Species i feels the average field phi_i = Σ_j F_ij * T_j. F_12 and F_21 are the pulls between species. F_11 and F_22 are each species' effect on itself, and their imaginary parts are the **drag**, D_i(P) = Im F_ii(P).

**Relativistic and causal** means this. F_12, F_21 and D_i keep the same form in every frame, so for timelike P each splits into spin parts that depend on s alone. The pulls vanish outside the source's future light cone, and grow no faster than a power. This is the glow result's [definition](../glow/PROOF.md#1-setting).

**Names for the rates.** At future timelike P, for one direction e in spin space, G_i(P) is the strength with which kicks add momentum P to species i ("emission"). A_i(P) is the strength with which they remove it ("absorption"). So G_i(P) = M_ii(P), A_i(P) = M_ii(-P) and

  **A_i - G_i = 2 D_i.**  (1)

## 2. The four-rate lemma

**Which numbers matter.** Split the cross noise in position space into real and imaginary parts, M_12 = n + iq, and let h be the direct force, H = ε ∫∫ h(x-y) T_1(x) T_2(y). Keeping the total chance at one fixes K's cross part to be (n + ih) T_1 T_2. Work out the average of any O_2, then any O_1:

  change in <O_2> = i(h+q) <T_1 [T_2, O_2]>, change in <O_1> = i(h-q) <T_2 [T_1, O_1]>.

So, in momentum space, **h + q = -F_21*, h - q = -F_12.** The shared noise n never shows up in the average law.

**Lemma 1 (PROVED at first order).** At each future timelike P where both species can make pairs, and for each spin direction,

  positivity: |n + iq|² <= G_1 G_2 and |n - iq|² <= A_1 A_2
  no entangling: |n - ih|² <= A_1 G_2 and |n + ih|² <= G_1 A_2.  (2)

*Proof.* Take normalised states psi_1, a in H_1 at right angles, and psi_2, b in H_2 at right angles. Start in psi_1 ⊗ psi_2.

- *No entangling.* Test the partly transposed output on v = alpha a⊗psi_2* + beta psi_1⊗b*. The input gives v no weight at order ε⁰, so the order ε part must be >= 0. Its diagonal entries are the chances Gamma(psi_1→a) and Gamma(psi_2→b). Its off-diagonal entry is <a b| L(rho) |psi_1 psi_2>. The kicks don't contribute to that, since each changes one species only. What's left is -<a b|K|psi_1 psi_2>. A 2 x 2 matrix is positive only if

  |<a b|K|psi_1 psi_2>|² <= Gamma(psi_1→a) Gamma(psi_2→b).  (3)

  For the first inequality, let psi_1 be a pair of momentum P, a the vacuum, psi_2 the vacuum and b a pair of momentum P. Then Gamma(psi_1→a) is an absorption and Gamma(psi_2→b) an emission. For the second, swap the species.
- *Positivity.* Test the output itself on alpha a⊗psi_2 + beta psi_1⊗b. The off-diagonal entry is now the shared noise M_12. Use vacuum to pairs in both, then pairs to vacuum in both. ∎

**Corollary (PROVED).** Subtract to remove n. For every shared noise,

  **|F_21| <= sqrt(G_2) (sqrt(A_1) + sqrt(G_1)), |F_12| <= sqrt(G_1) (sqrt(A_2) + sqrt(G_2)).**  (4)

In words: *if 1 pushes 2, then 2 must be kicked at random.* The kicks on 2 can be made small only if 1 is strongly damped or strongly kicked.

**What's KNOWN here.** The test vector and the determinant rule are in Benatti, Floreanini and Piani ([quant-ph/0307052](https://arxiv.org/abs/quant-ph/0307052), equations 12, 15 and 24) for two-level systems. They drop the direct force from equation 13 onwards, though it's in their equation 12. Angeli and Carlesso ([2501.16253](https://arxiv.org/abs/2501.16253), equation 4) have the matrix with n ± ih off the diagonal, for oscillators. They prove that its positivity is enough, and that it's needed when force and noise involve positions only (their conditions 1 and 2). They also say that failing it is "not, in general, indicative" of entangling. Here it is, because (3) names the state. Mari, Zippilli and Vitali ([2504.05998](https://arxiv.org/abs/2504.05998)) have the threshold for two oscillators that swap energy. Equation 13 is the equal case, lambda² > gamma² N(N+1). **Their supplement, equations S.25 and S.33, has the unequal case too:** lambda² > gamma_1 gamma_2 N_2 (N_1 + 1), which is F² > G_2 A_1. Theirs is about a light channel being entanglement-breaking, not about a short step.

**Three things to notice.**

- **The vacuum alone tells you nothing.** From the vacuum both species can only gain energy, and K's cross part conserves it. So (3) with both in the vacuum is empty. The assumption must hold for *excited* inputs, such as a colliding pair of photons, next to an empty electron field.
- **A cold common bath fails.** Pure friction has h = 0 and could have G = 0. Then (2) needs n = 0, and positivity needs n = -iq. So q = 0, and there's no pull. A cold shared bath leaves the vacuum dark, but entangles excited matter.
- **The same noise on both always fails.** If one real record feeds both species with the same noise N, then n = G_i = A_i = N, and (2) reads N² + h² <= N². So it entangles some input at first order, however loud it is. This is the known surprise that a classical model can entangle ([2411.02287](https://arxiv.org/abs/2411.02287), and Angeli and Carlesso). So the [glow result](../glow/PROOF.md) and this one cover different theories.

`four_rates.py` tests (2) as an exact rule on 1500 random few-level systems that aren't oscillators, with random product inputs and the ones in the proof. It's never wrong. It also rebuilds an edge case (n = q = 0) from product operations, so there (2) is enough as well as needed. We haven't shown that in general.

## 3. From one kick to a field

T(P) isn't an oscillator, and L is known only for a finite time. Here's how (2) still holds at each P.

1. **States.** Let a = ∫ phi_1(x) e·T_1(x)|0>, and b likewise for species 2, with smooth phi_i whose momenta lie close to a chosen P above both pair thresholds. Then <a|T_1(x)|0> is a smooth packet that dies away fast in space and time. T is Hermitian, so <0|T_1(x)|a> is its conjugate. *The same packet describes emission and absorption.* This works for any field theory, not just free particles.
2. **Time.** First let ε → 0 at fixed tau. That gives (3) and its partner. Then let tau grow. The packets sit inside the time window, so the entries settle to ∫∫ M_ii(x-y) a(x) a(y)*, and the like for n, q and h.
3. **Narrow packets.** The diagonal entries are >= 0 for every packet. By the Bochner-Schwartz theorem, G_i and A_i are positive measures in P. The inequalities then make F_12 and F_21 locally finite measures too. Shrink the packets around P. At almost every P, the smooth parts of the measures obey (2) and (4). Any spikes in G_i only add to the glow.
4. **The rate.** From the vacuum, species i gains total momentum in d⁴P at a rate per unit volume and time of Tr[G_i(P) R_i(P)] d⁴P/(2 pi)⁴. R_i is the strength of T_i between the vacuum and states of momentum P. The vacuum is relativistic, so R_i is a number R_i^j(s) for each spin j.

`field.py` checks this on a small field: two scalars on a ring, T = :chi²:, 49 states, a finite time window and memory. With the least noise that (2) allows, no input entangles. With 0.8 of it, a pair next to a vacuum does. The vacuum next to a vacuum never does.

## 4. The main theorem

**Lemma 2 (PROVED).** Let D+ be the larger of D_1 and 0. If F_21 ≠ 0, then

  **G_1 + G_2 >= sqrt(D+² + |F_21|²/4) - D+ > 0.**  (5)

*Proof.* If D_1 >= 0 then G_1 <= A_1, and (4) gives |F_21|² <= 4 G_2 A_1 = 4 G_2 (G_1 + 2 D_1). With g = G_1 + G_2, that's g(g + 2D_1) >= |F_21|²/4. Solve for g. If D_1 < 0 then A_1 <= G_1, so |F_21|² <= 4 G_1 G_2 <= g². ∎

**The sharp form for a two-way pull.** Suppose F_12 = F_21 = F and D_1 = D_2 = Im F >= 0, as for one field that treats both alike. Then

  (G_1 + G_2)/2 >= |F| - Im F if |F| >= 2 Im F, and >= |F|²/(4 Im F) otherwise.  (6)

*Proof (PROVED).* Let g be the mean, D = Im F and R = Re F. Then h = -R and iq = -D. Positivity gives |n - D| <= g. Adding the two lines of "no entangling" gives |n|² + R² <= g² + 2Dg. If g >= D we're left with g² + 2Dg >= R², the first case. If g < D then |n| >= D - g, which gives 4Dg >= D² + R². The switch is at R² = 3D². ∎

`floor.py` reaches (6) by brute force to 1 part in 10¹¹. The first case is the glow result's own floor. *The second is new to us: pure friction, F = i|F|, was dark there, and here it must glow at |F|/4.*

**Theorem (PROVED at first order. NOT YET REFEREED).** Take the setting in section 1. Suppose that

- the pull F_21 is causal, relativistic and not zero, in some spin part j
- the drag D_1 on the species that pushes is relativistic
- both species can make states of spin j from the vacuum at every s above some threshold s_0.

Then the rate at which the vacuum makes matter, summed over both species, is infinite. In more detail, it's at least

  ∫ d⁴P/(2 pi)⁴ (2j+1) r(s) [sqrt(D+² + |F_21|²/4) - D+], r = the smaller of R_1^j and R_2^j,  (7)

where the integrand depends on s alone.

*Proof.*

- *The integrand.* Apply (5) in each of the 2j+1 spin directions, with (1). In the relativistic average law, F_21 and D_1 are the same number in each direction and depend on s alone. G_1 and G_2 may have any frame. They've gone from the bound.
- *It isn't zero.* F_21's spin-j part f(z), z = P², is analytic away from z <= 0, because it's causal and relativistic. Section 3 shows that its value on the cut is a locally finite measure. By the F. and M. Riesz theorem that measure has no spikes. By Privalov's uniqueness theorem its density can't vanish on a set of s with any length, unless f is zero everywhere. So |F_21| > 0 at almost every s > s_0. D_1 is finite at almost every s. So the integrand is positive.
- *The boosts.* d⁴P = (ds/2) d³k/P⁰, and the integral of d³k/P⁰ at fixed s is infinite. ∎

**For free particles the third condition costs nothing.** If T's spin-j part made nothing from the vacuum, it would be zero (Reeh and Schlieder), and there'd be no pull in it. Light has spin 2 only, with total strength s²/(8 pi) over five directions.

**So at order G there are no exceptions left.** Pure friction, the tuned mixes of spin 2 and spin 0, and pulls trusted only at static range were gaps in the glow result at order G. Order G² was needed there. Here (4) uses |F|, not Re F, and works spin by spin. So we didn't attempt order G². It would still be needed for a *size* that relies only on static tests.

**A version with a cut-off.** Everything holds P by P. If "can't entangle" is assumed only for inputs with total energy up to E, the rate is still at least

  ∫ ds/(2 pi)³ (1/2) (2j+1) r [ ... ] x [E sqrt(E² - s) - s arcosh(E/sqrt(s))],

with the same [ ... ] as in (7).

**With Einstein's pull and no drag,** (2) gives G_1 G_2 >= |F|², so the sum of the two rates is at least 2 (8 pi G_N/s) sqrt(S_1 S_2), where S_i is species i's total spin-2 strength. If both were like light that's G_N s each, the glow result's figure. **But light alone has no floor.** It can be quiet if the other species is loud. So the glow result's 0.7 MeV doesn't carry over as it stands.

**Noise through other operators.** Let kicks use any local operators O_i^α of one species at a time, T_i included. The proof changes little. In (4), the shared noise n^{αβ} cancels again, for every pair of operators. G_1 and A_1 become total rates between the vacuum and the state a. Their difference is the total drag on a, which must be relativistic too.

## 5. What each assumption does

| Drop this | What then | Label |
| --- | --- | --- |
| Causality, or T being local | **Dark, relativistic, can't entangle.** See 5.1 | PROVED, first order |
| Drag that's relativistic, on *both* species | **Finite glow, with the pull still exactly relativistic.** See 5.2 | PROVED, first order; the total is NUMERICAL |
| Drag that's relativistic, on one species only, two-way pull | Still infinite. Use (5) with the species swapped | PROVED |
| "Can't entangle" for excited matter | A cold common bath: dark | PROVED |
| A pull that isn't zero | Drag alone can be dark | KNOWN (see [SEARCH.md](SEARCH.md)) |
| Linear in the state, or subtracting the vacuum by hand | Nothing here applies | |
| Kicks on one species at a time | Open. See 5.3 | |

### 5.1 The best counterexample: gravity that acts only on particles already there

Write T_i = S_i + (the part that makes or absorbs pairs), for a massive free field. S_i only scatters particles. The split is the same in every frame. Let gravity use S_i in place of T_i, with a direct force F(P²) S_1 S_2 and noise M_ii = |F(P²)|, at spacelike P. Then:

- *The vacuum is exactly untouched.* S_i|0> = 0.
- *It can't entangle.* n = q = 0 and G_1 A_2 = A_1 G_2 = h². The step is a mixture of product operations (`four_rates.py`).
- *Everything is relativistic, noise included.* If F falls fast enough at large Q, one particle is kicked at a finite rate, the same in its own frame at any speed. (`particle_only.py`: 5.37 at momenta 0, m and 5m, for F = 1/(Q²(1 + Q²)²).)
- *Slow masses feel exactly the pull you choose.*

**The price is causality.** S_i(x) isn't local. The commutator of S_i(x) with S_i(y) doesn't vanish outside the light cone. Its pieces carry the vacuum correlation of the field between x and y, which falls as exp(-m r). So a disturbance leaks out with that tail. That's one Compton wavelength, 4 x 10⁻¹³ m for an electron. For massless matter the tail is a power.

**So the theorem rests on causality at distances shorter than a Compton wavelength.** No lab test of entanglement comes near that. Pulling only between spacelike momenta is the same loophole: a pull that's causal can't do it, since f(z) would vanish on the cut.

### 5.2 Drag with a frame

Take F_12 = F_21 = F, real, and local drag with an odd number of time derivatives in one frame, D_i = c w⁵. It's a contact term, so it's causal. Let

  G_i(P) = sqrt(D² + F²) - D, n = q = 0,

at every P off the light cone. Then G_1 A_2 = F², so (2) holds, and the step is a mixture of product operations. At high boost G ≈ F²/(2 c w⁵). The sum over boosts at fixed s is finite once drag grows faster than w². With w⁵ the sum over s is finite as well: for F = 1/s and the spin-2 strength s², what's left falls as s^(-3/2).

(On the light cone itself, a 1/P² pull has a friction part. Add uncorrelated noise of the same size there. It makes no massive pairs.)

`floor.py`, at s = 5 m² and F = 1/s, with momenta up to K:

| K/m | No drag | Relativistic drag, 50 F | Drag 0.01 w⁵ on both | Drag 0.01 w⁵ on one |
| ---: | ---: | ---: | ---: | ---: |
| 10 | 115 | 1.15 | 0.433 | 115 |
| 100 | 1.25 x 10⁴ | 126 | **0.441** | 1.25 x 10⁴ |
| 300 | 1.13 x 10⁵ | 1.13 x 10³ | **0.441** | 1.13 x 10⁵ |

**So the frame has to sit in the average law, but it can sit in the drag alone.** The pull may stay Einstein's at every boost, if both species feel a drag that grows with speed. The headline has to say "pull *and* drag".

### 5.3 Kicks on both species at once

Suppose a kick is a joint operation, such as "a flash happens where species 2 is, and pushes species 1". Then the noise on 1 in the presence of matter can differ from the noise in the vacuum, and (3) says nothing about the vacuum directly. If the kicks are local operators, the vacuum can't be exactly dark: by the Reeh-Schlieder theorem, a local operator that leaves the vacuum alone is just a number (PROVED). **We don't know whether the glow must be infinite.** Models built on flashes belong here.

### 5.4 Is it physical that Einstein's response is real at timelike P?

It's a real feature of the average law, not an artefact. Im F is the drag: the energy that an oscillating source loses to the field. Einstein's field can carry energy away only at s = 0, as gravitational waves. So a source that oscillates with s > 0 loses none. At higher orders in Newton's constant, Im F needn't be zero, because the field can make pairs.

**The theorem doesn't need it.** Any relativistic Im F will do, pure friction included. Being real only fixes the size: with no drag the two emission rates multiply to at least |F|². It hasn't been tested. All tests of the static pull are at spacelike P.

## 6. Weakest steps

1. **Assumption 4.** That kicks act on one species at a time, through local operators. Sections 5.1 and 5.3 show that both halves matter.
2. **"The average law" includes self-drag.** That's a choice. Someone who means only the pull between species can escape through 5.2.
3. **First order only.** "Infinite" means that the lowest order has no finite rate in unlimited time. If drag isn't small like the pull, the glow first shows up at order F²/D instead.
4. **Section 3, item 3** uses standard theorems on measures. It's short, and nobody else has read it.

Scripts: `four_rates.py`, `field.py`, `floor.py`, `particle_only.py` and the older `two_modes.py`. All run in under a minute. `outputs.txt` holds the last run.
