# Proofs: the frame must sit in the average pull, not just in the noise

**27 December 2026. AI work. No specialist has checked it.** This merges two proofs written separately ([rest-frame](../rest-frame/PROOF.md), [boosts](../boosts/PROOF.md)) and makes the repairs asked for by two AI referees ([first report](../rest-frame/REFEREE.md), [second report](REFEREE-GAP.md)). Nobody has refereed the merged text.

| Part | Label |
| --- | --- |
| Sections 1 to 3: light at order G | PROVED at lowest order. Refereed before the merge. The repairs (spikes, the no-1/Q² step, extra drag) follow the referee and have not been read by anyone else |
| Section 4: trace-only pull at order G² | PROVED at lowest order. Refereed before the merge |
| **Section 5: any mix of spins at order G²** | **PROVED as written, at lowest order. NOT YET REFEREED** |
| **Section 6: size of the order G² glow** | **NUMERICAL, order of magnitude. Two codes agree. NOT YET REFEREED as merged** |
| Section 7: 0.7 MeV and the length | NUMERICAL. Three codes agree on 0.7 MeV |

Units hbar = c = 1. Signature (-,+,+,+), so p² = k² - w² is positive for spacelike p. Q² = p² there. For timelike p, s = -p² > 0.

## 1. Setting

1. Space is flat. Matter is an ordinary quantum field theory in its vacuum. It couples to a **classical record** phi_ab through phi_ab T^ab, with phi = h/2 for a metric disturbance h.
2. Evolution is linear in the quantum state and probabilities are positive. Averages don't change under shifts in space and time.
3. **Matter feels the record itself, noise included.** The part of the pull we discuss is the part that the record carries.
4. The record's average response to weak sources is linear: <phi> = F T. F may be split at each p into spin 2 and spin 0,

   F = (8 pi G/p²) [f2 (T·T - |tr T|²/3) - (f0/6) |tr T|²],

   with indices and traces taken at right angles to p. Einstein's response is f2 = f0 = 1. Between slow masses the pull is Newton's times (4/3) f2 - (1/3) f0. "F2" and "F0" mean the strengths of the two parts.
5. **M** is the variance of the record. **D** is the loss of coherence that isn't caused by feeling the record. The noise that acts on matter is **N = M + D**. M and D may have any memory and any rest frame.

**What "relativistic and causal" means.** F_j depends only on p². The response to a source vanishes outside the source's future light cone. Vanishing before the source in time isn't enough. Then F_j is analytic in z = p² away from z <= 0, F_j(z*) = F_j(z)*, and it's real at spacelike p. We also take it to grow no faster than a power.

## 2. The least noise

**Lemma 1.** For every v and every p, v⁺ N v >= |v⁺ F v|. Matter in its vacuum absorbs momentum p at a rate set by

  W = N - Im F, with v⁺ W v >= |v⁺ F v| - Im v⁺ F v >= 0.  (1)

This stays true if matter also feels an extra direct response g (friction, say) that isn't carried by the record.

*Proof.* Take two histories T, T' of matter. Given a record phi, positivity needs the weight of (T, T', phi) to be a positive kernel in (T, T'). For small sources the weight is a Gaussian in phi - F(T + T')/2 with variance M, times exp(-(1/2)(T-T')D(T-T')), times the phase from g. Collect the terms that link T with T'. They form a positive kernel if and only if, at each p,

  D - F⁺ M⁻¹ F/4 ± (anti-Hermitian part of g) >= 0.

So 4 (v⁺Mv)(v⁺(D - |Im g|)v) >= |v⁺Fv|², in shorthand for one direction v. The arithmetic mean gives v⁺(M + D)v >= |v⁺Fv| + |Im v⁺gv|. Matter absorbs N - Im F - Im g, which is at least |F| - Im F. Drag asks for more decoherence, and that cancels what it saves. ∎

The inequality without g is KNOWN (the classical-quantum trade-off; our constant is derived in [wave 1](../../wave-1/t05-34/PROOF.md), section 1). `friction.py` checks the condition with g against explicit matrices.

- **Noise that isn't a bell curve.** For weak sources only second moments enter, and wave 1's version of the trade-off doesn't need a bell curve. So sections 2 and 3 hold for any noise with finite second moments.
- **Noise that varies from place to place.** Average over shifts. The average of sqrt(MD) is still at least |F|/2. That average is all that a first-order rate needs. Sections 4 to 6 use products of N, so there we need M and D themselves to be uniform.
- **Infinite N.** Then the glow is bigger, not smaller.
- **Dressing the vacuum** changes a finite amount. It can't cancel a steady rate.

## 3. Order G: light

**Lemma 2 (KNOWN physics).** T makes pairs of photons of invariant mass sqrt(s) from the vacuum with total strength s²/(8 pi). It's shared equally by the five spin-2 directions. None is in the trace.

*Proof.* Go to the pair's rest frame, photons along ±z with energy sqrt(s)/2. Conservation gives T_0a = 0. The polarisation pairs xx and yy give T_ij = ∓(s/2)(xx - yy), and xy and yx each give -(s/2)(xy + yx). Each has squared size s²/2, so the sum is 2s². Two-body phase space is 1/(8 pi), and identical photons give 1/2. Averaging over directions shares it equally. ∎ (`rate.py` and `two_kicks.py` check this from polarisation vectors, two ways.)

**Theorem 1 (PROVED at lowest order).** At timelike P, the vacuum makes light at a rate per unit volume, time and d⁴P/(2 pi)⁴ of at least

  **(|F2| - Im F2) s²/(8 pi) >= (|F2| - |Im F2|) s²/(8 pi).**  (2)

*For Einstein's response this is G s.* The same holds for other matter, summed over spins j, with its own strength R_j(s) in place of s²/(8 pi).

*Proof.* The rate is the trace of W with the strength in Lemma 2. By (1), W >= |F2| - Im F2 in each of the five directions. Einstein has |F2| = 8 pi G/s and Im F2 = 0 off the light cone. ∎

**Corollary 1 (PROVED at lowest order).** If F2 is also causal and relativistic, the total rate is infinite, unless F2 = i|F2| at every s > 0 (pure friction). In that case F2 has no exact 1/Q² part. *M and D don't appear, so a rest frame in the noise doesn't help.*

*Proof.*

- **The boost sum.** (2) depends on s alone. d⁴P = (ds/2) d³k/P0, and the integral of d³k/P0 over all boosts at fixed s is infinite. So the total is infinite unless |F2| = Im F2 for almost every s.
- **Spikes.** Could the real part of F2 sit at isolated s? If N adds up to something finite over any bounded region, then by (1) so does |F2|. So the boundary value of the analytic function F2 is a measure. The F. and M. Riesz theorem says such a measure has no spikes. Put simply, a spike in the real part brings a 1/(s - a) in the imaginary part, whose size adds up to infinity.
- **No exact 1/Q² part** (wave 1, proposition B4(iii)). Suppose F2 is purely imaginary on the cut. Let H(z) = sqrt(z) F2(z). The values of F2 above and below the cut are complex conjugates, and so are those of sqrt(z), which is imaginary there. So H is real, with the same value on both sides, and it's analytic everywhere except perhaps z = 0. It grows no faster than a power at both ends, so it's a finite sum of whole powers of z. Then F2 is a finite sum of odd powers of Q, and 1/Q² isn't one. ∎

"Exact" matters. A sum of odd powers can imitate 1/Q² over a limited range of lengths.

**Totals.** Integrate G s over pairs with invariant mass below mu and total momentum below Lam, with mu much less than Lam. Write l² = hbar G/c³ = 2.61 x 10^-70 m². Then

  pairs >= l² mu⁴ Lam²/(32 pi³) per unit volume and unit ct, and energy >= G mu⁴ Lam³/(48 pi³).

Each photon's energy is spread evenly between 0 and the pair's.

## 4. Order G²: a pull that sees only the trace

Light has no trace, so section 3 misses this case. Suppose the noise is Gaussian and uniform.

**Lemma 3 (PROVED).** Matter evolves as if coupled to a free quantum field B whose fluctuations in its vacuum are W(p), apart from ordinary contact interactions of matter with itself.

*Proof.* Everything about a linear Gaussian record is contained in N (symmetric) and F (retarded). By (1), W >= 0 at p and at -p. So a generalised free field exists with those fluctuations. It has the same N, and the same commutator as F. A response that vanishes outside the light cone is fixed by its commutator up to a polynomial in p, which is a contact term. This is where full causality is used. ∎

B isn't gravity's quantum field. Its quanta can have spacelike momentum and negative energy. It's a way of counting.

**Lemma 4 (PROVED).** If N1 ± F1 >= 0 and N2 ± F2 >= 0, then |Tr(F1 X F2 X⁺)| <= Tr(N1 X N2 X⁺) for every matrix X.

*Proof.* Tr(AXBX⁺) >= 0 when A, B >= 0. Add the cases A = N1 + F1, B = N2 + F2 and A = N1 - F1, B = N2 - F2 for one sign. Swap the sign of F2 for the other. ∎

At spacelike p, F is a real symmetric matrix and N obeys this by Lemma 1. F needn't be positive.

**Lemma 5: the two-quanta chance is a true lower bound (PROVED at lowest order).** Sort the final states by the number of quanta left in B. States with different numbers are orthogonal.

- *None left.* Matter has total momentum zero, so nothing is made.
- *One left.* At every order, matter has exactly the opposite of that quantum's momentum. If that's spacelike, no state of matter has it. If it's timelike, terms of first and third order do interfere, but the chance is a square, so it can't go below zero.
- *Two left.* Orthogonal to both. At lowest order the chance of making the state f, per unit volume and time, is

  (1/2) ∫ d⁴p1 d⁴p2/(2 pi)⁸ Tr[N(p1) X_f N(p2) X_f⁺], over spacelike p1, p2.  (3)

Here X_f is the amplitude for two kicks p1, p2 to make f. By Lemma 4, (3) is at least the same integral with |Tr[F(p1) X_f F(p2) X_f⁺]|. **The absolute value is inside the integral:** the lemma holds for each pair of kicks and each f, so changes of sign can't cancel. ∎

**Two spacelike kicks never put the line between them on shell.** If they did, one kick would join two forward on-shell momenta, and so be timelike. X_f is finite.

**Theorem 2 (PROVED at lowest order).** Let F be causal, relativistic and trace-only, and not zero. Let matter include a scalar of mass m > 0 that feels only the trace, with Lagrangian term -(m²/2) chi² (1 + phi)². Then the rate is infinite.

*Proof.* In the pair's rest frame, with P = (2w, 0) and d_i = m² + (q - p_i)²,

  X = 4m⁴ (1/d1 + 1/d2) - 2m².

The last term is the contact term. X isn't constant in the pair's direction, so it vanishes only on a thin set. F is analytic for p² > 0, so it's non-zero for almost every p². So the lower bound on (3) at fixed P is positive. It's a function of s alone. The integral over boosts is infinite. ∎

The referee evolved the field's modes directly and got the same X, contact term included.

**What lowest order leaves out.** The mean of phi² is at least the integral of |F| over all boosts, so it's infinite as well. It has to be absorbed into the particle's mass. That doesn't touch (3). And "linear" is a real restriction here, because gravity acts on itself at this same order G². It isn't one in section 3. Section 5 deals with it by looking only at pairs of high spin.

## 5. Any mix of spin 2 and spin 0, at second order. NOT YET REFEREED

An earlier argument for this ("B4") had a false step ([DEAD-ENDS.md](DEAD-ENDS.md)). The repaired proof is the second referee's. I had derived steps 1 to 4 separately before I saw it, with separate code, and got the same formula. I then checked step 5 by hand and found no hole. No fresh referee has read it.

**Theorem 3.** Take uniform Gaussian noise. Let F be causal and relativistic, and not zero. Let matter include a free scalar of mass m > 0, with any coupling xi to curvature. Then the vacuum makes pairs of it at an infinite rate, at order G or order G², whatever the noise. *No static pull is needed.*

*Proof.*

**Step 1. Keep only pairs of spin 4 or more.** Let n be the pair's direction in its rest frame, and |q| the size of each momentum. Then

  X(n) = V(p1) V'(p2)/d1 + (the same with the pair swapped)/d2 + contact terms.

V is the one-kick vertex, a polynomial of degree 2 in n. Let X4 be the part of X with pair spin 4 or more. It equals X minus a polynomial in n of degree 3 or less.

- *Contact terms drop out.* They have two derivatives, so degree 2 at most.
- *X4 is conserved, so F and N are well defined on it.* Contract kick 1's index with p1. The outer particle is on shell, so the vertex gives d1 times q. That cancels 1/d1, and what's left has degree 3 or less. X as a whole isn't conserved on each leg, so Tr(F X F X⁺) with the full X depends on the choice of coordinates. With X4 it doesn't.
- *Weak self-interaction of gravity drops out.* At order G², its corrections to the kicks act through a single T at the pair's total momentum. That makes spin 0 or 2 only. The same goes for the third moment of the noise that it creates, which ties two kicks on one side to a single T on the other. Fourth moments then come at order G³. This is power counting. It assumes noise of about the least size, and corrections that are a power series in phi.

One quantum can't make spin 4, because it couples through a two-index tensor. So Lemma 5 applies with X4 in place of X, for each n:

  chance >= (1/2) ∫∫ |t(n)|, with t(n) = Tr[F(p1) X4(n) F(p2) X4(n)⁺].

**Step 2. The double pole.** At fixed kicks, X4 is a real rational function of n, so t is too. Continue n to complex unit vectors, using X4(n) itself in place of its conjugate. d1 depends on n only through n·k1, and

  d1 + d2 = p1² + p2² + s > 0,

so d1 and d2 never vanish together. At d1 = 0 the line between the kicks is on shell, with momentum r = q - p1. There

  T = 2RR + (a/2) p² theta, R = (q + r)/2, R·p = 0, R² = -(m² + p²/4), theta = eta - pp/p², a = 1 - 4 xi.

So F contracted with T at each kick depends only on p², and

  **d1² t → (8 pi G)² A(p1²) A(p2²)/(p1² p2²), A(Q²) = (1/6) [f2 (4m² + Q²)² - (f0/4)(4m² + bQ²)²], b = 1 - 3a.**

The polynomial we subtracted can't change a double pole. In words, A is the static pull of the particle on its own twin, both at rest, at wavenumber Q. At small Q it is 2m⁴ times (4/3) f2 - (1/3) f0, which is Newton's combination. At finite Q it isn't.

**Step 3. If A isn't identically zero, we're done.** A is analytic in Q² > 0, so it's non-zero for almost every Q². So t has a pole for almost all kicks, and isn't identically zero as a function of n. A rational function that isn't zero is non-zero at almost every real n. So the bound in step 1 is positive at fixed P. It depends on s alone, since every ingredient is relativistic. The boost sum is infinite.

**Step 4. The tuned case.** Suppose A = 0 at every Q². Then f0 = 4 r² f2, with r = (4m² + p²)/(4m² + b p²). By analyticity this holds at timelike p² too, where r is real. For s > 4m² the strengths of the two parts are F2 = (8 pi G/p²) f2 and F0 = -(8 pi G/p²) f0/2, as multiples of the projectors onto spin 2 and spin 0. **So F0 = -2 r² F2: they have opposite phases.**

**Step 5. The tuned case glows at order G.** Use Theorem 1 for this scalar. Its strength R_2 is positive for s > 4m². Its R_0 is proportional to (4m² - bs)², so it's positive for almost every such s. The rate is at least

  (|F2| - Im F2) R_2 + (|F0| - Im F0) R_0,

and the boost sum is infinite unless F2 = i|F2| and F0 = i|F0| for almost every s > 4m². With opposite phases, both must then vanish there. An analytic function whose boundary value vanishes on a stretch is zero everywhere. That contradicts F ≠ 0. ∎

**Note.** Step 5 needs the sign of Im F, so (2) must be used in its sharper form.

**Checks.** `mix.py`: X4 is conserved to 1 part in 10¹², the pole has the stated size at random strengths and curvature couplings, and the bound stays positive over 600 random mixes with Newton's pull. It also stays positive in the tuned case, so step 5 may not be needed (NUMERICAL). The referee's code finds that no choice of strengths at the two kicks cancels it, at 15 random settings.

**Not covered.**

- **Composite scalars, only partly.** For a pion, xi and the vertex depend on Q². Steps 1 to 3 still work if the amplitude is analytic out to the pole and A isn't identically zero. That holds for a 1/r pull with f2 and f0 finite at small Q. Step 4 fails.
- **Spin-1/2 matter.** Nobody has done the sum over spins for a general mix.
- **Strongly non-Gaussian noise.** Its fourth moment enters at the same order, and Lemma 4 says nothing about it.
- A massless scalar with xi = 1/6 doesn't feel f0.

## 6. The size of the order G² glow. NOT YET REFEREED

This needs no guess about changing fields. If the average is relativistic, static tests fix it for these kicks.

**Assumptions.** A trace-only Newton pull, used only for kicks with 1/Q between 52 micrometres and 1 metre. Neutral pions, treated as points. A steady rate for 13.8 billion years, with no redshift.

For kicks with Q far below m, at fixed P, d⁴p1 = (pi/2) d(Q1²) d(Q2²), and X depends only on w and the pair's direction. So the rate per d⁴P/(2 pi)⁴ is

  (1/2)(pi/2)(4 pi G)² [2 ln(1 m/52 micrometres)]² (1/(2 pi)⁴) x (|X|² over the pair's phase space).

**Result (`age.py`; the referee's `finite_age.py` agrees).**

- Any sensible budget for light is passed at the pion threshold, a total energy of 0.27 GeV. At 0.3 GeV the glow is about 10⁴ eV/cm³. The budgets are 6 x 10^-5 and 6 x 10^-7.
- Each kick then has a boost of about **4 x 10¹⁰ at 52 micrometres** (7 x 10¹⁴ at 1 metre). Kicks between 52 and 104 micrometres are enough by themselves, with boosts of 4 to 7 x 10¹⁰.
- For any mix with Newton's pull, using only pair spin 4 and above, the referee gets 0.28 to 0.30 GeV.
- A pair takes K/Q² to form: 0.01 seconds at 52 micrometres and two months at 1 metre.
- **If the average is exactly relativistic and only finite time limits the glow,** count pair masses below four pion masses. The glow is too bright by 10⁴³ if a pair may take the age of the universe to form, 10³⁹ for 100 Mpc, and 10²⁷ for 10 kpc (10²⁵ for any mix, by the referee). These are far above the critical density, so read them as "ruled out by a wide margin".

So a finite age doesn't rescue an exactly relativistic average. This closes the "tens of metres" way out in section 7, once section 5 and this one are refereed.

## 7. Numbers from light at order G

**The table.** `sky.py` counts pairs that form within 100 Mpc, adds up production since redshift 1, and compares it with the measured X-ray and gamma-ray sky. That's [astro-ph/9903492](https://arxiv.org/abs/astro-ph/9903492) up to 100 MeV, and table 4, model A of [1410.3696](https://arxiv.org/abs/1410.3696) above that. The whole measured sky is allowed to be glow. `lengths.py` and the [blind solver](../rest-frame/blind/REPORT.md) agree.

| c/(frequency of the metric's disturbance), in the pair's own frame | Highest total pair energy in the cosmic frame | Boost |
| --- | --- | --- |
| **52 micrometres** | **0.7 MeV** | 2 x 10⁸ |
| 1 mm | 22 MeV | 1 x 10¹¹ |
| 10 cm | 5 GeV | 3 x 10¹⁵ |
| 1 m | 80 GeV | 4 x 10¹⁷ |

- **What a row means.** Einstein's response on light can't hold over *the whole region* of pair masses up to hbar c/(first column) and energies up to the second. It doesn't say where in the region it fails.
- **What the first column is.** It's the length that goes with the frequency of the metric's disturbance. Each photon has half that frequency, so its wavelength over 2 pi is twice the length shown.
- **The assumption.** Tests at 52 micrometres are static. The table stretches Einstein's law from there to changing fields.
- **How firm.** A sky ten times brighter moves 0.7 MeV to 1.4 MeV. The blind solver's spread was 0.35 to 1 MeV.

**An exactly relativistic average, at order G only.** Then only the time a pair takes to form cuts the sum. Light must stop feeling Einstein's pull below **tens of metres, roughly 20 to 150**. Here is why the range is so wide.

| Pairs are cut at | Vacuum | Dropping pairs that the microwave background's refraction could spoil | Keeping refraction |
| --- | --- | --- | --- |
| the age of the universe | 213 m | 19 m | 976 m |
| 100 Mpc | 69 m | 19 m | 152 m |
| the photon's own absorption length | 43 m | 19 m | 154 m |

A pair can't take longer to form than its photons survive, so the last row is the right cut. Then 20 metres is cautious, 43 ignores refraction and 150 keeps it. Refraction acts like a mass squared of -(1.01 neV x E/TeV)², from [1412.4777](https://arxiv.org/abs/1412.4777). It matters above about 5 TeV. It doesn't touch the 0.7 MeV.

## 8. What isn't shown

"Infinite" means that the lowest order has no finite rate in unlimited time. None of this excludes classical gravity whose average response has a rest frame, gravity that follows an average of the quantum state, a pull that the record doesn't carry, a vacuum subtracted by hand, or curved space.
