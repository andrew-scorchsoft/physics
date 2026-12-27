# Referee's report: closing the gap for mixed spins (B4) and the size (B5)

**27 December 2026. One AI referee, who wrote neither B4 nor B5. No specialist has checked this.** It covers sections B4 and B5 of [rest-frame/REFEREE.md](../rest-frame/REFEREE.md). I derived the amplitude, the pole and the kick integral before I opened B4, B5 or their code. My code is in [referee-gap-code](referee-gap-code), with its output next to it. The repairs in section 3 are mine, so nobody has refereed those.

## 1. Verdicts

| Claim | Verdict |
| --- | --- |
| B4's conclusion: a causal, relativistic average response with a static pull gives an infinite pair rate at order G² | **STANDS WITH CHANGES.** The proof as written has a hole. Section 3 has a full proof, and it needs less: F only has to be non-zero |
| B4 point 1, "they can't all vanish" | True, but it doesn't prove that the trace is non-zero. Drop it |
| B4 point 2, the double pole at d1 = 0 | **STANDS** |
| B4 point 2, its size is "Newton's combination, whatever the mix" | **FALSE at finite Q.** True only as Q/m goes to 0 |
| B4 point 3, look only at pair spin 4 and above | **STANDS**, and does more than B4 says. It also settles gauge dependence and weak non-Gaussian noise |
| "This doesn't need Theorem 1" | **Not shown.** The written proof needs Theorem 1 in one special case. Numerically it isn't needed |
| "I expect it to hold for any stable massive particle" | **CONJECTURE.** Shown for an elementary scalar only |
| B5, pion pairs near 0.3 GeV, boost of about 10^10 | **STANDS WITH CHANGES.** The boost is 4 x 10^10 at 52 micrometres |
| B5, electron pairs at about 40 MeV | **FALSE.** The code leaves out 1/(2 pi)⁴. It's 180 MeV against the same budget, and that budget is the wrong one for electrons |
| B5, "more than 25 powers of ten" | **STANDS for pions** (25 to 43, depending on the forming time allowed). For electrons it can fall to about 10 |

## 2. What I attacked

**The hole.** For a scalar with R coupling xi, let a = 1 - 4 xi. Between on-shell states with K = q + l and p = q - l,

  T = (1/2)(K K + a p² theta), with theta = eta - p p/p².

`second_order.py` (part C) keeps only K K, which is xi = 1/4, not the minimal scalar. With the full tensor and F = f2 P2 + f0 P0 (true strengths, so Einstein is f0 = -f2/2),

  c(Q²) = T.F.T = [2 f2 (4m² + Q²)² + f0 (4m² + b Q²)²]/12, b = 1 - 3a.

Newton's combination is 2 f2 + f0. The two agree only at Q/m = 0. So an energy-dependent mix can have a static pull and no pole. For the minimal scalar (b = -2), take

  f2 = -(4m² - 2Q²)²/Q⁴, f0 = 2(4m² + Q²)²/Q⁴.

Then c = 0 at every Q, but 2 f2 + f0 = 48 m²/Q² - 6. That's a 1/r pull between heavy masses, plus a contact term. B4's step 2 says nothing about this case. If f2 and f0 are each no worse than 1/Q² at small Q, and the pull is 1/r at long range, B4's step does work, by letting Q go to 0. The hole is about generality, and it can be closed.

**The other attacks.**

- **Is the pole in the physical region?** No. The line between the kicks is on shell only if one kick is timelike. The pole sits at cos(theta) > 1. That's fine. At fixed kicks the trace is a rational function of the pair's direction, so if it vanished on any real patch it would vanish everywhere, pole included.
- **Is F real at spacelike p?** Yes. A real, causal, covariant response gives f(z*) = f(z)*, with f analytic off z = p² <= 0. So f2 and f0 are real for p² > 0, and F is a real symmetric matrix. Indefinite signature doesn't matter: Lemma 2 needs only Hermitian forms.
- **Can the integral cancel though the integrand doesn't?** The trace does change sign over the pair's directions (`projected.py`). It doesn't matter. Lemma 2 holds separately for each kick pair and each final state, so the bound is the integral of the absolute value. **Say this in the proof.** Theorem 2's wording can be read either way.
- **Gauge.** X alone isn't conserved on each leg: p1.X is about twice the size of X. F and N are only defined on conserved sources, so the bare Tr(F1 X F2 X⁺) depends on gauge. The part with pair spin 4 or more is conserved on both legs, to 1 part in 10^12. So use that part throughout, not only for non-linear gravity.
- **Non-linear gravity.** Corrections of order phi² that act through one T at total momentum P make pairs of spin 0 or 2 only. The contact terms do too. They can't touch spin 4 and above.
- **Non-Gaussian noise.** B3 says this isn't covered. If the third cumulant is of order G² and the fourth of order G³, as when non-linear gravity makes them, spin 4 and above isn't touched at order G². Third cumulants tie two kicks to one T, which has no spin 4. Strongly non-Gaussian noise stays open.

**Does any mix cancel?** Numerically, no. For generic kicks the four traces (2,2), (2,0), (0,2) and (0,0), taken over spin 4 and above, are linearly independent functions of direction. The smallest singular value was 0.38 to 0.79 of 1 at 15 random settings with xi = 0, 1/6 and 1/4, and rounding is near 10^-12. So f2 and f0 can't cancel, even in the tuned case above. NUMERICAL, and it doesn't use Theorem 1.

## 3. A corrected proof

**Theorem (PROVED at lowest order; the written proof below has not been refereed).** Take the setting of `boosts/PROOF.md`, section 0: flat space, translation-invariant Gaussian noise, matter that feels the record itself. Let the average response be causal and Lorentz covariant, with strengths f2 and f0, not both zero. Let the matter include a free scalar of mass m > 0 with any R coupling xi. Then the rate of making pairs of it from the vacuum, per unit volume and time, is infinite at order G or order G², whatever the noise. No static pull is needed.

*Proof.*

1. **Set-up.** Let two kicks p1, p2 be spacelike, with P = p1 + p2 and P² = -s < -4m². The pair is q, q', with q + q' = P, and d_i = (q - p_i)² + m². Then d1 + d2 = p1² + p2² + s > 0. If d1 = 0 at a real direction, then l = q - p1 is on shell and either p1 or p2 is a sum of two forward on-shell momenta, so it's timelike. So X is finite for real pairs.
2. **Spin 4 and above.** X = V V'/d1 + V V'/d2 + contact terms. Let X4 be its part with pair spin 4 or more in the frame of P. Matter's action doesn't change under coordinate shifts. So putting a pure shift on leg 1 gives minus <q q'|T(P)|0> contracted with something that doesn't depend on q. T makes only spins 0 and 2. So X4 is conserved on both legs, and F and N are well defined on it. Contact terms, field redefinitions and non-linear terms acting through one T(P) also have spin 0 or 2 only, so X4 doesn't contain them.
3. **Bound.** A pair of spin 4 or more needs at least two quanta, since one quantum couples through a two-index tensor. States with different numbers of quanta are orthogonal. So at order G² the chance is

  (1/2) sum over f of integral d⁴p1 d⁴p2/(2 pi)⁸ Tr[N(p1) X4 N(p2) X4⁺] >= the same with |Tr[F(p1) X4 F(p2) X4⁺]|,

  by Lemma 2, applied at each p1, p2 and each direction n of the pair.
4. **The pole.** At fixed p1, p2, X4(n) is X(n) minus a polynomial in n, so it's rational and real. The trace t(n) is rational too. At d1 = 0 (complex n), d2 isn't zero, and V and V' are on-shell matrix elements of T. K.p = 0 and K² = -(4m² + p²) at both vertices, so

  d1² t(n) → c(p1²) c(p2²), with c as in section 2.

  A polynomial can't change a double pole. So if c isn't identically zero, then, since f2 and f0 are analytic, c(p1²) c(p2²) is non-zero for almost all kicks, and t(n) is non-zero for almost all n.
5. **Boosts.** The right side of step 3, at fixed P, is then a positive function of s alone. The integral of d⁴P over boosts at fixed s is infinite.
6. **The tuned case.** Suppose c = 0 for all Q² > 0. Then f0 = -2 f2 r², with r = (4m² + p²)/(4m² + b p²), and by analyticity this holds at timelike p² too. There r is real for s > 4m². So f0 and f2 have opposite phases. Theorem 1 gives a first-order rate of at least the sum over j of (|F_j| - Im F_j) R_j(s). For this scalar R_2 > 0 above s = 4m², and R_0 goes as (4m² - b s)², so it's non-zero for almost every s. The rate is finite only if f2 = i|f2| and f0 = i|f0| for almost every s > 4m². Opposite phases then force both to be zero there. An analytic function that vanishes on a stretch of its boundary is zero everywhere, against the assumption. So the first-order rate is infinite. ∎

**Checked by code.** The Ward identity with the contact term, to 1 part in 10^15. The pole's size at random strengths, for xi = 0, 1/6 and 0.4. That X4 is conserved, for xi = 0 and 0.3.

**Limits.**

- Lowest order. An infinite mass shift has to be absorbed, as B3 says.
- m > 0 is needed for the spin-0 part. A massless scalar with xi = 1/6 doesn't feel f0.
- **Composite scalars.** Form factors make a and b depend on Q², and they're complex at timelike p. Steps 4 and 5 still work if the pair amplitude is analytic out to the pole, but step 6 fails. A composite particle is safe if c isn't identically zero, which holds for a 1/r pull with f2 and f0 no worse than 1/Q².
- Spin-1/2 matter isn't done. The pole is there, but I haven't summed over spins.

## 4. The size (B5)

**Assumptions.** A trace-only Newton pull, used only for kicks with 1/Q between 52 micrometres and 1 metre. No timelike response is assumed: covariance carries the static tests to moving kicks. Steady production for 13.8 billion years, with no redshift. Electrons and pions both treated as point-like scalars.

My formula agrees with direct integration over the kicks to 0.4%.

**The error.** The rate per d⁴P/(2 pi)⁴ carries a 1/(2 pi)⁴ from the second kick. `boosts/PROOF.md` has it. `second_order.py`, part D, leaves it out. With it put back, that script gives 450 MeV for electrons, not 43. Its cut on the pair mass at 60 m accounts for the rest: without that cut I get 180 MeV. The pion figure hardly moves, because the rate climbs so steeply from threshold.

| Pairs | Budget | Total pair energy K where the budget is passed | Kick boost, (K/2)/Q, at 52 micrometres |
| --- | --- | --- | --- |
| pions | 10^-17 J/m³ (6 x 10^-5 eV/cm³) | 0.27 GeV, which is threshold | 4 x 10^10 |
| pions | 5.8 x 10^-7 eV/cm³ (gamma-ray cascades) | 0.27 GeV | 4 x 10^10 |
| pions, any spin mix, pair spin 4 and above only | either | 0.28 to 0.30 GeV | 4 x 10^10 |
| electrons | 10^-17 J/m³ | 180 MeV | 2 x 10^10 |
| electrons, any spin mix, pair spin 4 and above only | 10^-17 J/m³ | 2 GeV | 3 x 10^11 |

- **Lead with pions.** The neutral one decays straight to gamma rays. At K = 0.3 GeV the glow is about 10^4 eV/cm³, eight powers of ten over the first budget. Keeping only kicks between 52 and 104 micrometres still leaves 60 eV/cm³. So being point-like to a factor of a few doesn't matter.
- **Don't compare 40 MeV electron pairs with a light budget.** Each electron takes about 6 x 10^10 years to lose its energy to the microwave background, and the light it makes is near 1 eV. X-rays need pairs of about 1 GeV. There the energy in pairs is 0.35 eV/cm³, so electrons do pass the X-ray budget somewhere between 0.2 and 1 GeV.
- **Which boost?** At fixed energy, longer kicks need more: 7 x 10^14 for 1 metre. "10^10 at 52 micrometres" with the full range of kicks mixes the two. For pions it does no harm: kicks from 52 micrometres to 0.1 mm alone pass both budgets, at boosts of 4 to 7 x 10^10.
- **Any spin mix** uses the least value of the trace over mixes that keep Newton's pull. It was 0.77 to 0.84 of the trace-only value at four pair masses, with constant strengths in the window. NUMERICAL.
- **Forming time.** K/Q² is 0.01 seconds at 52 micrometres and two months at 1 metre, for K = 0.3 GeV.

**Finite age only.** Let pairs form for as long as K/Q² takes, count only pair masses below 4m, and use kicks up to 1 metre:

| Longest forming time | Pions over budget | Electrons over budget |
| --- | --- | --- |
| age of the universe | 10^43 | 10^29 |
| 100 Mpc | 10^39 | 10^24 |
| 10 kpc | 10^27 (10^25 for any mix) | 10^12 (10^10 for any mix) |

These sums use a lowest-order rate in flat, steady space, and the answers are far above the critical density. Read them as "ruled out by a wide margin", not as a prediction.

**What can honestly be quoted:** "A Newton pull that is exactly relativistic between 52 micrometres and 1 metre would fill space with pions. To avoid it, the average pull must stop being relativistic by a boost of about 4 x 10^10. If only the age of the universe limits it, the glow is too bright by at least 25 powers of ten."

## 5. Repairs to make

1. `rest-frame/REFEREE.md`, B4: replace the argument with section 3. Mark "Newton's combination, whatever the mix" as FALSE at finite Q.
2. `boosts/PROOF.md`, section 3: replace "A gap" with a pointer to section 3, and in Theorem 2 use pair spin 4 and above, with the absolute value inside the integral.
3. B5: change 40 MeV to 180 MeV or drop electrons, lead with pions, and give the boost as 4 x 10^10.
4. `second_order.py`: part C needs the p² theta term, and part D needs the 1/(2 pi)⁴.
5. Section 3 needs a fresh referee before anyone calls the general statement settled. Step 6 is the newest part.

I haven't searched for prior work on any of this.
