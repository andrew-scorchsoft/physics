# Referee's report: must a dark vacuum brake something?

*Note added later the same day. [The whole-paper referee](../../paper/REFEREE.md) found two gaps here. The identity in section 4 also needs g to have a static limit. And "under 3%" holds only at well-chosen boosts of about 10¹² to 10¹⁶ if the pull on light is trusted only down to 40 micrometres. The paper has the repaired wording. A later search also found that the identity is KNOWN: it's the once-subtracted dispersion relation at fixed k² - w² ([search](../../paper/SEARCH.md#h-the-identity-is-a-known-one)). So "we found no earlier example" of it, below, is out of date.*

**27 December 2026. One AI referee, who wrote none of it. No specialist has checked this.** It covers [section 4 of the sound-cone report](../REFEREE-SOUND.md#4-why-such-a-law-must-have-a-slow-branch-mine). I derived parts (a), (b) and (d) from the definitions before I read them. My code is in this folder and shares nothing with the other folders, except the rough ultraviolet sky levels, which I marked. **Anything marked [mine] is unrefereed.**

## 1. Verdicts

| Item | Verdict |
| --- | --- |
| (d), the claim about *leading* drag, if "holds down to 1 mm" is dropped | **FALSE.** I have a counterexample ([section 3](#3-the-counterexample)). So that condition does real work |
| (a) and most of (b) as our own | **KNOWN in substance.** Agler, McCarthy and Young, theorems 7.8 and 7.14 ([section 6](#6-who-has-what)) |
| (a) the leading form exists | **STANDS**, with one line added |
| (b) the formula for T(v) | **STANDS WITH CHANGES.** d(x) can be a distribution, and the integral must be read that way |
| (c) smooth means drag | **STANDS** |
| (d) the boxed sentence | **STANDS WITH CHANGES.** A better argument needs no leading form, and says "brake", not "brake, or push" |
| 20 micrometres, 1.4 mm, 0.7 micrometres | **STAND.** The first two are true but slack. The best I get is 1.7 to 1.9 cm |
| "At any speed up to 0.9999" | **STANDS** |
| **Part 2: is there drag that some observation must see?** | **No. The drag can hide.** It can start as late as 0.99998 of light speed, where nothing dense moves and nothing would notice |

**None of this meets the project's bar.** It tidies up a no-go inside a narrow setting.

## 2. Part 1, step by step

Write h = 1 - g. Since |g| <= 1 at real momenta, Re h >= 0 throughout the forward tube.

**(a) STANDS.** On each ray through a real forward direction eta, h(iy eta)/y only grows as y falls, so it has a limit, finite or not. If it's finite for one direction, Harnack's inequality makes it finite for all, and bounds h(λp)/λ on compact parts of the tube. *The missing line:* the limits on the imaginary directions fix the limit everywhere, because a function that's analytic in the tube and zero there is zero (Vitali). At real momenta the limit holds **only on average**, as a distribution. That's enough for real bodies, which average over directions and wavelengths.

**The general leading form [mine].** For an isotropic law with T(0) finite,

  L = -i w [ T(1) + ∫ dm(x) (w² - k²)/((1 - x²)(w² - x²k²)) ], with m >= 0 on 0 <= x < 1 and ∫ dm/(1 - x²) finite.

*Why.* At fixed k, Re L >= 0 makes iL a Nevanlinna function of w. Analyticity in the tube confines its cut to |w| <= k. T(v) >= 0 as v → 1 makes ∫ dm/(1 - x²) finite, so nothing sits at x = 1. *Conversely,* each piece is allowed in three dimensions too: -1/L splits into x²/w and (1 - x²)/(w - k·k/w), and w - k·k/w has positive imaginary part in the tube (it's a Schur complement). 200,000 random points agree (`identities.py`).

- m is the *weakening* of the pull, Re L, for a body at speed x. The drag is its Hilbert transform. **So a law whose weakening is a spike at one speed has a drag like 1/(x₀² - x²), which can't be integrated.** The formula in (b) still holds as a principal value, or along a contour just above the cut. I checked this for a spike at 0.6.
- T(v) falls as v grows, and stays between 0 and T(0).

**(b) STANDS, read that way.** There's no end term. The reason given is right but short: T is finite at v = 1, so f grows no faster than an inverse square root there, and that adds nothing to the contour. It matches the exact L to six figures for five laws.

A form that's easier to use [mine]. Let l0 = Re ℓ(0), the weakening of Newton's pull: 1 - g(0, k) = k l0. Then

  T(0) = l0 + (2/pi) ∫₀¹ d(x) dx/(x sqrt(1 - x²)).

**Newton's law bounds l0, not T(0).** The two agree only if there's no drag. Section 4(d) uses it only in that case, so it's safe there. It should say so.

**(c) STANDS.**

**(d) The argument is right. Its condition is too strong for the headline, and its numbers are weak.** With no leading drag, T(v) = T(0) sqrt(1 - v²). My dual bound gives 6.4 x 10⁻²² s where the earlier referee's grid gave 6.6, on their own problem. If the floor is allowed to fall as sqrt(1 - v²), as it should, their 20 micrometres becomes 68, and 1.4 mm becomes 4.8. The best over all speeds is **1.7 to 1.9 cm**, from photons near 0.5 GeV (`cross_check.py`, `floor.py`). The 0.7 micrometres is right: it's (pi/2) x 4.5 x 10⁻⁴ x 1 mm. I opened the table. It's a 68% limit on a 1/r² potential, of either sign.

## 3. The counterexample

*Can a law have no drag at leading order, and hide it at the next?* **Yes [mine].** Let Z1 = sqrt(k² - w²), Zc = sqrt(k² - w²/c²) and

  g = [1 - e + e/(1 + D Z1)] · [1 + a Zc · D Z1/(1 + D Z1)]⁻⁸ · [1 + a Z1]⁻⁸,

with c = 0.9, a = 15 nm, D = 10 km and e = 10⁻⁵ (`escape.py`).

- |g| never passed 1 at four million real momenta or two million points of the tube, and no pole turned up. *That's NUMERICAL, not a proof.*
- The leading form is 10 cm x Z1, so **no body much bigger than 10 km feels drag at leading order, at any speed.**
- The glow at order G is under 1% of the measured sky.
- Newton's pull changes by 2.5 parts in 10⁴ at 1 mm. Most of the 10 cm shows up as a change of G by 1 part in 10⁵, which no lab test sees.

The drag hasn't gone. It acts on small things faster than 0.9. So **drag can hide by size as well as by speed.** Section 4(d) needs its condition, and the last question in its section 8 is answered: for *leading* drag, no.

## 4. The repair: exact at one length, with no leading form [mine]

**The idea.** Follow the curve p² = M² instead of a straight line. Put w = M sinh ζ, k = M cosh ζ with 0 < Im ζ < pi. That strip lies in the forward tube, and **both its edges are real spacelike momenta**, which are just what moving bodies feel. Its middle line is the imaginary directions, where the sky speaks.

**Identity.** For any bounded, causal, isotropic, real response, almost every M, and v = tanh a, gam = cosh a:

  **h(iM gam, iM gam v) = h(0, M) + (1/pi) ∫₀^∞ dθ Im g(M sinh θ, M cosh θ) [2 coth θ - tanh(θ - a) - tanh(θ + a)].**

*Proof.* Put t = e^ζ, which maps the strip to the upper half-plane. By symmetry and reality, h on the edge t < 0 is the complex conjugate of h at -t. Write h as the Cauchy integral of its imaginary part, take the value at t = 1 from the value at t = i e^a, and fold θ onto -θ. ∎ It matches three laws at three settings to six figures, one of them a law that overshoots. In the leading form it turns into (b).

The bracket equals 2(1 - x²)/[x(1 - x²v²)] with x = tanh θ, so **it's positive**. Three things follow.

1. **No drag means a relativistic law, length by length.** If Im g = 0 on the curve, then h is the same all along it.
2. **It must brake, not just push.** The left side is large, by the sky. If h(0, M) is small, then Im g > 0 somewhere on the curve. (This is drag on a ripple with that one wavelength moving at that speed. A solid body averages over ripples, and I haven't shown that some solid body has a net brake.)
3. **A clean bound.** If nothing slower than c is braked or pushed on this curve, then

  **h(iM gam, iM gam v) <= h(0, M) sqrt((1/c² - v²)/(1 - v²)).**

*Proof of 3.* Let σ = (w/k)². With no drag below c, h is analytic in σ everywhere except on [c², 1]. The map s = sqrt((1 - σ/c²)/(1 - σ)) sends that region to Re s > 0. The lab is at s = 1 and the sky at s = R, the square root above. Harnack's inequality for a positive harmonic function gives a ratio between 1/R and R. ∎ The sound cone's leading form saturates it, so it can't be improved.

**The number, with no leading form.** The sky and |g| <= 1 then say that if *nothing* slower than light is braked at length 1/M, the pull at rest there obeys:

| 1/M | g(0, M) is at most |
| --- | --- |
| 52 micrometres | 0.008 |
| **1 mm** | **0.03** |
| 1 cm | 0.21 |
| 10 cm | 0.78 |

So gravity would all but vanish at a millimetre. No fit to a 1/r² term is needed to reject that. (A pull that's equally weak at all lab lengths would also need the G of planets to be tens of times the lab's.)

*Hidden assumptions I looked for.* T(0) finite isn't needed any more. The sky part still needs what section 4 lists: one filter for both spins, a classical record, light feeling the same g as masses, order G with least noise, |g| <= 1 at *every* real momentum, and no preferred direction.

## 5. Part 2: the least drag

**It's zero, for every body we know of.** For neutron stars at 0.05 to 0.3, pulsars at 0.003, and galaxies and planets at 0.001, the least steady drag is exactly nothing. The sound cone with c above their speed does it: g is real below c, at every wavelength. The drag can wait until close to light speed.

**How close?** Bound 3 gives a floor on the weakening of Newton's law for *any* law with no drag below c. The last column is the best explicit law [1 + aZ(c)]⁻ⁿ[1 + aZ(1)]⁻ᵐ I found (`floor.py`, `cross_check.py`).

| Nothing braked below c = | Any law: 1/r² term at 1 mm, at least | Explicit law |
| --- | --- | --- |
| 0.003 | 5 x 10⁻⁹ | 1.3 x 10⁻⁷ |
| 0.03 | 5 x 10⁻⁸ | 1.1 x 10⁻⁶ |
| **0.3** | **5 x 10⁻⁷** | 1.1 x 10⁻⁵ |
| 0.9 | 2 x 10⁻⁶ | 4 x 10⁻⁵ |
| 0.9999 | 1 x 10⁻⁵ | 3 x 10⁻⁴ |
| 0.99999 or so (boost 200) | - | 4 x 10⁻⁴ |
| boost above about 10⁵ | more than 4.5 x 10⁻⁴ | - |

The published limit is 4.5 x 10⁻⁴. So:

- **The drag can hide at any speed up to at least 0.99998.** That's by explicit laws, checked at order G. The version with n = m = 8 passed the earlier referee's order G² check, and reaches about the same speed.
- **It can't hide above a boost of about 10⁵** (1 - v of 5 x 10⁻¹¹). That uses only X-rays and gamma rays, and takes the weakening at 1 mm to be the fitted 1/r² term. *Between boosts of 200 and 10⁵ I don't know.*
- The middle column uses poorly known ultraviolet light. With X-rays and gamma rays alone it drops by about 60 for slow c, 7 at 0.9999.

**What does move that fast?** Cosmic rays, electrons in jets, beams at colliders, and some electrons inside neutron stars. **They wouldn't notice.** On shell, a particle's stress contracted with Einstein's form is m⁴/2E², so the loss *falls* with energy. With the largest a that Newton allows and c = 0.9999 (`escape.py`):

| | Share of energy lost to drag, at most |
| --- | --- |
| Proton, 10²⁰ eV, 100 Mpc | 10⁻⁴⁴ |
| LHC proton, 10 hours | 2 x 10⁻³⁵ |
| Electron, 1 TeV, 1 kpc | 4 x 10⁻³⁹ |
| 100 MeV electron in a neutron star, 10¹⁰ years | 3 x 10⁻²² |

This is order G for one particle at a time. Only a dense, solid body moving at nearly light speed would notice, and none is known.

**So no merger, pulsar or planet has to see anything.** What survives is a choice of two: *either things slower than c are braked, or Newton's law has a 1/r² tail above the floor in the table.* To force neutron stars at 0.3 to show drag, that tail must be limited to 5 x 10⁻⁷ at 1 mm, 900 times better than now. And section 3 shows a second way to hide, by size.

*This says nothing about slowly changing forces.* Bodies that speed up or orbit can still shed a little sound. The earlier report covers that.

## 6. Who has what

*Searched on 27 December 2026: web (7 queries), arXiv abstracts (7, most of which returned nothing), INSPIRE (one full-text query that worked, and one "cited by" query that failed), and Zenodo (4, whose matches were useless). GitHub wasn't searched. I didn't do a full citation search.*

| Work | What it has | Opened? |
| --- | --- | --- |
| **Agler, McCarthy and Young**, "A Carathéodory theorem for the bidisk via Hilbert space methods", [1002.3727](https://arxiv.org/abs/1002.3727) | **Part (a), and the core of (b).** Theorem 7.8: at a boundary point with a finite slope, the directional derivative exists, is analytic and is homogeneous of degree 1. Theorem 7.14: it's given by one Pick function h, with -z h(z) also Pick. For an isotropic law, w + k and w - k are two half-plane variables, so this is our case | Yes |
| **Drozhzhinov**, Tauberian theorem and "quasi-asymptotics of passive systems", [Math. USSR-Sb. 45 (1983) 45](https://www.mathnet.ru/eng/sm2180) | From its abstract: scaling limits near zero for functions of positive imaginary part in a tube over a cone, with passive systems as the example. The general version of (a) | Abstract only |
| **Vladimirov**, [Linear passive systems](https://www.mathnet.ru/eng/tmf4553) (1969), and [Holomorphic functions with nonnegative imaginary part in a tubular domain over a cone](https://www.mathnet.ru/eng/sm3582) (1969) | Passivity as positive real matrices in a tube over a cone, and dispersion relations in many variables | Record pages only. The full texts wouldn't download |
| **Creminelli, Longo, Salehian and Zahed**, [2512.10843](https://arxiv.org/abs/2512.10843) | **The closest in physics.** Response G(w, k) without Lorentz symmetry, analytic in the same tube, with positivity carried into the tube, Herglotz-Nevanlinna functions, and integral constraints on Im G (eqs 5.6 to 5.10). They assume w Im G >= 0. We assume \|g\| <= 1 instead, and don't fix the sign of the drag | Yes, sections 5 and 8 |
| **Creminelli, Janssen, Salehian and Senatore**, [2405.09614](https://arxiv.org/abs/2405.09614) | **Leontovich's relation** (eq 4.8), Kramers and Kronig along w, k + (z - w)ξ with \|ξ\| < 1, and bounds on media from it. Proposition 4's straight rays are the same device | Yes, sections 4 and 8 |
| **Llosa and Salvat**, [1905.06069](https://arxiv.org/abs/1905.06069) | The same for three space dimensions, comparing Leontovich with Melrose and Stoneham | Yes, section 5 |
| **Gavassino**, [2301.06651](https://arxiv.org/abs/2301.06651) | A cousin of (d): sound at exactly light speed can't be damped. **Heller and others**, [2212.07434](https://arxiv.org/abs/2212.07434), have the inequality it rests on (I read only their abstract) | Yes |
| **Luger and Nedic**, [1705.10562](https://arxiv.org/abs/1705.10562) | The integral representation in several variables | Introduction only |

- I found Leontovich's *relation*, and people who combine it with positivity. I didn't find a "Leontovich inequality", and I didn't open the 1961 paper.
- *We found no earlier example* of the formula written in terms of drag, of the identity along p² = M², or of a link between either and a dark vacuum. All three are short steps from the works above. **A proper search is needed before anyone claims them.** The identity is the likeliest to be in the books, as a dispersion relation at fixed p².

## 7. Repair text

**1. Head of section 4, credit:**

> Parts (a) and (b) rest on known mathematics. For two half-plane variables, which is what an isotropic law has, Agler, McCarthy and Young ([1002.3727](https://arxiv.org/abs/1002.3727), theorems 7.8 and 7.14) show that the leading form exists and is fixed by one Pick function. Dispersion relations along slanted lines in (w, k) are Leontovich's. What we add is the form in terms of drag, and its use on the vacuum glow.

**2. (a):** add "At real momenta the limit holds as a distribution, which is enough for bodies of finite size. By Vitali's theorem the limits along imaginary directions fix L."

**3. (b):** add "d(x) may be a distribution. Then the integral is a principal value, or runs just above the cut."

**4. (d):** replace the condition "a leading form that holds down to 1 mm" with:

> The statement about *leading* drag needs a leading form that holds down to 1 mm. Without that it's false: a law can have no leading drag on any body bigger than 10 km. But the conclusion doesn't need it. Along the real momenta with k² - w² = M², the drag, weighted by a positive factor, equals the weakening that the sky demands minus the weakening of Newton's pull at length 1/M. With no drag there, Newton's pull at 1 mm would be under 3% of Einstein's.

**5. (d), the box:**

> **A causal average pull that's never stronger than Einstein's, darkens the vacuum and keeps Newton's law at a millimetre must take energy from something about a millimetre in size or smaller that moves slower than light.**

**6. (d), numbers:** "at least 20 micrometres" and "1.4 mm" can stay. Better: "at least 1.7 cm". Say that Newton's law bounds l0, which equals T(0) only without drag.

**7. "It doesn't say at what speed the drag starts":** add "It can start at 0.99998 of light speed, and must start below a boost of about 10⁵. Nothing we know of at those speeds would notice."

**The sentence a paper could safely print:**

> Within the assumptions listed, at lowest order, a causal and isotropic average response that is never stronger than Einstein's, keeps the vacuum dark and keeps Newton's law at a millimetre must dissipate for some sources moving slower than light; the dissipation can be confined to speeds within about two parts in 100,000 of light speed, so no known body need show it.

## 8. What this leaves open

- **Does the drag have to start below a boost of 200, or 10⁵?** The best explicit laws need about 20 times more weakening than my floor. A better law or a better bound would close that.
- **Can a 1/r² term at 1 mm be limited to 5 x 10⁻⁷ of Newton's?** Then any law of this kind would have to brake neutron stars that merge at 0.3 of light speed, unless it hides by size.
- **Is hiding by size limited by comparing G in the lab with G in the sky?** The counterexample shifts G between lab and planet by about 1.9 cm/D or more. A limit on that shift would cap D.
- **Does the identity along p² = M² give useful bounds for real media?** There the drag has a fixed sign, so it would be stronger.
