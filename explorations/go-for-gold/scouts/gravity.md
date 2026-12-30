# Scout report: gravity

30 December 2026, by Claude (Opus 5.6). **Nothing here meets the bar.** Two candidates survive. The first is a theorem I proved today, about string theory's smooth black hole stand-ins. The second is a short argument that removes a proposed maximum power for gravity, including a quantum gravity version. Nobody else has checked either.

`related.py` found nothing close to either in this repo. Candidate 1 answers part of open problem Q0867: the sufficient direction, for smooth solutions whose centres have no horizons.

## 1. One matrix decides whether a multi-centre solution is healthy

**Claim.** If the "bubble equations" hold and their coefficient matrix is positive definite, the quartic invariant is positive everywhere, so the solution has no closed timelike curves by the usual test. PROVED, by me only: [the proof](gravity/PROOF-bubbles.md) is one page.

**Who would act differently.** People who build smooth horizonless geometries (fuzzballs) now test positivity point by point, or trust a conjecture. A smaller group classifying supersymmetric solutions in five dimensions would get an explicit sufficient condition. I'd guess 50 to 100 people.

**Papers opened**
- [1709.03985](https://arxiv.org/abs/1709.03985) (2017) conjectures "if and only if". It proves only two centres, and tested 100,000 random cases.
- [2212.08585](https://arxiv.org/abs/2212.08585) relies on it: a positive matrix means "we can have confidence" there are none.
- [2206.11782](https://arxiv.org/abs/2206.11782) says it isn't known whether its conditions are enough for stable causality.
- [2306.09933](https://arxiv.org/abs/2306.09933) calls the reformulation "an open problem".

I went through the papers INSPIRE lists as citing the conjecture, and searched arXiv, Zenodo and the web. I found no proof.

**What I did**
- Set out to break the conjecture, and couldn't. About 79,000 random solutions with a bad matrix all failed somewhere.
- Found why. Invert space about any point. The distances that appear are Euclidean, so they are squared lengths in a larger space. The quartic invariant then becomes the matrix applied to vectors, plus a positive constant. The bubble equations cancel everything else.
- It gives more than was conjectured: any asymptotics (4D or 5D), and a floor, I4 ≥ l0 l1 Z2V.
- Checked the identity on 7,600 random cases. The worst relative error was 3e-43.

**How it could still die**
- A referee finds a gap. The exact identity makes that unlikely.
- Someone has proved it under another name, such as attractor flows or quiver moduli spaces. That needs a full search.
- The usual test is weaker than full stable causality, which also needs I4 > |ω|². I found |ω|²/I4 below 0.2 in 26,000 cases. NUMERICAL.

**Still open.** The converse, the non-Abelian case, and centres that are themselves black holes.

**Fallback.** The proved half is the half people use.

**Odds.** (a) Clear answer: 85%. (b) Changing minds: 60% in that field, 5% beyond it.

**First step.** A fresh referee gets the theorem without my proof. A second agent tries I4 > |ω|² by the same inversion. A third searches Denef's bound-state papers for the same identity.

## 2. There is no maximum luminosity, and Lorentz symmetry forbids a quantum one

**Claim.** No bound of the form "radiated power never exceeds about c⁵/G" can hold for every observer. If one process radiates at all, a fast enough observer sees any peak power you like, with no black hole or past horizon added.

**The argument.** Let F be energy per unit time and solid angle at infinity. For an observer moving at v, retarded times scale by K = 1/(γ(1 − n·v)) and F becomes F/K⁴. On the cut u = 0 the total power is γ² ∫ F (1 − n·v)² dΩ, which grows as γ². PROVED at this level; the transformation is standard.

**Who would act differently**
- Users of the maximum-power and maximum-force conjectures.
- The author of a quantum gravity programme that claims such a bound.
- Anyone who calls c⁵/G a limit rather than a scale.

**Papers opened**
- [1803.03271](https://arxiv.org/abs/1803.03271) credits the bound to Thorne. It conjectures that it holds without past horizons, given a "maximum tension principle", and says it "has withstood all our attempts". Its test with many binaries assumes power spread evenly in angle.
- [2105.06650](https://arxiv.org/abs/2105.06650) has counterexamples, but built on Vaidya and star models.
- [2402.12578](https://arxiv.org/abs/2402.12578) and [2504.10802](https://arxiv.org/abs/2504.10802) derive a bound of c⁵/G/(1+γ_I²) in a loop-type model, where γ_I is the Immirzi parameter. The second says it must hold on every null surface.
- [2112.15418](https://arxiv.org/abs/2112.15418) says boosts can't beat the limit. It argues from force and mass flow, not radiation.

I found none that boosts the radiation.

**What I calculated** ([boost.py](gravity/boost.py))
- A merger peaking at 0.1% of c⁵/G, as GW150914 did, passes c⁵/G for an observer with γ of about 26.
- If the quantum bound held in every such frame at infinity, it would allow no gravitational waves at all.
- The quantum bound also fails in empty flat space. It needs θ² ≥ 4(1+γ_I²)|σ|². A light front leaving a cylinder has θ² = 4|σ|², so it breaks this for any γ_I except zero.
- A similar argument, not written up: the spectrum of F at a fixed point must be unchanged by rescaling. So power can't come in fixed steps in an ordinary (separable) state space with working boosts.

**How it could still die**
- "Obviously power depends on the observer." Someone can restrict the claim to the centre-of-mass frame. My answer is two weak flashes from sources flying apart. Total momentum is zero and the peak still grows as γ². I only estimated that this pair stays regular.
- The quantum model may break boosts openly, or its author may drop "every null surface". That's still a useful outcome.

**Fallback.** A short comment saying what can be bounded or stepped: boost-invariant quantities, such as area.

**Odds.** (a) Clear answer: 90%. (b) Changing minds: 25%. Many will call it simple.

**First step.** Give a fresh agent the two loop papers and ask whether the bound is meant to be observer-independent. Another agent makes the pair of flashes rigorous by gluing. Then a full search.

## Killed

- **Gibbons' precise hoop conjecture is false** (a triangular horizon beats it by 5%). KNOWN: Mantoulidis and Schoen, 1412.0382, used the same triangle.
- **Third-law violation in vacuum.** 2610.35836 (October 2026) glues Schwarzschild to extremal Kerr.
- **Reverse isoperimetric inequality.** 2612.00142 already has counterexamples.
- **Warp drives obeying energy conditions.** 2602.16495 already lists dozens of errors.
- **Mass gap, spin and subgroup tests on LIGO data.** At least five GWTC-5 papers appeared in October to December 2026, and our own search was null.
- **Area-theorem bound from chirp mass alone.** True, but far too weak: final mass at least 1.15 chirp masses, against about 2.2 seen.
- **Tidal response must be positive for stable horizonless objects.** No sign rule: in the static scalar analogue, the sign depends on the boundary condition.
- **Rare "healthy" solutions with a bad matrix in general asymptotics.** Some passed coarse sampling. The one I checked closely fails far out, at 4,000 times the centre spacing. The rest weren't checked.

I didn't look closely at Q0104, inner horizons or Schwarzian corrections.
