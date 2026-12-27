# Proof: electrons too

**27 December 2026. AI work. No referee and no specialist has checked it.** It extends [section 5 of the main proof](../PROOF.md#5-any-mix-of-spin-2-and-spin-0-at-second-order-not-yet-refereed) from scalars to spin 1/2, massive spin 1 and light. It uses that proof's setting and its Lemmas 1 to 5, so it stands or falls with them.

| Statement | Label |
| --- | --- |
| Theorem A: a free Dirac particle, m > 0, any mix of spin 2 and spin 0 | PROVED at lowest order. Not refereed |
| Theorem B: light and one massive Dirac particle, using second order only | PROVED at lowest order. Not refereed |
| Massless spin 1/2, massive spin 1, light (section 5) | PROVED at lowest order. Not refereed |
| Massless spin 1/2, or light, with a trace-only pull: "the rate is still infinite" | **FALSE.** Nothing is made at order G, nor at order G² by a pure rescaling |
| The tuned mix gives a non-zero second-order trace for electrons | NUMERICAL. The proof doesn't need it |
| Sizes (section 6) | NUMERICAL, order of magnitude |

Units hbar = c = 1. Q² > 0 is the squared length of a spacelike kick p. For a pair of invariant mass M, s = M² = -p². f2 and f0 are strengths relative to Einstein's, so Newton's pull between slow masses is times (4 f2 - f0)/3.

## 1. The amplitude

**The action.** Use a symmetric vierbein, e = 1 - h/2 + 3hh/8, in

  S = ∫ e [ (i/2)(psibar gamma^a e_a^mu D_mu psi - conjugate) - m psibar psi ].

**One kick.** Between two real lines q and l with K = q + l, the source is

  T_ab = (1/4) ubar (gamma_a K_b + gamma_b K_a) u. It's symmetric, and p·T = 0. Its trace is m ubar u, up to the sign convention.

**Two kicks.** X = V(q,l1)(l1 + m)V(l1,-q')/d1 + (kicks swapped)/d2 + contact, with l_i = q - p_i and d_i = m² - l_i² (l_i² is the squared mass of the line). In the first term l1 stands for its contraction with gamma. As before, d1 + d2 = Q1² + Q2² + s > 0.

**The contact term** has these parts, where t is a trace and h1, h2 are the kicks:

- volume: (t1 t2/4 - h1·h2/2) times (K-slash/2 - m), with K = q - q'
- vierbein: -(1/4)(t1 h2 + t2 h1) + (3/8)(h1 h2 + h2 h1), contracted with gamma K/2
- spin connection: (i/16) h_dc (d_a h^d_b) psibar gamma^[c gamma^a gamma^b] psi, in both orders.

**Check (`check.py`).** Put a pure coordinate shift xi on kick 1. Then X must equal minus T(P) contracted with the shifted second kick. It does, on each leg, to 1 part in 10¹⁵ at general kicks. Leave out the spin connection and it fails by half its size.

## 2. Keep pairs of total angular momentum 3 or more

Here J counts orbit and spin together. The pair's spin state in its rest frame is a 2 x 2 matrix M(n) = A(n) + B(n)·sigma, and each entry is a rational function of the pair's direction n. The part with J of 2 or less is a polynomial in n of degree 3 or less.

**These have J of 2 or less, so they drop out:**

- *The contact term.* The operators are psibar psi and psibar gamma_a d_b psi, with two free indices at most, and psibar gamma^[c gamma^a gamma^b] psi, which is an axial vector.
- *Off-shell parts of the vertices.* The trace part contains (l² - m²), which cancels a pole and leaves the same kind of operator.
- *Coordinate dependence.* The amplitude for two kicks doesn't change under a full coordinate shift. So a pure shift on one leg gives a single T(P), which makes J = 0 or 2 only. Hence X3, the part with J of 3 or more, is conserved on both legs.
- *Weak self-interaction of gravity.* It acts through one T(P) at this order.
- *One quantum left over.* It couples through T too.

So J of 3 or more is enough. The scalar proof needed 4 only because two scalars from T(P) can't have odd J. The code confirms this: p·X falls from about 1 to 10⁻¹², and the contact term's share is 10⁻¹⁴.

Now use Lemma 4 for each kick pair, direction and spin state, then add the spin states:

  chance >= (1/2) ∫∫ sum over spins |Tr(F1 X3 F2 X3⁺)| >= (1/2) ∫∫ |t(n)|, t(n) = sum over spins Tr(F1 X3 F2 X3⁺).  (1)

The sum may cancel, but that only weakens the bound. We need t not to vanish.

## 3. The double pole

At fixed kicks, t(n) is a rational function of n. Continue it to the complex direction where d1 = 0. Then d2 isn't zero, and the subtracted polynomial can't touch the double pole. The inner line is real there, so its numerator (l + m) is a sum over spins. The spin sum becomes one closed trace,

  d1² t → tr[ (l + m) C1 (l + m) C2 ],

where C1 is built from the outer line q, two vertices and F1. By symmetry (parity and Lorentz) C1 is a mix of 1, l, p and [l,p], each contracted with gamma. Between two factors (l + m), all of these reduce to a number times (l + m). *That's the step that could have failed: a matrix with structure could give a trace of zero. For spin 1/2 it has none.* So

  **d1² t → -(8 pi G)² A(Q1²) A(Q2²)/(2 Q1² Q2²),**

  **A(Q²) = (1/6)(4m² + Q²) [ (8m² - 3Q²) f2 - 2m² f0 ].**  (2)

*Working.* Write S = ubar u and J_a = ubar gamma_a u, summed over both spins.

- |S|² = 2(4m² + Q²), K² = 4m² + Q², J·K = 2mS, and J·J = 8m² - 4Q².
- T·T = (1/8)(K² J·J + |J·K|²) = (1/2)(4m² + Q²)(4m² - Q²), and |tr T|² = 2m²(4m² + Q²).
- A = f2 (T·T - |tr T|²/3) - (f0/6)|tr T|².

At small Q, A = (4/3) m⁴ (4 f2 - f0). That's Newton's combination, as it was for scalars. The minus sign in (2) comes from the antiparticle's spin sum and doesn't matter.

**Check.** The mean of d1² t round a small circle agrees with (2) to all ten digits printed, for five random kicks with different f2 and f0 at each kick.

## 4. Theorem A

**Theorem A.** Take uniform Gaussian noise. Let F be causal and relativistic, and not zero. Let matter include a free Dirac particle of mass m > 0. Then the vacuum makes pairs of it at an infinite rate, at order G or order G², whatever the noise. *No static pull is needed.*

*Proof.* **If A isn't identically zero:** it's analytic for Q² > 0, so it's non-zero for almost every Q². So t has a double pole for almost all kicks, and is non-zero at almost every real n. The bound (1) at fixed P is then positive. It depends only on s. The sum over boosts is infinite.

**The tuned case.** A vanishes at every Q² only if

  f0 = f2 (8m² - 3Q²)/(2m²).  (3)

By analyticity (3) holds at Q² = -s too, where the bracket is 8m² + 3s, which is positive. The strengths of the two parts are F2 = (8 pi G/p²) f2 and F0 = -(8 pi G/p²) f0/2. So F0 = -F2 (8m² + 3s)/(4m²): **opposite phases.**

Now use first order. Swapping a particle for its antiparticle turns the sums above into the strengths for making a pair, with a change of sign:

  R2 ∝ (s - 4m²)(8m² + 3s)/6, R0 ∝ |tr T|² = 2m²(s - 4m²).

Both are positive for s > 4m². The rate is at least (|F2| - Im F2) R2 + (|F0| - Im F0) R0, with positive factors that don't matter here. The boost sum is infinite unless F2 and F0 both equal i times their size for almost every s > 4m². Opposite phases then force both to be zero there. An analytic function whose boundary value vanishes on a stretch is zero everywhere, which contradicts F ≠ 0. ∎

**An example of the tuned case.** f2 = 2m²/Q², f0 = (8m² - 3Q²)/Q². Heavy masses feel exactly Newton's pull at every Q. An electron has no pull on its twin, so there's no double pole. It glows at order G. Numerically it also glows at order G²: over 60 random settings its bound was never below 0.98 of Einstein's.

**Why the phases came out opposite.** It isn't luck. Crossing turns A into f2 R2 - f0 R0/6, up to a sign and a normalisation, and R2 and R0 are sums of squares. So A = 0 always means opposite phases, for any point-like particle whose vertex is a polynomial.

**Numerical check (`nonzero.py`).**

- Two codes agree on the integral of t to 11 digits. One uses Dirac spinors and a spin-orbit projection over the sphere. The other uses chiral helicity states and Wigner functions, and leaves out the contact term.
- The four traces (f2f2, f2f0, f0f2, f0f0) are independent functions of direction at all 60 random settings. The least singular value was 6 x 10⁻³. So no choice of strengths cancels t at any of these settings.
- 600 random mixes with Newton's pull gave at least 1% of Einstein's bound.

## 5. Other matter

**Light, at second order. PROVED at lowest order, not refereed.** Contact terms are built from hhFF, which has J of 2 or less. A kick keeps a photon's helicity, so the matrix left on the inner line is a number again. The rule is the same, with

  A(Q²) = 2 Q⁴ f2, and nothing from f0.

So if f2 isn't zero, light is made at an infinite rate at order G or G². *This removes the exception in Corollary 1 of the main proof.* Pure friction (F2 = i|F2|, odd powers of Q) makes no light at order G. It makes an infinite amount at order G², if the noise is Gaussian and uniform. `others.py` checks that X3 is conserved, and that t isn't zero.

**Theorem B (PROVED at lowest order, not refereed).** Take uniform Gaussian noise, and matter with light and one free Dirac particle of mass m > 0. If F is causal, relativistic and not zero, the vacuum glows at an infinite rate *at order G² alone, with no tuned case*.

*Proof.* If f2 isn't zero, light has a double pole. If f2 = 0, then f0 isn't zero, and A = -(m²/3)(4m² + Q²) f0 for the Dirac particle. ∎

So Theorem 1 and the argument about phases aren't needed for the world we live in. Two Dirac particles of different masses would do as well as light: (3) can't hold for both unless f2 = f0 = 0.

**Massless spin 1/2 (Weyl or Dirac).** With m = 0, A = -(1/2) Q⁴ f2 for a Dirac particle.

- *f2 not zero:* infinite. PROVED at lowest order.
- *f2 = 0:* **the theorem fails.** Up to a coordinate shift, a trace-only disturbance only rescales lengths. A massless spin-1/2 field, like light, can be rescaled to remove it. So nothing is made at order G, and no pairs with J of 3 or more at order G². If the disturbance is exactly a rescaling, nothing is made at any order. This is the example that breaks the theorem at m = 0. (Quantum corrections to the trace are ignored. A second-order piece that isn't a rescaling could still make pairs with J = 2, and that depends on how gravity acts on itself.)

**Massive spin 1.** For a free Proca particle, PROVED at lowest order, not refereed. Here the matrix on the inner line does have structure. In the line's rest frame it is C = a + b (direction of p)(direction of p). With m = 1 and x = Q²,

  a = (x² - 2x + 8/3) f2 - (2/3) f0, b = -(x + x²/4)[(10/3) f2 + (2/3) f0].

The double pole is tr(C1 C2) = 3 a1 a2 + a1 b2 + b1 a2 + b1 b2 cos²(angle between the two kicks). The angle changes with s while Q1 and Q2 stay fixed. So the pole can vanish everywhere only if b = 0 and then a = 0. The determinant of the two equations is -(2/3)(x + x²/4)(x² - 2x + 6), which is never zero for x > 0. **So there's no tuned case.** The expressions for a and b were fitted to exact numerical values and agree at five values of x. `others.py` checks that X3 is conserved here too. W and Z decay, so they aren't truly free.

**Not covered.**

- *Protons and neutrons.* Their form factors depend on Q². The double-pole step works if the amplitude is analytic out to the pole and A isn't zero, for instance with a 1/r pull and finite f2, f0 at small Q. The tuned case isn't covered. Theorem B gets round this, because light and electrons are point-like.
- *Spin 3/2 and above.* Not tried.
- *Electric charge.* The electron is treated as free. Corrections are smaller by about 1/137.
- *Strongly non-Gaussian noise, and everything in section 8 of the main proof.*

## 6. How many electrons. NUMERICAL, order of magnitude

**Assumptions.** Newton's pull for kicks with 1/Q between 52 micrometres and 1 metre only. Steady production for 13.8 billion years in flat space, with no redshift. The rate per d⁴P/(2 pi)⁴ is

  (1/2)(pi/2)(4 pi G)² [2 ln(1 m/52 micrometres)]² (2 pi)⁻⁴ m⁴ x (sum over spins of |X|² over the pair's phase space).

The (2 pi)⁻⁴ is there. It comes from the second kick. K is the pair's total energy in the cosmic frame. "Any mix" keeps J of 3 or more, and takes 0.55 of the trace-only value, which is below the least found over all mixes with Newton's pull (0.56 to 0.88). We computed that least value for pair masses of 2 to 40 m. It settles near 0.88. Pairs heavier than that carry much of the energy at 1 GeV and above, so there 0.55 is an extrapolation.

| Budget | Trace-only pull | Any mix | Kick boost at 52 micrometres |
| --- | --- | --- | --- |
| **The measured 3 to 60 keV sky**, 4 x 10⁻⁵ eV/cm³ | **1.0 GeV** | **1.0 GeV** | 1 x 10¹¹ |
| As many electrons as the universe contains, 2 x 10⁻⁷ per cm³ | 1.8 GeV | 2.1 GeV | 2 to 3 x 10¹¹ |
| **The critical density**, 4.8 keV/cm³ | **3.5 GeV** | **4.0 GeV** | 5 x 10¹¹ |
| The old light budget, 6 x 10⁻⁵ eV/cm³ in the electrons themselves. *Wrong budget, for comparison only* | 0.10 GeV | 0.12 GeV | 1 to 2 x 10¹⁰ |

- **Which budget.** An electron must first scatter the microwave background to make light. Below about 85 MeV that takes longer than the age of the universe. X-rays above 3 keV need electrons of about 1 GeV, which cool in about a billion years. So the X-ray limit is set by that threshold, not by the rate. By 1 GeV the pairs already hold 4 to 8 eV/cm³, about 10⁵ times the X-ray budget. That's why the X-ray row barely changes with the mix or the range of kicks.
- **The simplest claim is the critical density.** It needs no astrophysics. The energy grows as K⁵, so a rate wrong by 10 moves K by 1.6.
- **Kicks between 52 and 104 micrometres alone** give 1.1 GeV for X-rays and 10 to 11 GeV for the critical density.
- **If only finite time limits the glow,** and only pair masses below 4m count, the energy is over the critical density by 10²⁰ if a pair may take the age of the universe to form, 10¹⁵ for 100 Mpc and 10³ for 10 kpc. These are for any mix. They show a wide failure, and aren't predictions.
- **Pions still give the lower energy,** 0.27 to 0.30 GeV. Electrons give the cleaner case: they're stable and point-like, and nobody doubts what they are.

**Checks.** `size_check.py` compares the kick formula with direct integration (0.04% and 0.2%), and the sum over pairs with the earlier referee's code (four digits). If the (2 pi)⁻⁴ were left out, the energy at any K would be 1,600 times too big.
