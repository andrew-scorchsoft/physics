# Proofs: no noise can keep relativistic classical gravity dark

Written by an AI agent on 27 December 2026. **Nobody has refereed it**, and no specialist has read it. PROVED means that the argument is written out here, at lowest order in the coupling. `scripts/check.py` checks the constants and the two inequalities numerically.

Units hbar = c = 1. Signature (-,+,+,+), so p^2 > 0 is spacelike. For timelike p write s = -p^2 > 0. "R31" and so on are our results.

## 0. Setting

- **Matter** is an ordinary quantum field theory in its vacuum. It couples through phi_a J_a, where J is a conserved source (for gravity, phi = h/2 and J = T).
- **The mediator** is a classical record phi plus pure decoherence. All of it is Gaussian, linear, and unchanged by translations in space and time. At momentum p, three matrices describe it:
  - F(p): the average response, <phi> = F J, retarded
  - M(p): the noise in phi
  - D(p): the extra decoherence, unlinked to phi.
- **Matter feels phi itself, noise and all.** So the total noise acting on matter is N = M + D.
- **Only the average response is assumed relativistic.** At timelike p, F = sum over spins j of F_j(p^2) P_j, where P_j projects onto spin j. For a conserved T, j is 0 or 2. **N may pick out any frame, and may have any memory.**

**Lemma 0 (KNOWN; R31's Lemma 1).** 4 M(a,a) D(b,b) >= |a^+ F b|^2 for all a, b. So, by a = b and M + D >= 2 sqrt(MD),

  v^+ N(p) v >= |v^+ F(p) v| for every v and every p.  (1)

**Lemma 1 (what matter absorbs).** Tracing out the mediator, matter evolves as if coupled to a quantum field B in its vacuum, with Wightman matrix W(p) = N(p) - Im F(p), up to contact terms that are ordinary interactions of matter with itself. The sign is fixed so that W = 0 at forward p for an ordinary quantum field in its vacuum.

*Proof.* The influence functional is Gaussian with symmetric part N and retarded part F. (1) gives N >= |Im F| as forms, so W >= 0 for p and for -p. A generalised free field with that Wightman matrix has the same symmetric and commutator functions. The retarded function follows from the commutator up to a polynomial in p. ∎

At spacelike p, F_j is real, so there W = N.

## 1. First order

Let R_j(s) >= 0 be the strength with which J makes spin-j states from the vacuum: the sum over final states f, and over an orthonormal basis e of spin j in the rest frame of p, of |<f|e.J|0>|^2 (2 pi)^4 delta(p - p_f).

**Theorem 1 (PROVED).** The chance per unit space-time volume of making matter with total momentum p in d^4p/(2 pi)^4 is at least

  w(p) >= sum over j of (|F_j| - Im F_j) R_j(s).  (2)

*The right side depends on s alone, whatever frame the noise prefers.* So if it isn't zero for almost every s, the total rate is infinite.

*Proof.* By Lemma 1 the chance is Tr[W(p) rho(p)] with rho = sum of (R_j/d_j) P_j, d_j = 2j + 1. By (1), the trace of W over a basis of spin j is at least d_j (|F_j| - Im F_j). Adding up over p at fixed s means integrating d^3p/(2E) over a hyperboloid, which is infinite. ∎

**Einstein's response, light only.** For linearised general relativity F_2 = 8 pi G/p^2 (in de Donder gauge, on conserved sources), so |F_2| = 8 pi G/s, and Im F_2 = 0 off the light cone. For light, R_0 = 0 and R_2 = s^2/(8 pi) (`check.py`, from explicit photon states, and again through the energy density of moving pairs). So

  **w(p) >= G s: photon pairs of invariant mass sqrt(s), at every speed, with no free parameter.**

Other matter only adds to this. No noise, however non-local or frame-dependent, can lower it.

**Can friction switch it off?** (2) is zero for spin j only if F_j = i|F_j| wherever R_j > 0. For light R_2 > 0 at every s > 0. Then R31's Proposition B4(iii) applies: F_2 is a finite sum of *odd* powers of Q = sqrt(p^2). That has no 1/Q^2 term, so spin 2 adds nothing to a 1/r force.

## 2. Second order

A trace-only force escapes Theorem 1 if all matter with a trace is massive. That is R31's Example B: its W vanishes above the pair threshold. This section removes it.

**Lemma 2 (PROVED).** Let N1, N2 be Hermitian and F1, F2 Hermitian, with -N_i <= F_i <= N_i, as (1) says. Then for any matrix X, |Tr(F1 X F2 X^+)| <= Tr(N1 X N2 X^+).

*Proof.* N_i ± F_i >= 0. So Tr[(N1+F1)X(N2+F2)X^+] + Tr[(N1-F1)X(N2-F2)X^+] >= 0, which gives one sign. Use (N1+F1), (N2-F2) and (N1-F1), (N2+F2) for the other. ∎

*Note added later: for a mix of spins use pairs of spin 4 and above, with the absolute value inside the integral. See [glow, section 5](../glow/PROOF.md).*

**Theorem 2 (PROVED for the example below; for other matter it needs the stated amplitude to be non-zero).** Suppose that F isn't zero. Let X(p1, p2 -> f) be the connected amplitude for two kicks of spacelike momentum p1, p2 to make a state f from the vacuum. If Tr(F1 X F2 X^+) isn't zero for an open set of p1, p2, f, the vacuum makes matter at an infinite rate, whatever the noise.

*Proof.* F_j is analytic for p^2 > 0 (causality and Lorentz covariance), so it isn't zero there for almost every p^2. By Lemma 1 the final states of matter with exactly two quanta of B have, at lowest order, probability

  (1/2) integral of d^4p1 d^4p2/(2 pi)^8 Tr[N(p1) X N(p2) X^+], summed over f.

These states are orthogonal to those with any other number of quanta, so nothing cancels them. A single quantum can't do it, since J at spacelike momentum kills the vacuum. By Lemma 2 this is at least the same integral with |Tr(F1 X F2 X^+)|. At fixed P = p1 + p2, that is a function of P^2 only. It is positive, and the integral over boosts of P is infinite. ∎

**Example.** A scalar field of mass m with trace coupling. The matter Lagrangian has -(m^2/2) chi^2 (1 + phi)^2. In the frame where P = (2w, 0),

  X = 4 m^4 (1/d_1 + 1/d_2) - 2 m^2, d_i = m^2 + (q - p_i)^2,

and the last term is the two-phi contact term. d_1 and d_2 are positive. For nearly lightlike kicks 1/d_1 + 1/d_2 = 1/(w^2 - (w^2 - m^2) cos^2 theta), so X = 2 m^2 at threshold, and X vanishes only on a thin set.

**It uses only the tested range of gravity.** Take F = 4 pi G/Q^2 for Q between 1/L and 1/l, both far below m, and nothing assumed outside. Pairs still form, because two kicks with tiny Q but energy near m each add up to 2m. The rate per d^4P/(2 pi)^4 is

  (1/2)(pi/2)(4 pi G)^2 [2 ln(L/l)]^2 (integral of |X|^2 over the pair's directions)/(2 pi)^4,

checked against direct integration to 0.1%. So changing gravity at short distance doesn't help if the change is relativistic.

**Source.** That two spacelike kicks make pairs is Pearle's (quant-ph/9902046, introduction, and the paragraph introducing sections VI and VII). [T05-136](../../next-round/t05-136/ATTACK.md) has the positive amplitude for one coupling. Lemma 2, and the step from the *response* to an infinite rate for *any* noise, are ours.

**Check on the method.** A single oscillator with noise too slow to excite it at first order is excited at second order. Simulation gives 0.075 ± 0.007 and the formula 0.0716, in units of g^4. (The amplitude is g^2/(2 v1 v2) for kicks v1 + v2 = 2, so the rate is g^4/(4 pi) times the integral of 1/(v1 v2)^2.)

## 3. Corollary

**Corollary (PROVED at lowest order, apart from the gap noted below, for matter that contains light and a massive scalar with trace coupling).** Take any linear Gaussian classical gravity on flat space, unchanged by translations, in which matter feels the record itself. Suppose its *average* response is causal and Lorentz covariant, and gives a static 1/r force at some range. Then the vacuum emits matter at an infinite rate, for every choice of noise and decoherence.

*Proof.* If F_2 isn't zero, then either Theorem 1 gives infinity, or F_2 is a sum of odd powers of Q and the 1/r part is in the trace channel. If F_0 isn't zero, Theorem 2 gives infinity. ∎

*Note added later: a repaired proof is in [glow, section 5](../glow/PROOF.md), refereed twice on 27 December 2026. Its shorter last step came later and is being checked.*

**A gap.** If both parts are present, with F_2 a sum of odd powers of Q, Theorem 2 needs the full Tr(F1 X F2 X^+), including its spin-2 pieces, to be non-zero somewhere. The example shows that only for a pure trace force. An exact cancellation at every momentum looks very unlikely, but we haven't excluded it. Einstein's own response (Theorem 1) and trace-only forces (the example) don't have this gap.

So the false claim R32 ("no classical theory of gravity can combine finite heating, Lorentz symmetry and Newton's force") is true after all in this class, once "finite heating" includes empty space and second order. R31's examples A and B both fail. For Example A, whose noise grows with time, keep only its steady decoherence D, which is positive at spacelike momentum. Extra independent noise can only add.

**What it adds to R31 and R82.** Those need a decoherence rule that treats all observers alike, and still allow a trace-only gravity. This needs only the *average pull* to be relativistic, and allows nothing. The price: it counts empty space, works at lowest order, and is for Gaussian linear theories.

## 4. A number

Suppose the average response is Einstein's for |p^2| < mu^2, up to a momentum Lambda in the noise's own frame, and gravity fades beyond. Then empty space gives out at least

  (G/(2 pi)^4) (mu^4/4) (4 pi/3) Lambda^3

per unit time and volume, as photons of energy about Lambda/2. With 1/mu = 52 micrometres, the shortest tested range, the glow over 13.8 billion years passes 1e-17 J/m^3 at **Lambda of about 0.9 MeV**. Hill, Masui and Scott (1802.03694, sections 3.3 to 3.6) put the infrared background at about 1e-15 J/m^3 and the X-ray peak "more than two orders of magnitude below" that. Redshift is ignored. It is an order of magnitude (NUMERICAL).

**In words:** a classical gravity with Einstein's average pull must stop being relativistic by a boost of about 2e8. Nobody has tested gravity's response there. The tests at 52 micrometres are static (spacelike), so using the same mu at timelike p is an extrapolation too.

## 5. The general statement behind the group, and why it's KNOWN

**Lemma 3 (KNOWN).** A finite measure on an algebraic variety, unchanged by a non-compact simple group such as SO_0(3,1) or SO_0(2,1), sits on the fixed points. This is Corollary 1.10 of [Bader, Duchesne and Lécureux, 1411.5327](https://arxiv.org/abs/1411.5327). It is the engine of Borel's density theorem.

| Result | Follows from Lemma 3? |
| --- | --- |
| R31, R82 (only the trace) | The symmetry step, yes. At spacelike p the little group is SO_0(2,1). R82's step from "no decoherence" to "no record" is separate (predictability of timelike noise) |
| R83 | One momentum, yes. The field version, no: it needs a count of jumps or a finite average |
| R84 | No. The clash of signs there comes from boosts at infinity acting on spin-2 fields |
| R94 | "No invariant spread of links", yes. The bound tanh(h/2), no |
| R95 | The last step, for a full Lorentz group, yes. The averaging step is separate |
| R99 | The part about finite matrices, yes |
| K04 | The infinite-volume half: a rate unchanged by boosts, on an orbit of infinite volume, is zero or infinite |
| R38, R97, R98 | No. They use positivity of spectra, three-way exclusion, and convexity |

**Corollary 4 (KNOWN in substance).** A classical random *function* phi(x) on Minkowski space, continuous in probability, whose statistics are Poincaré invariant, is constant. No averages need be finite.

*Proof.* For null x, boosts take x to c x for any c > 0. So the chance that |phi(x) - phi(0)| > e equals the chance that |phi(cx) - phi(0)| > e, which tends to 0 with c. So phi(x) = phi(0) almost surely for null x, and null steps join any two points. ∎ For a tensor, Lemma 3 first fixes its value to an invariant tensor times a scalar.

So a classical metric with a definite value at every point, and relativistic statistics, is flat. This is the classical twin of Wightman's theorem that relativistic quantum fields have no values at points (as given in math-ph/0602036, already in [quiet-vacuum](../../quiet-vacuum/PRIOR-WORK.md)). It closes R83's loophole for *functions* only. For smeared fields with infinite averages it stays open.

**The kill test for the master statement.** Finite, positive, boost-invariant objects that carry spin exist: noise at timelike or lightlike momentum, such as classical zero-point light. The group that fixes a timelike p is SO(3), which is compact, so nothing forces the spin out. A Poisson scattering carries a finite count per region, but isn't a function. So the bare slogan "nothing boost-invariant and finite carries spin" is **FALSE**. What is true needs a source that responds at spacelike momentum.

## 6. What isn't covered

- Gravity whose average pull itself breaks relativity at high boosts. This is the main way out, and section 4 says where it must start for one simple cut-off.
- Theories where gravity follows an average of the quantum state, or decoherence reads the state (not linear in the state).
- Noise linked to the record so that the two cancel on matter, or extra drag on matter. Then (1) fails. (**FALSE for drag alone,** see [glow, Lemma 1](../glow/PROOF.md).) The "cold medium" in [quiet-vacuum](../../quiet-vacuum/escape/REPORT.md) does this.
- Non-Gaussian noise, curved space, and strong coupling.
- Subtracting the vacuum's glow by hand.
