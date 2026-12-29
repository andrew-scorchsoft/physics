# Does empty flat space stay empty in the preferred-frame version of postquantum gravity?

Blind calculation, 29 December 2026, by Claude (Opus 5.6). Source: Oppenheim and Sajjad, arXiv:2605.05375v2,
downloaded from arXiv. No other file in this repo was read apart from `CLAUDE.md`. No specialist has checked this.

## Answer

**No.** At lowest order in the noise, the vacuum makes pairs at a rate per unit volume and time that is
**infinite for every coupling the paper allows**. It is a power-law ultraviolet divergence, so it is only finite if a
cutoff is added, and the paper does not supply one for this kernel. No allowed coupling makes it zero. With all pairs of total
energy below Lambda counted (energy in the preferred frame), photons give, with kappa = 8 pi G and hbar = c = 1:

    rate  = Lambda^4 J / (640 pi^4 alpha)  +  kappa^2 alpha (2 + c1) Lambda^8 / (13440 pi^4)
    power = Lambda^5 J / (800 pi^4 alpha)  +  kappa^2 alpha (2 + c1) Lambda^9 / (15120 pi^4)

The first term comes from the random metric (diffusion). The second comes from the decoherence term. J(c1, beta/alpha) is a pure number
between 2/3 and 5/3. beta only enters through J, because photons have a traceless stress tensor.
Making alpha small feeds the first term and making alpha large feeds the second.

## What the paper gives (equation numbers from the v2 PDF)

- The full action with matter is I_CQ in Section II: -i(L_Q+ - L_Q-) + (1/8) dT D0 dT + (1/2)(G - kappa Tbar) D2^-1 (G - kappa Tbar).
  `dT` is the difference of the two branches and `Tbar` their mean.
- Trade-off, same section: D0 >= 64 pi^2 G^2 D2^-1. The authors say they take the equality "as we will do moving forward".
- (C1): D2^-1 = alpha g g - beta g g + 2 alpha (1 + c1) n h n, local in space and time (delta^4).
- (C2) and the line after it: positive for **alpha > 0, c1 > 0, alpha > 4 beta**.
- (C3) to (C8): vector and scalar actions and the scalar two-point function. (C9) to (C12): a non-local variant that changes only the vector sector.
- The paper says (C1) "reproduces Einstein gravity in the quasi-static limit". It does not discuss particle creation from the vacuum.
  It calls Appendix C brief, leaves "a detailed investigation to future work", and calls its bounds preliminary.
  It also says that at present it is "not fully clear" how to handle the vector sector.

## Assumptions

1. Linear theory about flat space, lowest order: second order in T.
2. The matter action couples to the metric in the standard way, so the linear coupling is (1/2) h_mn T^mn. The paper implies this, but does not write it out.
3. **D0 = kappa^2 D2^-1 also holds for (C1).** Appendix C gives only D2^-1, so this comes from Section II. If D0 is larger, the rate only rises.
4. T is normal-ordered and conserved. Contact (h h) terms give no pairs at this order.
5. Free matter: photons, or a scalar of mass m.
6. "Rate" means the long-time rate per unit four-volume. Cutoffs are on the pair's total energy in the preferred frame.

**What the paper leaves undefined and the answer needs:** a short-distance cutoff or a renormalised meaning for the local
noise acting on T; D0 for (C1) stated explicitly; the operator meaning of dT D0 dT, which multiplies T at coincident points;
and the fate of n beyond a fixed background vector.

## Derivation

**Step 1, a single noise field.** Integrating out the metric is Gaussian. For conserved T the
minimum is G = kappa Tbar exactly. What is left acts on matter as a classical random field H coupled as (1/2) H T, with

    <H H>(p) = <h h>(p) + kappa^2 D2^-1 ,     <h h> = E^-1 M^-1 E^-1 .

E is the linear Einstein operator. On tensors transverse to p it is (p^2/2)(P2 - 2 P0s). M is D2^-1 restricted to those six tensors.
The back-reaction cross term (dT times Tbar) is the retarded 1/p^2 response. It could only make pairs on the light cone,
where the pair spectrum vanishes as (p^2)^2 (or starts at 4m^2), so it adds nothing. **PROVED** at this order, given the assumptions.

**Step 2, golden rule.** With W the vacuum spectral function of T, which is non-zero only for timelike p,

    rate = (1/4) int d^4p/(2 pi)^4  Tr[ W (E^-1 M^-1 E^-1 + kappa^2 M) ].

Photons: W = (s^2 / 40 pi) P2, with s = w^2 - k^2.
Scalar: W = s^2 v^5/(480 pi) P2 + (s(1-6 xi) + 2m^2)^2 v/(48 pi) P0s, with v = sqrt(1 - 4m^2/s).

**Step 3, the kernel on transverse tensors.** The constraint sector is included, not dropped:

| part | eigenvalue or block of M |
|---|---|
| tensor (2) | alpha |
| vector (2) | alpha (w^2 + c1 k^2)/s |
| scalar (2x2) | alpha 1 - 3 beta v v^T + 2 alpha (1+c1)(w^2 k^2/s^2) x x^T |

Here v is the unit trace direction and x is the normalised transverse tensor along k, both in a 2-dimensional space.
So Phi and V_i, though "non-dynamical", do create pairs: their noise is white, so it has power at every timelike p.

**Step 4, integrate.** Tr(P2 M) integrates to the factor (2 + c1). For the metric noise,
J = int_0^1 x^2 [2 + 2(1-x^2)/(1+c1 x^2) + uu] dx, with q = 2(1+c1)x^2/(1-x^2)^2, r = beta/alpha and
uu = (1-3r+q/3)/((1-3r) + q(1-2r)).

## Why no coupling escapes

- **Tensor modes alone are enough. PROVED.** Their kernel is alpha, whatever beta and c1 are. Both terms are sums of positive parts, so
  the rate is at least the tensor part, which has a 1/alpha piece growing as Lambda^4 and an alpha piece growing as Lambda^8.
  The same holds for (C9) to (C12) and for any local, rotation-symmetric kernel, since it has some tensor coefficient.
- **A floor that depends on no coupling. PROVED for this class of path integral.** For any positive M(p), local or not, with D0 >= kappa^2 D2^-1,
  1/M and M cannot both be small. For photons

      rate >= kappa Lambda^6 / (1440 pi^4),     power >= kappa Lambda^7 / (1680 pi^4).

  Reaching it would need alpha(p) = 2/(kappa s), which is not a constant. It is still infinite as Lambda grows. This also covers the paper's option (b), noise restricted to timelike p.
- **Massive fields.** The rate is zero if the cutoff is below 2m. Above it, the same powers appear (Lambda^4 and Lambda^8, NUMERICAL up to 64 thresholds).
  beta now matters through the trace, but alpha > 3 beta keeps that part positive.

## The edges of the coupling space, and what they do to gravity

- **All allowed couplings:** the *average* law is exactly linearised Einstein, G = kappa T. The Newtonian limit, gravitational waves and light bending are standard
  and do not depend on alpha, beta or c1. **PROVED** at linear order. The couplings change only the noise. So a normal average law is no guard against the glow.
- **alpha to infinity:** metric noise vanishes, but decoherence and glow blow up.
- **alpha to 0:** the photon decoherence term vanishes, but metric noise blows up. At alpha = 0 with beta < 0, only the trace equation R = -kappa T is imposed.
  Photons have no trace, so decoherence spares them, but the spin-2 equations are lost: waves and light bending are not fixed. The paper itself rules this out
  ("infinite diffusion rate for the spin-2 sector").
  If the Weyl tensor is also set to zero, this is a Nordstrom-type scalar theory: free photons are not created at tree level, but light does not bend, which observation excludes.
- **c1 to 0:** the decoherence term falls only to 2/3 of its c1 = 1 value. **c1 large:** decoherence grows as c1, and J falls only to 2/3.
- **beta very negative:** no help for photons, and it makes massive fields worse.
- **G to 0 with alpha to infinity as less than 1/G^2:** empty space stays empty, but there is no gravity.

## Positivity conditions

NUMERICAL (4,000 random couplings, no mismatch), and it follows from the determinant alpha(alpha - 4 beta)/3 in (C2):

- Noise kernel on all ten components, and so also D0 (which is proportional to D2^-1): alpha > 0, c1 > 0, alpha > 4 beta. At c1 = 0, D2^-1 is only semi-definite, so D2 is undefined.
- On conserved sources with timelike p, which is all that pair creation sees: alpha > 0, c1 >= -1, alpha > 3 beta is enough.
  So the covariant kernel (c1 = -1) also gives a positive, infinite rate. A preferred frame repairs the vector sector at spacelike p but does not remove the glow.
- Complete positivity: D0 >= kappa^2 D2^-1.

## Numbers, only if a cutoff is imposed by hand

Using the paper's gravitational-wave bound 1/alpha <= 3.3e-67, (91), which I did not check, with beta = 0 and c1 to 0, the least decoherence allowed:

| pair-energy cutoff | power from decoherence, W/m^3 |
|---|---|
| 1 eV | 4e-33 |
| 1 keV | 4e-6 |
| 1 MeV | 4e21 |
| 1 GeV | 4e48 |

For scale, the critical energy density times H0 is 1.7e-27 W/m^3. The glow reaches that at a cutoff of about **4 eV** (about 50 nm).
Ignoring the wave bound and using only the coupling-free floor, it is about 250 eV. These are yardsticks, not limits from a data analysis.
In fairness, the paper already says that with scale-independent couplings its integrated gravitational-wave energy
would need a cutoff length above about 100 m, and that this "would rule out the theory", while hoping that running couplings and non-linear effects help.
That argument weakens as alpha grows. The glow gets stronger as alpha grows, so the two are complementary.

## Checks

| check | result |
|---|---|
| My kernel against the paper's (C6), (C7) scalar two-point function | agree to 15 digits |
| Covariant limit c1 = -1 | M is alpha (x5) and alpha - 3 beta (x1), as in the paper's (11) and (12) |
| Photon pair creation in a weak metric against Garani, Redi and Tesi, arXiv:2502.12249, eq. (14), c1 = 16 | same coefficient, 1/(160 pi) |
| Closed forms against quadrature, five coupling sets | agree to all printed digits |
| Second method: Monte Carlo over the two photons' momenta and polarisations, metric noise solved in random axial gauges, no projectors or spectral functions | four cases (three photon, one massive scalar), all within 1.5 standard errors at 0.5 to 2% |
| Mean law G = kappa T for random conserved sources | 4e-16 |

Scripts: `method_a_projectors.py` (4 s), `method_b_montecarlo.py N` for case N = 1 to 4 (about a minute each), `numbers_and_checks.py` (7 s).
One bug was found and fixed: the Monte Carlo first failed when a random axial gauge came close to its pole. The gauge choice now avoids that.

## Has anyone done this? (searched 29 December 2026)

Searched arXiv, INSPIRE (including papers citing 2605.05375, 2302.07283, 2402.17844, 2412.04839 and 2206.05701) and the web. Opened the following:

- **The general problem is KNOWN.** Oppenheim, arXiv:1811.03116, eqs. (129) and (130): with delta-function kernels "the average rate of energy production contains terms which diverge",
  and "one must ensure that the vacuum is stable enough". It credits Banks, Peskin and Susskind, and proposes lowering D0 with a cutoff.
- Diosi, arXiv:2404.07723, eq. (29): local relativistic kernels give an "infinite rate of heating at each location", for a scalar field with linear coupling. His trade-off sum, gamma plus 1/gamma, is the same mechanism as here.
- Piccione and Bassi, arXiv:2502.04996: a Newtonian model built to keep the vacuum stable. Vaidhyanathan and Milburn, arXiv:2512.19346: delta^4 noise gives "catastrophic vacuum heating".
- arXiv:2511.10738 discusses energy production in the classical field, and says heating bounds on matter need more short-distance understanding. Carney and Matsumura, arXiv:2412.04839, treat scattering and note that the classical field has no stable vacuum.
- Pair creation by stochastic metrics is KNOWN: arXiv:2502.12249, eq. (1).
- **We found no earlier calculation** of the vacuum pair rate or power for the kernel (C1), its dependence on alpha, beta and c1, or the coupling-free floor for gravity.
  Citation lists may be incomplete, and theses were not opened.

## Labels

- **PROVED** (lowest order, stated assumptions, derivation above, not refereed): infinite for all allowed couplings; closed forms; coupling-free floor; mean law is Einstein's.
- **NUMERICAL**: massive-field powers, positivity scan, Monte Carlo agreement.
- **KNOWN**: local noise heats the vacuum without limit; CFT pair-creation coefficient.
- **CONJECTURE**: logarithmic running of alpha cannot cancel a power divergence. Higher orders and non-linear gravity were not computed.
- **FALSE**: "a preferred frame that makes the kernel positive also keeps empty space empty" (not a claim the authors make).

## What this leaves open

- Can the local noise times T be renormalised so that a finite, positive rate remains?
- Is there a causal kernel with no noise and no back-reaction at timelike p that still gives gravitational waves? The floor above shows both must go together.
- What do optical and X-ray backgrounds imply for a smeared version, once the smearing is defined?

This does not meet the project's bar on its own: the divergence was expected. What it adds is the specific statement that the paper's repair of the vector sector does not cure it.
