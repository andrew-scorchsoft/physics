# Proofs

One AI agent, 27 December 2026. **Nobody has refereed this.** Units hbar = c = 1. Signature (-,+,+,+), p² = k² - w², and m² = -p² for a pair's invariant mass. l² = hbar G/c³ = 2.61 x 10^-70 m².

## 1. Setting

1. Matter couples to a classical random metric: H = -(1/2) h_{mu nu} T^{mu nu}. Write phi = h/2.
2. The mean response phi = chi T is linear and unchanged by translations.
3. Once the history of the metric is given, gravity adds only a loss of coherence exp(-(1/2) D(dT, dT)). It adds no other force. So matter feels gravity only through the metric.
4. Evolution is linear in the quantum state, and probabilities are positive.
5. Light is ordinary quantum light. We work at lowest order in G.

M(a, a) is the variance of phi(a). M and D may be anything: any memory, any preferred frame, any dependence on place, time or other matter. For noise that isn't a bell curve, D means the second-order part for weak sources.

**Trade-off (KNOWN; wave 1, Lemma 1, in terms of phi).** chi(a, b)² <= 4 M(a, a) D(b, b). In this convention the noise that acts on matter is N = M + D, and so

**N(a, a) >= 2 sqrt(M D) >= |chi(a, a)|.** (1)

*Why the two add.* At a fixed metric history, matter gets the phase exp(i phi.dT) and the loss D. Averaging the phase over the metric's spread gives exp(-(1/2) M(dT, dT)). By assumption 3 there's no term that links the two.

If M and D aren't uniform, average (1) over all shifts of a in a large region. The average of sqrt(M D) is still at least |chi|/2 at each point, so the averaged N obeys (1). Below, N means this average. That is all the rate per volume needs, because the vacuum is uniform.

## 2. Light is the worst probe for hiding a frame (elementary; KNOWN in substance)

**Proposition 1.** Let N be a positive quadratic form on sources of one spacelike momentum p, unchanged by boosts and rotations. Then N = 0 for a beam of light T = q q with q.p = 0.

*Proof.* The transformations that leave p alone include a boost along q. It takes q to s q for any s > 0. So N(qq) = N(s² qq) = s⁴ N(qq), and N(qq) = 0. ∎

So if D is relativistic and M is finite, light makes no metric. If M is relativistic and D is finite, light isn't bent. This is R82's conclusion for light in two lines. The general statement is Bednorz and Belzig's (2203.13187).

**With a rest frame u,** the same step gives N in the frame of u boosted along the beam as s⁴ times N. The noise that light feels has no relativistic part at all, at any strength. So "how much must it break relativity?" has no small answer: in this channel the breaking is total. Turning up the noise doesn't dilute it. Only its absolute size can be small.

## 3. The glow

**Lemma 2 (KNOWN physics; checked in `rate.py`).** Light's stress tensor makes photon pairs of invariant mass m from the vacuum with total strength m⁴/(8 pi), shared equally by the five spin-2 directions, and none in the trace.

*Proof.* In the pair's rest frame, with photons back to back along z and energy m/2 each, linear polarisations xx, yy, xy, yx give T_ij = -(m²/2)(xx - yy), its negative, and -(m²/2)(xy + yx) twice. Each has squared size m⁴/2. The sum is 2 m⁴. Multiply by the phase space 1/(8 pi) and by 1/2 for identical photons. T_{0 mu} = 0 there by conservation, and the trace is zero. ∎

**Theorem 1. PROVED at lowest order, given the setting.** Let R be a set of forward timelike momenta on which the mean response of light's T to light's T is Einstein's, chi = 8 pi G/p² on the traceless part. Then empty space makes photon pairs at a rate per unit space-time volume of at least

**G x integral over R of m² d⁴p/(2 pi)⁴.** (2)

*Proof.* The rate for the vacuum to take four-momentum p is N(p), less the part of the response that drains energy, contracted with the strength in Lemma 2. Off the light cone Einstein's response is real, so nothing is drained. On the five spin-2 directions |chi| = 8 pi G/m² times the identity, so (1) gives N >= 8 pi G/m² in each. Multiply by m⁴/(8 pi). ∎

With d⁴p = 2 pi k² dk dm²/w, the region m < mu, k < Lam with mu much less than Lam gives

**pairs >= l² mu⁴ Lam²/(32 pi³) per unit volume and unit ct.** (3)

Photon energies are spread evenly from 0 to k. A single cut-off w < Lam gives 1.79 x 10^-4 l² Lam⁶ pairs and an energy 1.54 x 10^-4 G Lam⁷. That's ten times the Newton-only glow in the quiet-vacuum report, which `rate.py` shows is 1.54 x 10^-5.

**Corollary 1. A rest frame in the noise isn't enough. PROVED on the same terms.** If the mean response is Einstein's in a window of m at every boost, (3) grows without limit as Lam grows. M and D don't appear, so no choice of them helps. If the noise is stronger than the floor, there is more glow.

The mean response needn't be exactly Einstein's. Let the spin-2 part of chi be any causal, relativistic function F(p²), growing no faster than a power. The rate is at least |F| - |Im F| at each m. Its integral over boosts is infinite unless F is purely imaginary at almost all m > 0. [Wave 1, B4(iii)](../../wave-1/t05-34/PROOF.md), then says that F has no 1/k² tail, so light isn't bent by distant masses as Einstein says. That proof uses only F, not a relativistic N. So the conclusion holds even when all the noise has a rest frame.

**Our reading of one example.** Wave 2's Proposition 5 is a classical theory with exactly Einstein's average, and noise in the frame of all matter's momentum. It was built for prescribed sources. Once light is a quantum field, Corollary 1 says that its vacuum glows without limit.

**Remark: forming time.** In a universe of age t0 a pair of mass m and wavenumber k needs a length of about 2k/m² to form. Pairs with 2k/m² longer than some ELL shouldn't be counted. So with a finite age the glow from a window of m is finite, with k < mu² ELL/2. Cline, Jeon and Moore make the same cut. The word "infinite" in Corollary 1 is about the rate in unlimited time.

## 4. Against the sky. NUMERICAL

`sky.py` keeps pairs with m² > 2k/(100 Mpc), adds up production since redshift 1, and dilutes and redshifts it. It compares the spectrum with

- the X-ray and soft gamma-ray fit of Gruber and others ([astro-ph/9903492](https://arxiv.org/abs/astro-ph/9903492), 3 keV upwards)
- Fermi-LAT's isotropic background ([1410.3696](https://arxiv.org/abs/1410.3696), table 4, model A) above 100 MeV
- for more energetic light, the total energy that cascades may leave, 5.8 x 10^-7 eV/cm³, quoted as eq (1) of [1603.03989](https://arxiv.org/abs/1603.03989). They argue for less. It's strictly for sources above 100 TeV, and we use it from about 60 TeV.

The whole measured sky is allowed to be glow, and only photons are counted. Both make the limit weaker than it could be.

For an exactly relativistic average law, set Lam = mu² ELL/2. The energy grows as mu^10, so the length is steady: 35, 69 and 138 m for ELL = 10, 100 and 1000 Mpc.

**Checks.** (3) and the even spread of photon energies were checked by a Monte Carlo over photon pairs, with amplitudes built from polarisations (8.09 ± 0.02 against 8.06, in units of 10^-3 G). The Newton-only number agrees with the older `glow.py`, which was written separately. The sky comparison has been done by one code only, with a hand estimate of the energy.

## 5. What this doesn't show

- It doesn't rule out classical gravity with a rest frame in its average law.
- It assumes Einstein's response at timelike p. Static tests see only spacelike p. For an exactly relativistic, causal law the two are parts of one analytic function, but closeness on one side doesn't force closeness on the other by any fixed amount.
- In a relativistic theory the static pull between masses mixes spin 2 and spin 0 as (2/3) F2 - (1/6) F0 = 1/2 in units where Einstein has F2 = F0 = 1. So Newton's law at 52 micrometres doesn't by itself fix F2.
- Theories in which gravity follows an average of the quantum state break assumption 4.
