# Workings: does blur stop the frame leaking?

**Read this first.** A [referee](../referee/REFEREE.md) checked this file. The algebra holds, but these points below are wrong or go too far: the use of 5×10⁻²¹ as the limit (it's for electrons outrunning light, and here light outruns electrons); "any number of loops" in Theorem 1 (one loop only, to first order); "L drops out" (only for regions much bigger than the cutoff length); and the limits drawn from the decay in section 3 (the model has broken down there). [REPORT.md](REPORT.md) has the corrected version.

26 December 2026. Written by one agent. Nobody else has checked it, and no specialist has read it. [REPORT.md](REPORT.md) gives the plain version.

**Set-up.** Signature (+,-,-,-), c = 1. A scalar couples to a fermion with strength g (Yukawa). Pi(p) is the scalar's self-energy, defined by E^2 - **p**^2 - m^2 - Pi = 0. A *frame* is a unit future timelike vector u. The *leak* is xi = d^2Pi/d(p0)^2 + d^2Pi/d(p1)^2 at p = 0, as in Collins et al. ([gr-qc/0403053](https://arxiv.org/abs/gr-qc/0403053), appendix). It's zero if Pi is Lorentz invariant, and it changes the scalar's speed by a factor 1 + xi/4. We use the unit

  X = xi / (g^2/6 pi^2).

## 1. The one-loop result (KNOWN, reproduced)

Collins et al. multiply each fermion propagator by f(|**k**|/Lambda) and find X = 1 + 2 int_0^inf x f'(x)^2 dx, whatever Lambda is.

*Our derivation.* Do the k0 integral by residues. With k1, k2 = **k** +/- **p**/2, E_i^2 = k_i^2 + M^2 and S = E1 + E2,

  Pi = -2 g^2 int d^3k/(2 pi)^3 f1 f2 S/(S^2 - p0^2) [1 + (**k1.k2** - M^2)/(E1 E2)].

| Cutoff f | Their formula | Residues, M/Lambda = 0.01 |
| --- | --- | --- |
| exp(-x^2) | 2 | 1.9947 |
| exp(-x^4) | 3 | 2.9988 |
| (1+x^2)^-2 | 1.8 | 1.7907 |
| exp(-x) | 1.5 | 1.4379 |

The gaps shrink as M/Lambda falls (`collins.py`). Two other methods, both with M = 0 and the Gaussian cutoff, give 1.999999 (real-time Schwinger parameters) and 2.0000000000 (momentum space, angular contour) in `frames.py`.

## 2. If the whole loop sees one frame, blur only makes it worse

**Theorem 1 (PROVED).** Suppose that for a fixed frame u the self-energy at second order in p is a p^2 + b (u.p)^2. Rotation symmetry in the rest frame of u forces this form, at any number of loops. Average over any probability measure rho on frames with finite <u0^2>. Then in every inertial frame the leak is

  xi = 2b (1 + (4/3) <sinh^2 eta>),

where eta is the rapidity of u relative to that frame, and xi is averaged over directions. So |xi| is never below its unblurred value 2|b|, with equality only if there's no spread. For any light-like p the leak has the sign of b in every direction.

*Proof.* Averaging gives T = a eta + b<u u>, and xi = 2(T_00 + T_ii/3), the direction average. The eta part cancels, since 1 + (-3)/3 = 0. The rest is 2b<cosh^2 + sinh^2/3> = 2b<1 + (4/3) sinh^2>. For light-like p, <(u.p)^2> > 0 because u.p > 0. ∎

*Why no choice of measure works.* Invariance needs <u u> = eta/4, so <sinh^2 eta> = -3/4. A probability can't do that. This is the same obstruction as "positive weights can't give a wave equation" in [section 6 of the quantum proofs](../../pick-two/quantum/PROOF.md).

**An even spread over a rapidity ball of radius R:**

  <sinh^2> = [sinh(4R)/32 - sinh(2R)/4 + 3R/8] / [(sinh 2R - 2R)/4] -> exp(2R)/8,

so xi/(2b) -> exp(2R)/6. With the Gaussian cutoff, X = 2, 4.1, 20.6, 138, 7348 at R = 0, 1, 2, 3, 5. The factor was also checked by direct integration with both legs boosted, at rapidities 0.3, 0.6 and 1.0.

**Consequences.**
- *Different species.* Every species sees the same <u u>, so the difference between two is (b1 - b2) times the same factor. A common metric can't absorb it.
- *Mixed cutoff shapes.* In the Collins class X >= 1 for every f, so mixing shapes can't cancel either.
- *Classical regions of size L.* Waves much longer than L feel the average tensor to first order, so L drops out. Waves much shorter than L feel the full unblurred leak inside each region.
- *A global superposition of frames.* Nothing at low energy changes the frame label, so it behaves as a mixture. Each branch has the full leak: relative speed shift (xi/4)(cosh eta - sinh eta cos theta)^2 for motion at angle theta.
- *1+1 dimensions.* There, spreads can be nearly invariant in the sense of Theorem A. But <u u> still grows, so near-invariance of the spread doesn't protect the field.
- *A ceiling.* At one loop the scalar's time term changes sign when (xi_0/2)<cosh^2> = 1, with xi_0 the unblurred leak. For g^2/4pi = 1/137 and a Gaussian cutoff that's R = 4.3. Beyond it the calculation can't be trusted.

**Signed weights would work (PROVED, but no use alone).** Give weight w = -3/(4 sinh^2 eta) to an even shell at rapidity eta and 1 - w to the rest frame. Then 1 + (4/3) w sinh^2 eta = 0. The price is a negative probability.

## 3. If each internal leg is averaged separately

This is the nearest one-loop version of a frame that's blurred inside the amplitude: each propagator carries F(k) = <f_u(k)>, with f_u = exp(-((u.k)^2 - k^2)/Lambda^2).

**Exact Gaussian integral.** For legs in frames u and u', let Q_u = u u - eta, A_j = Q_j - i s_j eta and A = A_1 + A_2 (Lambda = 1). Then

  T = 4i g^2/(16 pi^2) int ds1 ds2 det(A)^(-1/2) [ -A2 A^-1 eta A^-1 A1 - (1/2) tr(eta A^-1) A1 A^-1 A2 ], symmetrised.

For light-like p, with a = u.p, a' = u'.p and w = u.u',

  Pi = (g^2/12 pi^2) [ (P/2)(a + a')^2 + (N/2)(a - a')^2 ].

P(w) and N(w) are one-variable integrals of rational functions (`closed.py`).

**Results (NUMERICAL).**
- The Schwinger and momentum-space methods agree to 10 digits for legs at rapidity +r and -r, with r = 0.2 to 1.5.
- **P and N have negative imaginary parts for every w > 1 tested** (105 values, w - 1 from 1e-5 to 1e8). So the low-energy scalar decays, in every direction, as soon as the frames differ. Nothing in the model is there for it to decay into, so unitarity is lost.
- Re P > 0 and |Re N| < 0.6 Re P at the same points. So the real leak is positive in every direction and can't cancel in any average.
- Large w: Re P -> 7.712/w^2, Re N -> -1.712/w^2, Im P and Im N -> -1.5/w.

| R | One frame per loop | Each leg averaged |
| --- | --- | --- |
| 0 | 2 | 2 |
| 0.5 | 2.43 | 2.18 - 0.59i |
| 1 | 4.10 | 2.60 - 1.52i |
| 3 | 138 | 3.83 - 9.21i |
| 5 | 7348 | 3.993 - 19.57i |
| 7 | 4.0e5 | 3.9998 - 30.22i |

A direct average over 6,000 random pairs at R = 1 gives 2.617(10) - 1.518(5)i, against 2.604 - 1.516i.

So the exponential growth goes, but the real part doubles and a damping term appears. It grows like -(16/3) i R.

*Where 16/3 comes from.* At large w the tensor is -(3i/2)(uu + u'u')/w, so X = -2i(C^2 + C'^2)/w, with C and C' the boost factors. Averaging 1/w over angles gives about R/(CC'). Averaging (C^2 + C'^2)/(CC') over two balls gives 2 x 2 x (2/3) = 8/3. The product is -(16/3) i R. The table gives a slope of 5.331 between R = 6 and 7.

*Why it happens.* For u = u' the energy integral can be rotated to imaginary time. For u and u' differing by rapidity 2r, a singularity at S = 2 sinh^2 r blocks the rotation.

**Scope.** Gaussian cutoff, massless fermion, one loop. Other cutoffs weren't tried. [Belenchia, Gambassi and Liberati](https://arxiv.org/abs/1601.06700) find that damping put into one field in a single frame doesn't pass to low energies. Ours comes from the mismatch between frames, which they don't consider.

## 4. An exactly invariant cutoff

If the cutoff depends on k^2 only and the integral can be rotated to imaginary time, X = 0 (KNOWN; Collins et al. say the same). The price:

**Lemma (PROVED; standard).** Let D(K^2) = int d mu^2 rho(mu^2)/(K^2 + mu^2) at Euclidean momentum K, with rho >= 0. Then K^2 D(K^2) never decreases as K grows. *Proof.* Each K^2/(K^2 + mu^2) increases. ∎

So an invariant propagator with only positive-norm states can't fall faster than 1/K^2, and can't act as a cutoff. An invariant cutoff on the propagator needs negative norms (Pauli-Villars), or gives up this spectral form.

- *Causal sets* offer an example. [Aslanbeigi, Saravani and Sorkin](https://arxiv.org/abs/1403.1622) (section 3.4) say subtracting a delta function from their propagator "would then render all loops finite", as "a genuinely Lorentzian regulator". By the lemma, the subtracted propagator can't have a positive spectrum. They present it as a proposal. We didn't test it in a loop.
- *Imaginary-time lattices* with equal steps also have no leak. [Polchinski](https://arxiv.org/abs/1106.6346) says why that doesn't help: "a lattice propagator has an analytic structure not consistent with unitarity".

**Softening first, frame later (KNOWN idea, our number).** If an exactly invariant partner of mass Mr cancels the loop well below the frame scale K, `pauli_villars.py` gives X = 0.0053 at Mr/K = 0.01 (Gaussian), roughly 11 (Mr/K)^2 ln(K/Mr). Belenchia et al. (section 4) study this protection by separated scales.

## 5. Frames that flicker

Let h be Gaussian noise in a kinetic term (1 + h) phi_t^2/2, with size sigma and correlation length l in both space and time. At second order:

- 1+1 dimensions, classical wave: energy grows at rate sqrt(pi) sigma^2/(4 l), for any wavelength much longer than l. Simulation gives 0.00435, 0.00428 and 0.00406 against 0.00443 (sigma = 0.1, l = 1, wavelengths 128, 32 and 16), 0.00223 against 0.00222 (l = 2) and 0.00110 against 0.00111 (sigma = 0.05). Some gaps are larger than the sampling error. They grow as the wavelength nears l, as expected. We put the rest down to higher orders and the finite grid, but didn't check. NUMERICAL (`heating.py`).
- 3+1 dimensions, vacuum: energy density appears at rate c sigma^2/l^5 with c = 0.00246, from

  (1/8) int int d^3k d^3k'/(2 pi)^6 S(K) w w' (w + w'), with S = sigma^2 (2 pi)^2 l^4 exp(-l^2 K^2/2) and K = k + k' as a four-vector.

Staying below the universe's critical density for its whole age needs l > 1.8 m at sigma = 1e-3, or sigma < 2.4e-91 at Planck-size l. This is an estimate, not a proof. It applies to a *classical* random frame that changes in time. A quantum field in its ground state gives out no energy.

## 6. Phase noise

Suppose the mean leak were somehow removed and only region-to-region scatter sigma stayed.

- *Straight-ray picture:* path noise is about sigma sqrt(L D) over distance D.
- *Wave picture:* a beam of width sqrt(lambda D) crosses many regions side by side and averages them, cutting this by a further L/sqrt(lambda D) or more. For X-rays from 1e26 m and Planck-size regions that's 1e-43.

So the ray picture isn't a safe basis for a limit here. CONJECTURE: we haven't derived the wave version for this model beyond counting independent regions.

## 7. Searches

26 December 2026, WebSearch and arXiv. We searched for: frame leaks averaged over random or fluctuating frames; superposed lattices or boosted states with loop corrections; group averaging over boosts; spacetime foam and dimension-four terms; and interacting causal-set propagators. We found no earlier example of Theorem 1's factor or of the damping in section 3. Theorem 1 is short enough that it may well be written down somewhere we didn't look.

The closest earlier work, all opened:
- [Corichi and Sudarsky](https://arxiv.org/abs/gr-qc/0503078) (2005, conclusions) suggest averaging a state over boosts, giving "a suitable 'superposition' of states which will not be associated with any preferential frame" and "immune to the constraints". They call it "clearly beyond anything that has been considered so far", and don't work out a loop. Theorem 1 says that plain averaging over any finite spread fails. A full average over all boosts isn't a probability measure, so it isn't covered.
- [Gambini and Pullin](https://arxiv.org/abs/1406.2610) (2014) consider superposed lattices in loop gravity, and conclude that avoiding large violations needs particular non-local interactions.
- [Hossenfelder](https://arxiv.org/abs/1207.1002) (2012) has light speeds in superposition, with a frame appearing only on measurement. We found no loop calculation there.
