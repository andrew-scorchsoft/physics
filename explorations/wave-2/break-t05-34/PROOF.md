# Proofs

Written by an AI agent. An AI referee read them line by line on 26 December 2026 ([REFEREE.md](REFEREE.md)). It used Krein's and the Riesz theorem as known results and didn't look them up. Two passages changed after that, and nobody has rechecked them: "What this says about frame dragging" in section 4, and the first paragraph of the proof in section 5. No specialist has read any of it.

Units have c = hbar = 1. The signature is (-,+,+,+) and p^2 = k^2 - w^2, so p^2 > 0 means spacelike. "Wave 1" means [the wave-1 proof](../../wave-1/t05-34/PROOF.md). "Traceless" means eta_{mu nu} b^{mu nu} = 0.

## 1. Setting

- A **source** is a real, conserved, symmetric tensor T^{mu nu}(x), smooth and of compact support. If the theory has a start time, sources begin after it.
- A **record** is anything classical that the theory writes down: the metric, a smeared piece of it, extra classical fields, or all of them. For each source T there is a probability law P_T for the record.
- **Classical** means that a system which controls whether T or T' acts keeps a coherence of size at most BC(P_T, P_T') = integral of sqrt(dP_T dP_T'). This is positivity of the joint state, summed over the values of the record (wave 1, Lemma 1).
- **Causal** means that the law of a record finished by time T0 depends only on the source up to T0.
- **Bounded, invariant decoherence** means that, for every pair of sources, the coherence is at least exp(-(1/2) D(T - T')), where D is one finite, continuous quadratic form, unchanged by translations, rotations and boosts. If there is a start time, D is first given for later sources, and translations extend it to all of them.

Nothing is assumed about the noise. It can be infinite in variance, non-Gaussian, growing at any rate, or different from place to place. The response needn't be linear or translation-invariant.

## 2. Theorem 1: no record of anything but the trace

**Theorem 1.** In a causal classical theory with bounded, invariant decoherence, take two sources J and J' of compact support with the same trace. Every record has the same law in both cases, whenever it is finished.

The idea fits in three lines. Traceless sources lose coherence only through timelike momentum. Noise like that is so regular that a later source can undo all but an arbitrarily small part of the lost coherence. If coherence can still come back, nothing about it was written down.

**Step 1: a Hilbert space.** Let H be the complex Hilbert space made from traceless sources with the inner product given by D (null vectors removed, then completed). Translations act on it by unitary operators U_x, continuously because D is continuous. So there is a projection-valued measure E on momentum space with <v, U_x b> = integral of exp(ip.x) d<v, E(p) b>. Boosts and rotations are unitary on H too, and move E(A) to E(Lambda A).

**Step 2: only timelike and lightlike momentum.** E vanishes on p^2 > 0. To see this, write box^2 b = d_alpha d_beta U^{mu alpha nu beta}, where U = b^{mu nu} d^alpha d^beta + b^{alpha beta} d^mu d^nu - b^{mu beta} d^nu d^alpha - b^{alpha nu} d^mu d^beta, each term meaning the derivatives of that component of b. U has compact support. The form C -> D(ddC, ddC) on compactly supported C is positive, continuous and translation-invariant, so Bochner and Schwartz give a tempered matrix measure for it. On p^2 > 0, wave 1's steps 2 and 3 show that this measure sees only the trace of ddC. The trace of box^2 b is zero, so the spectral measure of the vector box^2 b vanishes on p^2 > 0. That measure is (p^2)^4 times the one for b, so the one for b vanishes there as well.

**Step 3: the line k = 0.** Let L be the line k = 0 with the origin removed. Boosts turn L into uncountably many lines that don't meet, so the projections E(Lambda L) are at right angles to each other and unitarily equivalent. H is separable, so they are all zero.

**Step 4: the future determines everything.** *Claim: for every time T, the traceless sources that act only after T are dense in H.* Let v in H be at right angles to all of them. Fix a traceless source b and put g(t, x) = <v, U_{(t,x)} b>. This is the Fourier transform of a finite complex measure m on the solid light cone, |w| >= |k|. If t is large enough, b moved by (t, x) acts only after T for every x, so g(t, x) = 0 for t > T'. Let f(x) be a rapidly decreasing function whose Fourier transform has compact support in |k| >= q, for some q > 0. Then g_f(t) = integral of f(x) g(t, x) d^3x is the Fourier transform of a finite measure living on |w| >= q, and it vanishes for t > T'. By the theorem of F. and M. Riesz that measure has a density in the Hardy space H^1 of a half-plane. A function in H^1 that vanishes on a set of positive length is zero, and this one vanishes for |w| < q. So g_f = 0 for every such f. Hence m lives on k = 0, and by step 3 only on p = 0. Then g is constant, and it vanishes for late t, so g = 0. As b was arbitrary, v = 0.

**Step 5: finish.** Let b = J - J', which is traceless. Fix a record finished by T0 and any e > 0. By step 4 there is a traceless source c, acting only after T0, with D(b - c) < e. (Step 4 may give a complex c. Its real part does at least as well.) Compare the sources J and J' + c. Their difference is b - c, so

exp(-e/2) <= coherence <= BC(P_J, P_{J'+c}).

By causality, P_{J'+c} = P_{J'} for this record. So BC(P_J, P_J') >= exp(-e/2) for every e > 0. BC equals 1 only when the two laws are the same. ∎

**Weak sources.** If the bound on decoherence holds only to second order in a small source, replace J, J' by small multiples s J, s J'. Then c scales too. The same steps give total variation distance at most s sqrt(D(b - c)) + o(s), because that distance is at most sqrt(1 - BC^2). Since c is arbitrary, the laws agree to first order in s. So Theorem 1 covers the first-order response of a non-linear theory.

**Corollary 1 (currents).** Replace T by a conserved current. There is no trace, so records don't depend on compactly supported currents at all.

**What it adds to wave 1.** Wave 1's A1 also assumed finite metric noise with power-law growth, a linear, translation-invariant and tempered response, and got a statement about the mean. Theorem 1 drops all of those and gets the whole probability law. The price is that the bound on decoherence must hold for all pairs of sources, with one D. Wave 1 used only pairs of the form b/2, -b/2. In a linear Gaussian theory the two are the same. Theorem 1 doesn't replace A4, where decoherence may be infinite.

**It closes an escape.** Wave 1 listed infinite metric noise as a way out. For a causal theory it isn't one.

**A caution.** The later source c exists on paper. It may have to be very large, last very long and be finely tuned. Theorem 1 is a consistency argument, not an experiment. Nothing says that c has positive energy either. A theory that promises finite decoherence only for sources with positive energy isn't covered.

## 3. Theorem 2: which decoherence can a classical recorder explain?

Take one source variable f(t), real, smooth and of compact support, and decoherence (1/2) D(f - g) with D(f) = integral of |f-hat(w)|^2 dmu(w). Here mu is a tempered, symmetric measure. Let mu'(w) be the density of its smooth (absolutely continuous) part.

**Theorem 2.** A causal classical recorder whose record depends on f can fit within that decoherence if and only if the integral of log mu'(w) / (1 + w^2) dw is finite.

*Proof.* If the integral is minus infinity, Krein's continuous version of Szego's theorem says that sources acting after any time T are dense in L^2(mu). Step 5 above then shows that the record doesn't depend on f. (For a tempered mu, first divide by (1 + w^2)^n. The operator 1/(1 + d/dt)^n sends later sources to later sources, so density carries over.) If the integral is finite, there is a causal filter h with |h-hat|^2 = mu'. Let the record be r = h * f plus white noise of variance 1/4 per unit time. It is causal, it depends on f, and its overlap for f and g is exp(-(1/2) integral of |h-hat|^2 |f-hat - g-hat|^2 dw) with the matching Fourier normalisation, which is at least exp(-(1/2) D(f - g)). ∎

So any gap in the spectrum, however narrow, rules out a causal classical recorder with this decoherence. The mathematics is Szego's and Krein's. We quote it as standard and didn't open a textbook for it.

## 4. Proposition 3: trace-only gravity can bend light if it isn't linear

**Proposition 3.** Let phi solve box phi = 4 pi G (rho - sum of pressures), with source minus the trace of T, in flat space. Let n_mu = d_mu phi / sqrt(d phi . d phi) where that is spacelike, and let light and matter move in the metric

g = eta + 2 phi eta - 4 phi n n.

Around one static spherical star, g is the linearised Schwarzschild metric. So it gives the Newtonian force and bends light by 4GM/b, exactly as general relativity does at that order. No frame is preferred: g is built from phi and eta alone.

*Proof.* phi = -GM/r and n is the unit radial vector. So g_tt = -(1 - 2GM/r), g_rr = 1 + 2GM/r, and the sphere has squared radius r^2 (1 - 2GM/r). To first order put R = r - GM. Then the sphere has radius R and g is Schwarzschild's metric to first order. ∎ `scripts/verify.py` checks the linear vacuum equations exactly and the angle by integration.

This doesn't contradict wave 1's A1(ii), which assumes that the metric responds *linearly*. Here h is proportional to phi in size, but it isn't linear in phi, because n doesn't shrink when phi does. The idea is published: Novello and others have a full scalar theory with this feature.

**What the example doesn't have is noise.** See section 5.

### What this says about frame dragging

*Rewritten after the referee's report. The earlier version left out the assumptions below.*

A source and the same source with its spin reversed have the same trace. If both have compact support, Theorem 1 says that they give the same law for the metric, linear or not. So frame dragging doesn't depend on linearity, as light bending does.

A steadily spinning planet doesn't have compact support. Total angular momentum is conserved, so the spin must be balanced by the opposite spin in a far-off shell, and both must be switched on at some early time. The stresses that do this reach outside the planet. To pass from there to the steady planet we need two assumptions that Theorem 1 doesn't make:

1. *Nothing travels faster than light.* Section 1 assumes only that causes come first in time. With this, the shell can be too far off to matter.
2. *Old transients fade.* The record must forget how the spin was switched on.

Then the law of a gyroscope's drift doesn't depend on the direction of the planet's spin. To say more we need a third assumption:

3. *The drift has an average, and the theory has no built-in direction.* Turning the experiment upside down then reverses the average drag on a gyroscope in a polar orbit. So the average equals minus itself, and is zero.

**An average of zero isn't a reading of zero.** Suppose that the average drag is zero and that the noise in the yearly drift is Gaussian with size s, shared by all the gyroscopes. Then Gravity Probe B's -37.2 ± 7.2 milliarcseconds a year lies 37.2 / sqrt(7.2^2 + s^2) standard deviations from zero. That is 5.2 for s = 0, below 5 once s passes about 1.9, and below 1.96 (95% confidence) once s passes about 17.6. So the claim "Gravity Probe B rules this out, however large the noise" is FALSE. It rules out the quiet theories only.

## 5. Proposition 4: exactly invariant classical noise can't be squared

**Proposition 4.** Let phi be a real Gaussian classical field with zero mean whose statistics are unchanged by translations, rotations and boosts, and whose spectral measure mu isn't concentrated at p = 0. Then its Wick square, tested on any non-zero smooth function f of compact support, has infinite variance.

*Proof.* The variance is 2 times the integral of |f-hat(q + q')|^2 dmu(q) dmu(q').

First split off any lump at p = 0, which is a random constant added to the field. Write mu = c delta_0 + mu', where mu' gives no mass to p = 0. Then mu' is symmetric, Lorentz-invariant and not zero. The variance is at least the same integral with mu' in place of mu, because every term left out is positive or zero. So it is enough to show that the integral for mu' is infinite. From here on, mu stands for mu'. (*Added after the referee's report.* Without this step, pairs made of the lump and any q would lie on one line and have positive measure.)

Suppose that some ball B of spacelike momenta has finite mu x mu measure for q + q' in B. The same then holds for boosted copies of B, so for small balls around every point of the surfaces that B meets. Split that measure by the value of p = q + q'. For almost every p in B this leaves a finite measure on q, unchanged by the group that fixes p. That group is SO(2,1) and contains one-parameter subgroups that move every q off to infinity unless they fix it. A finite invariant measure can't charge such points (Poincare recurrence), so q is a multiple of p. So almost every pair (q, q') with sum in B lies on one line. But an invariant mu with no mass at 0 gives zero to every line through 0, because boosts and rotations make uncountably many copies of it. So almost no pair has its sum in B.

Let nu be the image of mu x mu under q + q'. It is Lorentz-invariant. So every ball of spacelike momenta has nu-measure zero or infinity. Its support does contain spacelike momenta: mu is symmetric, so if q is in its support then so is -Lambda q for every Lorentz transformation Lambda, and q - Lambda q is spacelike for an open set of Lambda. Take such a point p0. By invariance the whole surface p^2 = p0^2 is in the support, so every ball around every point of it has infinite measure. f-hat is analytic because f has compact support. If it vanished on that whole surface for every such p0, it would vanish on an open set, because the squares p0^2 that occur fill an interval: q - Lambda q takes a continuous range of lengths. So it is non-zero, hence bounded below, on some ball of infinite measure, and the variance is infinite. ∎

**The exception.** If mu is only a lump at p = 0, the field is one random number, the same everywhere. Its square has finite variance.

**Meaning.** A theory with this noise can't use products of the noisy field, such as d phi d phi, as an ordinary classical quantity. Proposition 3's metric uses phi and n in a less tame way still. So we don't know whether light bending survives once exactly invariant noise is switched on. That is open, not proved either way.

## 6. Proposition 5: a relativistic classical gravity that uses the matter's own frame

**Proposition 5.** There is a causal classical-quantum theory of a linearised metric, at the level of prescribed sources, with these properties. Its laws are the same for all steadily moving observers. The mean metric is the full linearised Einstein one. The noise in gauge-invariant, smeared values is finite, with power-law growth. Decoherence is finite between any two histories that have the same total energy and momentum and whose difference is square-integrable.

*Proof.* Consider isolated systems on t > t0, whose total momentum P is timelike and conserved. Let u = P/|P|. Given u, let box hbar^{mu nu} = -16 pi G (T^{mu nu} + xi^{mu nu}) with retarded solutions, where xi is white Gaussian noise whose covariance is s times the sum over components in the rest frame of u. Only smeared values h(a) with a conserved are kept. (The part of xi that isn't conserved only shakes them further.) The law of h given T is then a Gaussian P_T with a fixed covariance for each u. Let the coherence between T and T' be BC(P_T, P_T') if they have the same P, and zero otherwise. For the noise xi the first is at least exp(-|T - T'|_u^2 / (8 s)), with |.|_u the square-integral over t > t0 of all components in the frame of u, so decoherence is finite. The kernel sqrt(P_T P_T') is positive as a function of (T, T'), and setting it to zero between sectors keeps it so. The construction uses only eta, T and P, so a Lorentz transformation of T and h together leaves it unchanged, apart from the start surface. P is conserved, so it is known from the start, and the law up to time t uses T only up to t. ∎

**Which assumption it breaks.** Decoherence depends on T and T' separately, through P, and not only on T - T' through one invariant D.

**What it does to wave 1's reading of A4.** Wave 1 says infinite decoherence "for every compact source difference with a spin-2 part" would mean that interference is never seen. That needs decoherence to depend on the difference alone. Here the infinity sits only between different *total* momenta of a closed system. Two arms of an interferometer, recoil included, have the same total momentum, so they interfere.

**Is it reasonable?** It is non-local: the noise here depends on the momentum of all matter everywhere. In practice it is a preferred frame chosen by the contents of the universe. White noise like this also heats matter hard unless it is smeared in the frame of u. It shows that the assumption does real work. It isn't a proposal.

## 7. The paragraphs of wave 1 that no referee had checked

We read each one line by line, and checked no figures by machine.

| Paragraph | Verdict |
| --- | --- |
| Section 2, complex case | Holds. |
| Step 5, end (limit of cut-off sources) | Holds. |
| A4, start-time paragraph | Holds. Two steps are left unsaid. Lorentz invariance of the extended D: a boost turns the ball-shaped cut-off into another shape, and the smearing bound shows that any such cut-off gives the same limit. In "doesn't depend on how c is written", c^(r) tends to 0 because each cut-off f_i tends to f_i as a rapidly decreasing function. |
| A4, finish with a start time | Holds. It uses the triangle inequality for the extended sqrt(D). |
| A4, last remark (no lower semicontinuity) | Holds. |
| A4, "Meaning" | Holds for linear Gaussian theories, which it assumes. The last step, to "interference would never be seen", fails without that (section 6). |
| A4, infinite example | Holds. |
| Remarks after A1 on rings and stars | Hold. The light pulse is still only argued as a limit, as the text says. |
| "Infinite metric noise is an escape on paper" (README) | **False for causal theories with bounded, invariant decoherence**, by Theorem 1. True if causality is dropped. |

We found no counterexample to A, A1 or A4 as stated.
