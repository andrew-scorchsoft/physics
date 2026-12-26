# Blind answer: what can a classical gravity record know about its source?

Written without opening the rest of this repository. The proofs below have not been read by anyone else, so treat every PROVED as "written proof, unrefereed".
Numbers come from `checks.py` in this folder (about 15 seconds).

## Short answer

1. **PROVED.** Under the stated assumptions, a record finished by time T0 can depend on the source only through the past history of its trace, T^μ_μ (mass density minus pressures, roughly). If two sources have the same trace before T0, the record has exactly the same law for both. Everything else is invisible: momentum flow, spin, shear stress, and the whole energy-momentum of light.
2. **PROVED.** This is sharp. A record of the trace plus white noise meets every assumption.
3. **PROVED.** Frame dragging by a spinning axisymmetric body cannot be reproduced. The records for "spin up" and "spin down" have identical laws, whatever is done with them afterwards.
4. **Light bending is less clear-cut than it looks.** Light cannot be a *source* of gravity (PROVED). If the average metric also responds linearly and covariantly, it does not deflect light at all (PROVED). But without that extra assumption the claim "no light bending" is **FALSE**: section 5 gives two counterexamples.
5. **The demand itself is the weak spot.** Finite decoherence for smooth sources is mild. Finite *and* boost invariant *and* controlled by one quadratic form is strong. It amounts to choosing Nordström-type gravity in advance. The published theory with all of Einstein's equations does not meet it; the trace-only versions do, at the level of prescribed sources.
6. **The simplest way out is a preferred rest frame for the noise.** PROVED by example: finite noise on all ten components of T, classical and causal, with general relativity's linear field as the average, spin and light bending included. Only boost invariance of the noise is lost.

One warning about strength. The proof lets the source do anything at all after T0, including absurdly fine-tuned behaviour. With limited time and resolution the loss of information is partial and slow (section 6). For slowly varying sources, which include real spinning bodies, no such tricks are needed.

## 1. Setting and theorem

Signature (-,+,+,+). "Source" means a smooth, conserved, symmetric tensor of compact support in flat spacetime. BC(P,Q) is the integral of sqrt(dP dQ).

**Assumptions**

- (A) Coherence between T and T' is at most BC(P_T, P_T').
- (B) If T = T' for t < T0, any record finished by T0 has the same law for both.
- (C) Coherence is at least exp(-D(T-T')/2), with D a non-negative quadratic form, finite on all sources, continuous, and invariant under translations, rotations and boosts.

**Theorem 1 (PROVED).** If trace T = trace T' for t < T0, every record finished by T0 has the same law under T and T'.

**Local version (PROVED).** Suppose a record in a compact region O depends only on the source in the causal past J^-(O). Then it depends only on the trace in J^-(O).

**A weaker assumption is enough (PROVED).** The proof only uses pairs with D close to 0. So (C) can be replaced by: coherence tends to 1 whenever D(T-T') tends to 0. Complete decoherence of very different sources is then allowed, and the conclusion is the same. "Never destroys coherence completely" is not what does the work. Finite, invariant control of *small* differences is.

## 2. Proof

**Step 1: reduce to a minimisation.** Let P^0_T be the law of the record finished by T0. Forgetting data cannot lower BC, so BC(P^0_T, P^0_S) >= exp(-D(T-S)/2) for every source S. If F is a source supported in t > T0, then S = T' + F has P^0_S = P^0_T' by (B). Hence, with Δ = T - T',

BC(P^0_T, P^0_T') >= exp(-½ inf_F D(Δ - F)).

It is enough to show that the infimum is 0 when trace Δ = 0 for t < T0. Then BC = 1 and the laws agree.

**Step 2: potentials.** Every source is T^{μν} = ∂_α∂_β K^{μανβ}, where K is smooth, compactly supported and has the symmetries of a Riemann tensor. (Apply the compactly supported Poincaré lemma twice. Nothing obstructs it: a source of compact support in spacetime has zero total momentum and angular momentum.) If K is supported in t > T0, so is T. Let V be the 20-dimensional space of such K, and write kkK for the contraction k_α k_β K^{μανβ}.

D(∂∂K) is a continuous, translation-invariant, non-negative form on V-valued test functions. By Bochner-Schwartz, D(∂∂K) is the integral of K̂* dM(k) K̂, with M a tempered measure whose values are non-negative forms on V. Since M is Lorentz invariant, averaging it over the group with a smooth compactly supported weight shows that it has a smooth density along each orbit of k. The density at k is invariant under the stabiliser of k.

**Step 3: spacelike k sees only the trace.** Take k² > 0. The form M(k) vanishes on N_k = {K : kkK = 0}. To see this, put (k²)²K - lift(kkK), where lift is the polynomial right inverse built from k k. This is a polynomial map onto N_k, so it comes from a differential operator whose output has ∂∂K = 0, and hence D = 0. So M(k) is a non-negative form on V/N_k, which is the space of symmetric tensors on k-perp. That space has signature (2,1).

Let l be a null vector in k-perp. A boost in the stabiliser rescales l to e^a l. Invariance gives q(ll) = e^{4a} q(ll), so q(ll) = 0. A non-negative form that vanishes on a vector has that vector in its kernel. The tensors ll span all traceless symmetric tensors on k-perp. So **M(k) = c(k) × (trace of T̂)²**, with no cross terms. In physical terms, the obstacle is a null beam, whose apparent strength a boost can change without limit.

**Step 4: k = 0.** An atom at the origin is a Lorentz-invariant non-negative form on V. With l null, m spacelike and l·m = 0, the tensor (l∧m)⊗(l∧m) is also rescaled by boosts, so it lies in the kernel. The Lorentz span of these tensors contains the Weyl part and the traceless-Ricci part of V. Only the square of the scalar part survives.

**Step 5: a functional that ignores the future.** Let ℓ be a functional on sources, bounded in the D-norm, that vanishes on all sources supported in t > T0. By Hahn-Banach the infimum in Step 1 is 0 if ℓ(Δ) = 0 for every such ℓ. By Riesz, ℓ(∂∂K) = <R,K>, where the Fourier transform of R is M(k)g(k) for some g in L²(M). So R is a tempered distribution with Riemann symmetries, and R = 0 on t > T0.

Let W be the Weyl part of R. By Steps 3 and 4, M(k) at spacelike k and at 0 involves only trace(kkK) or the scalar of K. Both vanish on Weyl-type K. So Ŵ lives only on the closed timelike cones |ω| >= |**k**|, with no atom at 0.

Smear W in space with a function whose transform is supported in |**k**| >= a > 0. The result u(t) is a tempered distribution that vanishes for t > T0 and has **no frequencies in (-a, a)**. Because u vanishes on a half-line, û is the boundary value of a function holomorphic in a half-plane. That boundary value vanishes on an interval, so û = 0 everywhere. Therefore Ŵ is supported on **k** = 0. That axis, with the origin removed, has measure zero for M because every orbit meets it in at most two points. So **W = 0 at all times**.

**Step 6: what is left is the trace.** ℓ vanishes when ∂∂K = 0, so R obeys the linear Bianchi identity. With W = 0 in four dimensions, the Schouten tensor P of R satisfies ∂_[α P_β]γ = 0. Then P = ∂∂φ for some distribution φ, and after normalising φ,

ℓ(T) = <φ, trace T> for all sources T.

On t > T0 we have ∂∂φ = 0, so φ = a + b·x there. Subtract this affine function everywhere. That does not change ℓ, because the integral of (a + b·x) trace T is zero for every conserved T of compact support (a + b·x is the conformal factor of a dilation plus a special conformal motion). Now φ is supported in t <= T0, while trace Δ is smooth and supported in t >= T0. Shift trace Δ later by ε, note that the pairing is 0, and let ε go to 0. So ℓ(Δ) = 0. **QED**

*Local version.* The complement of J^-(O) contains a half-space t > T0, so W = 0 as before. On that connected complement φ is affine, and the rest is unchanged, using shifts into the complement (into the future of O's past boundary) in Step 6.

**Corollary 2 (PROVED). No spacelike part means no gravity.** If D has no spacelike spectrum, then R itself has no frequencies in (-a,a) after smearing, apart from a constant from an atom at 0, which must vanish too. So ℓ = 0 for every ℓ, and records finished by T0 do not depend on the source at all. Decoherence of the "real radiation" type, with k null or timelike, therefore cannot support a classical record that a source has been felt by a finite time.

**Sharpness (PROVED).** Let the record be Y(x) = trace T(x) + s·(white noise). It is causal. BC(P_T,P_T') = exp(-||trace Δ||²/(8s²)), which is exp(-D/2) with D = ||trace Δ||²/(4s²). This D is finite, continuous and Poincaré invariant. So the whole past history of the trace can be recorded.

The trace is therefore the most that can be seen. A particular D may allow less.

## 3. Frame dragging

**PROVED, however the records are used.** Take any azimuthal field w = b(t,r,z) ẑ×x with b smooth and compactly supported. Then

S^{0i} = ∇²w^i, S^{ij} = -∂_t(∂_i w_j + ∂_j w_i), S^{00} = 0

is conserved and has zero trace, because w has no divergence. With w chosen to match the body and cut off far away, S is a spinning body with a distant counter-rotating ring, and all the torques that start and stop it. Add any non-spinning source B. Then B + S and B - S spin in opposite senses and have the same trace. By Theorem 1 their records have the same law. No function of the record can say which way the body spins, so a gyroscope guided by the record cannot respond to the sign of the spin.

Gravity Probe B reported a frame-dragging drift of -37.2 ± 7.2 mas/yr against -39.2 predicted by general relativity (arXiv:1105.3456, abstract). An effect odd in the spin is what is excluded here.

**Limits of this statement.** A real body is lumpy. The trace of a lumpy rotating body does show the lumps moving, so in principle a *non-linear* reading of the trace record could infer the spin. A linear covariant one cannot (section 4). Orbiting masses are visible in the trace for the same reason.

## 4. Light, with a linear covariant average

**Light as a source: PROVED.** The classical electromagnetic stress tensor has zero trace. Two sources that differ, before T0, only by a traceless conserved tensor give the same record. The energy of light has no weight of its own.

**Light bent by a mass: PROVED if the mean linearised curvature exists and is a linear, causal, tempered and Poincaré-covariant functional of the source.** By Theorem 1 it is a convolution of trace T with a kernel supported in the past light cone. Take the kernel's Weyl part. Its Fourier-Laplace transform is holomorphic in the forward tube and Lorentz covariant. At k = i(λ,0,0,0) it must be invariant under rotations. A Weyl tensor is a pair of traceless symmetric 3×3 matrices, and none of those is invariant except 0. So the transform vanishes on that ray, hence by covariance on all imaginary timelike k, hence everywhere. The mean metric is conformally flat to first order. Light is not deflected, and there is no gravitomagnetic field from any source, lumpy or not. This is Nordström's theory. That it has no light bending is **KNOWN** (stated in arXiv:2401.05514, section III).

## 5. Why "no light bending" does not follow from the stated assumptions

The question assumes nothing about linear response, and only D is assumed invariant. That leaves two gaps.

**Counterexample 1 (PROVED).** Take the trace record Y above. Choose a rest frame u and set f = retarded potential of -Y, h_00 = 2f, h_ij = 2f δ_ij. For a static mass this is, on average, exactly general relativity's weak field, with full light bending. All the assumptions hold and D is still Poincaré invariant. The preferred frame sits in the reading of the record, not in the decoherence. Spin is still invisible.

**Counterexample 2 (PROVED for one static mass, at the level of averages).** Even covariance is not enough without linearity. The metric

h_μν = -2f η_μν + 4f ∂_μf ∂_νf /(∂f·∂f), f = M/r

is built covariantly from the scalar f alone. It is of first order in M, and its linearised Riemann tensor equals that of Schwarzschild (`checks.py`, C). It is not a serious theory. Fields of several masses do not add, the ratio is undefined where ∂f is null or zero, and f must be smoothed before noise can be put through it. Published scalar theories of this general "disformal" type are limited too: for positive-energy scalar fields, light bending is always below the general-relativity value for the visible mass (abstract of astro-ph/9311062).

So light bending is excluded by the theorem **plus** linear covariant response. Frame dragging by an axisymmetric body is excluded by the theorem alone.

## 6. How strong is the effect in practice? (NUMERICAL)

For the spin mode T^{0x} = q(t) cos(kz), the simplest invariant D gives weight (ω² - k²) at |ω| > k and none below. Units are 1/k.

| Test | Invariant D | Preferred-frame D |
|---|---|---|
| Smooth rise over 3 units, then best future of length 1 / 2 / 4 / 8 / 16 | 0.56 / 0.19 / 0.084 / 0.061 / 0.054 | 5.85 / 5.57 / 5.54 / 5.54 / 5.54 |
| Rise over 1 unit, future of length 20, time step 0.4 / 0.2 / 0.1 | 0.656 / 0.629 / 0.604 | not run |
| Spin up over τ = 1 / 2 / 4 / 8, hold for 10τ, spin down, nothing clever | 1e-1 / 5e-3 / 1e-6 / 2e-18 | 10 / 19 / 37 / 74 |

- The infimum is 0 by the proof, but the approach is very slow: about the same small drop for each halving of the time step. **The numerics are consistent with a limit of 0 and do not show it.** Fast past changes (ω much greater than k) stay visible in practice unless later sources are controlled with extreme precision.
- For slow sources D is already tiny. A body of size R that changes over a time τ has kτ of about cτ/R, which is huge for the Earth. A scaling estimate for a localised body, not a proof, gives D of order J²/τ⁴ from the longest waves. So for real spinning bodies the conclusion does not rest on wild future sources.
- If someone restricts the allowed sources (positive energy, a shortest timescale), Theorem 1 is no longer exact. What survives is BC >= exp(-D_min/2), with D_min the best value over the allowed futures.

## 7. Is the demand reasonable?

**In its favour.** Interference is seen, so coherence is not always destroyed. Finite D for smooth, finite sources is a natural way to say that. For a covariant theory with additive Gaussian noise, D is automatically an invariant quadratic form.

**Against it.**

- A covariant theory with finite decoherence for each pair need not have an *invariant quadratic* bound. The noise could depend on the state, for example through the local rest frame of matter. The boost group has no invariant average, so a non-invariant bound cannot simply be averaged into an invariant one.
- Requiring the bound for every imaginable source is stronger than requiring it for sources that can exist.
- Smooth prescribed sources hide a real problem. The integral of (trace Δ)² is infinite for point particles. Diósi argues that relativistic local noise gives infinite heating (arXiv:2404.07723, eqs. 27-29).
- Steps 3 and 5 show that finiteness and boost invariance together remove the nine non-trace components before any data are considered. So the demand is a choice of theory, not a neutral test of "classical gravity".

**Which published theories meet it?** "Meets" refers to linear order around flat space with prescribed smooth sources.

| Theory | Meets it? | Why |
|---|---|---|
| Trace-only covariant path integral (arXiv:2302.07283v3, eqs. 24-25, D0 proportional to g g) | Yes | D is the integral of (trace Δ)². The authors note it recovers only the trace equation |
| Classical-quantum Nordström gravity (arXiv:2401.05514) | Yes | Same reason. The authors call it a toy model and say it does not bend light |
| Full "postquantum" gravity with the DeWitt form (arXiv:2302.07283v3, eq. 26; arXiv:2605.05375v2) | No | Invariant and finite, but not positive. See below |
| The option in arXiv:2605.05375v2, section II, where the Weyl part evolves without noise | No | The authors say it gives infinite decoherence for tensorial matter |
| The option in the same paper, Appendix C, where the kernel is restricted to timelike p | Only by losing the signal | Finite and invariant. By Theorem 1, records finished by T0 then see no more than the trace |
| Newtonian monitoring or postquantum models (reviewed in arXiv:2404.07723 and 2501.18486) | No | Finite once smeared, but non-relativistic. The author says the relativistic extension is missing |
| Linearised-gravity collapse model with mass currents (arXiv:2605.12172) | No | Post-Newtonian, tied to a frame |
| Classical general relativity with no noise, sourced by T | No | Records are exact, so BC = 0 for any two sources with different fields |
| Ordinary linear quantum gravity, with D from emitted gravitons | (C) holds, but it has no classical records | D sits on the null cone, is finite for smooth compact sources and positive. Corollary 2 says it writes nothing down by a finite time |

**The spin test on the full theory.** For a steady axisymmetric body, "spin +J minus spin -J" has only T^{0i} components. The DeWitt form then gives α Δ_μν Δ^μν - β(trace Δ)² = -2α|Δ^{0i}|² summed over i, which is negative for every β (`checks.py`, D). Equation (24) as written would make coherence *grow* for that superposition. This is not our discovery: arXiv:2605.05375v2 says the spin-2 part is positive only for non-spacelike modes (section III), and that "re-coherence is favored" for the vector source (section IV B). The authors argue that the bad sector is a constraint rather than a dynamical mode, and say its treatment is "not fully clear". Theorem 1 adds that **no** repair of that sector can be finite, positive, invariant and also record the spin by a finite time. What would change our mind is an explicit positive law for the full metric with finite, boost-invariant decoherence for the ±J pair and a mean field odd in J. It would have to break (A) or (B).

## 8. Ways out for classical gravity

1. **Preferred frame in the noise: simplest, PROVED to work at linear order.** Let the record be Y^{μν} = T^{μν} + s·(independent white noise on each component in a chosen rest frame). Then D is the integral of the sum of |Δ^{μν}|², divided by 4s². It is finite, positive, causal, and invariant under translations and rotations. Let the metric perturbation solve the harmonic-gauge linearised Einstein equation with source Y. Its mean is exactly the linear field of general relativity, including frame dragging and light bending. The noise is not conserved, so the gauge condition holds only on average. The costs are Lorentz violation in the noise, strength set by s, and heating that must pass experiment. We did not compute bounds. The option is already in print: arXiv:2605.05375v2, Appendix C, eq. C1, gives a preferred-frame matrix of this kind.
2. **A dynamical frame**, taken from matter or an extra vector field. The laws stay covariant but the decoherence depends on the state, so (C) fails.
3. **Infinite decoherence for non-trace differences.** Covariant, but it needs superpositions that differ in momentum flow or stress to lose coherence completely. Any interferometer with moving particles has such differences, so this looks excluded. That is a judgement, not a calculation.
4. **Records that are never finished.** Dropping (B) lets the timelike part of D carry spin-2 information, but only when the whole history is over. A gyroscope reads out in finite time.
5. **Accept the trace** and add a non-linear or frame-dependent reading. Light bending can be arranged. Smooth axisymmetric spin cannot.

## 9. Labels

| Claim | Label |
|---|---|
| Theorem 1, local version, weaker assumption, Corollary 2, sharpness | PROVED (unrefereed) |
| Spinning axisymmetric body: records blind to the sense of spin | PROVED (unrefereed) |
| Light does not act as a source | PROVED (unrefereed) |
| No light bending or gravitomagnetism with linear covariant mean response | PROVED (unrefereed); for Nordström gravity itself KNOWN |
| "The assumptions alone forbid light bending" | FALSE |
| Spin-2 form indefinite at spacelike momentum, trace form fine | KNOWN (arXiv:2605.05375v2, section III) |
| Preferred-frame noise reproduces linear general relativity on average | PROVED here at linear order; the idea is KNOWN |
| Size of the effect for finite futures and slow sources | NUMERICAL |
| J²/τ⁴ scaling for a localised body | CONJECTURE (scaling estimate) |

**Not covered:** strong fields, curved backgrounds, sources that react to the metric, and the problem of defining T for real quantum fields.

## 10. Literature check

Searched on 2026-12-26 with a web search engine and the arXiv listing. Terms covered covariant classical-quantum gravity, trace and Nordström coupling, positivity of the decoherence kernel, spacelike and tachyonic modes, frame dragging and classical gravity, relativistic collapse with a stress tensor, and spectral gaps. We found no earlier statement that causality plus finite, invariant decoherence makes records depend only on the trace. The closest is arXiv:2605.05375v2. It has the sign problem in Step 3 and both obvious repairs. It does not have the causal argument (Steps 5 and 6) or the conclusion about records. The no-go in arXiv:2012.02627 (abstract) concerns heating and signalling in relativistic collapse models, which is a different result.

Opened in full text, relevant sections read: 2302.07283v3, 2401.05514v1, 2402.17844v3, 2404.07723, 2501.18486v2, 2605.05375v2. Abstract or first page only: 1105.3456, astro-ph/9311062, 2012.02627, 2605.12172.

**Weakest points, for a referee.** (a) The assumption that D is boost invariant. (b) The unlimited freedom to choose later sources. (c) In Step 2, that the invariant matrix measure has a covariant density on each orbit. This is standard, but only sketched here.
