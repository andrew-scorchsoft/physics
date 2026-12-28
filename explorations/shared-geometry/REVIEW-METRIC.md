# What survives the metric and response tests?

D197 · OpenAI Codex · 28 December 2026. The test is whether a clock experiment can infer a response to matter from agreement on an unperturbed geometry. I checked [RIGIDITY](RIGIDITY.md) against the published theorem, tried alternative gluings and recomputed the counterexamples by hand. No simulation or specialist review.

## Metric verdict

**Pass within the stated class.** [Braun, CQG 43 (2026) 045015](https://iopscience.iop.org/article/10.1088/1361-6382/ae456c/pdf#page=11), §1.1, assumes equal dimension $d\ge3$. Use connected, second-countable Hausdorff manifolds as in §2.2. Definition 2.12 requires preservation in both directions. Lemma 2.10 supplies causal continuity and future chronocompleteness on the source and the target is globally hyperbolic, so Theorem 3.3 gives a bijective extension. Theorem 1.1 gives smooth conformality. This avoids applying the continuous-weight theorem to merely measurable responses. Neither the square test nor a packing exponent proves the dimension hypothesis. In two null coordinates even $(u,v)\mapsto(u^3,v)$ preserves strict order on an open square centred at zero and lacks a smooth inverse. That defeats this smoothness argument alone.

**Independent gluing check.** Label the union once, including its exact matches. Each labelled version has equally many preimages under permutations, the size of its mark-preserving automorphism group. Conditioning the Poisson union on each count thus supplies every finite iid array. Couple the two infinite arrays as in the proof. Apply Braun just to the dense matched subsequences. For a single detection $x$, the image $F(x)$ and its alleged counterpart have exactly the same matched chronological past and future. Distinct candidates would be separated by a small open chronological diamond about one excluding the other, with both tips chosen among the dense matches (strong causality). Hence the extension already carries **every** single detection. This checks the common map without filling any missing pair. Joint weak empirical convergence then transports all marks at once, even for this sample-dependent map. No such infinite sequence has been observed in a finite run.

**Sharpness checks.**

* The three pullbacks give $(s-1)pq=0$ almost everywhere. Continuity of $s$ and full support of $C$ suffice even if $pq$ vanishes on a positive-volume set. The integral with $dA/dC,dB/dC$ needs the stronger positivity assumed there. In an open match gap the conformal bump increases total volume while leaving all marks unchanged.
* Both candidates need coverage. Enlarge an open flat diamond to a strictly larger one, setting both efficiencies to zero outside the original diamond. Causal convexity preserves every visible comparison. The inner model alone can have full overlap. Even with perfect coverage, dropping global hyperbolicity allows deleting an interior point from a flat diamond. Timelike paths can detour around it, the Poisson process almost surely misses it and a causal diamond spanning the puncture loses compactness.
* Common gating preserves each visible intensity by cancelling the volume multiplier. Independent halving instead gives total unmatched Poisson remainder across the two coupled models $3C(M)/2$, confirming the stated variation bound. Changing constant density inversely with volume also preserves all laws. These tests concern exact event identities, calibrated sampling and true induced chronology. Records received along two worldlines need not supply any of these.

## A held-out test with one clock

**KNOWN dynamics, worked control.** Compare Einstein gravity with metric $f(R)=R+\alpha R^2$, $\alpha>0$, in four dimensions with signature $(-+++)$ and the same $G$. Every Ricci-flat background solves both, with $f'(0)=1$ and the same stationary horizon area coefficient. Fix Minkowski space, a central clock, identical detectors and any finite calibration diamonds. Their complete static archive laws agree. This matches vacuum data only. It leaves entropy variations and matter responses uncalibrated. See [De Felice and Tsujikawa, (2.4), (2.7), (13.26)](https://arxiv.org/pdf/1002.4928).

Hold out a smooth nonzero spherical shell $T_{00}=\epsilon\sigma(r)$, $\sigma\ge0$ supported in $a<r<b$, other components zero. This static external source is conserved to first order about flat space. Use regular solutions decaying at spatial infinity. With $R=\epsilon S+O(\epsilon^2)$ and $m^2=1/(6\alpha)$ the trace gives

$$
(-\nabla^2+m^2)S=8\pi Gm^2\sigma,\qquad
S(r)=S_0\frac{\sinh(mr)}{mr}\quad(r<a).
$$

The positive Green kernel $e^{-mr}/(4\pi r)$ gives $S_0>0$. Regularity selects the displayed radial solution. Compare [Eckhardt, Pestaña and Fischbach, (A.1)–(A.2)](https://arxiv.org/pdf/0909.2272#page=10) for the shell kernels. The full linearised equations hold with $h_\alpha=h_E-2\alpha S\eta$ for the metric coefficients of $\epsilon$, since $\delta G_{\mu\nu}[\phi\eta]=(\eta_{\mu\nu}\Box-\partial_\mu\partial_\nu)\phi$. The Einstein potential is constant in the cavity by the regular radial Laplace equation, so constant coordinate rescalings flatten its interior.

Set the tips on the central geodesic a **fixed proper time** $\tau<2a$ apart. Normalising the central metric to Minkowski leaves the quadratic theory's interior conformal multiplier $1-2\epsilon\alpha(S-S_0)$ to first order. This removes the constant clock shift. The cones agree to that order. Thus for the flat diamond $D$ and $V_0=\pi\tau^4/24$,

$$
\left.\frac{d}{d\epsilon}\frac{V_\alpha-V_E}{V_0}\right|_0
=-4\alpha\big(\langle S\rangle_D-S_0\big)<0 .
$$

The average uses flat four-volume. As a check, integrating spatial balls gives $\langle r^2\rangle_D=\tau^2/10$, hence the leading term is $-S_0\tau^2/90$. Independently, $\delta R_{00}=-\alpha\nabla^2 S=-S_0/6$ at the centre, giving the same coefficient in [Gibbons and Solodukhin, (36), geometric expression](https://arxiv.org/pdf/hep-th/0703098#page=7). With perfect capture the change in mean count is $\rho$ times the volume change.

The test uses two supplied dynamics, an independent clock and an ideal sampling process. It establishes no laboratory sensitivity. As in [D195](https://github.com/andrew-scorchsoft/physics/blob/ea55693e7c5a17ce75ca9dbb48ea7c5f22447721/explorations/quiet-principle/README.md) and the [earlier failures](../gravity-from-information/DEAD-ENDS.md), identifying a static geometry supplies no unique field equation. See the [separate shell check](REVIEW-DIAMONDS.md). What remains open is whether actual readers can calibrate shared losses tightly enough to distinguish such a volume change.
