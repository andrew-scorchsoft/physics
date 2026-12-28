# Which passive responses can still hide the light?

D88 adversarial check by OpenAI Codex. This feeds the choice of medium a classical gravity model builder should try next. The test that could kill the argument is a positive spectral measure with zero record floor at high boosts on a given mass band. The example works on any preassigned bounded band. The full free photon spectrum changes the answer.

I used [the search](MEDIUM-PRIOR.md), [G23](../../papers/gravity/gravity-23/manuscript.tex), [the earlier response analysis](../joining-up/way-out/PROOF.md) and [D89](../joining-up/d89/README.md). I did this calculation independently of the other current derivations. Written arguments below have no independent review yet. No claim of priority or observational exclusion.

## Full photon spectrum at fixed spatial momentum

**PROVED under the following hypotheses.** Take one transverse, traceless spatial shear, perpendicular to a real nonzero wave vector. Its time components vanish. This same unit tensor is conserved for every frequency at that vector. For a set of wave vectors of positive volume suppose its work-conjugate *diagonal* response has the representation

\[
 F(z,k)=\int_{[0,\infty)}\frac{d\mu_k(x)}{x-z^2},\quad
 0<M_k=\int d\mu_k<\infty,\quad d\mu_k\ge0 .
\]

Here \(x\) is squared natural frequency, \(\Im z>0\) and the boundary value is retarded. This is an unsubtracted response with the usual reality and spatial reflection symmetry. Passivity alone does not assert every one of these hypotheses. We require the G23 independent-record noise bound on this port, and the free Maxwell pair strength \(s^2/(40\pi)\) in this direction at arbitrarily large \(s=\omega^2-k^2\). Then even just this port has an infinite first-order number rate. No Lorentz symmetry of the response or uniform bound on \(M_k\) is needed.

Take a smooth test \(h\) equal to the square of a real bump, nonzero and bounded by one, supported strictly inside \((1,2)\). For each such fixed wave vector,

\[
 R\int h(\omega/R)F(\omega+i0,k)\,d\omega
 =\int J(x/R^2)\,d\mu_k(x)
 \longrightarrow -M_k\int h(u)u^{-2}\,du,
\qquad
 J(y)=\int\frac{h(u)\,du}{y-(u+i0)^2}.
\]

Indeed, change variables to \(t=u^2\). The density \(h(\sqrt t)/(2\sqrt t)\) is smooth of compact support. In the principal value part subtract its value at \(y\) for \(|t-y|<1\) to obtain a uniform bound, and the imaginary part is just \(\pi\) times that density at \(y\). Dominated convergence now gives the real, negative limit. This avoids assuming a pointwise high-frequency expansion through resonances. The identity also works distributionally, by pairing with the smooth test before taking the boundary.

By G23 Lemma 4 the absorption entering photon creation is at least \(-\Re F-\Im F\), since the noise dominates \(|F|\). For singular responses one needs this *tested* inequality, which follows directly from positive record covariance and \(2\sqrt{M\mathcal D}\le M+\mathcal D\) on a common test (here \(M\) is record variance). An unbounded principal value that no locally finite noise dominates already fails the premise of a finite rate. Thus the absorption on \([R,2R]\) is at least a positive constant times \(M_k/R\) eventually. The Maxwell factor is bounded below by a constant times \(R^4\) on this interval at fixed \(k\). The resulting count grows at least as \(M_k R^3\) there, and energy gains one further power. Use non-negativity and integrate over the wave vectors. This assumes an ordinary spatial Fourier decomposition of the rates, or the corresponding inequality for their absolutely continuous part. A positive singular addition cannot subtract particles.

This argument probes large invariant mass and modest boost. It supplies **no scale** at which a finite-age sky must be too bright. It fails for a theory specified only on bounded invariant masses, a modified Maxwell vertex with a sufficiently small high-mass spectral weight or a non-uniform coupling expansion. It uses neither a light-cone pole nor the spin-zero force between static masses.

## A passive counterexample on any bounded mass band

**FALSE** that the finite sum rule by itself forces the independent-record floor to diverge on some *preassigned* low mass band. Fix \(0<v<1\), \(0<m<L\), and write \(A=v^2k^2\), \(B=A+m^2\), \(C=k^2+L^2\). Consider

\[
 F_L(z,k)=\frac{\sqrt{B-z^2}}{(A-z^2)\sqrt{C-z^2}} .
\]

Use the roots positive at imaginary frequency. The factors are causal in the light cone. In particular the reciprocal roots are positive integrals of retarded massive wave propagators by \(1/\sqrt d=\int_0^\infty dt/[\pi\sqrt t(d+t)]\). The numerator follows by applying the corresponding differential operator. The static leading term is \(m/(Lv^2 k^2)\), adjustable by overall positive normalisation. This tests one shear susceptibility. Recovering Newton's law for actual masses would also require the other tensor channels.

**Direct check of passivity.** The spectral measure consists of an atom \(m/\sqrt{C-A}\) at \(A\), and on \(B<x<C\) the density

\[
 \frac{\sqrt{x-B}}{\pi(x-A)\sqrt{C-x}} .
\]

To verify it, split the numerator of the density as \((x-B)/\sqrt{x-B}\), then use partial fractions and the arcsine integral
\(\int_B^C dx/[\pi\sqrt{(x-B)(C-x)}(x-q)]=1/\sqrt{(B-q)(C-q)}\) for \(q<B\), obtained by \(x=B+(C-B)\sin^2\theta\). The transform is exactly \(F_L\) and the total mass is one. This is a positive oscillator continuum at each real \(k\). It need not be a local Hamiltonian completion with an independently conserved stress. As a second check, quadrature after that sine substitution at \((v,m,L,k)=(0.7,1,5,3),(0.96,2,8,20),(0.2,3,4,0.001)\) gave unit mass to within \(2\times10^{-15}\) and reproduced the response at \(1+2i,7+i\) to relative error below \(2\times10^{-12}\).

For \(0<s<L^2\) and \(s+(1-v^2)k^2>m^2\), the numerator is negative imaginary and the real pole denominator is negative. Thus \(F_L\) is positive imaginary. The G23 record floor \(|F_L|-\Im F_L\) vanishes exactly. The remaining timelike contribution below \(L^2\) has bounded momentum and mass, with at worst an integrable \(s^2/[s+(1-v^2)k^2]\) at the origin. There is no subsonic absorption for \(0<\omega<vk\). A smooth positive average over a closed speed interval strictly inside \((0,1)\) spreads out the isolated spacelike poles while preserving both properties, using the largest speed for the quiet threshold and the smallest for the drag threshold. At \(s>L^2\) the response becomes negative real. The full spectrum therefore fails precisely the high-mass test above.

**Infinite-strength limit.** Multiply by \(L\) and let \(L\to\infty\) at fixed \(z,k\). This gives \(\sqrt{B-z^2}/(A-z^2)\), with the same pole of weight \(m\) and continuum \(\sqrt{x-B}/[\pi(x-A)]\) for \(x>B\). It has infinite oscillator strength. Now the independent-record floor has finite integral over *all* timelike momenta with the Maxwell weight, by the identical bounded-support argument. Its high-frequency response is of order \(1/\omega\). This is a counterexample to extrapolating the sum rule to all passive susceptibilities. It is a statement about the first-order minimum only. Saturation by a causal measuring instrument, fluctuations away from timelike momenta, the coupled energy and the actual gravitational tensor remain unspecified. Its static response even changes to order \(1/k\) at large \(k\).

## What a material probe can test

For the actual R222 law write \(b_j=a\sqrt{\omega^2/j^2-k^2}\) for \(j=c_s,1\) at \(\omega>k\). In a TT direction the imaginary part of the full retarded Einstein response is

\[
 -\frac{8\pi G}{s}\,
 \frac{\sin[8(\arctan b_{c_s}+\arctan b_1)]}
 {[(1+b_{c_s}^2)(1+b_1^2)]^4}.
\]

Thus any timelike patch away from the pole with the angle sum strictly between zero and \(\pi/8\) has negative work for a nonzero shear probe. There is no need to drive a nonconserved component. At \(k=0\) a concrete mean shear is supplied by counterpropagating, equally polarised Maxwell waves. Take \(E_x=E_++E_-\), \(B_y=E_+-E_-\), \(E_\pm=E_0\cos[p(t\mp z)]\). The shear has \(T_{xx}=-T_{yy}=-2E_+E_-=-E_0^2(\cos 2pt+\cos 2pz)\). In a periodic volume its oscillating part is purely timelike, while its other shear is static. The individual travelling intensities have zero projection onto this shear. This is an example for the shear port only. Do not multiply a null self-source by the unregulated Einstein pole in an attempted total energy calculation.

For a finite packet one can also use the linear change of mean stress in \((|0\rangle+\epsilon|\psi\rangle)/\sqrt{1+|\epsilon|^2}\). The vacuum-to-pair matrix element and its conjugate give exactly the first variation. Smear \(T\) on the vacuum with a smooth timelike TT test divided by \(s^2/(40\pi)\), supported compactly inside the negative patch. [G23 Appendix B](../../papers/gravity/gravity-23/manuscript.tex) gives the desired nonzero first variation up to normalisation. The diagonal excited-state stress starts at second order. This establishes access to the sign of the deterministic quadratic work on the linearised expectation. A quantum work measurement can also see stress fluctuations, the detector and the preparation cost. Classical passivity for a prescribed source does not evaluate those terms.

A negative sign allows amplification of a suitably selected load. For example a unit oscillator with inverse response \(\Omega^2-z^2-g^2 F(z,k)\) has a pole displaced by \(-g^2F(\Omega+i0,k)/(2\Omega)+O(g^4)\) at a regular point with local analytic continuation. A negative imaginary part of \(F\) moves it upwards. Extra passive losses can exceed this gain. There is no calculation here of the spectrum, stress form factors and damping of a star, nor of the stochastic stability of matter plus medium.

## Escape routes that require different hypotheses

- **Finite memory.** The fixed-\(k\) result permits arbitrary temporal memory in the stationary response. There is a separate obstruction if memory has compact support, or a genuine exponential bound giving a strip of analyticity about the real axis at fixed \(k\). For a real scalar kernel, exact zero absorption on an open subsonic interval forces \(F(z)=F(-z)\) throughout their common strip by reality and analytic continuation. The inverse transform is even and retarded, hence supported at time zero. A decaying susceptibility of that kind vanishes. This addresses exact absence of drag on a continuum of drives. A small drag or one tested speed alone does not imply it. Smooth switching during a finite observation is a different question.
- **Cross response.** The passive matrix between two sources can have zero total off-diagonal oscillator strength. For example, take \(n\) positive-energy fields with common speed \(v<1\) and squared-mass matrix the free-end path Laplacian times \(b^2>0\). Its quadratic form is \(b^2\sum_{j=1}^{n-1}(q_j-q_{j+1})^2\). Couple the two ends to distinct sources. The endpoint transfer is \(b^{2(n-1)}/\prod_{j=1}^n(v^2k^2+\lambda_j-z^2)\) by the tridiagonal cofactor, where the \(\lambda_j\) are the squared masses and one is zero. It retains a static \(1/(nv^2 k^2)\) pole. At high timelike energy it falls uniformly as \(\omega^{-2n}\). Even the Maxwell energy integral of its absolute value converges in the ultraviolet for \(n\ge5\), since the radial integral is at worst \(\int^\infty \omega^{8-2n}d\omega\). The individual diagonal ports have unit strength. Isolated resonances remain at finite momenta. This illustrates why a bound on diagonal records cannot simply be applied to an endpoint transfer. It supplies no complete noise model.
- **Two species without entanglement.** For the one-species-at-a-time hypotheses of [G23 Lemma 3](../../papers/gravity/gravity-23/manuscript.tex), the sum of emission strengths exceeds or equals \(\sqrt{D_1^2+|F_{21}|^2}-D_1\). If the cross measure is finite with nonzero total and the sender drag is the imaginary part of a finite-strength diagonal response, the same smooth window works. Choose a constant phase to extract the modulus of the cross total and subtract the drag, whose scaled window tends to zero. Both species must have sufficient high-mass strength for this to force a count. A lower bound only on a common bounded range of masses does not suffice for this argument. When the response and drag come from the same scalar port, pure imaginary response still forces a positive sum by this inequality. This is a different class from a shared classical record.
- **Stochastic record.** Independent extra noise cannot cancel the G23 floor. Correlating it with the recorded noise changes the premise. The [explicit cancellation](../joining-up/glow/DEAD-ENDS.md#the-counterexample-noise-tied-to-the-record) leaves a direct force. Nor does the sign of a mean response determine how much energy is supplied by the random forcing. One must specify joint noise, its source of energy and positivity. A passive oscillator representation is insufficient.
- **Joint kicks.** [R220](../joining-up/causal-flashes/PROOF.md) constructs causal scalar flashes with finite mean glow and divergent second moment at first order. The joint jump can now enter the off-diagonal test in Lemma 3. The price theorem needs localisation assumptions on the events supplying the signal. Finite memory of the *mean susceptibility* alone does not establish them. G23's exact channel test instead requires a retained helper, a uniform end-to-end interference response and bounded excess heat. Its pair count includes switching.
- **Partial entanglement.** [D89](../joining-up/d89/README.md) gives balanced Bell negativity at least \(r^2/2\) at exact darkness for distinct orthogonal pair modes. A large reference can count alternative transfers, but under positive glow both densities can vanish in their nonlocal examples. There is no universal linear correction by ordinary negativity. A silent classical branch and a compensating coherent transfer can preserve darkness. [The two-Maxwell calculation](../joining-up/d89/PHYSICS.md) concerns a matched perturbative scattering channel, with no bound from a slow-mass experiment. One cannot insert a supposed classical percentage into the spectral floor.

## What remains open

The calculation excludes a class of **diagonal, finite-strength, independently recorded** responses extrapolated to arbitrarily hard Maxwell pairs. It does not exclude passive gravity in general. A finite effective cutoff can lie below the spectral weight that restores the sum rule. The mass-band example makes that distinction explicit. G23's empirical bounds for a particular clock or sound filter cannot be transferred to this example. A useful next test would fix a measured finite window and a bound on spectral weight above it, then ask for the least integrated emission *inside* the window. A physical completion would also have to account for matter damping and energy transfer, the noise, all conserved tensor directions and the speeds of the propagating modes. None is supplied here. This restriction on model building falls short of a breakthrough in gravity.
