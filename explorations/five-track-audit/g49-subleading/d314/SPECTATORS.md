# The second-difference test for spectator and source transport

31 December 2026. Native OpenAI Dot analysis following D313. **Conditional analytic improvement and a falsification diagnostic; no physical value for the coefficient is established here.** The result is useful to the D3 instanton calculation because it tests the one linear combination that must be matched, without requiring every source Jacobian separately.

## 1. A separate counting at fixed bulk multiplicity

Use the D313 projected eight-dilatino component at the minimum local momentum degree, with photons of the degree-zero chirality. Distinguish this component from the hard comparison component obtained from the degree-eight supervertex: the former at N=8 has **zero** ordinary bottom-scalar legs, whereas the latter has 6+n bottom-scalar legs that become soft when reducing to the protected or target hard amplitude (n=0,1,2). At fixed N≥8 the projected component has N−8 ordinary bottom scalars independently of n. This distinction matters when interpreting the N=9 check.

Under the same local analytic power counting as [D313 R2](../d313/R2.md), a pure scalar one-point has excess zero; inserting the compulsory mixed pair in a one-scalar disc costs four eighths. A second bulk scalar in that disc costs eight more eighths; a scalar joined to a photon already at its minimal mixed pair costs eight more; a scalar joined to a one-dilatino disc costs eight more. An annulus costs eight above the corresponding disc. At a relative four-eighths correction there can be at most one extra mixed scalar pair across the whole connected source configuration. Its scalar endomorphism of the active doublet is a singlet, hence proportional to r. It cannot depend on which other hard legs are attached to *other* surfaces. The term with χ² and the pair costs another four eighths. These grade statements apply to analytic local vertices with retained propagators accounted for exactly once, not to an unsubtracted meromorphic worldsheet integrand: a soft pole could change the counting.

Thus for a genuine local, regular, common-projection contact multiplying a spectator scalar by (1+√g c r), the entire N-dependence of the projected component's coefficient, in units of m_n, is

    Y(n,N+1) − Y(n,N) = c,    N≥8,

through half-order. In particular a rectangular mixed difference between n and N vanishes, independently of c. The soft ladder from N=8 to the hard component has 6+n scalar removals, so even an unknown common finite c contributes only (6+n)c in the error formula. It cannot change the second difference in n. The corresponding relation using the original minimal bottom-ancestor components counts 2−n scalar discs, also affine; these are alternate component descriptions, not two contributions to add. This argument takes no stance on the sign of the finite scalar contact.

The separate one-dilatino source correction (eight copies) can contain a radial r and, in an arbitrary coordinate chart, a pure separation X². The latter yields 24 d_src/r after the χ Gaussian, and changes the second difference by 8 d_src. In a true isolated D(−1) displacement chart, a pure boundary disc transforms under transverse translation by the momentum phase: there is no derivative-free X². At this order a mixed disc can supply the w pair OR a pure separation square only if the pair is absent, and the latter surface is pure D(−1) again. Thus the direct local vertex inventory excludes an independent d_src in that chart. A mismatch in how the odd source transports between the separated-cylinder and physical-source charts is not excluded by this argument. Transport the same density and source rather than setting the chart Jacobian and source term to zero independently. The earlier [D312 quantum canonical counterexample](../d312/QUANTUM-UPDATE.md) prevents deriving this by treating an arbitrary SFT odd coordinate as an exact symmetry coordinate.

## 2. An exact integral criterion without assuming the six-polynomial class

Take the D309 leading radial distribution p_n(r) proportional to r^(2n+2) exp(−r²), and its mean m_n=Γ(n+2)/Γ(n+3/2). A common radial first-order source or measure mismatch f(r) contributes

    I_n := E_n[f]/m_n = (1/Γ(n+2)) ∫₀∞ e^(−x) x^(n+1) q(x) dx,
    x=r², q(x)=f(√x)/√x.

Here f is the *effective* mismatch after χ and odd integration, and is independent of n; this formula does not encompass arbitrary tensor-valued or n-dependent residuals. The exact combination is

    Δ² I := I₂−2 I₁+I₀
          = ∫₀∞ x e^(−x) (1−x+x²/6) q(x) dx.

This relation needs only absolute integrability of the three moments. For twice weakly differentiable q with vanishing integration-by-parts boundary contributions, the Laguerre/Rodrigues identity gives the sharper form

    Δ² I = (1/6) ∫₀∞ x³ e^(−x) q''(x) dx.                       (1)

Indeed the second derivative of x³ e^(−x) is (6x−6x²+x³)e^(−x). The boundary requirement is that [q(x)(x³ e^(−x))'−q'(x)x³ e^(−x)] has zero limit at both endpoints. This allows q=1/x, for example. For a nondifferentiable remainder use the first integral directly.

Consequences:

* All affine q, i.e. f=Ar+Br³, cancel identically. This is the radial version of eliminating the A,B directions from F−2D+2E.
* Convex q gives nonnegative residual and strictly positive residual if its curvature is nonzero on a set of positive measure; concave q gives the opposite. Independent of a polynomial expansion, |Δ² I| is bounded by one sixth the weighted L¹ curvature norm. If |q''|≤K, then |Δ² I|≤K because ∫x³e^(−x)=6.
* For f=1/r, q=1/x, Δ² I=1/3, reproducing the F coefficient in D313. In particular a common radial term does not automatically drop out. An equal relative correction in the raw unnormalised moments is not an equal correction in these units.
* More generally the per-spectator mismatch (s+n)I_n gives

      Δ²[(s+n)I_n] = (s+2)Δ²I+2(I₁−I₀)
                    = ((s+2)/6)∫x³e^(−x)q'' + ∫x²e^(−x)q'.   (2)

  The last step uses an additional first-order integration by parts. A constant q cancels even with affine spectator number. A common nonconstant q need not cancel. For f=r³, q=x, equation (2) gives 2. For f=1/r it gives (s−1)/3. This is a targeted quantitative check for the actual effective mismatch if numerical/analytic projected amplitudes become available.

These identities also show how a uniform bound on a weighted curvature norm of a *common* residual can prove it negligible; a bound on the mismatch separately at two calibrated values of n does not control this norm. The physical target has residual m₂ times (1) or (2) as appropriate, with m₂=16/(5√π). Do not count a residual already included in F−2D+2E a second time.

## 3. A blind-region counterexample to calibrating only two moments

A smooth rapidly decreasing nonpolynomial mismatch can pass both protected probes but fail the four-photon test, even if it is completely independent of spectator number:

    q(x)=e^(−x)(2x²−6x+3),   f(r)=r q(r²).

Direct integration gives I₀=I₁=0 and I₂=1/16. (The polynomial is L₂^(1)(2x), orthogonal to 1 and x with weight x e^(−2x).) It also leaves the rectangular N=8,9 difference zero if it occurs as a common density rather than a per-scalar contact. It yields a target shift m₂/16=1/(5√π). This is not a claim such a term comes from string theory. It is a concrete falsification case for inferring cancellation from protected probes and the N=9 scalar test without the common local analytic class or a nonuniform-remainder bound. The f in this counterexample is not a local homogeneous half-order polynomial in the original variables. A failure of uniformity near coincidence could in principle generate a nonpolynomial scaled profile; whether the actual worldsheet/BV integral does so remains to be demonstrated. See [D313 UNIFORM](../d313/UNIFORM.md).

## 4. What the primary literature actually supplies for the soft comparison

[Agmon et al., arXiv:2205.00609, §3 equations (3.1–2)](https://arxiv.org/pdf/2205.00609) use the chiral scalar soft limit of bulk MRV superamplitudes to relate different multiplicities. Their analysis includes explicit on-shell regularisation ambiguities and an open-closed SFT crosscheck; it does not establish the D3 projected mixed light-state identity. [Lin, Shao, Wang and Yin, arXiv:1503.02077, §2.4–5, §3.1–3.3](https://arxiv.org/pdf/1503.02077) use the bulk-modulus background derivative in their D3 local amplitude constraints, but their explicit soft theorem in §2.4 is for the *brane* translation Goldstone. Section 2.5 stresses massless brane/closed factorisation and continuum thresholds. One cannot merely substitute the bulk MRV theorem for this problem.

At a regular fixed-charge local effective interaction f(g)e^(2πiτ), insertion of a constant canonically normalised chiral modulus acts as κ y ∂τ plus regular frame/field connection, y=1/g, κ∝g. Differentiation of the exponential supplies a multiplicative constant through relative √g; differentiation of g powers (or logs) and the connection costs relative g. This gives the required ladder if the physical source in the same subtraction is the background derivative and there is no singular soft remainder. The important distinction is that background derivative of a smooth *action family* is not automatically the finite local constant in a regulated on-shell amplitude.

A constant symmetric NSNS metric deformation supplies a closer test: [Maccaferri and Vošmera, arXiv:2103.04921, abstract, §§3.2–3.3, §4](https://arxiv.org/pdf/2103.04921) explicitly compute the effective open mass deformation with projected states for an appropriate N=2 BCFT, obtaining the mass shift from antisymmetric deformation components in the D3/D(−1) example. This supports the absence of a physical derivative-free symmetric metric mass deformation at coincidence. It is not a proof that the entire complex axiodilaton/RR insertion or the mixed odd orbit has identical regulated transfer. [Sen, arXiv:1711.08468, §3.1](https://arxiv.org/pdf/1711.08468) demonstrates how marginal bulk matter deformations require field redefinitions and choices of state transport in closed superstring field theory (specifically the heterotic and type II formulations discussed there). His result is not a dilaton theorem for the present open/closed system with collective coordinates. [Sen, arXiv:2002.04043](https://arxiv.org/abs/2002.04043) identifies additional ghost-sector zero-mode contributions in D-instanton perturbation theory. This is exactly why the same subtraction and genuine BV measure must be used before identifying the soft constant. The statement that RR field-strength vertices vanish with momentum cannot by itself dispose of a derivative numerator divided by a removed pole, nor of the special D-instanton axion one-point.

## 5. Decision and concrete remaining test

The analytic local single-spectator contact is harmless for the target second difference even with arbitrary finite coefficient; the separate pure D(−1) translation chart excludes a genuine derivative-free X² single-source term. The finite-difference integral test identifies exactly what a more general common radial discrepancy would have to satisfy, and the smooth counterexample identifies a false positive. The new identities hold mathematically and are independently reproducible in `check_spectators.py`; neither excludes a nonuniform physical scaled profile or a pole-subtraction/source transport discrepancy.

What remains is to demonstrate, in the same projected physical scheme on which the three separated spin poles are tested, that all retained soft contributions either belong to the analytic local inventory or obey a weighted vanishing/no-half-order remainder. A concrete independent check is the rectangular N=8,9 difference at two n values, plus one actual pointwise/moment bound on the *common density* (which the rectangular test cannot detect). No specialist validation has occurred.
