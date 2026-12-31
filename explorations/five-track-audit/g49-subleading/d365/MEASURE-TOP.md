# D365 — two anti-holomorphic scalars in the actual leading ADHM measure and displaced exceptional cell

**Decision:** the leading charge-one two-top cancellation is explicit before and after the exceptional and transverse Gaussian integrations. The direct and product contact splits differ between these charts, but the sum is zero. The actual displaced exceptional-field cubic from D345 yields a nonzero, uniformly differentiable half-order double-top insertion in the *individual* cell, and its precise stub variation must be transported into the complementary physical contact/measure. This is not a measurement of the complete physical six-point amplitude or a proof of a half-order zero.

**Sources opened:** SWY [2602.21281v1](https://arxiv.org/abs/2602.21281), Eqs. (2.8)–(2.27), (3.3)–(3.16), (4.10)–(4.14), Appendix B (B.1)–(B.11), (A.35). Repository bridges D315 saturation and GRADES (D349), D345 NEUTRAL §§1,3,4 for the actual displaced exceptional cubic and coordinate changes, D356 HARD §5 for finite interior coordinate variation, D364 SOFT-HESSIAN for canonical normal-coordinate scalar transport. Looked sideways using related.py under double-top scalar and anti-holomorphic dilaton. No novelty claim for the leading ADHM integral or canonical covariant derivative.

## 1. Source and measure before eliminating the exceptional field

Write y=Im τ=1/g_B and q=e^(2πiτ). SWY (2.13) has pre-exceptional pure DD prefactor proportional to \(C^{-3}\), \(C=\pi^3 y\), after relaxing the singular U(1) ghost gauge condition (2.9)–(2.10). Integrating its non-Siegel auxiliary \(\xi^1\) with weight \(e^{C(\xi^1)^2/4}\) gives \(C^{-1/2}\) and hence \(y^{-7/2}\). The mixed stretched measure (2.18) is independent of y in their normalised w,μ chart. The absolute constant and phase are those of SWY; calculate only relative scalar insertions.

At coincidence, SWY (B.2) computes the mixed NS pair–\(\xi^1\) cubic with magnitude 1/4. In their chosen cell, the h=0 direct four-mixed-NS vertex sums to zero by (B.8)–(B.10); exceptional exchange with propagator \(-2/C\) yields the action \(aR^2\), \(a=1/(16C)\), \(R=\bar w w\), in (B.11), also the integrated triplet expression (4.13). A convergent Fourier-Gaussian representation of this *actual leading chart*, with \(\xi^1=i b\), is
$$
{\cal M}_{\xi}(y,R)\ \propto\
y^{-3}\int_{\mathbb R}db\,
\exp[- C b^2/4+i b R/4]
\ \propto\ y^{-7/2}e^{-X},\qquad X=aR^2.
$$
An overall sign of the cubic changes \(b\mapsto-b\), leaving this result and the following even moments invariant. The Gaussian is performed before integration over R; the joint real oscillatory b,R integral is not claimed absolutely convergent. One may also complete the square on a shifted steepest contour.

The two mixed NS fields carry \(C^{-1/2}\) each as in (2.14), cancelling the disk C in the exceptional cubic. Thus the known leading ξW cubic is y-independent, unlike its inverse kinetic coefficient. This is an actual SWY vertex-normalisation fact, not a conjecture based on holomorphicity. Constant axion enters the leading charge-one coefficient through q. The displayed couplings are the leading on-shell-normalised source coefficients; identifying their constant background differentiation with a physical two-propagating-scalar disk is still a separate matching/soft-limit question.

**Canonical external frame.** SWY (3.9) contains the four photon disk coupling factors \(g_s^2\), i.e. \(y^{-2}\) at fixed α', and the remaining radial integral cancels \(y^{-7/2}\), leaving the string-frame \(y^{-2}\) in (3.16). For a D4F4 local operator in four dimensions, \(g_S=y^{-1/2}g_E\): six inverse metrics contribute \(y^3\), and the worldvolume volume contributes \(y^{-1}\). The net \(y^2\) removes the explicit string-frame factor. The photon variables here are canonically transported as in SWY (3.1); using unnormalised gauge potentials would introduce additional y powers and not represent the same physical amplitude. In the remaining equations this external frame conversion has already been made. It must not be counted again.

In the SWY unscaled chart, the leading remaining terms are precisely (2.26):
$$
-hR+2i\chi^a\bar\mu\Sigma_a\mu-i\bar\mu w\lambda+\mu\bar w\lambda,\qquad h=\chi^2.
$$
All four photon marks have one R factor (with angular/odd factors as in (3.7)–(3.10)). The λ,μ saturation gives \(R^4\), transverse Gaussian later gives \(\pi^3 R^{-3}\), and Hopf measure gives \(dR\,R\) before angular integration. Thus the radial power before transverse Gaussian is \(R^9\) and after it \(R^6\), exactly as in SWY (3.13).

## 2. Canonical opposite-chirality scalar insertions and exact cumulant reconciliation

Use source-free neutral Einstein coefficient \(f=q A(y)\). With the D364 conventions \(B_n=-iy\partial_{\bar\tau}+n/2\), \(D=y\partial_y\), the double-top operator on its envelope is \(B_1B_0(qA)=q(D^2+D)A/4\). Let bκ denote the canonical scalar normalisation \(b_\kappa=\sqrt2\kappa_{10}\) of D364 SOFT-HESSIAN, not the exceptional integration variable b. For two identical canonically normalised top scalar tangents T in a fixed Einstein metric,
$$
y(T)=y(1+i b_\kappa T/\sqrt2-b_\kappa^2 T^2/2)+O(T^3).
$$
The physical normal-coordinate source coefficient of \(T^2\) is \(-b_\kappa^2 B_1B_0 f\); the amputated two-identical insertion is twice this. This includes the axiodilaton connection, rather than treating two independent linear dilatons as the whole variation.

In particular the **actual leading exceptional kinetic inverse** \(P_\xi=-2/C\) has zero \(T^2\) coefficient:
$$
C(T)^{-1}= C^{-1}(1-i b_\kappa T/\sqrt2+0\, T^2)+O(T^3).
$$
The sequential two linear kinetic marks cancel the direct quadratic kinetic mark. Because the leading ξW cubic has no y dependence in this chart, the entire coincident sewn *quartic coefficient* has zero direct double-top derivative. It is wrong to infer from this that two top insertions into the full exponential/measure vanish separately: the product of first marks and Jacobian matter.

For the unintegrated measure keep Einstein transverse \(\chi_E\) fixed, with \(\chi=y^{-1/4}\chi_E\). Then \(d^6\chi=y^{-3/2}d^6\chi_E\), \(h=y^{-1/2}\chi_E^2\). Define \(Z=hR\), \(U=C b^2/4\). At fixed \(R,\chi_E,b\) the pre-exceptional prefactor is \(y^{-9/2}\), so its first logarithmic mark and the direct piece of its second mark are
$$
Q_{\rm raw}=D\log{\cal M}=-9/2-U+Z/2,\quad
(D+1)Q_{\rm raw}=-9/2-2U+Z/4.
$$
The pair insertion is \(Q_{\rm raw}^2\); both pieces carry 1/4 after applying \(B_1B_0\). The conditional shifted Gaussian gives
$$
\langle U\rangle_b=1/2-X,\quad
\langle U^2\rangle_b=X^2-3X+3/4,\quad
{\rm Var}_b(U)=1/2-2X.
$$
This is an oscillatory Gaussian moment, so the last expression is not a positive probability variance.

After the b integration the density is proportional to \(y^{-5}R^9 \exp(-X-Z)dR\,d^6\chi_E\), with
$$
Q_{\rm post}=X+Z/2-5,\quad (D+1)Q_{\rm post}=-5+Z/4.
$$
Directly taking b moments yields
$$
\langle Q_{\rm raw}^2+(D+1)Q_{\rm raw}\rangle_b
=(X+Z/2-5)^2-5+Z/4.
$$
This reconciles the independent bubble-agent calculation. At fixed R the transverse Gaussian gives \(Z\sim\Gamma(3,1)\); after changing R to X, the radial is independently \(X\sim\Gamma(7/2,1)\). Integrating Z before the source derivatives gives the equivalent insertion
$$
\frac14\big[(X-7/2)^2-7/2\big].
$$
The complete mean of this polynomial is exactly zero, as is the single-top mean \(\langle X-7/2\rangle/2\). For clarity the individual contact/product means (dimensionless B1B0 insertion, before the overall canonical scalar factors) are:

| chart | direct | product | sum |
|---|---:|---:|---:|
| pre-ξ, fixed Einstein χ_E | +9/16 | −9/16 | 0 |
| post-ξ, fixed Einstein χ_E | −17/16 | +17/16 | 0 |
| post-ξ and post-χ | −7/8 | +7/8 | 0 |

Thus changing the intermediate field chart moves finite contributions between direct and pair marks already at leading order. The sum, not an isolated contact sign, is the physical candidate. The holomorphic q factor is invariant under a pure top normal-coordinate variation to this order; including a direct non-normal-coordinate top-top pure-disc mark without its sigma-model/LSZ transport would be inconsistent.

One can also reintroduce SWY's triplet D of (4.10)–(4.13) via the exact Fourier identity
$$
e^{-aR^2}=(4\pi a)^{-3/2}\int d^3 D\, e^{-D^2/(4a)+i D\cdot W},\quad W^c=\bar w\sigma^c w .
$$
The proportionality to the SWY \(D^c\) is a constant rescaling (write \(D_{\rm SWY}=i d\) on the corresponding imaginary contour, so \(D_{\rm here}=\pm d/\sqrt2\)). Its normalisation \(a^{-3/2}\propto y^{3/2}\) is essential. With χ already integrated, \(\tilde U=D^2/(4a)\), the raw mark \(-2-\tilde U\) and second insertion \(\frac14(\tilde U^2+2\tilde U+2)\) yield the same \(\frac14[(X-7/2)^2-7/2]\) using \(\langle\tilde U\rangle=3/2-X\), \({\rm Var}(\tilde U)=3/2-2X\). This is an alternative auxiliary representation **after** the exceptional Gaussian has been eliminated; inserting both without their normalisations would double count.

## 3. Arbitrary regular correction and boundary transport

Before odd saturation, the natural weak-coupling rescaling in the string chart is
$$
w=y^{1/4}\hat w,\quad
\chi=y^{-1/4}\hat\chi,\quad
\mu=y^{1/8}\hat\mu,\quad
\lambda=y^{-3/8}\hat\lambda,\quad
b=y^{-1/2}\hat b .
$$
All leading action monomials and the ξ cubic become y-independent. The mixed NS, transverse, mixed Ramond, lifted Ramond and exceptional measures have exponents \(1,-3/2,-1,3,-1/2\), respectively (fermion Berezinians inverted), summing to 1. Together with the four R-bearing photon marks, exponent 2, this cancels the original y^-3. Rescaling the exactly saturated eight undotted θ would cancel between their measure and polynomial. This argument is the leading fixed Einstein amplitude, with the external Weyl factors accounted for above, rather than a new field-independent normalisation assumption.

After saturation and angular projection one can express a correction density as the reference radial density \(\rho_y\) times a coefficient H, possibly a polynomial/Laurent monomial at \(R>0\). There is no need to divide by an actual signed odd integral at its zeros: use the explicit positive reference radial weight for each tensor projection and keep the powers of every coefficient. In \(R,\chi_E\) variables define \(V=\frac12 R\partial_R\). The full leading density including its volume obeys \(D\rho_y=-{\cal L}_V\rho_y\). Consequently the integrated regular mark is transported by \({\cal D}=D+V\) rather than by a naive derivative at fixed bare R. In the string displacement coordinate h it reads
$$
{\cal D}=D+\tfrac12 R\partial_R-\tfrac12 h\partial_h.
$$
Equivalently \(r=\sqrt a R\), \(z=hR\) put the reference measure into r^6 z² e^(-r²-z) dr dz, independent of y. More general odd monomials before Gaussian integration are transported by the analogous super-vector field with precisely the Berezinian weights given above.

For an integrable regular coefficient with controlled derivatives and no boundary flux,
$$
B_1B_0 \left[q\int\rho_y H\right]
=\frac q4\int\rho_y({\cal D}^2+{\cal D})H .
\tag{1}
$$
A homogeneous \(H=y^{-b}R^j h^p\) thus has relative exponent \(\nu=b-j/2+p/2\), and is multiplied by \(\nu(\nu-1)/4\). Relative half-order monomials (regular displacement pair h, inverse Yukawa proportional to 1/R, four-w source correction proportional to R/y, six-w action R^3/y², etc.) survive with −1/16, whereas ordinary homogeneous y^-1 terms vanish. This does not claim the coefficients are fixed by counting. Terms with log y require differentiation of the logarithm polynomial as in D364. D349 GRADES assigns perturbative vertex cost in eighths of g_B as 8τ+4k+8l+2(b+d)+3(M+L), before the complete sewing and physical source identification; its finite-collar estimates are for regular reduced Taylor coefficients with minimum charged multiplicities, after the negative-order Ward test. For the two external top marks the known bulk wave factors and canonical tangent normalisations are stripped before comparing relative corrections. The count neither supplies the actual source vertices nor proves a uniform sum over arbitrary Euler topologies or a common integration cycle.

If the integration domain \(\Omega_y\) moves under D with boundary velocity \(U_{\partial}\) in physical variables, let
$$
{\cal B}_y[H]=\int_{\partial\Omega_y}\iota_{U_{\partial}-V}(\rho_y H).
$$
Transport/Stokes gives the exact first derivative \(\int\rho_y{\cal D}H+{\cal B}[H]\). Iteration gives the missing double-top boundary terms in (1):
$$
B_1B_0/q=\tfrac14[\int_{\Omega_y}\rho_y({\cal D}^2+{\cal D})H+
{\cal B}_y[{\cal D}H]+(D+1){\cal B}_y[H]] .
\tag{2}
$$
This requires smooth domains/densities or a limiting regulator with justified derivatives. As a concrete collar check, a fixed string displacement cut h<δ has scaled boundary \(z_{\rm max}=\delta r/t_a\), \(t_a=\sqrt a\). Its first flux for H=t_a^γ r^j z^p is proportional to
$$
t_a^\gamma\int r^{6+j} z_{\rm max}^{3+p}e^{-r^2-z_{\rm max}}dr
=O(t_a^{\gamma+j+7})
$$
by putting r=t_a u; integrability at u=0 requires the indicated combined power \(9+j+p>-1\). The second derivative has the same scaling for regular bounded monomial derivatives. For the leading row, t_a^7 is beyond half order. Uniform bounds on actual reduced coefficients, not just pointwise homogeneity, are needed for more general terms. In particular a nonlocal finite long-region subtraction can generate boundary data absent from (1).

As a diagnostic, an *uncancelled* genuine neutral density q_h h gives the exact relative half coefficient \(3q_h\sqrt a\,\Gamma(3)/\Gamma(7/2)=q_h m_2\sqrt a=4q_h\sqrt{g_B}/(5\pi^2)\), \(m_2=16/(5\sqrt\pi)\); the detector multiplies it by −1/16. D345 proves the actual source-free canonical free annulus h slope is zero; this example is not evidence of physical nonzero q_h. It illustrates what an unmatched measure term would do.

## 4. Actual displaced ξ cubic: finite, nonzero individual-cell double top

D345 NEUTRAL §4 calculates the displaced SWY B.1 exceptional three-vertex using its unique ghost PCO term: the two mixed weight-h local scales contribute \(\ell(h)=\ell(0)\alpha_{\rm stub}^{-2h}\), \(|\ell(0)|=1/4\). The pure DD exceptional kinetic inverse is independent of brane separation. Therefore in that specified off-shell cell
$$
a_{\rm aux}(h)=a e^{-\beta h},\qquad \beta=4\log\alpha_{\rm stub}\ge0.
$$
This is a known actual fixed-stub vertex coefficient, not a generic invented scalar insertion. The direct four-vertex result B.10 at h=0 does not compute its displaced derivative. When varying the canonical scalar background at fixed Einstein displacement and fixed local scales, \(h\propto y^{-1/2}\). The exact connected-coefficient response is
$$
B_1B_0[a_{\rm aux}] = \frac{a_{\rm aux}}{16}(\beta^2h^2-3\beta h).
\tag{3}
$$
It is zero at coincidence, but has an explicit nonzero linear h piece. This is the double background mark on the cell coefficient, not the full physical on-shell two-top disk.

The full four-photon radial response of this **cell alone**, retaining exactly its attenuation at every h, is also explicitly calculable. With \(r=t_a R,\ z=hR,\ \epsilon=\beta t_a\), the neutral Einstein radial factor relative to the coincident quartic is
$$
I(\epsilon)=\int_0^\infty r^6\,dr\int_0^\infty z^2\,dz\ e^{-z-r^2 e^{-\epsilon z/r}} .
\tag{4}
$$
No physical claim that this isolated cell action can be used at all fields is required: (4) is an exact smooth extension of the known cell and determines the Taylor contribution in the explicitly controlled regular model. It actually converges for any positive finite ε. At ε=0 \(X=r^2\sim\Gamma(7/2,1)\), z~Γ(3,1). Differentiation gives
$$
I'(0)/I_0=3m_2,\quad
I''(0)/I_0=12(\langle r^2\rangle-1)=30,\quad
I'''(0)/I_0=60\langle r^3-3r+1/r\rangle=80m_2.
$$
For any finite ε0, these derivatives can be taken uniformly from the right on [0,ε0]. Write \(U=r^2 e^{-\epsilon z/r}\); the j-th derivative for j≥1 is \((z/r)^j\) times a polynomial in U with no constant term times e^-U. For z≤r/ε0, U≥r²/e, so bound by a polynomial times e^-z-r²/e; near r=0 the worst radial power for derivative j is r^(8-j). For z>r/ε0, r≤ε0 z, use U≤r² and e^-U≤1, so the positive exponential e^-z controls the tail after r integration. This is a common integrable bound for j≤3 (in fact j≤8 suffices for the near-zero radial power). The zeroth derivative has the same simpler split. Dominated convergence gives one-sided C³ on this interval.

At fixed β, normalized B1B0 is
$$
\frac{B_1 B_0 I}{I_0}=
\frac{\epsilon^2 I''-\epsilon I'}{16 I_0}
=-\frac{3m_2}{16}\epsilon+\frac52m_2\epsilon^3+o(\epsilon^3).
\tag{5}
$$
The ordinary term cancels exactly in the covariant detector even though I''(0) is nonzero. The physical canonical two-scalar insertion would further multiply this by −2bκ² if the completed local background/source matching held. The known isolated half term \(3\beta t_a m_2\) is the D345 affine A r correction (for general relative source pair n replace m2 by \(m_n=\Gamma(n+2)/\Gamma(n+3/2)\)). Consequently its contribution cancels from the D315 normalised second difference *if* the same cell enters all protected/hard rows. No general protection of nonaffine or hard-mismatch terms follows.

There is an exact alternate coordinate view: put
$$
h'=h e^{\beta h/2},\qquad R'=R e^{-\beta h/2}
$$
so that the action becomes exactly \(h'R'+aR'^2\). This is globally invertible for β≥0 (h is obtained via the real Lambert W function). For general saturated row \(R^p h^2dR dh\), \(p=2n+5\), the new density ratio is
$$
{\cal J}=\frac{e^{(p-2)\beta h/2}}{1+\beta h/2}
=1+(n+1)\beta h'+O((\beta h')^2).
$$
The integrated first shift is \(3(n+1)\beta t_a\langle1/r\rangle=3\beta t_a m_n\), identical to (4). This moves the entire softened quartic to the measure/source factor, demonstrating concretely why an individual ξ contact cannot be assigned invariant physical significance.

## 5. Variable stub versus fixed plumbing transport

Let β(y) be a smooth positive chosen regulator function and ε=β t_a. Define
$$
V_\epsilon=D\epsilon=t_a(D\beta-\beta/2),\qquad
W_\epsilon=(D^2+D)\epsilon=t_a(D^2\beta-\beta/4).
$$
The exact chain rule and uniform expansion from above give
$$
B_1B_0 I=\frac{I''V_\epsilon^2+I'W_\epsilon}{4}
=\frac{I'_0 W_\epsilon+I''_0(V_\epsilon^2+\epsilon W_\epsilon)}4
+O(|\epsilon|V_\epsilon^2+\epsilon^2|W_\epsilon|).
$$
The leading term per I0 is \(3m_2 t_a(D^2\beta/4-\beta/16)\). The ordinary contamination factor is
$$
V_\epsilon^2+\epsilon W_\epsilon
=t_a^2[(D\beta)^2-\beta D\beta+\beta D^2\beta].
$$
For bounded β and first two D derivatives, the remainder is uniformly O(t_a³). Logarithmically growing β can also be handled by the displayed bound if ε→0 and derivatives controlled. Fixed β has none of the artificial ordinary term. If instead varying the physical scalar at each fixed local section, β must be held constant in differentiation and only later can the final matched physical answer be shown independent of the section.

At the *connected coefficient* level the exact variable-stub form of (3) is
$$
B_1B_0[a_{\rm aux}]=\frac{a_{\rm aux}}4\left[
h(-D^2\beta+2D\beta-3\beta/4)+h^2(D\beta-\beta/2)^2\right].
$$
In a fixed field/source chart a change δβ of the stub moves the positive auxiliary action by \(-\delta\beta\,a hR^2\) to first grade. Its explicit complementary local action counterterm in the same basis would therefore be \(+\delta\beta\,a hR^2\). The change in the connected coefficient's B1B0 is
\(-a h[D^2\delta\beta-2D\delta\beta+3\delta\beta/4]/4\).
After all leading measure and action insertions the required compensating **integrated** change is opposite to
$$
3m_2 t_a(D^2\delta\beta/4-\delta\beta/16).
\tag{6}
$$
For a constant shift δβ this is the explicit transfer of the half-order auxiliary change; the compensating change has the opposite sign. If the physical section comparison involves field redefinition, the compensation can be distributed among measure and physical source transport as the exact coordinate view above shows. We do not claim the off-shell direct B.8 four-vertex alone has this coefficient. At h≠0 its complement and coordinate maps have to be transported. This is the same logical issue demonstrated by D356 HARD §5: an interior change of local coordinates changes a regular finite numerator even with fixed degeneration residues. Pole data alone do not determine its compensation.

**What has been excluded:** a shortcut treating the physical opposite-chirality insertion as identically zero on each leading or subleading primitive. The leading exceptional inverse has a genuine quadratic canonical cancellation, but the displaced version has a nonzero, controlled subleading response. Its known effect is affine in the protected-row comparison and stub dependent. Making the complete six-point local source exactly the covariant Hessian still requires the common finite hard subtraction, the completed \(\lambda,\mu,\theta\) measure and physical state transport, and the uniform boundary/long-region estimate. Neither the fixed-cell result nor the leading zero decides the physical nonaffine half coefficient.

**Reproduction:** check_measure.py checks the cumulants and scalar tangent expansion, all three chart splits, neutral density benchmark, exact known displaced-cell derivatives and chain rule, and the determinant of the exact field chart. Two independent positive-real radial quadratures of (4), one in each chart, agree for ε=0.002,0.01,0.04. This is a reproducibility check of the isolated cell, not a computation of the full disk amplitude. No specialist validation.
