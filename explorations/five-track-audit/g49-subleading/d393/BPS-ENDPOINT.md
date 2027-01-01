# Classical asymptotic endpoints: localized BPS charge and constant-flux probe

**Decision.** Two actual supergravity sectors supply additional controlled checks beyond the linear isolated-charge and pure D3 cases. Neither computes the physical charge-one `D^4F^4` mixed current or establishes D379's defect E=0. A lower-derivative bosonic quartic cylinder is in fact nonzero off the BPS locus. It must not be confused with the target supervertex.

## 1. Two-angle D3 background: exact normal density and induced Page charge

Use Maldacena–Russo, [hep-th/9908134v3](https://arxiv.org/pdf/hep-th/9908134v3), eq. (2.3). In asymptotically string-normalized coordinates, set b1=tan θ', b2=tan θ and g=g_B. Let f=1+L^4/r^4, L^4=4πgNα'^2/(cosθ cosθ'), h_i^{-1}=sin²θ_i/f+cos²θ_i. The string metric has tangent eigenvalues f^{-1/2}h_i (two copies of each) and six normal eigenvalues f^{1/2}. The dilaton is e^{2φ}=g²h1h2. Rescaling the Einstein metric by the constant needed to normalize the asymptotic metric sets its conformal factor to (h1h2)^{-1/4} relative to the string metric. Hence in Cartesian coordinates
$$
\sqrt{g_E}=f^{1/2}(h_1h_2)^{-1/4},\quad
\sqrt{g_E}g_E^{IJ}=\delta^{IJ},\quad
\sqrt{g_E}g_E^{\mu\mu}=f/h_i.
$$
This identity is exact for both independent angles, not only the equal-angle BPS locus. If only the axion kinetic contribution is considered, its radial flux density at radius r is
$$
\frac{\Omega_5}{2\kappa^2}r^5 e^{2\phi}\partial_r C_0
=\frac{4 i\pi^3g}{2\kappa^2}\sin\theta\sin\theta' L^4\frac{h_1h_2}{f^2}.
$$
Here C0 = (i/g) sinθ sinθ' /f plus any constant shift, and κ²=64π⁷g²α'^4 (D381 convention). At infinity h_i and f tend to one. The limit is
$$
i\frac{N}{8\pi^3\alpha'^2} b_1b_2.
$$
This is exactly the induced D(-1) WZ charge density in the orientation of (2.3): μ3 times (1/2) b∧b per unit tangent volume, with μ3=1/(8π³α'^2). A finite-radius kinetic contribution alone is not the conserved Page current. The ordinary two-derivative Page variables used in D391 ASYMPTOTIC-FLUX have extra contributions proportional to B times G3, B² times G5 and Chern–Simons products. In the asymptotic gauge with constant B and RR potentials subtracted, two-form coefficients and scalar deviations are O(r^-4), their gradients O(r^-5); Page corrections from products of these with differentiated fields are O(r^-9) in orthonormal components and have zero r^5-integrated limit. A possible constant axion is handled by the corresponding RR two-form shift, not by changing Page charge. Thus the nonlinear classical cross fields cannot change the displayed asymptotic induced axion Page charge. The coefficient of b^4 in that charge is exactly zero; the WZ charge does not measure DBI energy. Differentiating this identity with respect to constant asymptotic scalar parameters, using fixed asymptotic gauge and flux conventions, cannot produce a quartic Page flux.

Limitations: these are uniform fluxes (charge density, not a localized exchanged four-photon amplitude). The constant-flux sector has no external photon momentum, and the Page-charge statement does not eliminate finite terms in a renormalised mixed-soft insertion. In particular the statement says nothing about a local quartic axiodilaton source multiplying four further derivatives.

## 2. Localized separated instanton on the selfdual-flux D3

Das, Kalyana Rama and Trivedi, [hep-th/9911137v1](https://arxiv.org/pdf/hep-th/9911137v1), eqs. (2.7), (2.21)–(2.26), construct an actual separated instanton, holding Einstein metric, two-forms and five-form fixed. This is not a smeared ansatz: the source is a ten-dimensional delta function. The scalar relation is iC0 + U^{-1}=const, U=e^φ=U0+UI, and ∇²UI=−4πκ² k δ^10/√g in normalized coordinates. It follows exactly that the excess axion kinetic density is −i√g g^{MN}∂_N UI. At tangent momentum zero, the scalar Green equation reduces to −Δ_6 G=δ^6 by the normal-density identity; with decaying solution and no extra throat charge, `G=1/(4π³|x−s|⁴)`. Thus the excess axial normal flux is exactly i 2πk when divided by 2κ², the charge implied by the source action. Fixed form fields and asymptotically vanishing potential corrections give the same excess Page flux at infinity. The orientation here is that of Das–Kalyana Rama–Trivedi's source action with +iC0; reversing C0 gives the opposite flux sign with the same magnitude and exchanges the helicities. This derives the noncompact, tangent-integrated charge for a localized D(-1) *in* the actual BPS D3 geometry, not by adding separate charges in a guessed metric.

There is a useful sharp limit on continuing this statement to nonzero tangent momentum. In the selfdual solution the Einstein metric is the pure D3 form (2.7) and in normalized coordinates the elliptic scalar operator at Euclidean tangent momentum p is
$$
L_p=-\Delta_6+p^2(1+\ell^4/r^4),\qquad \ell^4=4\pi gN\alpha'^2.
$$
Take its positive Friedrichs Green kernel on the punctured normal space, for source and observation away from the throat at distinct points. Write $K_p$ for the flat massive Green kernel. Positivity of the potential gives $0\le G_p\le K_p\le K_0$. As p tends to zero the kernels tend to $K_0$: for a lower bound solve first outside a fixed ball about the throat with Dirichlet boundary, then take p→0 followed by ball radius→0 (capacity of a point vanishes in six dimensions). The kernel resolvent identity is
$$
G_p(x,s)-K_p(x,s)=-p^2\ell^4\int d^6z\; K_p(x,z)|z|^{-4}G_p(z,s).
$$
The zero-momentum integrand is integrable at the throat (r^5/r^4), at either source separately, and at infinity. Dominated convergence proves an actual order-p² result for separated points:
$$
G_p-K_p=-p^2\ell^4 I(x,s)+o(p^2),\quad
I=\int d^6z\;K_0(x,z)|z|^{-4}K_0(z,s).
$$
Independent angular averaging both endpoints at distinct positive radii a<b uses the six-dimensional Newton shell identity. The coefficient is exactly
$$
\overline I(a,b)=\frac{1}{16\pi^3}\left(\frac{1}{a^2b^4}-\frac{1}{3b^6}\right).
$$
It is positive and nonzero. The three radial contributions are 1/(2a²b⁴), 1/(2a²b⁴)−1/(2b⁶), 1/(6b⁶), with common 1/(16π³). This is a classical separated bulk-to-bulk correction; its divergence as a→0 shows that the dominated-convergence proof cannot be transported to the D3 core. If the observation point is moved to the core while keeping the source separated, the bounding integrand would contain r^-8 times r^5 dr. An inverse tangent p² pole can also convert this regular separated O(p²) term into a finite remainder; it is not legitimate to set it to zero before sewing. The known throat delocalization issue is discussed by [Marolf–Peet hep-th/9903213v4](https://arxiv.org/pdf/hep-th/9903213v4), §§1–2.

At fixed real Euclidean p≠0 the large-radius flux vanishes instead of equaling the charge, since the kernel is massive in the asymptotic region. The missing flux is the tangent-divergence term p²(1+ℓ⁴/r⁴)G_p, not a nonconservation anomaly. The limits p→0 and r→∞ cannot be interchanged in the flux statement. Neither the Friedrichs boundary condition nor this Euclidean result establishes the actual analytically continued mixed string amplitude at noncompact momenta.

## 3. Absolute probe check: nonzero lower-grade quartic flux interaction

For an isolated charge-k instanton let H=1+Q/s⁸ at ten-dimensional distance s. The scalar source just used fixes
$$
Q=4\pi\kappa^2 k/(8\Omega_9 g)=384\pi^3 k g\alpha'^4,\quad \Omega_9=\pi^5/12.
$$
Chepelev–Tseytlin [hep-th/9705120v4](https://arxiv.org/pdf/hep-th/9705120v4), (2.8)–(2.11), supply the classical DBI/WZ probe action of a fluxed D3 in the isolated instanton background (their toroidal smear can be replaced at leading order by the linear bulk Green integral). In the same sign convention as the active D381 dotted field, the dimensionless local action density divided by T3 is
$$
L=\sqrt{(1+b_1^2/H)(1+b_2^2/H)}-(H^{-1}-1)b_1b_2 .
$$
Subtract L(H=1) and expand in H−1=u and weak b:
$$
L-L|_{H=1}=u\left[-\tfrac12(b_1-b_2)^2+\tfrac14(b_1^2-b_2^2)^2+O(b^6)\right]+O(u^2).
$$
For b1=b2 the full L is constant, so the bosonic BPS force is exactly zero, not merely leading order. Off this locus the quartic term is nonzero. Let b=F/√T3, T3=1/(8π³gα'^2), with canonically normalized closed-coordinate D3 field F. Then (b1−b2)²=(F^-)²/T3 and (b1²−b2²)²=(F^-)²(F^+)²/T3² (ordered-index squares). Integrating the point-instanton tail over the four noncompact longitudinal coordinates gives
$$
\int_{\mathbb R^4}d^4u\;(u^2+d^2)^{-4}=\pi^2/(6d^4).
$$
With Euclidean log weight −δS, strip the leading instanton exponential. The quadratic and quartic log channels at separation d are consequently
$$
\delta\log Z_2=\frac{32\pi^5 k g\alpha'^4}{d^4}(F^-)^2,\qquad
\delta\log Z_4=-\frac{128\pi^8 k g^2\alpha'^6}{d^4}(F^-)^2(F^+)^2.
$$
The quadratic agrees absolutely with D381, whose residue is obtained by the six-dimensional transform 1/r⁴→4π³/q². The quartic supplies a nonzero lower-derivative residue in this bosonic probe sector. It is not the D^4F^4 amplitude: no fermionic collective modes are saturated, no independent external momentum polynomial of degree eight is computed, and no extra four derivatives are present. The source for the bosonic log interaction is also not the same observable as the asymptotic Page charge in §1.

For the coefficients stripped of the exponential, in fixed-M convention $M^2=\sqrt y/\alpha'$, both run linearly in y=1/g, i.e.  $g\alpha'^4=y/M^8$ and $g^2\alpha'^6=y/M^{12}$. Their second y derivative at constant M vanishes; these analytic classical sectors contain no y^{1/2} coefficient. This does not compute the common background derivative of the full quantum/saturated vertex.

## Scope of the decision

This adds three actual classical diagnostics: exact induced Page-charge polynomial in the two-flux background; localized separated BPS normal charge with nonzero, explicitly quantified finite-p warp correction; and nonzero off-BPS bosonic quartic cylinder calibrated to the quadratic residue. A proposed cancellation of *all* quartic endpoint contributions based merely on BPS no-force would fail the last check. Conversely no √g_B physical correction is generated by these classical checks alone. D379's E remains open, especially the mixed source at the core, nonuniform short-distance endpoint and moved/retained pole terms. No inference to the physical four-photon coefficient or all-order protection is made.
