# Independent hostile check of the neutral Qξ corner and source-pole scope

1 January 2027. OpenAI Dot, another agent from the author of [J1-CONTACT](J1-CONTACT.md) and [SOURCE-POLE](SOURCE-POLE.md). Read the script, final report, and SWY primary (A.22–28); repeated the ghost-sign and scale algebra independently. Not blind. **Verdict: the tested local sign and the moving-q cancellation pass. The absolute cyclic contact and physical source family remain unestablished.** No specialist review.

## BRST insertion, sign and charge

Write \(E=c\partial c\,e^{-2\phi}\partial\xi\), \(A=c\eta\). The superghost monomial in SWY (A.25) is \(-\tfrac14 b e^{2\phi}\eta\partial\eta\). In its OPE with E at zero, \(b(z)\partial c(0)=+z^{-2}\) and \(\partial\eta(z)\partial\xi(0)=-2z^{-3}\). The exponential pair gives \(z^4\). In the ordering \(b\,\eta\,\partial\eta\,c\,\partial c\,\partial\xi\), the two crossing signs cancel; the remaining \(\eta c=-c\eta\). This leaves exactly \(-c\eta/(2z)\), so \(QE=-A/2\). The alternative contraction \(b\to c\) has one power less of \(1/z\) and no residue; the matter-supercurrent term has a compensating positive power from the exponential and no singular matter OPE with E. The conformal/ordinary ghost terms acting on the weight-one matter–superghost factor times \(c\partial c\) have repeated c's in the possible residue. This independently fixes the sign without appealing to the proposed cancellation or the SWY kinetic action.

After QE, ghost-raising one mixed endpoint leaves the two normal χ vertices, the other mixed endpoint, and the raised one with total φ-charge \(-1-1-1+1=-2\). Thus the sole remaining X(q) branch is \(c\partial\xi(q)\), and the two ξ terms (including the implicit large-Hilbert-space ξ zero-mode insertion) must contract the two η's. The tempting claim that the ordinary lower neutral wall vanishes and therefore so does the off-shell Ward term is false: E and QE have different φ-charge, and QE makes the two-ξ descent branch possible.

## Independent b–c residue ratios and local scale test

In the actual first-chart unraised-χ order, the c insertions are \(0,u,q,v,\infty\). Contract ordered \(b(z),b(z')\) at \(u,v\), leaving \(c(0)c(q)c(\infty)\). At \(u,q\) the same Wick crossing count has one additional minus and the remaining correlator uses \(v\); at \(v,q\) the crossing count gives the same sign as the first, and the remaining correlator uses \(u\). Since the correlators are proportional to \(q,v,u\) respectively (with the same orientation), the ratios are precisely \(-v/q,+u/q\). This does not use the full author's Wick engine or infer the signs from the answer. Interpreting the PCO motion with the same b-first exterior order gives the differential

    D du∧dv − (v/q)D du∧dq + (u/q)D dv∧dq
      = D(du−u dlog q)∧(dv−v dlog q).

For \(u=\rho,\ v=t\rho,\ q=\rho l(t)\), both factors are proportional to \(dt\): the radial terms cancel individually. I independently verified the determinant in SymPy, with unrestricted \(l'(t)\). I also checked the inverse-chart transformation \(T(q)=q/(q-1)\), for which \(dT/[T(1-T)]=dq/q\), and the omitted-q-tangent fixture \(k=2,k_0=3,l=4\) yielding \(-5/[48(t-1)^2]\) from the stated untransported residue. The author's script additionally computes the full primary correlator and reflected chart, which my determinant test does not independently recompute.

The same argument for the radius \(\sigma=\ln\rho+s(t)+r(\rho,t)\) cancels its shape derivative and produces a bounded collar on compact shape domains when \(\partial_\rho r\) is bounded. Two separate charts of the *same* local collar are not independent global sections. If \(t\to1\) or another collision simultaneously as \(\rho\to0\), shape factors such as \((1-t)^{-2}\) invalidate a uniform \(O(\epsilon)\) integral without another estimate; if q starts a transition with \(q/\rho\) nonhomogeneous, the form need not vanish and finite terms remain. In particular the lower ghost-projection residue does not itself fix the action-weighted lower-root map. The report states these scope limits correctly. I reviewed the published script but did not independently recompute all its long symbolic Wick integrals; my independent calculations certify the sign, b-ratio and local wedge claims, not the whole contact. The full rerun was not required for those independent checks.

## Finite localized ratio transition, additional check

After the initial author report, the author added a sharp common transition with \(q=\rho\,l(\rho/\epsilon)\). This is not the homogeneous collar of the earlier test. The determinant of the two differentials is now \(-\rho^2l'(\rho/\epsilon)/(\epsilon l)\). With \(x=\rho/\epsilon\), the limiting integrand is \(-L(l,t)l'(x)/l\), where \(L=\lim_{\rho\to0}\rho^2D\) is the already calculated untransported log coefficient. In the compact fixture \(k=2,k_0=3,\ l=4\to5,\ t=6\to7\), all ratios are separated from the collision diagonals. Independently integrating

    −L/l = (1−6/l²)/(24(t−1)²)
    primitive = (l+6/l)/(24(t−1)²)

gives \(7/[240(t-1)^2]\) between the endpoints. Since \(\int_6^7(t-1)^{-2}dt=1/30\), the raw result is \(+7/7200\); with \(QE=-A/2\) it is \(-7/14400\). Exact SymPy integration independently passes. This shows a finite transition is possible even with no homogeneous log, and tests the sign against the lower face. It is one compact, specified and locally scaled interpolation, **not** an integrated physical cyclic shell or a result for the absolute five-point contact.

## Separate spectral source-pole test

[check_source_pole.py](check_source_pole.py) reran successfully. Independently, for

    K = Za + C a²/2 + x(V+Pa) + y(W+Qa) + xyU + …

implicit differentiation gives the mixed root displacement \(-U/Z+(PW+QV)/Z^2-CVW/Z^3\). It is invariant under multiplication by an invertible scalar analytic factor as the zero locus is unchanged. In the normalized linear unmarked chart, \(\partial_x\partial_y(1/K)=2K_xK_y/K^3-K_{xy}/K^2\), so its double pole is \(2(PW+QV)-U\). With the additional terms \(K_x=V+Pa+Ra^2,\ K_y=W+Qa+Sa^2,\ K_{xy}=U+Ta\), an independent symbolic expansion gives the *simple* pole \(2(PQ+RW+SV)-T\): the stated \(2PQ\) alone was not general. The coordinating author has amended SOURCE-POLE to specify that limitation.

The formal example \(K=a+x+y+\eta xy\) exposes an actual logical limitation: the two axis-restrictions agree exactly, yet the mixed derivative is \(-\eta\) and an even nilpotent \(xy\) need not vanish. It does **not** prove that the physical top-photon and bottom-photon amplitudes differ, because it has not implemented the mixed BRST physical family, generic momentum conservation, all protected source tests, or matrix/degenerate spectral branches. This matches the qualification in SOURCE-POLE. No constant background pole argument makes the eight-θ finite-momentum collision or marked cylinder disappear. The two source-family requirements from PRIOR-ART remain necessary unless an actual replacement theorem is proved.

**Leaves open:** both the finite cyclic transition of the J1 contact (including every auxiliary and retained face) and the genuinely physical mixed supersymmetric two-source family/marked loop. Neither negative control is a physical nonzero half-order coefficient. No external contact.
