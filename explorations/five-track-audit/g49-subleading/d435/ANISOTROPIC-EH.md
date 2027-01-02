# The charge-two equivariant contribution on the resolved end

**Scope.** [SWY 2602.21281v1](https://arxiv.org/pdf/2602.21281v1) C.14, Table 2, C.24–27; [DHK hep-th/0105090](https://arxiv.org/abs/hep-th/0105090) (4.10); standard equivariant characteristic forms (e.g. [Blau–Thompson hep-th/9501075](https://arxiv.org/abs/hep-th/9501075)). G49's manuscript gives the isotropic \(m=0\) EH profile; D308/SPECIALIST-LEDGER gives the exact centred fixed-point polynomial \(3/2+c/2\) via [Carlsson–Okounkov 0801.2565v3](https://arxiv.org/abs/0801.2565). DHK already gave Euler value 2, bulk \(3/2\) and boundary \(+1/2\). Here the same characteristic class is integrated in a single explicit smooth representative on EH and its flat cone, deriving the generic two-weight radial escape and quantitative error. This is a refinement of known localisation geometry, not a proof of the finite-\(C\) or full physical string matching.

## 1. Actual relative weights

At the separated locus in the real positive-FI rank-one ADHM reduction, use orthonormal traceless relative coordinates \(z_i=(B_{i,11}-B_{i,22})/\sqrt2,\ i=1,2\); divide by residual \(S_2\) only once. SWY C.6–7 and Table 2 remove common \(\Theta_{1,2},\chi_{1,\ldots,4}\); relative \(\Theta_{1,2}\) pairs have weights \(\epsilon_1,\epsilon_2\). Complementary \(\chi_C^{(2)}\), conjugate \(\chi_C^{(3)}\) pairs have weights \(\epsilon_1-m,\epsilon_2-m\). On a real rotation contour \(Qz=\theta,\ Q\theta=i\epsilon z,\ Q\bar z=\bar\theta,\ Q\bar\theta=-i\epsilon\bar z\). The invariant gauge fermion \(-i\epsilon(\bar z\theta-z\bar\theta)/2\) has Q-variation \(\epsilon^2|z|^2-i\epsilon\bar\theta\theta\). With normalised auxiliary \(\chi H\) Gaussian the second pair contributes \(i(\epsilon-m)\) up to common orientation; the boson integral \(d^2z/\pi\) gives \(1/\epsilon^2\). Each plane contributes \((\epsilon-m)/\epsilon\), with sign fixed by the one-block C.24 character. Product \(c=(\epsilon_1-m)(\epsilon_2-m)/(\epsilon_1\epsilon_2)\). This is an asymptotic relative free multiplet, not a statement that the interacting C.15 integrand factorises before normal directions are integrated.

## 2. Exact quotient representative

Let \(X=T^*\mathbb{CP}^1\) (EH) with complex orientation, bolt scale \(\ell>0\), \(V=t V_{ab}\) lifting simultaneous real torus rotations in \(z_1,z_2\) by \(a,b\) (\(\epsilon_1=ta,\epsilon_2=tb,m=tM\)); \(t>0,\ ab\ne0,\ a\ne b\). Use Levi-Civita/Chern connection \(\nabla\) of \(g_\ell\), curvature \(F\), \(\mu=L_V-\nabla_V\). Invariance gives
\[
\nabla_u\mu=[\nabla_u,L_V]-[\nabla_u,\nabla_V]=-F(u,V)=\iota_V F(u).
\]
Then \((\nabla-\iota_V)(F+\mu)=0\) by Bianchi, with Cartan sign \(D=d-\iota_V\). The inhomogeneous characteristic form \(P=\det[(i(F+\mu)-tM I)/(2\pi)]\) is D-closed. Write \(\lambda=g(V,\cdot)\), \(D\lambda=d\lambda-g(V,V)\), and \(\Omega_u=[P\exp(uD\lambda)]_4\), \(u>0\). All are invariant, \(D^2=-L_V\). Since \(\partial_u(Pe^{uD\lambda})=D(P\lambda e^{uD\lambda})\), top-degree variation is \(d[P\lambda e^{uD\lambda}]_3\), whose boundary vanishes for fixed \(t>0\) and compact positive \(u\)-intervals by Gaussian ALE decay. Thus the integrated form is independent of \(u>0\).

The resolution charts \((z_1^2,z_2/z_1)\) and \((z_2^2,z_1/z_2)\) have fixed-point weights \((2\epsilon_1,\epsilon_2-\epsilon_1)\), \((2\epsilon_2,\epsilon_1-\epsilon_2)\). At \(u\to\infty\), local normal coordinates give \(d\lambda=2\sum w_i dx_i\wedge dy_i+O(r)\), \(|V|^2=\sum w_i^2|z_i|^2+O(r^3)\). Gaussian rescaling suppresses positive-degree curvature corrections in \(u^{-1}\). The surviving \(P_0(u d\lambda)^2/2\) integrates to \((w_1-m)(w_2-m)/(w_1w_2)\), including signed weights. The integral away from two isolated fixed points vanishes exponentially for the given generic weights. Thus
\[
\int_X\Omega_u=R_a+R_b=\frac32+\frac c2,
\quad R_a=\frac{(2\epsilon_1-m)(\epsilon_2-\epsilon_1-m)}{2\epsilon_1(\epsilon_2-\epsilon_1)},
\quad R_b=\frac{(2\epsilon_2-m)(\epsilon_1-\epsilon_2-m)}{2\epsilon_2(\epsilon_1-\epsilon_2)}.
\]
These are the two C.24 fixed-point contributions, with Weyl division already included. The sum extends to \(a=b\) by dominated continuity at fixed \(t>0\), even though the fixed locus is not isolated. No uniform bound claimed at zero or degenerating weight ratios.

## 3. Cone transgression and radial term

At \(u=1\) on flat \(\mathbb C^2\), \(i\mu=t\operatorname{diag}(a,b)\), \(d\lambda=2t(a\,dx_1\wedge dy_1+b\,dx_2\wedge dy_2),F=0\), so
\[
\Omega_{\rm flat}=\frac{t^4 ab(a-M)(b-M)}{\pi^2}
e^{-t^2(a^2|z_1|^2+b^2|z_2|^2)}\,d^4x .
\]
Divide by two on the cone. Its total integral is \(c/2\); the integrals of the same representative on the resolved quotient minus cone therefore differ by exactly \(3/2\) for every \(t>0\). This does not mean \(\chi(EH)=3/2\); at \(m=0\) the resolved equivariant total is 2. The cone term is ordinary orbifold-volume integration with stabiliser \(1/2\), not an orbifold Euler characteristic including twisted sectors.

Smooth plane primitives \(\gamma_i=(1-e^{-\epsilon_i^2|z_i|^2})d\arg(z_i)/(2\pi)\) give \(\Omega_{\rm flat}=c\,d(\gamma_1\wedge d\gamma_2)\), invariant under simultaneous sign reversal. At radial cutoff \(R\) the cone integral is \((c/2)F_{a^2,b^2}(t^2 R^2)\), where
\[
F_{p,q}(U)=1-\frac{q e^{-pU}-p e^{-qU}}{q-p},\qquad
F_{p,p}(U)=1-e^{-pU}(1+pU).
\]
Direct convolution of the two exponentials \(\int_0^U p e^{-px}(1-e^{-q(U-x)})dx\) derives this relative term independently of choosing the known bulk value.

## 4. Actual EH end and uniformity

For \(r\ge2\ell\) the explicit EH metric has \(g-g_{\rm flat}=O(\ell^4/r^4)\), \(\partial^j(g-g_{\rm flat})=O(\ell^4r^{-4-j})\) for \(j\le2\), \(|F|=O(\ell^4r^{-6})\); \(V\) agrees with the flat rotations in the asymptotic chart. Thus \(\mu-\mu_{\rm flat}=O(t\ell^4/r^4)\), \(d\lambda-d\lambda_{\rm flat}=O(t\ell^4/r^4)\), \(g(V,V)-g_{\rm flat}(V,V)=O(t^2\ell^4/r^2)\). For real weights bounded away from zero, \(g(V,V)\ge c_0t^2r^2\) far enough out. Comparing the \(F^2,t^2F,t^4\) components gives
\[
|\Omega_1-\Omega_{\rm flat}|\le C_0 e^{-c_0t^2r^2}
 [\ell^8r^{-12}+t^2\ell^4r^{-6}+t^4\ell^4r^{-4}+t^6\ell^4r^{-2}].
\]
The last term is the mean-value comparison for the exponent. Integrating \(r>R\ge2\ell\), with volume bounded by \(Cr^3dr\), gives error
\[
O((\ell/R)^8+t^2\ell^4/R^2+(t\ell)^4[1+\log^+(1/(tR))]).
\]
Inside \(R\) compare to \(e(g)=c_2(F)\): exponent suppression gives \(O((t\ell)^2)\) from \(t^2\int r^2 |F|^2\), mixed term \(t^2\int |F|=O((t\ell)^2)\), trap term \(O((tR)^4)\); compact bolt region follows by scale. Under \(r=\ell\rho\), \(g_\ell=\ell^2 g_1\) after pullback; components with \(t^j\) pair with \((d\lambda)^j\) to give \((t\ell)^{2j}\). Bounds uniform when \(t\ell\to0\) and \(\ell>0\). Choose \(R=\sqrt{\ell/t}\), so \(\ell/R=tR=\sqrt{t\ell}\to0\). Inner integral tends to \(\int e(g)=3/2\) from \(|{\rm Riem}|^2=384\ell^8/r^{12}\), \(dV=\pi^2 r^3dr\) (DHK). Outer is the flat Gaussian with vanishing error. At scaled cutoff \(r\le L/t\), fixed \(L>0\), the integral tends to \(3/2+(c/2)F_{a^2,b^2}(L^2)\). Taking regulator off at fixed finite radial cutoff and then extending it discards the cone contribution; for an inner cutoff held fixed this first yields the Euler integral inside that cutoff, then \(3/2\) on extension. Extending radius first retains \(c/2\); \(m\to0\) first leaves \(c=1\).

Weights are in compact sets bounded away from zero with bounded \(M\). No claim at a singular \(\ell=0\) matrix quotient or degenerating weight ratios. For complex weights use complex *bilinear* continuation (not Hermitian modulus). On compact subsets of \(\operatorname{Re}a^2,\operatorname{Re}b^2>0\), tails are dominated and holomorphic continuation from each real sign chamber yields the same formulas. The real \(u\to\infty\) proof is not asserted for arbitrary complex contours or as an identification with the JK rapid-decay cycle.

D307's deletion criterion offers another controlled warning: if the quotient trap is \(h=t^2\), the relative odd masses of this representative are \(O(\sqrt h)\), not \(O(h)\). For a two-near-child node with D307 exponent \(-8\), deleting \(d\le8\) rows at worst gives \(h^{d/4}\sum_s s^{-8+3d/2}e^{-ch s^2}\). At \(d=8\) the dyadic scaling can be \(O(1)\); for smaller \(d\) it vanishes with \(h\) where deformations are removed (in particular the difference from the undeformed \(d=0\) integrand is then controlled by original integrability). This is why that sufficient theorem cannot simply be applied to the actual C.16 relative completion.

**Limit.** The exact subtraction is about a specified equivariant characteristic form. It does not show that finite-\(C\) C.15 with radial cutoff pushes forward to that representative plus its boundary current, or implements a physical sourced contour. Normal/auxiliary pushforward, its boundary current, source transport and complementary hard/retained pieces remain distinct tasks. There is no priority claim for the known Euler, bulk, or divisor values. A hostile reader independently checked the sign and Gaussian normalisation, generic fixed points, anisotropic CDF, ALE error integrals and analytic-continuation scope. See [check_quotient.py](check_quotient.py) for the exact arithmetic tests, not a certification of all the physical prerequisites.
