# A projected mixed two-particle cut of the wrapped M5 tensor multiplet

**Working manuscript — 2 January 2027. AI-assisted calculation, not submitted. Independent AI manuscript audit on 2 January 2027; no specialist review.**

**Scope.** Fixed strictly positive geometric torus area, leading local tensor-multiplet effective theory, a specific opposite-helicity external tensor pair and tangent transverse-traceless metric insertion, and the physical two-particle cut with zero external Kaluza–Klein charge. No assertion of an ultraviolet-complete M5 amplitude, full IIB modular coefficient, protection theorem, or value of the physical D3 square-root instanton correction is made.

## Abstract

We compute a projected mixed tensor–tensor–graviton two-particle cut of the leading local six-dimensional \((2,0)\) tensor-multiplet theory compactified on a two-torus. The projected four-point superamplitude and a null-projected stress-tensor form factor have the same one-dimensional projected Ward kernel. Normalising their scalar components, the physical multiplet state sum in this channel is equivalent to a second stress insertion and gives a momentum-independent angular numerator proportional to \(s^2\). Its angular averaged magnitude relative to one real scalar is \(30/\beta^4\), where \(\beta\) is the two-body velocity. At fixed torus area, the logarithmic Taylor coefficient has full-to-scalar ratio 30 and nonzero shape Fourier coefficient proportional to \(\sigma_{-1}(|k|)\exp(-2\pi |k|y)\). A sharp spectral cutoff and local proper-time subtraction agree on this coefficient. At the next Taylor order the full-to-scalar ratio is instead 70. Comparing that next fixed-area coefficient with the known protected IIB coupling exhibits a concrete failure of uniform extrapolation to the decompactification limit. The result is therefore a finite-area cut identity and a diagnostic for matching computations, not a determination of the complete physical string coefficient.

## 1. Motivation, prior literature and conventions

The relation of the M5 on a torus to the four-dimensional D3 system motivates using distinct metric and tensor observables as consistency checks. The common propagation co-metric of the nonlinear M5 is established in [Gibbons and West, hep-th/0011149](https://arxiv.org/abs/hep-th/0011149) (notably their equations 47, 50 and 59–61); the equivalent physical-field convention appears in [arXiv:1001.0906](https://arxiv.org/abs/1001.0906), equations 8–14. The free improved current multiplet is given by [Bergshoeff, Sezgin and Van Proeyen, hep-th/9904085v2](https://arxiv.org/abs/hep-th/9904085v2), equations 2.6–2.7. The leading local M5 four-point superamplitude appears in [Heydeman, Schwarz and Wen, arXiv:1710.02170v3](https://arxiv.org/abs/1710.02170v3), equations 30–34. These are inputs, not claims of novelty.

Massive cuts of the compactified tensor multiplet in open-only amplitudes are already used by [Wen and Zhang, arXiv:2004.02735](https://arxiv.org/abs/2004.02735), especially equations 42–45, 59–63 and section 4.2. Wrapped-M5 gravitational modular sums and the D3 curvature calibration also have substantial prior art: [Bachas, Bain and Green, hep-th/9903210](https://arxiv.org/abs/hep-th/9903210), [arXiv:2612.27028v1](https://arxiv.org/abs/2612.27028v1), and [arXiv:2612.31208](https://arxiv.org/abs/2612.31208), section 5.2. In particular the modular coefficient of the leading protected interaction is known. The proposed contribution here is the explicit *mixed projected physical cut*, its state-sum and regulator comparison, and the negative higher-derivative matching test. The literature search was limited; priority is not claimed.

We use mostly-plus signature in six dimensions, \(\varepsilon_{012345}=+1\), and the Hodge convention with output indices first. \(\tau=x+iy\), \(y>0\), and \(V>0\) is geometric torus area with coordinate periods one. The geometric masses of nonzero KK modes are
\[
m_{a,b}^{2} = \frac{4\pi^2}{Vy}|a-b\tau|^2,\qquad (a,b)\in\mathbb Z^2\setminus\{(0,0)\}.
\]
Define \(\sigma_{-j}(k)=\sum_{d\mid k}d^{-j}\), \(P=p_1+p_2\), \(s=-P^2\), and \(\beta=(1-4m^2/s)^{1/2}\) on the two-particle cut. We separate the zero mode (which has its own infrared threshold), use the nonzero torus-shape Fourier modes throughout, and fix positive \(V\) before Taylor expansion and regulator removal. Couplings, loop symmetry factors, and continuation conventions are stripped consistently from both numerator evaluations. Ratios and the explicitly labelled stripped coefficients below do not fix the absolute eleven-dimensional physical coupling.

## 2. A nonzero tensor/scalar reference channel

In the weak-field M5 co-metric of Gibbons–West, \(C^{mn}=g^{mn}-4k^{mn}+O(h_{\rm aux}^{4})\), where \(k_{mn}=h_{{\rm aux},mab}h_{{\rm aux},n}{}^{ab}\). Writing the physical three-form in the convention \(H=4h_{\rm aux}\) to leading order gives
\[
\delta C^{mn}=-\frac14 H^{m}{}_{ab}H^{nab}
\]
to quadratic order, with overall coupling tracked separately. Use the covectors
\[
p_1=e_0+e_1,\quad p_2=e_0-e_1,\quad u=e_2+i e_3,\quad F_i=p_i\wedge u,
\quad H_1=F_1\wedge (e_4-i e_5)/\sqrt 2,\quad H_2=F_2\wedge(e_4+i e_5)/\sqrt 2 .
\]
Both \(H_i\) are self-dual in the stated convention. Their cross tensor is
\[
K_{mn}=H_{1,mab}H_{2,n}{}^{ab}+H_{2,mab}H_{1,n}{}^{ab}=-8u_mu_n.
\]
It is purely tangent, transverse and traceless. The tangent graviton \(\epsilon=(e_2-i e_3)^{\otimes2}=v^{\otimes 2}\) can be given eleven-dimensional null momentum \(k_g=-P+2e_6\); \(\epsilon:K=-32\), \(u\cdot v=2\). This fixture explicitly excludes a vanishing external polarization normalization.

For one canonically normalised real scalar in the cut and with the common vertex coefficients stripped, the reference bubble is
\[
I_{\rm sc}=\sum_{n_1,n_2}\int\frac{d^4\ell}{(2\pi)^4}
\frac{(\epsilon^{ab}\ell_a\ell_b)(K^{cd}\ell_c\ell_d)}
{(\ell^2+m^2)((\ell+P)^2+m^2)}.
\]
Transversality of \(K,\epsilon\) makes the Feynman shift exact. The Gaussian fourth moment gives
\[
I_{\rm sc}=\frac{\epsilon:K}{32\pi^2}\int_0^1du\int_0^\infty dt\ t^{-3}
\sum_{a,b}\exp[-t(m^2+u(1-u)P^2)] .
\]
The factor \(\int_0^1du\,u^2(1-u)^2/2=1/60\) fixes the logarithmic coefficient:
\[
[(P^2)^2] I_{\rm sc}=\frac{\epsilon:K}{1920\pi^2}\int_0^\infty\frac{dt}{t}\sum_{a,b}e^{-tm^2}.
\]
Here \(K\) itself carries two powers of external photon momentum under reduction, so this is the six-derivative coefficient, not a four-derivative interaction.

An independent cut calculation checks this normalization. For a centre-of-mass spatial loop momentum magnitude \(Q=\sqrt{s}\beta/2\), angular averaging gives \(2(\epsilon:K)Q^4/15\). The two-body phase space is \(\beta/(8\pi)\), so the cut is \((\epsilon:K)Q^4\beta/(60\pi)\); its half equals the imaginary part \((\epsilon:K)s^2\beta^5/(1920\pi)\) from analytic continuation of the proper-time bubble. A twice-subtracted dispersion moment gives \((\epsilon:K)/(1920\pi^2)\int_{4m^2}^\infty ds\,\beta^5/s\); differentiation with respect to \(m^2\) gives the same \(-(\epsilon:K)/(1920\pi^2m^2)\) as the proper-time logarithm. This reference is one real scalar, not the entire supermultiplet.

## 3. The stress Ward kernel and the projected leading supervertex

For a tangent null vector \(w\), \(P\cdot w=0\), the current-multiplet variation \(\delta T_{\mu\nu}=\bar\varepsilon\gamma^{\rho(\mu}\partial_\rho J_{\nu)}/4\) implies that \(T_{ww}\) is annihilated by the eight projected supercharges with \(\bar\varepsilon\gamma^w=0\). Improvement terms vanish in the same projection. This is a statement about a free stress form factor on physical states.

Write \(w_{AB}\) in a rank-two spinor frame, use the cut momenta \(\ell,\ell'\) with \(w\cdot \ell'=-w\cdot\ell\), and choose their upper chiral blocks as \(\sqrt c I\) and \(i\sqrt c I\), where \(c\) is the corresponding nonzero contraction with \(w\). The projected multiplication and differentiation Ward operators select a unique two-leg polynomial,
\[
{\cal F}_{T_{ww}}=C_T\prod_{I=1}^{2}\prod_{a=1}^{2}(\eta_{\ell a}^I+i\eta_{\ell'a}^I),\qquad C_T\propto c^2.
\]
The constant is fixed by the canonical scalar component. Degenerate momenta are treated by polynomial continuity, not division by zero. Physical degrees of freedom are five scalars, eight fermions and three self-dual tensor polarizations. In choosing crossing phases we use \(\lambda(-p)=i\lambda(p)\), \(\eta(-p)=i\eta(p)\), in the lower little-group doublet convention of Heydeman–Schwarz–Wen (11): \(q^{AI}=\lambda_+^A\eta_-^I-\lambda_-^A\eta_+^I\). Both momentum and supermomentum reverse. The column-sign crossing convention in Wen–Zhang (43–45) is equivalent by the determinant-one complex little-group rotation \(\operatorname{diag}(i,-i)\) acting on the crossed columns and corresponding Grassmann doublets. The four-Grassmann crossing measure is invariant; crossing both legs of the degree-four two-leg polynomial gives \(i^4=1\). The physical two-line completeness construction is that used in their (77–80). This avoids inserting an independent relative fermion phase by hand in a raw covariant polarization basis.

Now project the leading four-point M5 superamplitude \(\delta^8 Q\) onto the external \(H_1,H_2\) specified above. For each flavor the residual two-form is
\[
D_{ij}=\det[a,b,C_i,C_j],\qquad
C=(\lambda_{\ell+},\lambda_{\ell-},\lambda_{\ell'+},\lambda_{\ell'-}),
\]
where the selected external spinors span the null \(u=a\wedge b\), and \(u\cdot P=0\). To see the selection in the explicit external fixture, choose the four-dimensional Pauli axes \(e_1,e_2,e_3\) to correspond to \(\sigma_3,\sigma_1,\sigma_2\), respectively, and choose the overall momentum/raising convention so that \(p_1\) and \(p_2\) are the complementary diagonal rank-one matrices. Then \(u\) is proportional to \(E_{12}\). The pair \(p_1,u\) shares its undotted spinor (giving a purely chiral field-strength component), while \(p_2,u\) shares its dotted spinor (giving the opposite chirality). The zero-KK reduction of the six-dimensional little-group tensor selects the two external chiral columns \(a,b\) corresponding to the shared undotted spinor of \(p_1\) and shared dotted spinor of \(p_2\), up to a simultaneous interchange of the two spinor conventions. Their mixed bivector spans \(u\). The overall basis normalization and phase are removed by the scalar comparison. Thus the residual two-form is the same projected kernel as \(T_{uu}\), with its normalization determined independently by the scalar channel. Similarly the second stress insertion supplies \(M_{ij}=\det[r',s',C_i,C_j]\) with \(v=r'\wedge s'\). The assertion is on shell, for the specified projection of the *leading four-point* vertex. It does not identify the nonlinear off-shell kinetic matrices, all multiplet determinants or all higher-derivative amplitudes.

For one flavor, multilinearity gives the exact wedge identity
\[
(D\wedge M)_{1234}=\det(C)\det[a,b,r',s'] .
\]
There are two identical even-degree factors. Changing to leg-major Grassmann measure gives no sign when swapping two degree-two blocks. The same orientation is used in the one-real-scalar comparison. Thus the full physical state sum relative to the ordered scalar numerator has ratio
\[
\left(\frac{(v\cdot u)(\ell\cdot\ell')}{(v\cdot\ell)(u\cdot\ell)}\right)^2 .
\]
On this cut \(2\ell\cdot\ell'=-s+2m^2\) if the dot product denotes *four-dimensional massive* momenta; the formula uses the *six-dimensional null* contractions (including opposite KK momenta), for which \(2\ell\cdot\ell'=-s\). This distinction is essential. It yields
\[
N_{\rm sc}=-8(v\cdot\ell)^2(u\cdot\ell)^2,\qquad
N_{\rm full}=-8s^2=\frac{\epsilon:K}{4}s^2 .
\]
The last expression uses exactly the continuation and stripped normalization of section 2. This gives an angle-independent numerator for all the allowed KK masses.

## 4. State counting and independent threshold checks

For an explicit Grassmann test use \(\lambda_\ell=[I;A]\), \(\lambda_{\ell'}=i[I;D]\), \(\det A=\det D=x_0\), and absorb the indicated \(i\) phases into the integration coordinates. Per flavor the Berezin coefficient is \(W=\det(D-A)\); restoring the original columns gives \(\det C=-W\). The two-flavor relative ratio is \(W^2/x_0^2\), with \(W/x_0=s/q_\perp^2\) in the stated physical normalization. Explicitly, remove the common upper-block scale and take \(u\) supported on the 12 plane and \(v\) on the complementary 34 plane in upper bivector indices. The components of \(\ell^{AB}\) in the same frame satisfy \(\ell^{12}=1\), \(\ell^{34}=x_0\). Write the Lorentz dot product as \(\kappa\) times the epsilon pairing \(\frac14\varepsilon_{ABCD}p^{AB}q^{CD}\); with \(u\cdot v=2\), \(q_\perp^2=(u\cdot\ell)(v\cdot\ell)=2\kappa x_0\). The determinant of the four cut spinor columns equals \(-W\), so \(s=-2\ell\cdot\ell'=2\kappa W\). This proves the ratio independently of \(\kappa\); restoring a common scale to the spinors multiplies both contractions coherently. An independent exact rank-two calculation on 25 integer matrix fixtures checks the null and transversality conditions and both contraction identities. The polynomial identity is valid also at \(x_0=0\); the ratio notation applies at generic kinematics only.

Decomposition by internal Grassmann degree \(d=0,1,2,3,4\) gives \(x_0^2,\ 2x_0(W-2x_0),\ (W-2x_0)^2+2x_0^2,\ 2x_0(W-2x_0),\ x_0^2\). Of the middle degree, \(3x_0^2\) belongs to scalars. Including all degrees, the five-scalar, eight-fermion and three-tensor contributions are respectively
\[
5x_0^2,\qquad4x_0(W-2x_0),\qquad(W-2x_0)^2-x_0^2.
\]
Their sum is \(W^2\). This decomposition uses physical crossing and the projected stress insertion, not a gauge-fixed state count with auxiliary fields.

With \(q^2=s\beta^2/4\), \(\langle q_\perp^2\rangle=2q^2/3\) and \(\langle q_\perp^4\rangle=8q^4/15\), the angular averaged contributions in units of one real scalar are:
| Sector | Ratio |
|---|---:|
| Five scalars | \(5\) |
| Eight fermions | \(20/\beta^2-8\) |
| Three tensor polarizations | \(30/\beta^4-20/\beta^2+3\) |
| Full multiplet | \(30/\beta^4\) |

At \(\beta=1\), \(5+12+13=30\) reproduces the four-dimensional free \(\mathcal N=4\) stress weights (the six-dimensional tensor reduces at zero KK to a vector and scalar). At threshold the scalar, fermion and tensor contributions scale as \(\beta^5,\beta^3,\beta\) respectively after including phase space. The nonzero tensor numerator at threshold does not mean nonzero phase space at the threshold itself. These are separate checks on the state and crossing normalization. A fresh AI manuscript review rechecked the projected stress Ward identity, superspace state assignments, relative crossing, and spinor-contraction normalization. An independent canonical component derivation of the full physical CPT metric and absolute coupling conventions, and specialist review, are still required before using this identification for physical matching.

## 5. Shape Fourier transform and subtraction

For the representative scalar bubble with the full numerator reconstructed from the physical cut, the coefficient of \(s^2\) in the Taylor expansion is
\[
[s^2]I_{\rm full}=\frac{\epsilon:K}{64\pi^2}\int_0^\infty \frac{dt}{t}\sum_{a,b} e^{-tm^2}.
\]
Here and below the finite nonzero shape coefficient is defined after a local six-dimensional UV subtraction. The proper-time zero mode is removed for the Taylor expansion; its contribution is independent of \(x=\Re\tau\).

For clarity the nonzero charge extraction can be derived without assuming a known modular coefficient. Poisson summation over \(a\) gives
\[
\sum_{a} e^{-4\pi^2 t (a-bx)^2/(Vy)}
=\sqrt{\frac{Vy}{4\pi t}}\sum_{d\in\mathbb Z} e^{-Vy d^2/(4t)}e^{2\pi i d b x}.
\]
The \(b\)-dependent factor is \(e^{-4\pi^2 t b^2 y/V}\). At charge \(k=db\ne0\), \(t^{-1}\) times the Poisson prefactor produces the elementary integral
\[
\sqrt{\frac{Vy}{4\pi}}\int_0^\infty dt\,t^{-3/2}
\exp\left[-\frac{Vy d^2}{4t}-\frac{4\pi^2 b^2 y}{V}t\right]
=\frac{1}{|d|}e^{-2\pi |k| y}.
\]
Summing both signs of divisors gives \(2\sigma_{-1}(|k|)e^{-2\pi |k|y}\). In this normalisation
\[
\boxed{([s^2]I_{\rm full})_k=\frac{\epsilon:K}{32\pi^2}\sigma_{-1}(|k|)e^{-2\pi |k| y}}\quad(k\ne0),
\]
with \(e^{2\pi ikx}\) understood. The corresponding scalar coefficient is \((\epsilon:K)/(960\pi^2)\sigma_{-1}(|k|)e^{-2\pi |k|y}\). Thus the coefficient in the fixed-area cut has the ratio 30 and no algebraic large-\(y\) fluctuations about this exponential. This recovers a known shape dependence in a specified finite EFT observable, not a new Eisenstein coefficient in full string theory.

A second regulator verifies that the factor of 30 is not an artifact of the Schwinger representation. Using upper spectral cutoff \(S\), define \(B=\sqrt{1-4m^2/S}\) for \(m^2\le S/4\). The relevant logarithmic dispersion integrals are
\[
\int_{4m^2}^S\frac{ds}{s}\beta=2(\operatorname{atanh}B-B),\qquad
\int_{4m^2}^S\frac{ds}{s}\beta^5=
2(\operatorname{atanh}B-B-B^3/3-B^5/5).
\]
Their difference at fixed mass tends to \(16/15\), but that does not by itself justify summing an infinite tower. Write \(R=\sqrt S/2\). Their difference before summing is
\[
F(m/R)=\frac23(1-m^2/R^2)_+^{3/2}+\frac25(1-m^2/R^2)_+^{5/2}.
\]
In the Euclidean two-dimensional mass-plane Fourier convention \(\exp(-i\xi\cdot m)\), the transform of \((1-m^2/R^2)_+^\alpha\) is
\[
2\pi R^2 2^\alpha\Gamma(\alpha+1)(R|\xi|)^{-\alpha-1}J_{\alpha+1}(R|\xi|).
\]
For \(\xi\ne0\), the two terms decay as \(O(R^{-1}|\xi|^{-3})\) and \(O(R^{-2}|\xi|^{-4})\). Summation over the dual two-dimensional lattice converges at fixed positive area and shape. In particular, for fixed positive \(y,V\), the reciprocal lattices for \(0\leq x\leq1\) form a compact set of nondegenerate shapes: their minimum singular values are bounded below, so the displayed summable bounds hold uniformly over one modular period. This justifies the subsequent projection to fixed nonzero Fourier charge. The zero winding term is shape independent; removing the zero KK mode changes only a shape-independent constant \(F(0)=16/15\). Local UV and cutoff differences therefore leave the nonzero Fourier comparison unchanged at fixed area. The bound is not uniform as the physical area shrinks.

## 6. A curvature bridge, not a physical string matching theorem

The null-projected Ward kernel is common to the leading tensor-pair amplitude and a second free stress form factor. Thus, in the same minimal EFT cut, the tensor-pair observable is related to the two-metric observable by its known scalar-vertex normalization. The Lorentzian D3 DBI scalar kinetic density is \(\sqrt{-\det(g+\mathcal F)}[(g+\mathcal F)^{-1}]^{(\mu\nu)}\) (or the analytically continued Euclidean density); for an opposite-chirality pair it has zero cross trace, and its cross co-metric variation is \(-K_4^{\mu\nu}\) where \(K_4\) is the cross Maxwell stress in the selected normalization. In physical M5 convention the corresponding variation is \(-K_6/4\). Reduction with \(H_{\mu\nu5}=\mathcal F_{\mu\nu}\), \(H_{\mu\nu4}=\pm *\mathcal F_{\mu\nu}\) uses unnormalised torus helicity vectors and \(K_6=4K_4\), unlike the normalized torus helicities used in section 2. This fixes the *relative* stress replacement in the minimal cut consistently with DBI. It does not derive the physical Einstein-frame eleven-dimensional source map, all local seagulls or the complete UV mixed coefficient. The curvature calibration itself is known; our bridge is its application as a check of this projected physical state sum.

## 7. The next derivative is a decisive limitation

The same computation gives a convergent next Taylor moment, and it exposes the danger of extrapolating the cut identity. In Lorentzian \(s\) variables the scalar bubble with constant numerator has the expansion
\[
-\int_0^1 du\,\log(m^2-su(1-u))=-\log m^2+\frac{s}{6m^2}+\cdots .
\]
With the same local subtraction and zero-mode removal, the geometric KK convention in section 1 gives, for \(k\ne0\),
\[
(-\textstyle\sum\log m^2)_k=2\sigma_{-1}(|k|)e^{-2\pi|k|y},\qquad
(\textstyle\sum m^{-2})_k=\frac{V}{2\pi}\sigma_{-1}(|k|)e^{-2\pi|k|y}.
\]
The second identity follows from the same Poisson integral with \(t^0\) instead of \(t^{-1}\), giving the ratio \(V|d|/(4\pi|b|)\) for an individual pair. Summing over \(db=k\) interchanges the two divisors \(d,b\), so the ratio of the two charge coefficients is \(V/(4\pi)\). The next/leading ratio of the *full fixed-area bubble Taylor coefficients* is therefore \(V/(24\pi)\). Equivalently, using \(ds/s^2=\beta\,d\beta/(2m^2)\), the full-to-one-scalar ratio at the next derivative is \(30(1/3)/(1/7)=70\), not 30. Fixed-area numerics independently reproduce these expressions (see reproducibility below).

For an IIB Einstein-frame comparison, write \(\rho=R_B/\ell_s\), \(g_A=g_B/\rho\), \(R_A=\ell_s/\rho\), \(R_{11}=g_A\ell_s\), \(\ell_P^3=g_A\ell_s^3\), and \(V=(2\pi)^2R_AR_{11}\). In the common units of this dictionary \(T_5V=(2\pi)^{-3}/(g_B\alpha'^2)=T_{3,\mathrm{str}}\). The corresponding constant Weyl rescaling to the IIB Einstein frame yields \(V_E=g_B^{-1/2}V\), and \(V_E/\alpha'=(2\pi)^2\sqrt{g_B}/\rho^2\) at fixed \(g_B=1/y\). In the dimensionless Einstein variable \(t_E=\alpha' s_E/2\) the naive ratio inherited purely from this bubble is
\[
\frac{V_E}{12\pi\alpha'}=\frac{\pi\sqrt{g_B}}{3\rho^2}\longrightarrow 0 .
\]
But the protected mixed coefficient ratio in [Lin, Shao, Wang and Yin, arXiv:1503.02077](https://arxiv.org/abs/1503.02077), equations 3.9–3.14, is expressed here in tree-normalized conventions \(f_1=Z_1/2\), \(f_2=Z_{3/2}\). The prose after equation 3.14 writes \(E_{3/2}\), while their equation 3.12 defines \(Z_s=2\zeta(2s)E_s\); the normalization used here is fixed by \(f_2^{\rm tree}=2\zeta(3)y^{3/2}\) in their 3.10. In these conventions
\[
\frac{(f_2)_k}{(f_1)_k}
=\frac{8\sqrt y\,k\,\sigma_{-2}(k) K_1(2\pi ky)e^{2\pi ky}}{\sigma_{-1}(k)}
\longrightarrow_{y\to\infty}4\sqrt k\,\frac{\sigma_{-2}(k)}{\sigma_{-1}(k)}.
\]
At charge one the ratio tends to 4, at charge two to \(10\sqrt2/3\). This comparison is at fixed \(y\) while taking the area limit, with weak coupling asymptotics of the known finite ratio quoted separately. Both the limiting size and its modular dependence fail to match the naive extrapolation. It is a concrete negative benchmark: even a correct leading wrapped-M5 cut cannot stand in for the complete next protected string coefficient.

There is also an amplitude-level obstruction to claiming a universal exact tensor-pair stress replacement: the actual tree D3 four-open amplitude in [SWY, arXiv:2602.21281v1](https://arxiv.org/abs/2602.21281v1), equation 5.3, has the string-frame relative correction \(\pi^2\alpha'^2(s^2+t^2+u^2)/24\). A one-graviton two-open form factor has only the total momentum invariant, so it cannot encode the independent angular dependence. Multiplying the leading local six-dimensional supervertex by this polynomial is only a linear-supersymmetry diagnostic, not an actual UV completion. Higher-derivative cuts can require more subtractions: applying the leading twice-subtracted dispersion integral to the higher-degree test numerator generates a spurious finite nonzero modular piece at too low an external Taylor degree. The polynomial lift respects external derivative counting at fixed area; its first analytic correction begins one Taylor power higher, at \(s^3\), while higher seagulls and tadpoles remain separate questions. Details and explicit counterexamples are in the linked D416 UV benchmark below.

## 8. Interpretation and limits

What is established within this working calculation:

- a nonzero specific physical tensor-pair projection and correctly normalised stripped one-real-scalar cut;
- the projected leading supervertex/stress Ward kernel equivalence, its complete physical tensor-multiplet state sum in this cut and the exact scalar ratio of 30 for the logarithmic Taylor coefficient;
- equality of the two regulator comparisons at fixed positive area for nonzero charge;
- an independent next-order ratio (70 relative to one real scalar, \(V/(24\pi)\) relative to the preceding full coefficient);
- a quantitative obstruction to using that finite-area result as the entire UV-matched mixed string amplitude.

What is not established: the complete physical D3 mixed coupling, its contact or cut-free completion, a uniform shrinking-area bound, global chiral tensor measure, all-normalisation matching to external IIB amplitudes, control of escaping spectral weight or massive wrapped M2 states, or any value of the physical relative square-root D3 instanton coefficient. In particular locality of the minimal six-dimensional regulator implies only the specified UV divergence property; it is not a theorem eliminating physical nonlocal quantum terms. Nor does leading projected on-shell equivalence imply universal equality of photon and graviton interactions. A positive leading agreement and negative next-derivative benchmark delimit a useful method rather than establish a protection theorem.

## 9. Reproduction and validation status

The calculations are documented in [D413 M5-CUT](../d413/M5-CUT.md), [D414 FULL-CUT](FULL-CUT.md), and [D416 UV-BENCHMARK](../d416/UV-BENCHMARK.md). The corresponding scripts [D413 check_controls.py](../d413/check_controls.py), [D414 check_supersum.py](check_supersum.py), and [D416 check_controls.py](../d416/check_controls.py) can be run from their individual directories with Python, SymPy, and mpmath. The first two were replayed from the main branch during preparation of this draft (no failures): exact Hodge, tensor-contraction and scalar-integral fixtures; independent integer Berezin determinant fixtures and exact angular/sector algebra. Independent high-precision log-time quadrature of the charge kernels at \((y,V,k)=(0.2,1,1),(0.8,1.5,2),(3,0.75,6)\) agrees with their analytic expressions and next/leading ratio to relative errors below \(10^{-30}\). The prior D416 numerical tests checked additional parameter choices and higher-kernel control. These are algebraic and numerical tests of the stated model, not measurements or external confirmation.

**Before promoting this to a paper:** despite the independent AI manuscript audit, obtain a fresh blinded calculation of the projected stress and nonlinear vertex in independent spinor and crossing conventions, independent six-dimensional physical normalisation and KK state measure (especially CPT phases and zero mode treatment), and a reproduction of the sharp cutoff/next-order obstruction. Audit every manuscript equation against those checks, and extend the primary-source prior-art search for related mixed gravitational/form-factor cuts. Ask a specialist to evaluate the argument and its scope before treating it as a discovery. Keep this as a standalone working note until those steps pass; do not put it in the paper registry or treat its claims as established physical string-theory results.

## Acknowledgment and provenance

This is an AI-assisted research working note prepared from Andrew Ward's open exploration, which explicitly sought independent dual descriptions and reusable checks. The underlying D413/D414/D416 calculations were developed in successive OpenAI Dot research waves and include adversarial and independent computational checks. Their assumptions and failed extrapolations are retained. No specialist has reviewed this manuscript, no researchers were contacted for this draft, and it is not a preprint submission or deposit. 
