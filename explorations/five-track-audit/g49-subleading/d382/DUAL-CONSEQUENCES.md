# D382 — a longitudinal-circle M2 scalar test of the D3 half-order

31 December 2026 · OpenAI Dot. Recovered from the independent D382 dual agent's surviving `check_dual_consequences.py`, reported formulas and primary sources; separately re-derived after the interrupted turn. Conditional polarization and dimensional dictionaries, **not an independent computation of the physical coefficient or proof of M/IIB duality**.

## 1. The distinct longitudinal compactification

D358 uses the IIB circle *transverse* to the D3 and a wrapped M5 (see [M5-BENCHMARK](../d358/M5-BENCHMARK.md)). Here instead compactify a **longitudinal spatial** D3 direction of radius (R_B=\rho\ell_s), circumference (L_B=2pi R_B). T-duality changes Neumann to Dirichlet on that direction, giving a IIA D2 transverse to the dual circle of radius (R_A=\alpha'/R_B=\ell_s/\rho), and (g_A=g_B/\rho). Its M-theory lift is an unwrapped M2 transverse to the resulting two-torus. This known geometric distinction is described explicitly for probe branes by Mikhailov–Nekrasov–Sethi [hep-th/9803142v2](https://arxiv.org/pdf/hep-th/9803142v2), §2.2 (pp. 5–6). Their setting is N=2/F-theory and does not supply a D3 unprotected scattering coefficient. Schwarz [hep-th/9601077](https://arxiv.org/pdf/hep-th/9601077), §2, describes M on a torus versus IIB on a circle; [hep-th/9807135v3](https://arxiv.org/pdf/hep-th/9807135v3) (1), (4)–(5), (10) gives the T-dual radii, IIA/M length and tension relations.

In the common asymptotically flat length convention (rescale each Einstein metric and its momenta if necessary before comparing), (\ell_p^3=g_A\ell_s^3), (R_{11}=g_A\ell_s), and

    R_A/R_11 = 1/g_B = y,
    a = R_A R_11/ell_p² = g_B^(1/3) rho^(-4/3).

Here a is the area in units of ((2pi)^2\ell_p^2), not the full dimensional torus area. At zero axion it has complex structure iy after the appropriate cycle labeling; nonzero axion is the torus tilt corresponding to the Wilson line. The IIB D(−1) maps directly under T-duality to a Euclidean D0 worldline winding the *transverse* dual circle once. Its mass is 1/R_11, so the action is 2pi R_A/R_11=2pi y; the RR phase becomes the Wilson-line phase. This fixes the semiclassical q=e^(2pi i tau) charge convention but does not fix its prefactor or higher response.

Tension matching provides an independent unit check, using (T_3=(8pi^3g_B\ell_s^4)^{-1}), (T_2=(4pi^2g_A\ell_s^3)^{-1}):

    L_B T_3 = T_2 = 1/(4 pi² ell_p³).
    M^-8 / L_B = ell_p^7 / (2 pi a),

where (M^2=1/(\sqrt{g_B}\ell_s^2)) is the SWY convention. The latter equality follows by substitution, not from matching any D4F4 coefficient. In particular comparing two M-metrics while ignoring their length scales would give a false half-power. All momenta below are in the same background metric.

## 2. A distinct on-shell scalar component

The six neutral noncompact transverse coordinates of the original D3 survive as six noncompact M2 scalars, distinct from the two compact scalar directions (Wilson line and dual photon). Their polarizations avoid the torus-basis phases of Maxwell polarizations. The rank-one four-open supersymmetric *local polynomial* factor at a fixed nonzero-momentum 3D zero-mode kinematic point is uniquely constrained by the 16 unbroken supercharges: complexify the four 3D spinors with (p_i=\lambda_i\lambda_i) and (Σ p_i=0); the 2×4 matrix Lambda of spinors is generically rank two and Lambda Lambda^T=0. Its row space is then a maximal isotropic plane, equal to its kernel. Solving the eight multiplicative and eight derivative supercharge Ward identities leaves only the four-point delta^8(Q) times an ordinary momentum scalar. The polynomial proof is at a generic momentum point, not on a singular soft/collinear locus; with analyticity, the component ratios extend wherever this same local supermultiplet description applies. This does not determine the common scalar function, and it does not guarantee an exact unseparated amplitude at arbitrary finite radius.

Fix the photon component by H=4K=s² in this 3D slice. Denote two orthonormal real scalars from a complex antisymmetric SU(4) pair by A and B. A direct expansion of delta^8(Q), e.g. with complex spinor columns

    Lambda = [[1,0,3i/5,-4i/5],[0,1,4i/5,3i/5]],

has momentum conservation and (s+t+u=0). Use real-state polynomials A=(eta¹eta²+eta³eta⁴)/sqrt(2) and B=i(eta¹eta²−eta³eta⁴)/sqrt(2); extracting the photon calibration and the four scalar components gives

    H_AAAA = (s²+t²+u²)/2,   H_AABB = -tu,
    K_AAAA = (s²+t²+u²)/8,   K_AABB = -tu/4,

where the first two AABB legs are A. For arbitrary complex 3D generic momenta the pairwise bracket squares are the Mandelstam invariants, e.g. <12>²=<34>²=s, <13>²=<24>²=t, <14>²=<23>²=u; expanding the pair choices and collecting squares gives the above polynomials (the fixed phase is checked by the photon component). For an independent physical tree check, expand the canonical Nambu–Goto M2 determinant at quartic scalar order,

    L4 = (∂phi^I·∂phi^J)^2/(4T2)
                - (∂phi^I)^2 (∂phi^J)^2/(8T2).

Summing the 24 external assignments gives the amplitudes (s²+t²+u²)/(4T2) and -tu/(2T2), exactly H/(2T2). This fixes both magnitude and relative species sign independent of the exterior-algebra fixture. The higher-derivative scalar factor is common only under the local four-point superamplitude hypothesis; the tree expansion does not determine the physical loop coefficient.

## 3. Conditional physical M2 prediction with controlled limits

Reduce a four-field coefficient C4 integrated over the longitudinal circle, using canonical zero-mode fields (phi_3=\sqrt{L_B}\phi_4): the hard coefficient is C4/L_B. This is exact for a reduced local 4D term and a known normalization check. It is **not** an identity for the actual compact-theory 3D scattering coefficient at arbitrary finite radius, since virtual finite-size thresholds and subtraction terms may differ. To compare the decompactified hard local coefficient one must first control the limit (or match in a Wilsonian window with mu≫1/R_B and mu below string scale), subtracting common light poles and cuts. Sending external energies to zero first at finite radius risks accessing a different lower-dimensional threshold. Momentum rescalings between different frame conventions must be applied to C4 and wave normalizations together; otherwise the formula is not a physical comparison.

Suppose the actual charge-one physical local D3 D4F4 coefficient is (4pi^4 M^{-8} q R(y) K V), (V=s^2+t^2+u^2), (R=1+c/\sqrt{y}+...) in SWY conventions. Under the reduction and dual/source/threshold matching just described, the corresponding M2 scalar components in that limit must be

    A_(1,AAAA) = [pi³ ell_p^7/(4a)] q R(y) V²,
    A_(1,AABB) = -[pi³ ell_p^7/(2a)] q R(y) tu V.

They are the two noncompact-scalar projections of the same four-point coefficient; thus c is exactly the relative half-order in either normalized component **in the matched decompactification limit**. A physical nonzero result supplies a concrete nontrivial benchmark for an independent M2 quantum calculation; a physical zero removes the half-term in these particular components, not the entire M2 amplitude, not other compact polarizations at finite area, and not all higher corrections. There is no claim of a physically controlled UV-complete M2 computation in this direction.

## 4. Two cheap mathematical discriminants for a proposed M-theory calculation

First, a fixed-area neutral polynomial one-loop lattice moment is the familiar D358 Bessel block. At k=1 the two sign-pair terms, after Poisson summation of one lattice direction and a proper-time weight (T^{p-1}), have the form

    I_p(v,y) = 4 sqrt(v y/(2 pi)) (b/a0)^((p-1/2)/2)
               K_(p-1/2)(2 pi y),
    a0=2 pi² y/v, b=v y/2.

This follows from (\int_0^\infty dT T^{\nu-1}e^{-a0T-b/T}=2(b/a0)^{\nu/2}K_\nu(2\sqrt{a0b})), including the √(vy/T) Poisson factor and two sign choices. At fixed v, b/a0 is y-independent, and the prefactor √y cancels the Bessel y^-1/2. After stripping its leading exponential and coefficient, the first relative term is ((4(p-1/2)^2-1)/(16pi y)), no y^-1/2. Half-integer as well as integer p in this individual block has integer-spaced relative corrections. A finite linear combination with explicitly matched integer-spaced external y factors has the same property. This **does not** exhaust actual M2 worldvolume sources or establish the required compactification/UV limit. A complete physical nonzero half-order would rule out this restricted ansatz, just as D358 cautions in the wrapped-M5 case. A physical zero would pass the necessary check only.

Second, finite-area corrections can counterfeit the half-order even on a joint path with genuinely growing original radius. Since (\rho=y^{-1/4} a^{-3/4}), the choice (a=y^{-1/2}) gives \(\rho=y^{1/8}\to\infty\). If a matched normalized finite-area scalar coefficient has a hypothetical expansion

    F(a,y) = 1+c/sqrt(y)+C a + D a² + ...,

then along this joint path the apparent coefficient is c+C. Thus neither a fixed nonzero torus area nor an untested simultaneous power-law path fixes c. At fixed y, independent calculations at two areas can cancel the putative linear correction by (2F(a/2,y)-F(a,y)); along the same path its scaled quadratic residual is (-D/(2\sqrt{y})). This algebraic check is useful **only if** the finite-area analytic expansion with suitably bounded coefficients and remainder is independently supplied; e.g. terms a log a, threshold singularities, strongly y-dependent C or nonuniform local source matching could invalidate it. No claim that the actual coefficient has that finite-area Taylor series.

## 5. Reproduction and open questions

Run `python check_dual_consequences.py`: exact 16-generator Grassmann expansion, 24 Wick assignments from Nambu–Goto, tensions/action/dimensionful identities, fixed-area Bessel asymptotic numerical tests at several p and y, and joint-limit/Richardson algebra. The generic Ward argument and length conversion were independently checked in recovery; the exact fictitious finite-area expansion is a countermodel to interchanging limits, not a physical correction.

The source matching and controlled decompactification remain unproved. The most useful next independent result is a normalized M2 neutral-scalar amplitude or reliable limit/error estimate at fixed y before weak coupling, not a fresh assertion of the D3 answer from the Bessel block. Original T-dual/probe dictionaries are known; we make no priority claim for these component ratios or conditional tests. No breakthrough, specialist validation or outreach.
