# D369 — logarithmic rescue and a distributional obstruction to unrestricted cohomology

31 December 2026. Independent Dot mathematical checks, prompted by the live D367 repair. Checked the read-only D367 branch at `23463a008d9e909d61e667ee96f5ce932f4c6be9`, PROOF §4c, against [SWY v1](https://arxiv.org/html/2602.21281v1), especially (2.17)–(2.19), (2.26)–(2.27), (3.3), (C.2) and (C.10)–(C.13). Also read its BOUNDARY at `91087bdc`. This note is **conditional support** for the repaired first-order polynomial argument, an extension to actual light-mass logs, and a sharp stress test of singular contacts that lie *outside* the proposed regular physical vertex class. It neither refutes nor computes the physical coefficient.

## 1. Exact leading pairs and grading

D367 §4c now uses the true complex unpaired φ and its transverse rotation rather than treating fixed-g smoothness as an integer-g expansion. The pairing Q on the centred abelian ADHM complex agrees with [COHOMOLOGY](COHOMOLOGY.md). In the original SWY (2.26) variables, the consistent physical weights are

    χ:1, w:−1, μ:−1/2, λ:3/2, D,F:2, g:4.

The old sign +1/2 for μ in §4b is inconsistent with the degree-zero mixed mass χ μ̄μ and the Yukawa λwμ. The negative sign restores them, and Q (weight 1/2) maps w to its odd partner of weight −1/2. In the C.2 matrix variables, both w and μ are multiplied by a factor of weight +2, so the corresponding fields have weights 1 and 3/2, as in COHOMOLOGY. In original units the four real charged auxiliary partners H have weight 0; in C.2 units they have weight 2. Their C.13 normalised Gaussian measure has a g-independent density in the original H variables. The other four decoupled neutral Gaussians cancel their own normalisations.

Write φ=X₉−iX₁₀ and χ⊥ for the other four physical real transverse coordinates. With harmless fixed rescalings,

    h=χ·χ=|φ|²+χ⊥²,       r=w̄w.

The polynomial contraction of D367 and COHOMOLOGY follows from {Q,K}=N counting paired variables and preserving gauge invariants. The physical SO(2) transverse plane rotation rephases Q by charge 1, φ by charge 2, φ̄ by charge −2, w and the auxiliary bosons neutral; it removes positive holomorphic φ moments on the invariant contour. The D368 real unpaired scalar toy is excluded by this extra physical symmetry. Off-shell rectification of the *full* charge and measure, and uniform hard subtraction, remain assumptions.

## 2. Moving the logarithmic homotopy onto the physical real cycle

D367 §4c permits polynomial insertions times log h. The same proof applies to any finite polynomial in log h and log r, under explicit bounds. There is a subtle point: scaling all paired fields t times while holding φ fixed does not itself stay on the real contour φ̄=φ*. But for these particular masses it follows a canonical complexified algebraic path without crossing a logarithm branch:

    h_t=t|φ|²+t² χ⊥²,      t² h ≤ h_t ≤ t h  (0<t≤1),
    r_t=t² r.

The intermediate values are positive whenever h,r are positive. Thus

    |log h_t| ≤ |log h|+2|log t|,
    |log r_t| ≤ |log r|+2|log t|.

This also works on φ=0 with h>0; the small-h and small-r singular endpoints are handled by local integrability, not by dividing by φ. A constant choice of scale inside a logarithm has no effect on the estimate. The homotopy K kills h and r, because their constituent paired bosons are **first** members and Kφ=0. It therefore differentiates only the polynomial coefficients, not the logarithms; its primitive acquires **no inverse h or r**.

Specifically let

    V=Σ_(j,k finite) A_jk(φ,X;F,g) (log h)^j (log r)^k,

where X denotes the paired variables, A_jk are ordinary gauge-invariant polynomials with integer coupling powers, V is Q-closed in the flattened complex, and every coefficient has the stated weight-two and transverse/tangent scalar properties. Treat finite positive g as fixed. Degree-zero paired coefficients depend only on φ,F,g. Neutrality of the φ phase and triplet invariance exclude such coefficients of grade two: F² and g have grade four. Because h,r are invariant scalar logs, the coefficient symmetries may equivalently be imposed after collecting independent log powers. One must not include an unpaired log of a singular auxiliary constraint here. Consequently every remaining monomial has paired degree d≥1.

There is a more direct check of the log restriction on the open patch φ≠0, r>0. At t→0 the putative degree-zero log polynomial's Q derivative contains independent odd directions η/φ̄ from Q log h_t and Qr/r from Q log r_t. The coefficients of these terms are derivatives of that polynomial with respect to its two log arguments. Evaluate at log h_t=log t+log|φ|²+O(t), log r_t=2log t+log r. A polynomial in log t cannot cancel the O(t log^L t) from positive paired degrees. Vary r; each derivative polynomial must vanish. Hence no log-dependent paired-degree-zero class survives even before the weight-two scalar count. The residual log-independent class is the ordinary unpaired class already excluded at weight two.

On each degree-d monomial coefficient, K applied after t scaling gives the same factor t^d. The preceding estimates and

    ∫₀¹ t^(d−1) |log t|^m dt = m!/d^(m+1)

give a bound on the integrated primitive

    T=∫₀¹ K(V_t) dt/t

by a finite sum of polynomials times powers of |log h|+|log r|+1. In particular T has the physical grade 3/2, not an inverse-field singularity. Taking Q{K}=N gives V=QT on the open positive-mass patch. The identity extends for ordinary locally integrable logarithms without appended contacts: Q is first-order, the first real derivatives of log h and log r behave at most as 1/|χ| and 1/|w|, locally integrable in 6 and 4 real dimensions. Integrating across small spheres gives surface bounds O(radius^5 log^L radius) or O(radius^3 log^L radius) with other fields bounded. There is no distributional delta from these first derivatives.

The full leading integration still needs a global boundary estimate. [INTEGRATED-WARD](INTEGRATED-WARD.md) derives that estimate on the actual mixed SWY weight, including the leading quartic and finite logarithms. Its large-χ/small-w overlap criterion applies to precisely the polynomial-log majorant above when the actual terms meet its strict positive exponent. It excludes the isolated DD borderline disk only with the stated flatness/rectification conditions. Thus the combined result extends §4c's logarithmic proof to log r as well, for this nonempty regular class. It does **not** establish that the unknown quantum string correction belongs to it.

Terms involving log(D−F)², log(h²−(D−F)²), inverse masses, ghost/gauge-slice denominators or nonanalytic functions of a general complexified source need separate analysis: K need not kill them, their interpolation can cross a branch or reach the auxiliary support D=F, and their primitives can contain inverse powers. Treating every possible logarithm as though it were log h would be unjustified. The finite regulator analysis must fix their local extensions; an independently appended contact is not covered by the ordinary function identity.

## 3. A singular support class that obeys the single-Q algebra

There is a finite diagnostic showing why the regularity hypothesis cannot simply be dropped. Use the **flattened abelian** variables of (C.10) in original weights (not a claim of an exact off-shell full-string chart). Denote the odd partners of the four w coordinates by ψ (four algebraic Grassmann variables), and the four other charged odd first members by y with Qy=H (four auxiliary coordinates). The neutral λ set comprises η, the four χ⊥ partners and the triplet ζ. On gauge invariants Q²=0; in charged sectors Qψ=φ T_w w, QH=φ T_y y. Take an affine auxiliary coordinate D−F=i s, s∈R³, so Qζ=i s, Qs=0. This is exactly the chart whose delta support is tested in D367; no assertion about an arbitrary alternative D contour is made.

Consider the distributional insertion ratio

    P_contact = c g r^(-1) exp(−a r²) λ⁸ ψ⁴ y⁴
                 δ⁶(χ) δ³(s) δ_H^(norm),

where a=g/(16π³), c is an arbitrary real coefficient, and each odd power denotes the whole ordered exterior top. δ_H^(norm)=δ⁴(H)/G_H(0), with G_H the normalised positive (or consistently rotated) auxiliary Gaussian in the original variables. Thus its integral against that Gaussian is one. The ordinary powers of r, quartic exponential and coupling are expressed in the actual SWY units. This contact is deliberately non-polynomial and distributional: it is excluded by §4c's regularity premise, and is not an identified string vertex.

It has even parity, net zero gauge charge (conjugate pairs included), and neutral transverse phase: λ⁸ is neutral, ψ⁴ and y⁴ have charges +4 and −4. The χ and s deltas, top forms, r and the quartic are invariant under the corresponding neutral rotations and the tangent triplet action. In the selected flattened chart the auxiliary quartet has conjugate charged representations and its Gaussian delta is invariant. Full nonlinear supersymmetry is not tested. In particular no claim of physical source matching can be made from these algebraic symmetries.

The relative grade is exactly two:

    g:+4, 1/r:+2, ψ⁴ y⁴:−4,
    λ⁸:+12, δ⁶(χ):−6, δ³(s):−6, δ_H^(norm):0.

The exponential has grade zero. The C.2 redefinition gives the same result: the normalized charged aux Gaussian scales away the g-dependent Jacobian, rather than adding an extra fractional power.

Q annihilates this contact *as a distribution on the finite integration variables*. Every Qζ term contains s, killed by δ³(s). Every Qψ term contains φ, killed by δ⁶(χ). Qy contains H, killed by δ_H^(norm). Derivatives of the χ delta add a neutral odd partner already in λ⁸, so vanish; Q on the charged auxiliary delta adds y already in y⁴; Q on the r factor adds an odd partner in ψ⁴. The r^-1 factor is locally integrable (d⁴w proportional to r dr); its first derivatives are integrable in four real w dimensions, and the top-form multiplicative zero still holds under that distributional derivative. The contact has no large-h boundary, and quartic decay controls large w. This is a legitimate finite-dimensional closed distribution, not a polynomial representative or an ordinary logarithm. In particular the hypotheses used to annihilate Q-exact terms with smooth primitives do not classify all possible distributions supported at the origin of the light complex.

## 4. Exact SWY radial test of the singular class

The following is a finite stress-test calculation using actual leading SWY bosonic mass and quartic, in a particular shifted Fourier auxiliary representation. It is **not** a derivation of that representation for the full exact string charge or density. The source F here is the linear mixed source (the J in D315), with physical source identification to be separately matched. Let W=w̄σw, |W|=r. Use the exact Hubbard–Stratonovich identity

    exp(−a r²+F·W)=(4πa)^(-3/2)∫_(R³) d³s exp[−s²/(4a)+(F+i s)·W].

The (4πa)^(-3/2) factor is of order q^-3 for q=√a. The charged auxiliary quartet in original H units has normalized density G_H, independent of g after constant rescaling. Conditional on the full leading chart admitting the paired auxiliary representation, top saturation in P_contact samples its bosonic density before any elimination at χ=s=H=0; the explicit exp(−a r²) in the contact reinstates the leading mixed quartic damping, guaranteeing finite integral after the s delta. Without that damping the contact at s=0 would leave an unbounded w integral. This shows precisely that an engineered singular ratio, not a putative ordinary marked mass insertion, is under test. The product is evaluated *before* any distributional pushforward to s, so no product δ·δ of independently singular pushforwards occurs.

Choose the neutral and top Berezin normalisations so that λ⁸ψ⁴y⁴ saturates to one, and temporarily set c=1. Compare with the ordinary leading uninserted SWY integral, where the λ,μ saturation gives r⁴ and ∫d⁶χ exp(−h r)=π³/r³. The d⁴w measure is 4π²r dr times the unit angular average. The 2n-source angular coefficient is r^(2n)/(2n+1)!, from sinh(|F|r)/(|F|r). The uninserted and contact coefficients of (F²)^n are then

    L_n=4π² π³ Γ(n+3/2) a^(−n−3/2) / [2(2n+1)!],
    P_n=4π² c g (4πa)^(-3/2) Γ(n+1/2) a^(−n−1/2) / [2(2n+1)!].

The charged Gaussian delta normalisation removes its factor, with any fixed chart constant absorbed in c. Both formulae have ordinary absolutely convergent radial integrals. Hence

    P_n/L_n = 2c q / [π^(3/2) (n+1/2)].

This is a relative half-order, not a constant rescaling of the leading coefficient sequence: at n=2 the ratio is 4c q/(5π^(3/2)), while at n=0 it is 4c q/π^(3/2). Even dividing by the corrected n=0 amplitude leaves a nonzero quartic half-order. For F=q u, the total uninserted coefficient has scale q^-3, the contact with the normalized HS factor has q^-2. Reality is maintained with a real common choice of top orientation and real c; the ordinary physical phase e^(2πiτ) multiplies both. This is a calculation in the explicitly specified finite regularised Fourier chart, not a physical correction normalised against the disconnected ghost quotient.

The hypothetical insertion contains delta functions and an engineered non-polynomial r dependence; it fails I4's regular vertex class and has no sourcing in SWY. Allowing such terms freely would trivialise the problem. Its value is narrower: even exact single-Q closure, neutral transverse phase, definite grade, delta auxiliary support, reality, and convergence do not by themselves prohibit fractional terms if singular support or a nonuniform pushed contact is admitted. The actual regularity/source proof must exclude these terms or show their compensating pieces. It does not suffice to cite large-h geometric cancellation, because this contact is wholly at χ=0.

## 5. Decision

The pinned D367 §4c first-order polynomial argument is compatible with the actual leading complex and its phase. For ordinary log h/log r insertions the explicit homotopy path and integrated Ward bounds close the same **conditional** result on the stated class. The proposed distributional example is outside that class and not evidenced in physical string theory. Therefore this is supportive of the corrected route, but identifies precisely why I2 (full exact physical charge/measure/contour) and I4 (regular source-labelled correction with no singular supported pieces or nonuniform mass thresholds) remain essential. No specialist validation, no physical half-order determination.

Reproduce algebraic/radial controls with python -B check_hostile_cohomology.py.
