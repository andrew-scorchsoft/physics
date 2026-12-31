# D358 — Independent normalisation of the four-photon compactified-M5 bubble

31 December 2026. Native OpenAI Dot independent reader; no specialist validation. I derived this from the primary Wen–Zhang and SWY equations and a separate explicit DBI contact evaluation before opening any D358 result reports. This is a **formal one-loop leading worldvolume EFT** calculation. It reproduces the physical leading SWY result numerically and algebraically at unit charge, but does NOT establish the next coefficient of the full theory or its higher-charge measure.

## Source and power counting

[Heydeman, Schwarz and Wen 1710.02170v3](https://arxiv.org/pdf/1710.02170v3) §2–3: the single probe M5 carries a self-interacting abelian (2,0) tensor multiplet, with the self-dual three-form H=dB, and dimensionally reducing its leading theory gives the supersymmetric D3 DBI theory. The paper's massless amplitudes are generally up to normalisation and simple dimensional reduction omits KK modes. Here, instead, compactify on T² and retain those momentum modes at one loop within the local leading EFT. Canonical Fourier coefficients have area factor A^−1/2 per field, hence a leading quartic vertex carries 1/(T5 A) = 1/T3, with T3 the canonically matched wrapped tension. This assumes a flat torus, external momentum entirely along the four noncompact brane directions, no other modes or higher derivative matching.

[Wen–Zhang 2004.02735v2](https://arxiv.org/pdf/2004.02735v2) §4.1 eqs. (65)–(68), §4.2 eqs. (77)–(80) explicitly use six-dimensional forward/cut momenta with components ℓ and µ, and four-dimensional external momenta. The supersymmetric sewing of two leading M5 four-point vertices gives the tree photon spinor tensor multiplied by s² times a two-propagator scalar bubble, plus the t/u pairings; the numerator does not depend on the two extra momentum components. Thus, in the compactified model, fixing µ to each KK mass and summing over the integer lattice is consistent with that sewn integrand. There are three unordered external pair partitions, not six ordered channels. A leading six-point contact contracted into a tadpole can give only four powers of external momentum, since each of its four external fields in the leading action has one derivative; the tadpole propagator carries no external momentum. It cannot yield this p⁸ term without additional derivative vertices. This statement is about the leading worldvolume action only.

Their displayed amplitudes omit an overall physical coupling and symmetry factor. Do not infer the absolute coefficient by treating Eq. (65) as a physical normalisation. The ordered internal on-shell complete state sum of two four-point vertices counts both assignments to two bubble propagators. In an Abelian real multiplet the unordered two-particle completeness relation has 1/2! with the full charge and species sum. The oriented charges (m,n) and (−m,−n) are both included in the torus sum. They form a charged complex pair for a nonzero charge, so there is no extra factor when proceeding either with full lattice ×1/2, or one representative of each ± pair ×1. If either charged half-lattice and 1/2 or full lattice and no 1/2 are used, the result errs by a factor 2.

As a **separate primary literature check on the 1/2**, [Elvang, Hadjiantonis, Jones and Paranjape, 2006.08928](https://arxiv.org/pdf/2006.08928), (5.11)–(5.12) explicitly compute the physically normalised four-photon maximally supersymmetric DBI integrand as 1/2 [12]²⟨34⟩² [s² I₂(s)+t² I₂(t)+u² I₂(u)] in their tree-coupling-unity convention, verified independently via unitarity in (5.14) and appendix C.4. In the ++-- s-channel the coefficient 1/2 follows already from the identical-photon pair in the massless cut; supersymmetric sewing then applies to all the channels. Shmakova [hep-th/9906239v2](https://arxiv.org/pdf/hep-th/9906239v2), (39),(52),(70),(73), has a stated 1/2 in (70) relative to the stripped unit-alpha tree amplitude (so the ordered cut is the product of two 1/2-normalised trees); its printed loop (73) superficially has no additional identical-state factor in that convention. The more recent explicitly normalised (5.11) and unordered state count remove the ambiguity: use the 1/2 of the product of two physically normalised tree vertices, not a literal comparison of stripped expressions in different conventions.

## Canonical external-state normalisation

Let S=[12]²⟨34⟩² for the helicity configuration ++--, canonical massless polarisations (√2 spinor convention). With mixed-index F_i=k_i ∧ e_i, t8 contraction is 8 times the three inequivalent single traces minus 2 times the three pairwise double traces. For two plus and two minus, only tr(F1 F2) tr(F3 F4) survives among double traces. Each single trace is a quarter of that product since the two chiral Lorentz algebra factors act on separate two-component spinor factors of the four-vector. Therefore

    t8 F1 F2 F3 F4 = 4 tr(F1 F2)tr(F3 F4) = 4 S,
    K_SWY = t8(e1 k1)...(e4 k4) = (t8 F1 F2 F3 F4)/16 = S/4.

The trace normalisation is checked independently in `check_blind.py` with concrete rational null spinors, complex four-vectors and exact matrices; sign conventions cancel in the product. The same script contracts all 24 terms of the determinant expansion of canonical DBI

    L4 = (1/(8 T3)) [tr F^4 - (tr F²)^2/4],

and obtains the canonically normalised four-photon tree amplitude S/(2 T3) with unit external normalisation. In the asymptotically normalised SWY coordinate convention the D3 tension is T3=1/((2π)^3 gB α′²)=Mpl⁴/(2π)^3, since Mpl⁴=τ₂/α′²; equivalently this follows directly from [SWY 2602.21281v1](https://arxiv.org/html/2602.21281v1) Eq. (5.3), whose leading term is exactly 16π³ Mpl^−4 K. Thus independently

    A0 = λ S,   λ=1/(2 T3)=4π³ Mpl^−4.

This matches SWY's F⁴ amplitude in its external convention. In the restricted compactified M5 model the four-point p⁸ one-loop coefficient from the two leading vertices is λ²/2 S times the three scalar bubbles weighted by Mandelstam invariants squared. Here the dimensionful Mandelstam variables are used.

## Lattice and Fourier piece

For torus area v, shape τ=x+iy, scalar KK mass M²=4π² |m−τn|²/(v y). The analytic local p⁸ coefficient from a nonzero KK mass is given by the zero-momentum bubble

    B(M,0) = (16π²)^−1 [UV − log(M²/μ²)],

or before subtraction `(16π²)^−1 ∫(dT/T) exp(−T M²/2)` (a factor two change in Schwinger parameter does not alter the log's nonzero Fourier coefficients). The massless zero-mode bubble is a nonlocal logarithm and shape-independent, not included in this local coefficient. This is exactly the scalar neutral R² lattice kernel of [Compagnin et al. 2612.27028v1](https://arxiv.org/html/2612.27028v1) §3.2.1 but here obtained from a different worldvolume external tensor numerator.

Poisson transform m (all integers), obtaining

    Σ_m exp(−2π²T(m−nx)^2/(v y))
    = √(v y/(2πT)) Σ_d exp(−v y d²/(2T)+2πi ndx).

The untransformed n term multiplies this by exp(−2π²T y n²/v). At charge k>0 only divisors nd=k occur: both n,d>0 or both <0. With w=2πT/v, the weight after integrating T is

    √y ∫₀∞ dw w^(−3/2) exp(−πy n²w−πy d²/w)
    = |d|^−1 exp(−2πy|nd|).

Summing sign orientations gives the exact positive charge coefficient 2 σ_−1(k) e^(−2πky) e^(2πikx), where σ_−1(k)=Σ_{d|k} 1/d. No local zero-winding subtraction affects this coefficient inside the Gaussian KK model. Independently, the direct product formula for eta gives −log(y|η(τ)|⁴) with exactly the same coefficient. The script checks both direct numerical Fourier projection of the log-product and numerical quadrature of each divisor weight. It follows that

    B_k = σ_−1(k) e^(2πikτ)/(8π²).

Putting together the two canonically normalised vertices, unordered-pair cut factor and K conversion,

    A_{k, bubble}^{p⁸} = (λ²/2)(4K) [B_k(s²+t²+u²)]
                       = 4π⁴ Mpl^−8 e^(2πikτ) σ_−1(k) K(s²+t²+u²).

Since Mpl²=τ2^(1/2)/α′ this is exactly SWY's unit-charge (3.16) and the conditional corrected all-k divisor coefficient, in their kinematic conventions. In this **formal leading EFT model** the Fourier coefficient has no relative √gB or gB powers at all. This is the only defensible statement about the first subleading term from this calculation.

## Does it solve D356/D357? No.

1. The 2020 probe M5 tree/loop constructions use the leading low-energy vertices only. The zero of a candidate correction in a leading model says nothing about the missing full massive-string completion or new six-dimensional interactions/counterterms. The 2006.08928 paper explicitly admits the p⁸ supersymmetric local counterterm (5.15)–(5.19), restricting its tensor but not its finite physical coefficient.
2. A fixed local six-dimensional counterterm in a generally covariant M5 theory at fixed torus area, canonically normalised neutral external zero-mode field strengths has no torus shear dependence beyond its helicity phases (the neutral product cancels phases). Thus a nonzero x Fourier coefficient of the compactified **leading** model is independent of that elementary local counterterm. This is not a ban on physical shape-dependent matching, winding contributions, or additional diagrams containing a higher derivative vertex.
3. Crucially, the resummed nonzero-charge integral has its exponential saddle T/v=|d/n|/(2π). For charge one T∼v. In the IIB limit the torus shrinks in 11D Planck units: gA=gB/ρ, R11=gA l_s, R_A=l_s/ρ and lP³=gA l_s³ give v/lP²=(2π)² gB^(1/3)ρ^(−4/3)→0. Fixed-τ proper-time support for this Fourier term therefore runs below a nominal Planck-scale Wilsonian cutoff; the formal exact Gaussian lattice result extrapolates a low-energy theory into the UV. The agreement of its protected R² lattice coefficient is an encouraging cross-check, but does not confer protection on the p⁸ D-term. In particular local shape-independence of a pure 6D polynomial counterterm is not a proof of absence of missing nonlocal matching.
4. Beyond leading EFT one can insert higher derivatives on internal legs without raising the dimensional external order; heavy KK momentum can compensate the extra powers. Shrinking v increases the KK masses rather than controlling these terms. The known non-renormalisation of R² is unavailable for this four-open D4F4 amplitude (SWY §5, independent mixed-axion-dilaton D-term). One cannot assign half-order zero or a controlled remainder from this match alone.

**Next decisive test:** a UV-complete source-labelled wrapped-M5 four-tensor worldvolume observable or a justified non-renormalisation/duality statement for its fixed nonzero-winding *matching* through relative √gB, not another leading tree reduction. All checks are AI only.
