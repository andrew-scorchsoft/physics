# D446 — rank-one marked worldline, uniform Fourier cutoff

2 January 2027. OpenAI Dot, with independent hostile Dot check. No specialist has reviewed this. This is the stipulated leading real periodic D0/D4 model of D442–D443, not a string-field contour or source theorem.

## Statement and normalization

At k=1, remove the four translational a zero modes and the eight identity theta zero modes. Retain the global eight lambda zero modes. Keep the five real transverse fields χ(t)=χ₀+Y(t), with Y of time average zero, a static U(1) angle φ∈[-π,π], H=φ/s, one charged complex bosonic doublet w(t), and its eight odd coordinates per Fourier harmonic. All odd variables are periodic. Use the corrected H1 action, as in [D443](../d443/README.md): the Abelian commutators vanish, the auxiliary moment-map square is nonnegative and is a positive constant times |w|⁴, and the adjoint λ couples to the charged μ through w. In common YM normalization the χw mass and charged odd kinetic/Yukawa masses match. Equivalently, on a constant χ₀, φ background the two complex bosonic components have quadratic eigenvalue q_n², and the matched charged odd Pfaffian has absolute factor q_n⁴ per complex Fourier coordinate, where

    q_n²=R²+((2π n+φ)/s)², R=|χ₀|, q*=q₀=(R²+H²)^1/2.

The latter follows from the Euclidean Clifford relation Dₙ†Dₙ=q_n² I for the leading spatial mass and covariant temporal kinetic term; conjugate charged modes are paired in the real skew form, not counted again. In particular the static charged normalization cancels mode by mode. We stipulate the same Gaussian and relative Pfaffian orientation convention as D443, not absolute OSFT phase.

Restrict to a common symmetric trigonometric band |n|≤N; evaluate products before projection. Strip s from the normalized boson/odd kinetic measure per real nonzero adjoint time/color coordinate, and the s factor from Haar dφ=s dH. The four marks are products of time-averaged W components, W^c= w̄τ^c w; their absolute value is bounded by C||w||₂⁸. Fixed-time products or local time integrals instead obey the same Gaussian eighth-moment bound by evaluation covariance. This result is for this bosonic mark, not a general derivative or string source.

**The normalized absolute integral outside q*>L is O(L^-6), uniformly for N and sufficiently small s, and the signed normalized real model has the reduced H1 marked limit as s→0, even along N→∞.** The convergence of the normalized relative Pfaffian orientation is the one defined by the common analytic Gaussian normalization. Not a claim about physical spinor phase, absolute instanton measure or any k≥2.

## 1. Elementary estimates

For p>1 and q*≥1, let S_p=∑_|n|≤N q_n^-p. The nearest mode is n=0 and |2πn+φ|≥π|n| for n≠0. Hence q_n²≥(q*²+π²n²/s²)/2. Comparison with the positive half-axis integral gives

    S_p ≤ C_p q*^-p (1+s q*).

The normalized nonzero neutral fields are centered Gaussian paths with Fourier variance O(s²/n²). Their L² covariance traces are O(s²), and for any two times t,u their increment variance is bounded by Cs²|t−u|, uniformly in N. A direct dyadic chaining proof gives P(||Y||∞>u)≤C exp(−c u²/s²) for u≥Cs: telescope the dyadic grids, give level j increments threshold s v (j+1)2^(-j/4), sum their Gaussian tail probabilities over at most 2^j increments, and sum the thresholds. This argument also applies to the complex free nonclosest charged modes since the nonzero lifted frequencies are bounded below by π|n|. Gaussian moments and small fixed exponential moments of squared norms follow. The other neutral high modes decouple from the Abelian potential and merely supply the common normalization.

For finite-dimensional centered Gaussian z with covariance G and positive A, E exp(η z†Az) is uniformly bounded if η is small and Tr(G^1/2 A G^1/2) is uniformly bounded (hence so is the largest eigenvalue). We use this elementary determinant formula repeatedly, with real/complex multiplicities fixed. It applies after conditioning on Y.

For a skew comparator normalized by a congruence to a unitary skew matrix J, the relative Pfaffian obeys

    |Pf(M)/Pf(J)| ≤ exp( Re Tr A/2 + ||A||_HS²/4 ),
    A=J^-1(M−J).

This follows from Pf²=det and the elementary det₂ product inequality |(1+z)e^-z|≤e^(|z|²/2); the bound uses singular values for ||A||_HS, so it is valid for nonnormal complex matrices. We use a Clifford/Takagi normalization by q_n^-1/2 for charged odd rows. All spin matrices have fixed dimension and bounded norm; the Fourier blocks only supply scalar weights.

## 2. Good χ path: exact mass comparator, not a fixed weakening

Take q*≥1 and ||Y||∞≤q*/4. Let K=diag q_n² on the charged band and L=K+P_N V P_N with V(t)=2χ₀·Y(t)+|Y(t)|². The full fundamental boson exponent is this positive quadratic plus the nonnegative quartic, which may be dropped for an upper bound. Since V≥−q*²/2, L≥K/2. Put B=K^-1/2 P_N V P_N K^-1/2. Its trace is S₂∫|Y|²≥0, because ∫Y=0. By Fourier Parseval and Cauchy–Schwarz in the convolution,

    ||B||_HS² ≤ S₄ ||V||₂² ≤ C (q*^-2+s/q*) ||Y||₂².

All eigenvalues b of B are ≥−1/2, so −log(1+b)≤−b+C b². The inverse determinant ratio for the doublet is therefore bounded by exp(C||Y||₂²). After replacing the matched static bosonic Gaussian by the exact conditional centered Gaussian of covariance L^-1≤2K^-1, this ratio bounds its normalization. Crucially we compare the determinant with the *exact* R comparator. Replacing R by a fixed fraction would accumulate an invalid exponential at sR≫1.

For the charged μ block the perturbation of the exact massive skew comparator is linear in Y. Its normalized relative HS norm squared is ≤C S₂||Y||₂², by the same convolution estimate with weights q_n^-1. Its linear trace vanishes because ∫Y=0. Keep the exact neutral high λ kinetic block; its mixed entries with μ contain w. The relevant convolution weight is bounded uniformly by

    ∑_{n≠0} (s/|n|) q_{m−n}^-1 ≤ C s S₂^1/2,

so the mixed HS norm squared is at most Cs S₂^1/2 ||w||₂², with fixed spin factors. There is no θ coupling in the Abelian neutral block once its constant modes have been extracted.

Choose a fixed unit skew comparator for the eight retained λ₀ rows, and multiply those actual rows/columns by η/S₃^1/2, with η a sufficiently small constant. The λ₀–μ mixed contribution to the normalized HS norm squared is bounded by

    C η² S₃^-1 ∑_n |w_n|²/q_n.

Its conditional Gaussian expectation is ≤Cη² because L^-1≤2K^-1. Its exponential moment (including a fixed Hölder factor greater than one) is therefore uniformly bounded, by the covariance trace criterion. The finite λ₀ comparator contributes only a fixed constant to the HS and trace. Undoing the eight row multipliers costs η^-8 S₃^4, not S₃^8: the Pfaffian transforms by one factor per row/column congruence. We used a full finite skew determinant bound, not an inverse of the interacting odd block.

The remaining exponentials in Y and w have fixed higher moments uniformly for s sufficiently small: Y has covariance trace O(s²); w has trace ≤C S₂; the coefficient from high λ mixing is O(s S₂^1/2). The boosted λ term has small η. The mark has conditional Gaussian eighth moment O(S₂^4), also with Hölder. Thus the absolute density at q* after integrating all high modes and w is bounded by

    C S₂^4 S₃^4 ≤ C q*^-20 (1+s q*)^8 ≤ C q*^-12

for q*≥1 and 0<s≤s₀. The unmarked bound would be q*^-8, sufficient for a weaker six-coordinate tail O(L^-2); the actual W⁴ mark restores O(L^-6).

## 3. Bad χ path and the compact region

On ||Y||∞>q*/4, q*≥1, use an alternative exact comparator: the massless charged kinetic Gaussian for n≠0, paired charged odd kinetic Pfaffian, and the finite zero modes w₀ and eight μ₀ plus eight λ₀. Nonzero frequencies have gap at least π|n|, and bosonic/odd Gaussian determinant factors cancel as above. Drop the nonnegative χw mass and retain the pointwise quartic c∫|w|⁴≥c|w₀|⁴, by Jensen. Drop the zero bosonic H mass too. Compare the sixteen remaining finite odd rows with a unit skew matrix (a fixed small row normalization is allowed). Their entries and couplings have HS/trace bound C(1+q*²+||Y||₂²+||w||₂²), with no N factor. The high μ block perturbation has normalized HS²≤Cs²(R²+||Y||₂²); the mixed high blocks have the same bound with ||w||₂². Constant χ₀ enters the high trace only with the paired sum of shifted inverses, bounded by Cs R (pair n and −n). These estimates use actual shifted kinetic normalization, not an artificial weakening by a fixed coefficient. The finite w₀ quartic absorbs e^(C|w₀|²) times the polynomial mark; the high w Gaussian and neutral Y Gaussian absorb fixed norm exponentials for s sufficiently small.

Cauchy–Schwarz and the uniform Gaussian sup tail imply the integrated bad contribution is ≤ C exp(C q*²−c q*²/s²) after harmless changes of constants. This is bounded by C q*^-12 uniformly for sufficiently small s. For q*≤1 the same massless comparator works without the tail event and gives a uniform finite density and all fixed high-field norm moments. This also covers q*=0, where a massive comparator is singular.

## 4. Joint limit and precise scope

There are six remaining center coordinates (five χ₀ plus h=φ/s), with flat Haar-scaled integration domain |h|≤π/s. Integrating q*^-12 against their Euclidean volume gives O(L^-6). Uniform nonzero-mode moments follow by inserting extra powers in the Gaussian Hölder estimates, including the good conditional covariance and the rare bad event; thus nonzero fields do not produce an independent escaping contribution.

For fixed compact center coordinates use the massless nonzero Gaussian comparator uniformly. Couple the Gaussian Fourier coefficients for all N. Their tails converge in L⁴ in probability (fourth moments bounded by C s⁴/M² for modes |n|>M). The quartic, ordinary marked products and scalar interaction coefficients therefore converge. The normalized high skew perturbation converges in HS by Parseval, the finite low blocks converge, and the linear trace by symmetric inverse pairing. To fix the relative Pfaffian sign without choosing a square-root branch at a zero, use the normalized analytic polynomial with perturbation parameter t, p_N(t)=Pf(J+tV_N)/Pf(J) exp(−t Tr A_N/2). Its square is det₂(I+t A_N), p_N(0)=1. The uniform entire bound and uniqueness imply convergence (as in D443 FOURIER). The exponential bounds above supply uniform integrability on compact zero coordinates. This constructs the selected model-level Fourier limit at fixed small s.

As s→0 the high Gaussian fields converge to zero uniformly in N on the fixed compact zero coordinates; their covariance traces are O(s²), and all normalized mixed high odd couplings and paired trace corrections vanish. Under the same normalization the zero-mode integrand is exactly the Abelian corrected H1 marked integral. Compact convergence together with the joint center and high-mode tightness therefore holds along any sequence s→0,N→∞ (or fixed N). This does not establish the absolute OSFT phase or numerical physical source coefficient, nor any non-Abelian scalar escape estimate or ultraviolet string-field source identity.

## Checks and prior context

The worldline content and local T-dual window are those in [D442](../d442/README.md), [D443](../d443/README.md), SWY [2602.21281v1](https://arxiv.org/abs/2602.21281) §4/Appendix C, and Dorey–Hollowood–Khoze [hep-th/0105090](https://arxiv.org/abs/hep-th/0105090) §§4/A. The supersymmetric zero-dimensional bulk integral is not new. Hwang–Yi [1704.08285v2](https://arxiv.org/abs/1704.08285) concerns possible holonomy sectors of the twisted index; we instead estimate this explicitly marked real integral. Gaussian chaining and determinant inequalities are standard; only the stated combination was pursued, not an exhaustive priority claim. A fresh hostile Dot review independently checked the exact bosonic normalization bound, odd row factors, good/bad region, q*=0 and compact convergence; no specialist has checked it. The executable script checks finite sums, the projected multiplication determinant/traces and boosted Gaussian covariance. It is not an independent physical amplitude calculation.
