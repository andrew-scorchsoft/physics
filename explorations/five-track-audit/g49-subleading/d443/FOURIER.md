# Uniform bounded-light Fourier-band control

D443. **A separate conditional bounded-light result in the stipulated leading periodic quantum mechanics.** It does not make the unbounded scalar estimates of the main note uniform in the Fourier cutoff. No specialist validation.

## 1. Exact commuting quadratic determinants and Haar factor

At a static commuting adjoint background, let r be the nine-dimensional scalar gap of a root pair, δ the shortest holonomy angle, and ω_n=2πn+δ. The corresponding transverse mass squared is (ω_n/s)²+r². In static-diagonal gauge eight complex scalar directions are transverse to the scalar difference and one complex longitudinal scalar has only frequency mass. The 16 real fermions per real color generator yield the root-pair Clifford determinant that cancels the eight complex transverse determinants. The root-pair net is proportional to ω_n^-2, independent of r, just as at r=0. Counting nine *scalar-gap massive* directions would instead produce a spurious r-dependent ratio. The fundamental paired Gaussian cancels in a static diagonal supersymmetric background when its masses match. This quadratic calculation does not bound the full interacting density or the longitudinal trace-row couplings; ULTRA-TAIL gives the latter obstruction.

[Makeenko, hep-th/9903030](https://arxiv.org/pdf/hep-th/9903030), §3 (12–16), explicitly discusses cancellation of the one-loop determinants when fermions are periodic rather than thermal. [Hwang–Yi 1704.08285v2](https://arxiv.org/html/1704.08285v2), §§1–2 and §6, distinguishes missing holonomy saddles in dimensional reduction. Their ADHM result concerns a twisted partition function. No priority claim for these determinants.

For a symmetric band around the nearest integer, the common normalized nonclosest factor for the root pair is

    ∏_(n=1)^N (1−δ²/(4π²n²))^-2 → [(δ/2)/sin(δ/2)]².

Uniform convergence for |δ|≤π follows from the Euler sine product and a summable O(n^-2) logarithmic tail. The product of this factor, the closest heavy factor (s/δ)^2, and Haar factor 4sin²(δ/2) tends to s² (continuous at δ=0 for the heavy-factor expression, not an assertion of integrating a massless Gaussian). When the closest mode is retained rather than Gaussian-integrated, only the nonclosest ratio is used and the ordinary small-angle Vandermonde remains. If starting with a symmetric band around the original Fourier label and reindexing to the nearest integer n₀=±1, its unmatched high endpoints give a bounded ratio tending to 1. The chosen largest-gap model of the main note instead defines a common full band in the selected lift from the outset.

## 2. Uniform interacting bounded-light majorant

For this section retain the closest resonant bosonic and odd modes as a finite block F (including all closest odd modes even if their bosonic partners have nonzero angular gap), and impose a fixed bound on the remaining light scalar and fundamental coordinates. All nonclosest boson modes are integrated against normalized free Gaussian kinetic measures, since the full leading quartic is nonnegative. All nonclosest odd modes form H. Follow the D442 angular hierarchy and free trace generators.

Normalize nonclosest odd coordinates and far closest odd coordinates by (s/|ω|)^(1/2) (or their gap analog). This leaves the nonclosest kinetic H block a unit-modulus skew operator. Normalize finite closest row block F by a small fixed η>0 as well. For each of eight selected trace rows in an unanchored angular cluster at merge gap d_e, additionally boost the row by (d_e/s)^(3/2). The resulting Berezin factor on undoing this boost is (s/d_e)^12 per cluster edge, exactly D442's suppression.

A trace cannot couple to another selected trace in the leading Yukawa, and any allowed trace coupling uses a bosonic and an odd mode with gaps ≥d_e. In the normalized row its ℓ² norm is bounded by a constant times

    η (d_e/s) ||x_gap≥d_e||_{L²} = η ||Y_e||_{L²},

where Y_e=(d_e/s)x_gap≥d_e. This follows by the kinetic weight on the other row and Parseval, also for the finite closest heavy sector. No trace coupling to a retained light matter field is present by its color/holonomy support. All other F-H and F-F terms are bounded by the same norms, bounded light coordinates, and factors of η. The finite F comparator is any fixed unit skew symplectic matrix, and the H comparator is normalized nonclosest kinetic. The dimension of F is fixed at fixed rank: all closest odd variables retained, with exactly the universal θ_CM removed, leaves even dimension.

Write M'=K₀+V for the resulting antisymmetric matrix and A=K₀^-1 V. On the H-H block, Parseval and Cauchy–Schwarz give

    ||A_HH||_HS² ≤ C s² ||X||_{L²}²,

because for each Fourier difference p, the sum of 1/(|ω_{a,n}||ω_{b,n-p}|) over nonclosest modes is bounded uniformly by the geometric mean of the two inverse-square sums. The latter are finite uniformly in holonomy and the finite band. The leading interactions are multiplication by scalar/fundamental fields, linear in the odd quadratic coefficient. F-H, H-F and F-F contributions give at most C η² (1+||X||²+∑||Y_e||²) plus a fixed-dimensional constant. The trace of A_HH is bounded by Cs||X₀||: the only diagonal Fourier contribution uses the zero mode of a multiplication operator, and paired inverse-frequency sums are uniformly bounded. In a symmetric band shifted around the nearest mode the paired inverse denominator is O(n^-2); the finite number of mismatched endpoints in a different band has a uniformly bounded (eventually vanishing) effect. The F trace is finite and similarly controlled. The skew matrices and real/conjugate Fourier mode conventions are the same throughout the normalized leading model.

Using det₂(I+A)=det(I+A)exp(−Tr A), the finite-dimensional inequality

    |Pf(M')/Pf(K₀)| ≤ exp( ||A||_HS²/4 + Re Tr A/2 )

follows from the elementary regularized determinant product bound |det₂(I+A)|≤exp(||A||_HS²/2). No inverse of an interacting or vanishing heavy Pfaffian is required; only the kinetic comparator is inverted. At fixed rank the normalized Gaussian covariance traces and norms of all X heavy coordinates and Y_e are uniformly bounded: each variance in Y_e is d_e²/ω²≤1 and the remaining tower has a finite inverse-square sum. The finite number of edges means their joint Gaussian squared norm has a uniformly bounded exponential moment at a sufficiently small coefficient. Choose η small and then s small. The determinant upper bound is integrable uniformly in band. The bosonic mark W^4 is polynomial (a product of four time-integrated bilinears bounded by a fixed power of the L² norm), and is absorbed by a slightly larger exponential coefficient within its range. The finite η Jacobian is a constant, and the trace boost gives the edge product ∏(s/d_e)^12. Hence D442's **bounded-light** angular tail O(L^-11) has a cutoff-uniform version in this model.

The leading model and all assumptions about the actual no-λ mark, unlifted dotted trace rows and nonnegative even action are essential. An equivariant twist, thermal fermions or another insertion need not satisfy these estimates.

## 3. Relative normalized limiting odd factor

In the stipulated normalized Gaussian model, the heavy bosonic Fourier paths can be coupled for all N. Their Gaussian tails give almost-sure L² and L⁴ convergence; for example the expected fourth norm of the tail is O(N^-2), allowing a summable Markov bound on subsequences or directly the fixed-threshold sequence. The weighted H-H matrix converges in Hilbert–Schmidt norm, the paired linear trace converges, and the finite rows converge. The relative normalized Pfaffian orientation can be tracked by its regularized analytic function

    p_N(t) = Pf(K₀+tV_N)/Pf(K₀) × exp(−t Tr A_N/2),
    p_N(t)² = det₂(I+t A_N),   p_N(0)=1.

Uniform entire bounds and uniqueness of this analytic square root (fixed value at zero, across zeros by analyticity) give convergence of the relative regularized Pfaffian, without replacing it by a positive determinant. This fixes a relative orientation in the stipulated model only; no physical absolute Euclidean Wick or mixed string fermion phase follows. Diagonal large-gauge winding relabelings alone shift Fourier labels with vanishing endpoint error in the paired trace and Euler products; that observation is not a proof for arbitrary time-dependent gauge transformations or a gauge-covariant regulator of the full string theory.

In D442's overlap window N can grow slowly with decreasing g_B while retained Fourier frequencies remain below the string scale. For instance p∈(0,1/4), β/√α'≈g_B^-p, and N≈g_B^-p/2 has N√α'/β→0. This is a permissible leading-QM bounded-light estimate, not uniform control of corrections from arbitrarily many omitted massive string fields.

A fresh Dot auditor checked the Euler ratio, paired inverse sums including shifted endpoints, the regularized determinant estimate, finite-block normalization and the relative Pfaffian orientation. Numerical checks of the sine product and inverse sums were repeated by two agents. The crucial unresolved issue is combining unbounded scalar and relative angular valleys **uniformly in N** and physical source/compactification transport. The rank-two uniform-in-s result in the main note has a fixed band; these two results cannot simply be interchanged.
