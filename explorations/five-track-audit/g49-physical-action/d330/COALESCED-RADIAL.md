# D330 independent direct Gaussian-integer check of the coalesced homogeneous RR core

31 December 2026. This is a Chern-character computation for a specified finite rectangular tachyon representative with trivial input connections, not an integration cycle or a physical NS tension calculation. The result corroborates the independent annulus/cylinder transgression in RR and blind reviews.

Let q(y)=y0 I−i Σ y_j σ_j, with y ordered (y0,y1,y2,y3). For fixed k≥1 take w a unit vector in C^k⊗C² and K its orthogonal complement; P=I−ww†. The retained coalesced block is T=u(I_k⊗q(y))|K : C^(2k-1)→C^(2k). This is the linear low block corresponding to equal centers and nonzero H with w=H†/||H||, not a general finite u full AMO chart. Write
    p_j = w†(I_k⊗σ_j)w, p²=Σp_j².
The Clifford convention is q†q=||y||²I, and q/||y|| has winding −1. The original graded connection d+iL, L off-diagonal T,T†, has curvature F=−L²+i dL. We compute (2πi)^−2 [Str exp(F)]_4 with trivial input connection.

## Direct radial Duhamel calculation

At y=(r,0,0,0), the massive and zero spectral projectors for L²/u² are Π1=diag(P,I_K) and Π0=diag(ww†,0), eigenvalues r² and 0 respectively. The left SU(2) symmetry taking q onto any point of its sphere leaves the density radial. Four one-form off-diagonal insertions are required. The sign from multiplying the four odd internal matrices past forms is (-1)^6=+1 and the factor i^4=1.

Define C_m as one quarter of the sum of signed exterior traces (over the 24 permutations of the four directions) with the four cyclic projectors, summed over the 16 binary projector choices for which m intervals are massive. The four-interval simplex expression follows from cyclicity of the *graded total-even* supertrace: the five-interval expansion has identical projector at its start and end, and splitting its interval produces its length. Averaging over the four cyclic positions replaces that length by 1/4. For 0<m<4 the resulting simplex measure is t^(m−1)(1−t)^(3−m)dt/((m−1)!(3−m)!), where t is total massive time. For m=4 it is e^(−u²r²)/6. m=0 is absent.

The direct trace identities are

    C0=C1=C2=0,
    C3=−12+8p²,
    C4=36−24k−12p².

For compositional verification, allowed constant unitary changes in instanton-index and spin spaces Schmidt-decompose w into at most two terms. For k=1 p²=1, C3=−4,C4=0 by direct 2×1 calculation. For k≥2 reduce w to (1,0,0,t)/sqrt(1+t²) on two sites (including the product-state limit), so p²=(1−t²)²/(1+t²)². The executable check certifies the k=2 formula exactly as follows. Clearing the denominator d=(1+t²) from each of the four projectors and four derivative matrices produces a numerator polynomial of degree at most 16. The script computes the Gaussian-integer trace sum and compares the two degree≤16 polynomials at each integer t=−8,...,8. Equality at 17 distinct points proves the identity. Arithmetic is exact int64 within a conservative bound: each scaled factor has norm ≤d, pair matrix multiplications use Gaussian-integer arithmetic, and d≤65 so even the sum of 384 dimension-8 traces is bounded by 3072·65⁸ < 2^63; individual intermediate sums are bounded by the product of operator norms (for each entry, Cauchy–Schwarz). Each additional full 2×2 ABS block adds C4=−24 and no C3, yielding the arbitrary-k identity. Numerical random/entangled spin fixtures at k=1 to 4 check the basis-independent interpretation.

Hence the **explicit radial density** in this homogeneous representative is

    ch2(y) = −u⁴/(4π²) [ (C4/6)e^(−τ)+(C3/2)∫₀¹ t²e^(−τ t) dt ] d⁴y,
    τ=u²r².

C3 and C4 are nonpositive in the stated dimensions. Thus this is nonnegative, integrable including tails of order r^-6 at fixed slope, and its integral is independent of u. Using the S³ area 2π² and ∫r³e^(−u²r² t)dr=1/(2u⁴ t²),

    ∫ ch2 = −1/4(C3/2+C4/6) = k−p²/2.

With u→∞ this homogeneous positive density converges weakly to (k−p²/2)δ0. It is not a fractional quantization of the physical D-instanton. The exterior rank-one Berry curvature of the *full* coalesced profile supplies p²/2, preserving charge k. At k=2 the product-spin H gives core 3/2 and the maximally entangled H gives core 2; the exterior curvature compensates the difference. At k=1 this recovers the half-core calculation. The split refers to a chosen off-shell finite superconnection representative and scaling regime, not a branching physical charge spectrum.

The calculation uses the Chern-character/graded heat-kernel identity familiar from superconnections (see the separately cited primary WZ literature in the RR and blind notes). It is an independently reproduced explicit formula, not a claim of priority for the indexed charge or general transgression.

## Reproduction

Run check_coalesced_rr.py. The script checks exact polynomial identities for k=2 via 17 integer samples of degree≤16, and compares the evaluated direct radial coefficient with the full expression at six spin states. The exact coefficient integrates to the same formula as the independent transgression. No physical source, fluctuation determinant, or contour matching has been proved by these checks.
