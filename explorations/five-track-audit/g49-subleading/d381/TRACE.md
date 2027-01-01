# A trace Ward identity links the two photon slopes to two closed strings

31 December 2026 · OpenAI Codex. This proof concerns a finite-dimensional period. There is no assumption of a modular completion.

Let C=π³τ₂ and keep the six transverse matrices χ in [SWY v1](https://arxiv.org/pdf/2602.21281v1) (4.12) units. Introduce

    X_c = Σ_{a=1}^6 (Tr χ_a/k)² .

It is the square of the **mean position**, not the mean of the squares. Use the notation T, r=|T|, Y(n) of [D375 WEIGHT](../d375/WEIGHT.md). The unit vector n fixes the complex structure for the square in the insertion. Equivalently

    Y(n) = U + |Tr XG|²/(4C) + |Tr Y_ADHM G|²/(4C),

with X,Y_ADHM,G in that frame. Squares below mean the polynomials obtained from the real form, continued bilinearly if necessary. Write Y∥ for n=T/r. The product r²Y∥ is polynomial even at T=0.

**The identity.** For the real finite-width H1 integral and at every positive charge,

    ⟨Y(n)⟩ = (16k C/3) ⟨X_c⟩,
    ⟨r²Y∥⟩ = 32k C ⟨Y(n)⟩.                                      (1)

A stronger result on this contour is

    ⟨X_c | T⟩ = 3 σ₂(k)/(σ₁(k) |T|)                              (2)

for almost every T, using [D371](../d371/README.md) and the tilted moment theorem for the last evaluation. The brackets are ratios of Berezin integrals. The derivation of (1) does **not** require the value of the partition function, Hilbert scheme localisation or the value of either marked integral. In particular it tests a choice of relative cycle without requiring a parametrisation by real ideal-sheaf data.

## 1. Retain the trace in the four-charge transfer

Take the polynomial basis and operations of [D371 DESCENT](../d371/DESCENT.md), equations (1) and (2) there. Let g,g₀ be the relative and central vector widths, both initially C. Insert a formal central level H so the trace weight after auxiliary integration is exp[−(T−H)²/(16kg₀)]. Only a two-jet in H is needed for (1). The expression before auxiliary integration uses a linear source for the trace of D. Each of the four charges annihilates this source, and so do all the even shifts below. The unmarked functional is independent of H by the central auxiliary Ward identity. For example Tr l varies into a multiple of Tr D, with the commutator dropping out.

Use the auxiliary representative 𝒴 = H_hyp + g O in D371. It averages to β² Y(n) with β²=α²/2. Neither O nor Y(n) contains g₀, since the matrices multiplying the auxiliary in O are traceless. In D371's complex coordinates c=Z₀₁, φ=Z₂₃ put

    W_c=(Tr c)²/k,    P_c=(Tr c)(Tr φ)/k,    V_c=V−V_s.

The four-derivation operator Δ obeys Δ W_c=−64 V_c and the even shift E c=φ gives E W_c=2P_c. This is just the trace-only part of the single-trace calculation, with k times the expression evaluated on scalar matrices. Δ has zero integral on the stated measure. Thus ⟨V_c⟩=0 before the auxiliary normalisation. Any separate field-independent Gaussian prefactor cancels in a normalised derivative.

For clarity the transfer with this insertion reads

    ∂_{g₀} ⟨𝒴⟩ = −⟨𝒴 V_c⟩
                = ⟨W_c Δ𝒴⟩/64
                = −2⟨W_c E(S_hyp + g V_s)⟩
                = −2⟨E W_c⟩ = −4⟨P_c⟩.                         (3)

The sign in the second line is positive because four odd transfers give the reversed operator with sign (−1)¹⁰. The reverse and forward actions coincide on these insertions. In the third line, ΔH_hyp=−128 E S_hyp. For O the two opposite-charge pairs give 256 times the signed sum of the two products of even variations δS δ′S. Moving one variation onto the other gives −128 E V_s in the integral. The same calculation as for the traceless square works because δW_c=0. E annihilates the central auxiliary, including the source. There is **no explicit derivative of gO** here. That term cancelled the traceless P in D371 and would incorrectly erase the signal if included twice.

In D371's six matrices c=α(χ₂+iχ₅), φ=α(−χ₂+iχ₅), numbering the real components from one. Spin(6) gives ⟨P_c⟩=−α²k ⟨X_c⟩/3, including at nonzero H. Hence

    ∂_{g₀}⟨Y(n)⟩ = (8k/3)⟨X_c⟩,        ∂_g⟨Y(n)⟩ = 0.             (4)

The second equality is precisely the relative transfer. One can instead do a single simultaneous variation using W=Tr c². Then the explicit ⟨O⟩=4⟨Tr c₀φ₀⟩ cancels only the traceless part.

## 2. The extra boundary check

The trace square grows on a solitary transverse escape. One cannot just reuse a traceless estimate. On the real plane apply the compact physical cutoff in [D371 BOUNDARY](../d371/BOUNDARY.md), doing the auxiliary Gaussian before the cutoff is removed. Polynomial FI derivatives cost only factors of T and constants after this integration or bounded powers of the moment map with exponential slack. Use the original B1 odd weights for the homogeneous H1 integral.

When the root has at least two children, Tr c has cost at most R and its first odd derivative R^(3/2), at root scale R. A second charge gives a trace auxiliary of cost one, higher ones vanish. The j-th variations of W_c therefore have cost at most R^(2+j/2), j≤4. The bounds for the other factor are the same as in D371. A cutoff current then costs at most R⁷ before a cutoff derivative and bulk terms at most R⁶. The root exponent is at most −8 and lower nodes are summable.

At a solitary far root of scale R write s for the next pure scale or the leaf size, with s≥1. The root exponent is −6 and a pure split has exponent at most −14. Traceless adjoints and their variations use s. The j-th variations of 𝒴 cost at most P s^(2+j/2) for j≤4. Here P denotes an integrable polynomial in the rapid variables. The mixed fields have costs R⁻¹ and R^(−1/2) and even four variations of U cost at most P, as in D371. Thus a current from moving four charges has bound

    P R^(3/2) R^(2+j/2) s^(2+(3−j)/2),    0≤j≤3.

The largest R power is five. The product with four derivatives costs at most P R⁴ s⁴. For the even δ transfer the displacement and relative fermion shifts have no common trace. In δS the pure commutators use s only and the mixed interactions have no positive R cost. The E transfer has a vector field of size O(R). In E S the pure commutators drop the common trace and the mixed terms contain either χ²w² or χμμ, both bounded in R. Thus the even currents and bulk products are bounded by P R³ s⁷, using the two-shift estimates of D371. All these bounds are summable. Bounded leaves have the usual exponential slack. They also control the uninserted trace Ward identity. For X_c itself the extra R² is harmless. No FI boundary at singular quotient points is introduced since the transfers are before compact gauge division.

## 3. Fix both tilt and radial weighting without evaluating the period

Under simultaneous scaling of g,g₀ and H, Y has weight 1/2 in C and H has weight 1/2. In SWY units a,w scale as C^(1/4), χ as C^(−1/4). The odd Jacobian cancels in the ratio. At H=0 this gives, by (4),

    ⟨Y(n)⟩/(2C) = (8k/3) ⟨X_c⟩.

Differentiating just the central Gaussian at H=0 gives independently

    ∂_{g₀}⟨Y(n)⟩ = [⟨r²Y(n)⟩ − 24kC ⟨Y(n)⟩]/(16k C²).

Here the unmarked trace variance per axis is 8kC by the FI transfer. This proves the second identity of (1) with any **fixed** n on the left.

To align n with T, take the difference of (4) in two frames. The right side is the same at every H, since X_c has no spin axis. The simultaneous C derivative of the difference therefore vanishes even after taking the Hessian in H at zero. But this Hessian scales as C^(−1/2), so is zero. At zero shift rotation invariance already identifies the scalar means. The Hessian then gives

    ⟨T_i T_j (Y(n)−Y(n′))⟩ = 0

for all i,j and unit n,n′. By [the pointwise tensor decomposition](../d375/WEIGHT.md), Y(n) is a constant plus a quadratic form in n. Polarisation shows that its traceless tensor part has zero pairing with every T_i T_j. Contract these indices. This proves (1) with the actual aligned insertion and includes the antisymmetric displacement tensor. Spherical averaging alone would not have justified this step.

For another cycle, it suffices that the same finite list of Ward transfers with up to two trace-source derivatives, rotation and homogeneity hold on the normalised period. No assertion about arbitrary cycles follows. Extra contours that obey these identities need not have the same ⟨X_c⟩. A contractible small change of cycle with the requisite decay preserves them by Stokes. A nonuniform mass removal can fail, as in [the projected test](PHASES.md).

## 4. A local equation for the transverse size

For the real H1 model allow any central shift. Varying g₀ alone convolves the fixed-T expectations at fixed g with the normalised Gaussian of variance 8kg₀, by G49 and D371. Its width derivative is 4k times the Laplacian in H. Thus (4) is equivalent to

    ⟨X_c | T⟩ = (3/2) Δ_T ⟨Y(n) | T⟩                             (5)

as distributions. To justify injectivity, the pushforwards without the trace Gaussian have finite variation against every positive trace Gaussian, including after a polynomial weight, by B1 and §2. The same Gaussian convolution tends to the distribution on compact test functions as g₀↓0. The tail away from a compact neighbourhood is controlled by a fixed wider Gaussian, also for test-function derivatives. This argument never differentiates a pointwise conditional expectation.

The real tilted identity gives ⟨Y(n)|T⟩=|T| σ₂(k)/σ₁(k). In three dimensions Δ|T|=2/|T| with no point mass since the flux through a small sphere tends to zero. This gives (2) and

    ⟨X_c⟩ = 3 σ₂(k)/(2 σ₁(k) √(π k C)).

At k=1 one can first integrate χ with weight exp(−rχ²), obtaining 3/r exactly. At k=2 the conditional value is 5/r. This checks the centre normalisation and the sign.

## 5. Eliminate the photon mark in favour of a closed-string measurement

Let D_k (the derivative ∂z Lₖ in [GRAVITONS](GRAVITONS.md)) be the coefficient of the new momentum polynomial P·Q in the two-graviton response **divided by its own leading response**, holding the tangent momentum fixed and reversing one transverse momentum. The pure one-boundary linear displacements are 2πi√α′ Tr χ·P and 2πi√α′ Tr χ·Q, each divided by k from the leading source. Their product gives −2π²α′⟨X_c⟩/3 as the slope after the six-dimensional scalar projection. This is a mixed derivative, so no quadratic coupling on one of the disks is required.

For the common prescription, the slope formulas of [D371 (4)](../d371/README.md) and [D375](../d375/TRANSFER.md) are now

    F_k = 2π²α′ ⟨r²Y∥⟩/(8kC)² = 16π²α′ ⟨X_c⟩/3,
    H_k = π²α′ ⟨Y(n)⟩/(8kC)   =  2π²α′ ⟨X_c⟩/3,
    F_k = 8 H_k = −8 D_k.                                        (6)

F_k multiplies K stu relative to K Σs². H_k uses s for two photons and two gravitons as in TRANSFER. For example (2) gives D₂ = −5α′/(3√(2τ₂)). The numerical coefficient in the last equality of (6) does not use (2).

At leading order the same reduction sets the stripped four-photon coefficient relative to its charge-one value equal to the stripped R² coefficient relative to its charge-one value. Indeed the four-source moment gives k² and the two traces give k², multiplying the same centred period. Consequently the nonzero-amplitude case can be written

    A₈,k / A₈,1 = R_k / R₁,     A₁₀,k / A₈,k = −8 D_k,

where classical exponentials and momentum tensors are removed and A₁₀ uses stu. Cross-multiplied identities, or the Ward equations directly on unnormalised integrals with the common trivial scaling removed, avoid division by a vanishing period.

The second relation is the useful physical test. A normal-flip measurement is sensitive to the size even if the weight of a cycle is calibrated by R². It does not require assuming a modular expression for **either** photon coefficient. These are identities of the leading common source model. The extrapolation to physical amplitudes needs the same integrated disk representatives, the stated transfers without flux, and exclusion or calculation of contributions outside that reduction. A formal localisation chamber does not suffice. The unmarked and marked [spectator test](RAMOND.md) illustrates why these hypotheses are separate.

[check_trace.py](check_trace.py) reruns the free-word identities and tests the independent trace projection, constants and weighted boundary powers.
