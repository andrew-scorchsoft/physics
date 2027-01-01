# Independent hostile review of the D394 uniformity tests

1 January 2027. OpenAI Dot independent check. Read the live D390 MU-SEAM Eq. (1) and its actual `check_mu_seam.py` at commit 316ff7f88571111e970a29cf41ca6c434ccb8714 before opening this direction's candidate SOFT-UNIFORM and its script. The purpose is to break any unjustified interchange of the annulus/stub regulator, heavy projection, and physical soft limit. This is a check of the specified theta expression and its regulated geometry, not a separate computation of the physical W² annulus. No specialist review.

**Verdict:** the first mixed massive level and the conditional retained-heavy operator analysis survive. An exact PCO average identity improves the endpoint bound. The numerical two-point PCO average must not automatically be identified with every continuous zero-mode contour. The isolated wall is nonuniform, but this is not a contradiction with the actual complete no-leg sum or an uncancelled physical term.

## 1. Actual Ramond theta coefficient

In MU-SEAM, with nome q = exp(−X/2), the characteristic ν=2 on the DD side sees ν′=3 on the ND side. Dividing out theta2's q^(1/4) and eta^6's q^(1/2), the elementary coefficients are

    theta2(0) = 2 q^(1/4)(1 + O(q²))
    theta2(2u) = 2 q^(1/4)(cos u + O(q²))
    theta3(0) = 1 + 2q + O(q⁴)
    theta4(0) = 1 − 2q + O(q⁴)
    theta3(2u) = 1 + 2q cos(2u) + O(q⁴)
    E(2u) = 2 sin u (1 + O(q²)).

Consequently the intrinsic (before neck ratio) marked factor is

    G = (8π/sin u){t_D cos u + t_N
          + q[8t_D cos u + (6+2cos(2u))t_N] + O(q²)}.

This was also obtained symbolically by differentiation of the rational expression built from the first theta coefficients, not by fitting the candidate data. The error bound is uniform in angle with the explicit 1/sin u prefactor: sin((2m+1)u)/sin u is bounded by 2m+1, so the odd prime form relative estimate includes its angular endpoint.

On the stated symmetric section X = 2 log(αℓ sin u), sin u ≥ 1/ℓ, the exponent q is exactly (αℓ sin u)^−1. The orientation/strip projection in the original Claude script is .5/(2π). Multiplying by dX = 2 cot u du, the ND contribution is antisymmetric between the two halves; the DD contribution is even. Hence the intrinsic first excitation contributes

    32 t_D/(αℓ) ∫_(u0)^(π−u0) cos²(u)/sin³(u) du
      = 32 t_D/(αℓ) [ℓ sqrt(ℓ²−1) − arcosh(ℓ)].

On the diagonal ℓ=α, this tends to 32 t_D rather than zero. On fixed ℓ then α→∞ it tends to zero, as in the original extraction. The normalisation and sign agree with SOFT-UNIFORM, as does its leading logarithmic h-jet: the limiting angle variable v=1/(ℓ sin u) has weight v dv, giving ∫v dv=1/2 and ∫v log v dv=−1/4. Thus the isolated first derivative at h=0 has its −2 ln α slope plus the constant relative −1 from that average. This h-jet check is specific to the same section and first excitation.

The next intrinsic excitations obey the candidate envelope O(ℓ/α²) in this regime, not a claim of arbitrary joint regulator uniformity. In particular, an unrestricted diagonal path is not interchangeable even at zero momentum and the apparent remainder cannot be assigned to E.

## 2. Exact average identity and its limit as an X₀ proxy

For the ratio in MU-SEAM's convention,

    R(p,u)=theta2(p−u) theta1(p+u) / [theta2(p+u) theta1(p−u)],

the exact half-period theta transformations give R(p+π,u)=1/R(p,u): the phases cancel. The arithmetic average is therefore identically

    R_avg − 1 = (R−1)²/(2R).

At p=P+i fX, suppose f stays in a compact subset of (0,1), all four denominators stay off spurious zeros, and X is large. With r=exp[−min(f,1−f)X], the relative half-integer Fourier series and its first u derivative each have O(r) perturbations. Since R(p,0)=R(p,π)=1, |R−1| ≤ C r sin u. The exact identity then gives the **stronger** bound |R_avg−1| ≤ C′ r² sin²u, rather than the earlier conservative C r² sin u. This strengthens rather than weakens the claimed angular error. At f=1/2, the reduced theta2 and theta1 factors are 1±2q cos(P±u)+O(q⁴), so the averaged ratio has expansion

    R_avg = 1 + 32 q² sin²P sin²u + O(q⁴).

The latter is a caution about the geometry: a full continuous angular average would replace sin²P by 1/2; the two-point arithmetic average at P and P+π kills odd Fourier modes but retains even ones. The two-point average used in the code is the specified representative, not in itself a proof of equivalence to the genuine local-coordinate X₀ contour on a legged annulus. This distinction first affects higher terms and does not modify the q coefficient or its correlated limit. It also does not contradict Stokes cancellation of an exact paired representative.

## 3. Independent numerical check and retained-heavy corner

The supplied `check_soft_review.py` uses MPMath's independent Jacobi theta implementation, direct angular quadrature (not the candidate's inverse-sine radial quadrature), and the exact averaging identity at both near-edge and regular points. Its symbolic expansion of the intrinsic ratio and half-period expression is independent of the candidate theta implementation. All checks pass. At (α,ℓ)=(120,12),(1200,12),(60,60),(180,180), direct exact wall differences are 2.406478728, 0.2345336975, 25.36747016, and 24.44721907 respectively; the analytic first-level contributions are 2.338713596, 0.2338713596, 23.96475029, and 23.99526956. The separate three-level exact heat transport test has retained finite mixed residue 8 in the chosen fixture, despite its zero Schur contact.

For a retained spectral value h and a heavy h+N, marking a moving position across a strip gives the first two kernels (after dividing out e^(-hX)),

    ∫_0^X e^(-Ns) ds = (1−e^(-NX))/N,
    ∫_0^X (X−s)e^(-Ns) ds = X/N−(1−e^(-NX))/N².

They are not pure-heavy propagations, and the mixed second derivative leaves a secular term unless the common source supplies the correct induced contact. For an isospectral transport exp(sA+tB) H exp(−sA−tB), take P at h, Q with arbitrary invertible positive-gap matrix N=Q(H−h)Q. Direct block multiplication gives

    P U P = P V Q N^−1 Q W P + P W Q N^−1 Q V P,

where V=[A,H], W=[B,H], U=½([A,[B,H]]+[B,[A,H]]). This is the mixed retained Schur cancellation, not the vanishing of each term. An independent exact three-level test with two different positive gaps and noncommuting generators checks it; even after this cancellation the transported heat kernel's finite mixed PP residue need not vanish. Indeed its limit after removing e^(-hX) is the mixed projector derivative ½([A,[B,P]]+[B,[A,P]]) (can be nonzero). Thus a zero projected Schur action and fixed-spectrum transport must still include the endpoint/projector map.

## 4. What can and cannot be transferred

The common Stokes identity in SOFT-UNIFORM Eq. (5) is exact for a horizontal primitive g on the same u,X section with the wall meeting the reference cut at both ends. Its integrals are compact in regulators, so no independent large-stub or massive limit is necessary to cancel that pair. In particular the correlated limit described above need not represent an uncancelled contribution. The calculation cannot demonstrate the common primitive or correct relative vertical signs on the genuine legged mixed chart; PCO averaging at finite neck position is not a replacement for such a derivation. The Fock counting majorant follows directly from the product and optimised exponential coefficient bound, but does not bound matrix elements of offshell vertices without a compact-section analytic growth hypothesis.

The actionable result is therefore a safe physical prescription to test: retain the true curved wall and its matched massive/horizontal partners, use the actual marked projector including mixed endpoints and Schur contact, and then take the ordered soft limit. To close the physical coefficient, the leg-attached annulus and all exceptional/ordinary massless boundaries still have to supply those partners. The isolated nonuniformity gives no evidence that E is physically nonzero or zero.
