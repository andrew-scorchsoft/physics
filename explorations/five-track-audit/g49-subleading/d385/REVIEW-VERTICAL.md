# D385 hostile second wave — actual W Szegő primitive and co-moving X₀ term

31 December 2026. Independent review of VERTICAL-DILATON, in particular its equations (2)–(10). **Pass after correction of a removable apparent pole in the first draft.** Both the nonzero local W term and its co-moving cancellation in the specified ordinary compact component survive. No complete physical amplitude or absolute ghost-dilaton source normalization is inferred.

## 1. Conditional propagator and the neutral-pair point split

Take a regular even spin structure so the commuting βγ kinetic operator is invertible. Its chiral propagator in the note's convention is G(z,w)=−Sν(z−w). Adding the Fourier sources enforcing δβ(a)δγ(v) to the Gaussian and completing the bilinear square gives the conditioned covariance

    K(z,w)=G(z,w)−G(z,v)G(a,w)/G(a,v).

There is a separate determinant prefactor: Bν=−1/(θν(0)G(a,v))=1/(θν(0)Sν(a−v)) in the note's convention. In particular this is not the product of unconditioned ηξ and independent bosonized-φ correlators. The constraints give K(a,w)=K(z,v)=0. From β(z) e^φ(a)~(z−a)∂ξ(a), the required first derivative is ∂z K(a,w). With S=Sν and R_w=S(a−w)/S(a−v),

    Bν ∂z K(a,w)=−R′_w(a)/θν(0),  N(p)=S(p−v) R_p(a).

The normal current sign j=:βγ:=∂φ is consistent with β(z)γ(p)=−1/(z−p)+∂φ(p)+…: the −1/(z−p)^2 ηξ contraction multiplies (z−p)(1−(z−p)∂φ+…).

An independent rank-two point-splitting proof of the crucial extra Wick contraction is particularly simple. Insert the additional neutral constraint pair δβ(p+ε)δγ(p). The determinant quotient normalized to the leading pair OPE is

    1/[−ε K(p+ε,p)] = 1+ε N(p)+O(ε²),

because K(p+ε,p)=−1/ε+N(p)+O(ε). Replacing ε by the prime form gives the same first coefficient (E(ε)=ε+O(ε³)). The twice-conditioned covariance is

    K₂(z,u)=K(z,u)−K(z,p)K(p+ε,u)/K(p+ε,p)
           =K(z,u)+ε K(z,p)K(p,u)+O(ε²).

The first coefficient of the product after ∂z at z=a is precisely

    ∂z K(a,u) N(p) + ∂z K(a,p) K(p,u).

The prefactor and the conditioning change each contribute. This verifies the full expression in (6):

    Pν(a,p)=−R_p(a)[S(p−v)R_u(a)−S(p−u)]/θν(0),

and the marked ∂ξ insertion is ∂a Pν(a,p) in the common local-coordinate fiber direction. This independent derivation checks the sign, not just the product rule.

## 2. Meromorphic loci: important correction and new limit checks

The first draft described a pole at a=p. This is false for distinct p,u,v and nonspurious p−v. Write ε=a−p and S0=S(p−v). Then R_p=1/(ε S0)−S′(p−v)/S0²+O(ε) while

    S0 R_u(a)−S(p−u)
       = S0 [ε R′_u(p)+ε²R″_u(p)/2+O(ε³)].

Therefore the complete Wick primitive has the **removable** apparent pole

    Pν(p,p)=−R′_u(p)/θν(0),
    ∂a Pν|_p=−[R″_u(p)/2−(S′(p−v)/S0)R′_u(p)]/θν(0).

The additional current contraction is precisely what removes the apparent divergence. I reported the correction and the author amended §3 and added symmetric-limit tests; the revised formulas are correct. The coincident actual PCO chart can still require its collision prescription, but the reduced primitive itself has no pole there.

At a=u with S(u−v)≠0 there is instead the genuine simple pole stated in (8), with the residue fixed by the ordinary η∂ξ OPE. At a=v, S(a−v) has its simple pole, both R's vanish linearly and the primitive has the regular first-order term S(v−p)S(p−u)(a−v)/θν(0). Substituting the actual bottom spin weight δν θν(0)^3 θν(x)^2 gives the four-theta Riemann combination of angles x,x,v−p,p−u (sum zero). With δ₂=−, δ₃=+, δ₄=− the signed even numerator is minus the corresponding θ₁ product, so the summed slope is −θ₁(x)^2 θ₁′(0)^2, not zero. This θ₁ addition formula is an identity of the even-spin sum, not a physical odd-spin contribution. I reproduced it independently at two moduli with generic separated complex p.

At a=a_s where S(a_s−v)=0, assume a simple zero and all other indicated arguments generic. Each R has a simple pole; the primitive generically has a double pole with coefficient

    −S(p−v) S(a_s−p) S(a_s−u) / [θν(0) S′(a_s−v)^2].

Its derivative has a cubic pole. Those zeros are the actual spin-dependent spurious denominators; do not extend the compact cancellation through them without the permitted decorated-chain prescription. As a function of a the ratios are elliptic because numerator/denominator spin multipliers cancel, so the meromorphic primitive has no independent A/B-period. This statement, or the removable p pole, does not authorize treating an endpoint exactly at a spurious zero as a physical correlator.

## 3. Relative co-moving sign and equality of the bc zero-mode factors

The horizontal W primitive degree-three component is evaluated with local b_v,b_p and modulus B_t in the fixed shared linear torus chart. It is legitimate to isolate b_v and b_p as contours about v and p respectively, at distinct positions: b_v contracts c(v) but not c(a), and b_p contracts the c in W(p) to leave j(p); neither contracts the spin or superghost factors. In the one-moving-PCO vertical piece the corresponding b_v is absent but b_p still removes the W c. Thus after these local b contractions the two cases contain, respectively, B_t paired with c(a) and with c(v).

The bc system on the torus has one holomorphic c translation zero mode and one b quadratic-differential zero mode. With just one b and one c remaining, saturation demands the zero-mode component of **both** insertions; a nonzero-mode-only contraction would leave both zero modes unsaturated. This proves ⟨B_t c(a)⟩=⟨B_t c(v)⟩ in a common linear coordinate, independent of the marked point. The common modulus pairing may have a factor dependent on t and the annulus-to-torus orientation, but is identical in the two terms. It does not act as a derivative of Sν or the matter correlator; differentiating them would require the corresponding stress tensor after BRST transport, which is a different, uncomputed form.

The sign can also be derived without assigning separate overall orientation signs to the two chains. The local operator X₀(a)c(v)=c(a)∂ξ(a)c(v) is a product of three odd factors in that order. The graded b contraction on the *co-moving pair* gives

    b·[c(a)∂ξ(a)c(v)] = (∂v a) ∂ξ(a)c(v)+c(a)∂ξ(a)
                       = [c(a)−(∂v a)c(v)]∂ξ(a).

This relative minus is independent of the common external-state ordering; a global sign change flips both terms. In the decorated form convention of Sen–Witten [1504.00609](https://arxiv.org/pdf/1504.00609), (2.3), the same minus arises from the −∂ξ(a) da term and replacement of the absent position b. The p contraction and shared modulus pairing multiply the two terms equally, and their βγ/current kernels are the same (6). Consequently the specified coefficient is proportional to ∂a P_W times (1−∂v a), as (10) states. For a=v+d held at fixed d in the selected base directions, it vanishes at every allowed d. Keeping the fixed-a horizontal term while dropping its co-moving companion would retain the genuinely nonzero false attached coefficient proportional to −θ₁(x)^2 θ₁′(0)^2.

This is a **relative** local normalization check: it does not assign the absolute normalization of C₀ or the physical scalar mark. If the p or t variation moves local coordinate germs, PCO coordinates or projectors, then the corresponding antighost vectors/forms must be transported. Likewise the reflected W component has its own oriented dbar-p and conjugate ghost contractions. None of this is the QW four-form or a sum over all marked annulus components. In particular equality of the B_t zero-mode pairing does not dispose of the Q acting on B_t or other moduli derivatives in the full BRST relation.

## Decision

The corrected finite Szegő primitive, local endpoint slope and horizontal/vertical relative sign are independently supported. The removable a=p pole is an improvement rather than a failure of their calculation. The result excludes a specific artificial missing-contact term in the regular ordinary compact component; it supplies no value for the total physical E, which still needs the full source-labelled collar, exceptional state and finite-momentum transport.

Reproduce: python -B check_review_vertical.py. The checks cover the exact Taylor cancellation, generic spurious coefficient, independent Riemann slope, elliptic periods, finite marked endpoint and a Grassmann-algebra sign test.

### Additional ordinary compact three-form basis sweep (31 December)

The OSFT track proposed extending the above single component to all components in the restricted fixed linear base (t,v,p,p*) with u fixed and a=v+d(t), independent of p,p*. I independently agree. For the holomorphic W, the horizontal matter and X₀ allocations each have three c's. There is no c at p*. Local translation-b contours do not supply the constant torus b zero mode (the integral of a constant b field against the local constant translation vector on a closed contour is zero). Thus a horizontal form without B_t vanishes, and only B_t,b_v,b_p survives. The one-moving-PCO vertical ghost allocation has two c's at v,p and also needs B_t; the two local options B_t b_p da and B_t b_v da are exhaustive. Since da=dv+d′(t)dt, the latter wedge vanishes, while the former is exactly the horizontal partner of (10). This separately applies to the reflected W with p and p* swapped.

One further check does not need to assume the free matter PCO is restricted to the specific excited-ND allocation of ANNULUS-GHOST. At zero displacement the ordinary NS BCC bottom is a matter superconformal primary: its T_F OPE has at most the simple superdescendant pole. The factor e^φ(a)e^(−φ)(v)∼(a−v) cancels it. The attached matter term at a=v consequently contains no φ charge (and the u-attached matter term already has none). The separated j(p) current in the even-spin βγ vacuum has vanishing normal coincident propagator because Sν is odd. Hence every regular matter allocation tends to zero in that compact attached limit; a subleading φ derivative carries an extra a−v and vanishes at separated p. This argument only applies to the ordinary compact on-shell h=J=0 chart, not an off-shell retained or exceptional-state collision that creates another pole, nor an independently moving local map or a singular/spurious PCO endpoint. It supplies an ordinary compact W³ limit, not the physical full four-form or a global marked annulus theorem.
