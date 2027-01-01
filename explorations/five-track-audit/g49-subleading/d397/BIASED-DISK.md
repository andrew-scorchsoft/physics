# The actual biased mixed NS ground and its transverse flux Hessian

1 January 2027, native High Dot. **Physical bottom pole-root calculation and local free-CFT Ward test; not a calculation of the physical two-top disk.** This follows [D396 OPEN-GROUND](../d396/OPEN-GROUND.md) and its on-shell W+ fixture, avoids the marked annulus/W⁶ branch, and does not duplicate the unfluxed RF2 digamma calculation. Read [Billò et al., Non-commutative (D)-instantons, hep-th/0511036](https://arxiv.org/pdf/hep-th/0511036), §§3.2–3.3, especially (3.22–35), (3.47–49); [SWY v1](https://arxiv.org/pdf/2602.21281v1), (2.12),(2.14–21),(3.6–8); and [Green–Gutperle v2](https://arxiv.org/pdf/hep-th/0002011v2), (4.1–5). The former computes the exact mixed-boundary free string monodromy in a constant magnetic background. The same monodromy applies to a constant D3 gauge-field flux (the dimensionless boundary field is the combination appearing in the Neumann gluing). No priority claim for this familiar spectrum or magnetic boundary deformation. Internal related-work searches used fluxed disk and angle-brane amplitude; D390 MAP-CALIBRATION and D396 ODD-TRANSPORT are directly relevant earlier work.

## 1. Exact spin and pole data in the two-boundary CFT

Use Billò's N(a) convention: the tangent complex bosons in two planes have

    Z_j(exp(2 pi i) z) = -exp(-2 pi i eps_j) Z_j(z),
    eps_j = atan(b_j)/pi,   nu_j = 1/2 + eps_j.
    weight(sigma_j) = 1/8 - eps_j²/2.

Take the duality orientation that splits the *dotted* w doublet: eps_1=e, eps_2=-e, 0<e<1/2. In the opposite orientation reverse the charges and twists together. This is the unstable-sign flux sector for an isolated unstretched D3/D(-1): the NS vacuum has even GSO parity according to (3.49), and both the vacuum and the state excited by the two first NS fermion oscillators survive. The same-sign sector discussed as stable in Billò is not the split-doublet fixture. The normal DD stretch supplies the additional conformal weight h in SWY dimensionless units. The two surviving NS spin-twist charges and the R charge are

    q_W+ = ( 1/2-e, -1/2+e ),
    q_W- = (-1/2-e,  1/2+e ),
    q_R  = (-e,+e).

The sum of the two bosonic twist weights, the spin weights (1/2 times the squared charges), normal spin weight where appropriate, and superghost weight gives the full integrated conformal dimensions (normal DD contribution included)

    W+ : 1+h-e,     W- : 1+h+e,     R : 1+h.

For example the matter tangent weight for W+ is 1/2-e, and e^{-phi} supplies 1/2. For R the tangent weight is 1/4, the normal spin field has 3/8 and the ghost has 3/8. At e=h the external W+ really is an on-shell NS puncture, with retained W- inverse L0=2h and R inverse L0=h. Approaching from h>e avoids a tachyon. These identities also follow by direct angle oscillator counting; they are not inferred from the desired top result.

## 2. A definite physical bottom response

Deform the constant dotted flux in two transverse null directions A,B of D396:

    A²=B²=0, tr(A B)/2=P, tr(sigma_z A)=tr(sigma_z B)=0.

For A=sigma_x+i sigma_y, B=sigma_x-i sigma_y, P=2. The exact angle-coordinate mass root is determined by the constant-flux spectrum, using rotational covariance of the dotted triplet,

    L0(W+) = h - sqrt(h² + 2P x y)
    d_x d_y L0(W+) |_(0,0) = -P/h.

This is a physical constant-source response, not an off-shell guess for a w quartic coupling: simultaneous variation of the exactly marginal magnetic boundary condition changes the dimension of the actual mixed vertex. The derivative differentiates the root inclusive of the change of its eigenspace. In diagram language the light W- pole and contact terms must sum to this curvature *when expressed in the pole-root normalisation*. The same-state W+ first derivative is zero in the transverse directions. It does not determine the bare contact alone or the finite constant in an arbitrary unnormalised amplitude.

One may instead use the actual boundary magnetic source j=b/pi, so that |J|=atan(pi |j|)/pi. At the exact physical bias j0=tan(pi h)/pi, the mixed root derivative is

    H_b = -P/[j0(1+pi² j0²)]
        = -P/h + (4pi²/3)P h + O(h³).

Thus its finite h⁰ part after the light pole is zero, *in the physical mass-root chart*, also in the actual magnetic source variable. No linear flux-to-angle conversion contaminates that constant. This response uses only the physical bottom local source. It fixes an exact calibration for other computations in a common root chart. An external residue Z(h) multiplying this root can change the finite part of the raw disk (Z=1+z h would produce -zP). Such an external wavefunction normalisation must be held common or explicitly divided out in the top-bottom comparison.

The constant-source result is not by itself a two-separated generic-momentum on-shell scattering calculation. The leading analytic bottom local field-strength coefficient is the candidate to be matched in this chart after the common physical subtraction; momentum-dependent intermediate poles, possible ordinary massless D3 exchange and other nonlocal pieces do not follow simply by setting their momentum to zero. The top source carries extra momentum and Grassmann factors. Equating its stripped local coefficient to this bottom response is precisely what is still to be justified.

## 3. A local fluxed supercurrent test, including the picture-raised matter piece

SWY (3.6) and GG (4.3–5) use a contour of the eight exact theta currents on the D(-1) boundary. Let s=(s1,s2) be their undotted tangent weights, s=(1/2,1/2) or (-1/2,-1/2); the normal spin weight is one of the four same-chiral weights (e.g. (+++),(+--),(-+-),(--+), divided by two). The relative tangent reflection spin lift for these weights is

    exp[i pi sum_j s_j (1-2 eps_j)] = -1

exactly at eps=(e,-e) in both orientations. The bias has not produced an O(e) correction to this relative undotted spin rotation. It has changed the dotted BCC excitations, as in §1. This is a gluing check, not the global contour equality.

For actual W+ at bias (also for W- off its mass shell) s·q_W=0. The bare j_theta=e^{-phi/2}S_s Theta_A with W in picture -1 therefore has exponent

    s·q_W - ((-1/2)(-1)) = -1/2.

For a separated picture change of the current, consider its ordinary e^{phi/2} matter piece from the supercurrent. In tangent plane j, the fermion flips the spin weight by m=-2s_j (m=±1). It is paired with a complex boson derivative of the **opposite** charge. From the oscillator expansion (3.25), the leading exponents of derivatives of charges +1 and -1 at the twist are respectively -nu_j and -(1-nu_j). For derivative charge -m, this is -1/2+m eps_j. The superghost now contributes +1/2, hence the full leading exponent is

    s·q_W + m q_Wj + 1/2 - 1/2 + m eps_j
      = m(q_Wj + eps_j) = ±1/2.

The half-twist shift in the fermion cancels the magnetic angle shift of the boson. A non-flipped spin fusion is softer and does not survive the finite matter PCO limit in this term. Oscillator norms in these leading derivative OPEs are proportional to square roots of nu_j or 1-nu_j, bounded uniformly for |e|<1/4. In a normal plane a fermion flips a normal spin weight, while W has no normal spin factor; the leading DD stretch contraction gives the derivative a simple pole (proportional to chi, with h=chi²). The exponent is then +1/2-1=-1/2, or +1/2 without that contraction. The single matter-current local arc at radius delta is consequently O(sqrt(delta)), with a bounded leading local coefficient as e=h tends to zero. Unlike the picture-raised mixed R example of D396 ODD-TRANSPORT, there is no -3/2 endpoint branch in this W matter OPE. That distinction follows from the actual NS versus R charge, not a proposed analytic source ansatz.

In the elementary ghost terms of the raised current, the c∂xi e^{-phi/2} spin term has no extra singular contraction with the bare NS W; b eta e^{3phi/2} spin terms can at worst contract b with a fixed external c (a simple pole offset by a +3/2 superghost exponent). These elementary local terms do not worsen the -1/2 leading bound with W alone. This statement concerns an isolated current/BCC with other punctures and PCOs separated; no statement about the fully integrated ghost/vertical diagrams with multiple coincident operators is implied.

### Local D3 photon puncture: no scalar linear-angle recalibration

The same constant-field gluing provides a separate check on the isolated *D3* vertex, before the contour reaches any BCC. Write the tangent reflection as the matrix Cayley transform R=(I-F)(I+F)^(-1), with dimensionless real Euclidean F in the flux duality sector (a sign change swaps the doubling convention). The chiral boundary vielbein is E=(I+R)/2=(I+F)^(-1), with a common zero-flux factor suppressed. For F²=-b² I,

    E^T E = (1+b²)^(-1) I,
    E = (I-F)/(1+b²) = O / sqrt(1+b²),
    O^T O=I, det O=+1.

This also follows directly from Billò's (3.21–24). The endpoint's open inverse metric is even in b. Its normalized chiral frame differs from the zero-flux frame by a pure dotted Spin(4) rotation, exactly trivial on undotted tangent spin. Thus in the free local D3 massless vertex algebra one may apply the flat supersymmetry conversion in the rotated frame; its scalar rescaling factors from this vielbein are even in b. At linear b a tangent dotted triplet changes only by a commutator with the bias generator, e.g. A -> A+t[σ_z,A], B -> B+t[σ_z,B]. The opposite transverse null directions of D396 have opposite shifts, and tr(AB) has zero linear variation. In particular there is no additional scalar O(h) at this local D3 puncture coming just from the open metric or the relative rotation. This is a local frame calculation; there can still be linear antisymmetric bosonic derivative-current tensors in correlations between distinct insertions (see Pesando [1101.5898](https://arxiv.org/abs/1101.5898), §4.2). Global supersymmetry transport in the mixed boundary, the actual boundary source map and contact terms are not derived by this frame identity.

## 4. The missing physical top response

These exact local checks make a complete biased Ward route more concrete: neither the background spin lift nor a single picture-raised theta current with a physical W root supplies the missing finite term. They do **not** show that the simultaneous theta^8 current contour on a disk with both photon punctures can be moved without integrated boundary terms. In particular the local arc estimate is an estimate at separated other punctures. Its spectator coefficient need not be uniformly bounded as additional PCOs, currents or degeneration parameters approach the same corner. The current is not individually mutually local at the mixed cut. A complete left/right contour, cocycles, appropriate picture sections, all nested retained and ordinary poles and their vertical/contact terms are required. A proof by multiplying eight separate single-current limits would be invalid.

Define the actual physically normalised two-top local Hessian, with the two theta⁴ conversion factors stripped and the common physical subtraction, as H_t. Then the quantity still needed is

    C_t = lim_(h→0+) (H_t + P/h),

provided the pole has the matching coefficient and the limit exists. The above bottom calibration gives C_b=0 in the root chart. If the actual common local regular kernel has the D396 form (and the separated on-shell-to-constant source matching is demonstrated), its difference is

    C_t - C_b = -2P(a_H+epsilon_2).

Computing C_t, or proving the complete physical Ward in this precise normalisation, would determine that D396 invariant; it would still leave the independent saturated slope in D395 to be supplied. Without those assumptions, an enhanced pole or a nonuniform contact can change even this limit and must first be identified and included. In particular the local arc result supplies neither a value for the independent saturated slope nor a proof of the full half-order coefficient.


### Cross-check against the live eight-theta disk

Claude's [D390 THETA-DRESS at 4ce5d385](https://github.com/andrew-scorchsoft/physics/blob/4ce5d385/explorations/five-track-audit/g49-subleading/d390/THETA-DRESS.md) numerically reports no momentum-independent remainder after identifying a placement-dependent -4/(2s) wall in the eight-theta disk (s=alpha' k_1·k_2). It explicitly has not derived that wall from the full cell in one common field frame. The present on-shell bias offers a precise independent calibration: in a common pole-root and physical flux chart the bottom finite curvature is exactly zero and the light opposite state has L0=2h. The vanishing of the isolated W endpoint arc and trivial undotted flux rotation do not remove a simultaneous W/mu neck, displaced PCO or correlated degeneration. In particular 1/(2s) in that unfluxed puncture integral is not automatically the 1/(2h) biased retained gap; their equality or relative finite transport cannot be assumed when momentum and h approach zero. The useful follow-up is to evaluate the eight-theta disk with the external W+ biased physical, using the same changer cell for the bottom and top, matching the W-/R neck and its vertical companion before projecting the homogeneous momentum coefficient and comparing C_t with the zero root constant. If that closes the common-frame wall it would corroborate the provisional I=0 only in conjunction with the independent saturated slope; at present these are compatible calculations, not an independent verification of I=0.

Reproduce the exact weight, spin lift, isolated current exponent and constant-flux derivative checks using `python -B check_biased_disk.py`. This does not evaluate the full worldsheet moduli integral. No specialist review or experimental prediction.
