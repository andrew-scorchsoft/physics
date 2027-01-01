# D403: two auxiliary legs on the actual mixed SWY plumbing

1 January 2027. Independent Dot calculation. Source: SWY [2602.21281v1](https://arxiv.org/html/2602.21281v1), App. A.24–A.29, A.37–A.40 and B.1–B.4, read directly. Executable companion: check_xi2_mixed.py. Compare [D390 XI-WALL](../d390/XI-WALL.md) and [RHO-PARTNERS](../d390/RHO-PARTNERS.md); the joined tree is the quantity identified in [D402 AUX-SLOPE](../d402/AUX-SLOPE.md). No specialist review.

## Decision

A finite mixed heavy-pole-subtracted tail can be computed exactly with the full ghost part of the actual strip PCO, including the finite radius of each external auxiliary coordinate inherited from the SWY cubic. It is nonzero and differs from the value with a concentric PCO contour. The difference is a change of off-shell section, not a separately physical contribution to the four-photon coefficient. The actual local-coordinate X₀ is **not** a Laurent average in the annular global coordinate. This distinction is suppressed at large stubs, not identically zero.

For the single oriented section normalised to D390's action convention, let s₀=4α². The exact SWY mixed sewn tail, with the retained ground pole removed in the exact plumbing length, is

    16 v_tail = 16 s₀/(s₀²−1) + 2 ln(1−1/s₀).

This is a contribution to the action coefficient v ξ²R, per the stated normalisation/order, not 2v/C (the Gaussian loop row). In a central both-raised chart with constant S, this supplies the nonzero mixed heavy-tail contribution to such a section. It is not the whole physical mixed vertex: the remaining neutral-channel matching, complete cyclic/BRST field map, and the pure-source/mixed-five-point jet have not been calculated in this section. **No determination of the physical joined h²R coefficient or c_half follows.**

## 1. Direct ghost calculation and two picture choices

Use E=ξ¹=c∂c e^(−2φ)∂ξ_gh, w=c e^(−φ)ΔS, and the ghost branch Wg=−η e^φ ΔS/4 of the raised mixed leg. Let the global positions be E(0),w(1),w̄(y),E(∞), y=e^τ>1. The auxiliary local-coordinate circles in log radius lie at −a and τ+a′, and S=a+τ+a′. The local-coordinate antighost is the sum of logarithmic-scale vector fields −da∮₀ zb and −d(τ+a′)∮_big zb. The latter enclosing contour contains the mixed moving puncture and the PCO in the strip description; dropping those contractions gives an incorrect result.

The independent Wick code uses Cauchy–Vandermonde ghost minors (the three c zero-mode rows z²,z,1 and one constant ξ zero-mode row), differentiates individual derivative-ghost rows or columns, and includes the statistics of each odd sector. The twist-spin factor is A.40. For the cubic, exchanging which mixed leg is raised reverses the signed 1/4 correlator. At leading mixed factorisation the propagator and SWY cubic fix the action sign, with retained coefficient −1/16 per exact mixed-strip length. This calibrates the raw disk correlator to action units.

With both external mixed legs raised, charge requires both Wg's. There is no c on either leg, so their position antighost gives no separate term. In the strip chart the unraised w is retained; total picture charge requires both +2 ghost terms in X(p), namely −e^(2φ)∂η b/4−∂(e^(2φ)ηb)/4. The independent determinants give the two horizontal forms after action calibration:

    16 Ω_att = G dS,     G=(y+1)/(y−1)
    16 Ω_strip = G dS−2V1 d(τ+a′)−2V2 da,
    V1=y/(y−1)+y/[p(p−y)],   V2=1/(y−1)+p²/(p−y).

These agree with D390. The code also checks the opposite raised leg at p′=y/p, exchanging the two local-coordinate coefficient slots with the oriented mixed-pair normalization. Equal auxiliary radii implement the corresponding relabelling in the horizontal form. No sum over both labelings should be taken without the action symmetry factors.

The vertical insertion ξ_gh(p)−ξ_gh(1) with both auxiliaries still present lacks sufficient φ charge, hence the bare four-external-leg vertical wall vanishes. This does **not** make the horizontal forms equal, since Q E is proportional to cη. Replacing one E by its BRST image cη and removing derivative c at the other gives a nontrivial transport pair. The independent ghost minors give the V1/4 and V2/4 kernels in the signed conventions at y=7,p=3 (7/48 and 25/48). The companion survives precisely where a naïve picture-independence argument would predict zero. This is a direct vertical correlator control, not an independently completed finite gauge-map normalization or five-point gauge-volume calculation.

## 2. Exact B.1 maps, not radial asymptotics

For the mixed split choose the internal puncture to be 3 on both cubics; on the left the auxiliary is 1 and the external mixed state 2, on the right these are 2 and 1 respectively. This cyclic choice uses the same B.1 maps on the triangles, after relabeling states. Let q∈(0,1], w3 w3′=−q, f3(w3)=(w3−2α)/(2w3), s=4α²/q. The right coordinate maps into the left as

    z = 1/2 + s/[2(1−2z′)].

The right auxiliary and mixed positions are Z₋=(1−s)/2,Z₊=(1+s)/2. The Möbius transformation M(z)=(Z₋−1)z/(Z₋−z) sends the four punctures to 0,1,y,∞, with

    y=(s+1)²/(4s),
    |(M∘f1)′(0)|=(s+1)/[α(s−1)],
    |(1/(M∘plumb∘f2))′(0)|=4s/[α(s²−1)].

Since the second radius is measured in the reciprocal coordinate, the two logarithmic radii relative to the boundary-changing points are equal:

    a=a′=ln[α(s−1)/(s+1)].

With the exact plumbing length ℓ=−ln q=ln(s/s₀),

    dτ/dℓ=(s−1)/(s+1),  da/dℓ=2s/(s²−1),
    dS/dℓ=(s+1)/(s−1).

This keeps the exact distinction between dℓ (the retained propagator) and dτ. Subtracting the retained pole in dτ instead would introduce a finite section error.

### Actual X₀ contour

The point p=M(z) has

    w3(p)=(2α/s)(p−b)/(p−c), b=(s+1)/2, c=(s+1)/(2s).

Thus X₀ uses d ln w3=[1/(p−b)−1/(p−c)]dp, and |w3|=√q winds around the sewn right chart (on the p sphere this contains b,y,∞). We evaluate minus the residues at excluded 0,c, with the excluded external puncture 1 harmless. The exact results are

    <V1>_w3=(s³−3s²+11s−1)/[(s−1)²(s+1)],
    <V2>_w3=(3s²+1)/[s(s−1)²].

The script checks both against direct complex-contour quadrature at α=2.5 and α=7, q=1 and q=.37. Substituting exact local radii yields

    F(s) := 16 Ω_strip/dℓ=−(s⁴−14s³−18s−1)/(s²−1)²,
    lim_s→∞ F(s)=−1.

The signed constant is the retained w exchange, not a heavy contact. Remove it on the mixed sewn cell only. The remaining massive-state/coordinate tail is integrable:

    16 v_tail = ∫_{s₀}^∞ [F(s)+1] ds/s
              = 16 s₀/(s₀²−1)+2 ln(1−1/s₀).

The inverse primitive and independent real quadrature verify the expression. This is not a claim that the neutral degeneration region has been evaluated in the same OSFT section.

## 3. Section/stub control

A concentric contour with d ln p at 1<|p|<y gives instead <V1>=y/(y−1)−1/y, <V2>=1/(y−1). At equal auxiliary stubs the form becomes

    16 Ω_conc=e^(−τ)dS−(1−e^(−τ))dτ.

On the same inherited radii its pole-subtracted tail is

    16 v_conc=4s₀/(s₀+1)²+4 ln(s₀+1)−2 ln[s₀(s₀−1)].

The pole residue is the same; the finite pieces differ.

| α | exact sewn 16v_tail | concentric 16v_conc | difference |
|---:|---:|---:|---:|
| 2.5 | 0.55938165198513 | 0.38645583573648 | 0.17292581624866 |
| 7 | 0.07140457674794 | 0.05078797901557 | 0.02061659773237 |

The script compares both sections at both stub sizes.

The actual and concentric contours have thus been compared as explicitly different sections, not asserted to be the same sewn OSFT vertex. A central section with constant S and equal ξ radii gives zero for the both-raised interior. Its mixed boundary must use the same S as the mixed sewn cell at their common face. A raw comparison between the central zero and a strip nonzero is not an obstruction to physical section independence. The finite critical test is the joined comparison including the BRST redefinition/radius partner, not adding a spurious wall to the four-point disk.

## 4. Joined tree and what transport proves

Use D402 variables R=w̄w, h=χ², C the pure auxiliary normalisation, and ξ₀=A h+B h². At first order in R the stationary tree is

    (m1+JA) hR + (m2+JB+AJ1+A²v) h²R.

The leading coefficient m1+JA is the actual physical displacement mass slope (1 in SWY units), not zero. D402 established cancellation of a *change* in this slope. Two transformations illustrate the distinction between raw contact and physical mass:

1. Auxiliary transport: ξ_old=ξ_new(1+γR/C). The pure action −Cξ²/4+C A hξ/2 induces Δv=−γ/2, ΔJ1=γA/2=−AΔv. These cancel identically in the stationary h²R coefficient. The off-shell BRST term computed in §1 is compatible with such an auxiliary map; assigning the entire finite section difference to this map without computing its partners would be unjustified.
2. Stretched-field transport: w_old=w_new(1+βξ) and likewise for w̄. This shifts the bare action Δv=2βJ, ΔJ1=2βm1. At the auxiliary saddle the raw coefficient changes by 2βA(m1+JA), generally nonzero. Only explicitly common normalization of R (and the corresponding Jacobian in the measure) removes this purely coordinate-induced factor. It cannot be set to zero using D402's leading section-cancellation result.

Both transformations are checked by symbolic action substitution. Neither fixes physical m2,B,J1. The exact SWY heavy tail is usable data for the full cyclic matching, but the stationary mass and physical half-order remain open.
