# D535 / lower — full lower disk L4[X0 K_v], both cyclic words

2 January 2027. Input: K_v exactly as in `../CONVENTIONS.md`; its sign relative to K inside the upper source is not decided here. Chart, orientation, PCO assignments and common stripped phase are D531's.

## Result

α=3, ρ_U=1/6, true X0 circle, whole retained NS q⁰ coefficient removed. Units i. NUMERICAL: the quadratures agree to about 2×10⁻¹⁷, apart from one coarse 14/18-point run at 10⁻¹³.

| piece | word1 [D,Y,A,μ] | word2 [Y,D,A,μ] |
|---|---:|---:|
| left NS neck, minus P dr/r | +6.18737×10⁻¹¹ | +2.5549286876×10⁻⁸ |
| compact | −1.06578403923×10⁻⁶ | +5.90290768648×10⁻⁶ |
| right R neck (r from r0 to 0) | −1.45966050311×10⁻⁸ | −8.64559802815×10⁻⁹ |
| left and right ξ joins | 0 (exact) | 0 (exact) |
| **total** | **−1.08031877055×10⁻⁶** | **+5.91981137533×10⁻⁶** |

**word1 − word2 = −7.00013014588×10⁻⁶ i.** Retained coefficient, the same in both words: **P = −2.21468107005×10⁻⁷ i** (coefficient of dr/r).

By upper collar (orientation and mirror signs included; the mirror halves have equal imaginary parts and opposite real parts, so each entry is the sum of the two halves):

| piece, collar | word1 | word2 |
|---|---:|---:|
| L, + | −4.6353006641×10⁻⁹ | +1.33067018682×10⁻⁸ |
| L, − | +4.6971743760×10⁻⁹ | +1.22425850056×10⁻⁸ |
| C, + | −7.65776039669×10⁻⁷ | +2.41872935990×10⁻⁶ |
| C, − | −3.00007999562×10⁻⁷ | +3.48417832659×10⁻⁶ |
| R, + | −9.7489832436×10⁻⁹ | −3.9623914346×10⁻⁹ |
| R, − | −4.8476217875×10⁻⁹ | −4.6832065936×10⁻⁹ |

Other charts (two resolutions each, same scripts), units i:

| α, ρ_U | P | word1 | word2 | word1 − word2 |
|---|---:|---:|---:|---:|
| 3, 0.12 (one resolution) | −8.26556019×10⁻⁸ | −4.0315829880×10⁻⁷ | +2.2096516503×10⁻⁶ | −2.6128099495×10⁻⁶ |
| 3, 0.25 | −7.47615667×10⁻⁷ | −3.6476890612×10⁻⁶ | +1.99771706606×10⁻⁵ | −2.36248597218×10⁻⁵ |
| 4, 1/6 | −2.94762307×10⁻⁸ | −1.7899853799×10⁻⁷ | +1.0079750298×10⁻⁶ | −1.1869735678×10⁻⁶ |
| 5, 1/6 | −6.17658179×10⁻⁹ | −4.420118284×10⁻⁸ | +2.502722508×10⁻⁷ | −2.944734337×10⁻⁷ |

The values depend on the chart, as an off-shell component should.

## X0 is a circle here, not the centre value (error in D531 §6)

D531 §§2, 4 replace the X0 circle by X(f_A(0)). That is right for X0 K, because X(a) is regular at J and O (checked). It is **wrong for any state containing Ξ=ξ(u)−ξ(y)**: X(a)ξ(u) has a double pole, (a−u)⁻²·½e^{2φ}b(u)+…, and the X0 circle encloses u=±1/(2α). X(a) is regular at z, y and x, so u is the only obstruction. All results above average over |w|=R_a and are the same for R_a=0.35, 0.4, 0.5, 0.6.

Using the centre value instead gives word1 +8.4037×10⁻⁷ i, word2 −2.8100×10⁻⁶ i, difference +3.6504×10⁻⁶ i and P=−3.96335×10⁻⁷ i. The signs are reversed, so the distinction matters.

The same correction applies to D531 §6, eq (4), the parent contact [D_node,H,μbar]. D531's centre value is −1.7263099965×10⁻⁷ i (reproduced). With the true circle the same integrand gives **+1.7677038744×10⁻⁷ i**. Its algebra is right; only the placement a=f_A(0)=1 is not X0. D531 §4 (the attached K numbers) is unaffected.

## Derivation and sign

One formula is used for everything: the literal operator string

    < B_t  X(p)  D  Y_l  X0[ A ]  μ >,     A = J(z)O(x)   or   A = Ξ B_q V(z)Y(y)W(x),

with b(z)c(0)~1/z, η(z)ξ(0)~1/z, the phi/spin powers of CONVENTIONS.md, e^{2φ}(a)Y_d(y) factors normalised so that X·Y=+1/4, and counted Koszul signs. Both states A are even, so neither acquires an extra sign. In detail:

Items 1–3 are exact rational-arithmetic identity tests at random points (probabilistic certainty for rational functions, not symbolic proofs).

1. All velocities and all positions random. For A=JO the string equals D531 eq (1) with coefficient **+1**, including the matter term −M_m. It also equals D531's `one()` at true chart points in L, C and R for both words. So the common stripped phase is fixed with no free sign.
2. For A=Ξ B_q VYW it equals Ξ[z′ J cY_d cO + y′ cJ Y_d cO] as written in the conventions, with sign +. B_q crosses only D, Ξ and even operators.
3. Link between the two states, tested at a random rational point in all 56 three-form components of (z,y,x,u,y_l,log a_D,a,p), 40 of them nonzero. Let Ω[S] be the full decorated form with source S, all PCO branches and both lower PCOs. Then

       dΩ[Ξ V Y W] = −( Ω[X(u) V Y W] − ¼ Ω[V W] ).

   The left side involves only (X₊₂,X₊₂). The right side mixes X₊₂X₊₂c∂ξ, X₊₂ with two matter PCOs, and for ¼Ω[VW] D531's (1). Changing the sign of the ¼ term breaks it. Components along u test ∂_u of ξ(u)−ξ(y); X(s→y)Y(y)→¼ is also checked inside the correlator. Separately dΩ[VW]=0 in 30 components. This identity is the natural tool for fixing K_v against K. Here it shows that the two lower functionals share one phase.

**Explicit integrand** (μ→∞, D at 0). Let c_k be the sites {0,∂0,l,z,y,x}, with B_t velocities {–,dlog a_D,dl,dz,dy,dx} and B_q velocities z′ at z and y′ at y. All sites are composite, e.g. z=f_A(z(q);t), and the velocities are physical ∂_t at fixed upper coordinate. Then

    Ω = (1/16)(∂_a+2∂_A)(∂_p+2∂_P) [ C₄(a,p) · E₃(A,P) · Φ ],
    E₃ ∝ det over η∈{P,0,A}, ξ∈{∂ξ_l, Ξ, ∂ξ_y}; Ξ column replaced by (u−y)²/((A−u)(A−y)²),
    Φ = (a−z)(a−x)²(a−l)⁴(a−y)⁴ (p−z)(p−x)²(p−l)⁴(p−y)⁴ (a−p)⁻⁴
        / [(z−x)(l−z)(l−x)²(y−z)(y−x)²(l−y)⁴].

Velocities are outside the split derivatives. Signs are as coded in `lower_kv.py: kernel`.

**Branches.** PROVED by φ charge. The bare charge is −6, so both PCOs must give e^{2φ}. Matter and c∂ξ branches vanish. A lower ξ join ξ(p)−ξ(p′), or any dp or da fibre, leaves at most −6+2=−4≠−2, so both joins and every vertical lower segment vanish identically on K_v. This does not mean the K_v integrand is independent of p. Its p-dependence is the identity of item 3, balanced by the X(u) and ¼VW terms, whose own lower joins are not zero.

## Ends of the chart

- **Left NS neck.** There is an ordinary Y/C ground pole, as in D531: density = P/r + O(1), no stronger power. The pure daughter [D,Y_l,node] has one PCO. The residue is the same for the three cyclic points, for the attached point p→y_l and for generic complex p (checked), and it is the same in both words. Exactly,

      P = −¼ Σ∫dq < cη(0) X0[Ξ B_q V Y W] μ(∞) >,   f_A(w)=1+w/(α(1−w/2α)),

  a parent cubic with no lower modulus. It agrees with r×density at r=10⁻⁶ and 10⁻⁷ in both words. Since this is the complete level-zero Y/C residue, the whole coefficient is subtracted, as in D531 §3, with no finite logarithmic remainder.
- **Right R neck.** No pole. The density is O(r) in word1 and O(1) in word2 as r→0 (NUMERICAL, down to r=10⁻⁶). Nothing is subtracted.
- **Upper q→0.** The integrand is O(q), with the double zero (u−y)² taken out analytically.

## Checks

- `check_master.py`: literal master against D531 (1); closure; the identity above; X·Y=¼.
- `check_kv_fixtures.py`: a separately coded bosonised evaluator against the exact determinant (random points and true chart points); counted permutation sign; SL(2) at random complex points with finite μ, and invariance under a global projective vector; μ→∞; independent geometry and its t-derivatives against D531 `geom()`; residue.
- `check_x0_contour.py`: the double pole at u, regularity elsewhere, and the corrected D531 (4).
- `check_lower_integral.py [α ρ_U]`: the table above, with two resolutions, R_a=0.5/0.4 and R seam |w|=(1+q)/2 or √q.
- Further runs (not scripted): 14/18, 12/26 and 12/34 Gauss points; r=r0 s² substitution on all regions; tanh-sinh in the lower variable on L and C; long double against double. All agree to the accuracy stated.

Accuracy is an empirical spread, not an interval bound.

## What failed

- FALSE: "X0 on K_v is X(f_A(0))", see above. My first probe tried both, and they differ in sign.
- Tanh-sinh on the R neck in double precision returns NaN at the extreme nodes (r near underflow of the differences). Replaced by the r=r0 s² rule, which agrees.
- My first parent-cubic fixture had the wrong sign, because B_q was moved to the far left without crossing c, η and Ξ. Corrected by the literal order.

## Open

- K_v's coefficient and sign relative to K is decided elsewhere. Item 3 supplies the identity.
- The b-less contacts need the circle prescription too, including the daughter normalisation of the corrected +1.7677×10⁻⁷ i.
- The absolute BPZ/spin phase is stripped. The raw component has no physical meaning by itself.
- No interval-arithmetic bound and no specialist check.
