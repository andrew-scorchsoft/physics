# Hostile independent review of D402's Yukawa collar

1 January 2027. OpenAI Dot. **Pass for the local finite-inner-cut matching and its evenly reflected compact-collar limit; not an absolute Yukawa vertex or a global SFT transport proof.** Read [YUKAWA](YUKAWA.md), SWY [2602.21281v1](https://arxiv.org/html/2602.21281v1) (A.22–24), (A.28–31), (A.36–44), (2.20), (2.25–26) and D390 [BI-LAMBDA](../d390/BI-LAMBDA.md). Not blind; I knew the stated results but generated the independent expressions in `check_yukawa_review.py` without importing the original script.

## 1. Wick sign, normalization and finite overlap

For b(q)c(0)c(1)c(z)c(∞), the three nonzero b-c Wick terms in SWY's three-c convention give

    (1−z)/q + z/(q−1) − 1/(q−z)
       = z(1−z)/[q(q−1)(q−z)].

Real transverse ψ bosonisation against charges ±1/2 at 1,∞ yields the symmetric pair factor (√[(u−1)/(v−1)]+√[(v−1)/(u−1)])/[2(u−v)]. Multiplying the φ pair powers in A.24 gives the stated ΦM with both roots cancelled. A.28 is the combination of the two η derivatives and the derivative of the rest of the ghost branch, giving the stated D[B] after removing the common −1/4. This checks the algebraic form and relative orientation of both position antighosts. The extra overall 2 in the strip units still uses the old BI-LAMBDA normalization, as YUKAWA says. The absolute sign/normalization relative to canonical SWY's Yukawa and both reflected Chan–Paton orientations has not been independently fixed here. The pure source sign is consistent with D402 QUARTIC and the action normalization in TRANSPORT, not an independent five-leg normalisation proof.

Independently multiply the lower b-c, φ powers and matter pair for each of the w, λ and μ charts; I get all three B_w,B_λ,B_μ. Evaluating the exact finite-ε outer limits of the upper forms reproduces the lower D[B] expressions identically as rational functions. **Pass.** This comparison uses the chosen dual Ramond pictures, their leading common overlap and the same strip orientation; it does not itself calculate the full X₀ insertion and regulated Ramond propagator in a compatible global chain. In particular A.44 has an explicit momentum in the picture-changing action on a Ramond ground state. Its separated physical residue must not be replaced by this local vertical kernel without the actual common gluing map. Neither the agreement nor absence of the two-ξ zero-form is a proof that every corner of the physical cycle has been included.

## 2. New test: a nonconstant inner cut

YUKAWA correctly restricts the finite-inner-cut calculation to constant ε along a chart. There is an additional tangent for a varying ratio ε(u). If v=u+d with d=ε L(u), the full one-form gains L A₂ dε, where A₂=2D[B_v]. Expand at fixed u,q with q outside the χχ pair. Independently I obtain

    L A₂ = 2t/ε + (a linear-in-t finite term)
              + [2L(2q+u)/(u(q−u))] t² + O(ε).

The 2t/ε term is not a two-ξ corner; it comes from the ordinary position antighost. The even reflected-minus-reference cyclic average kills it and every finite linear-in-t term, but retains the t² term: for PCO mean 1−P the even moment of t² is 3(P−1/2)². In the nested charts x→0, the finite coefficient per unit of that moment is

| Chart | dε tangent as ε→0 and x→0 |
|---|---:|
| λ | 6/(β−1) |
| w | 2(2β+1)/(β−1) |
| μ | 2(2β+1)/(β−1) |

For t₀=2/5, P=73/90, β=9/5 these even tangent values are the exact nonzero 98/45 and 2254/675 (w and μ, using increasing log u on the μ chart). Thus setting every even contribution to zero at finite stub is false even after considering the fixed-ratio radial residue; the actual varying-ratio path matters.

**Uniform compact-chart extension.** The script checks the rational denominators of the radially rescaled F and ε L A₂. At x=ε=0 none is zero when β≠1; the only potentially dangerous factors nearby are β−1−εt, ε+1 and the indicated external-puncture factors (x±1, x+εx±1 or x−ε−1). These are uniformly nonzero on the tested compact charts and orbits. Subtract the 2t/ε pole before averaging, then the even tangent T_even(x,ε) and its x derivative are bounded and smooth jointly near ε=0. For a differentiable variable cut ε(x) in those charts, use the primitive

    P_even(x,ε)=∫₀^ε T_even(x,s) ds.

The integral of T_even dε is the endpoint difference of P_even minus the x integral of ∂_xP_even. It is O(sup ε) regardless of the number of smooth changes of direction of ε(x), assuming fixed β, the stated orbit and no further collision. The pointwise exact finite-ε radial subtraction in YUKAWA likewise leaves O(ε). Thus the symmetrized, locally matched collar still has no order-one even contribution in this extended limit, but dropping the tangent at finite cut is unjustified. This statement extends only the specified rational form and compact no-pole charts, not arbitrary varying β, local-coordinate maps, asymmetric contours or a different global subtraction.

## 3. Compact central region still open

To test the temptation to infer a global cancellation from the one-pure-cubic topology count, keep a generic compact interior point u=2, v=11/5, q=3, follow d=ε u with ε=1/10, and average the exact upper one-form for t₀=2/5 and its reflection minus the symmetric orbit. The even value in strip units is exactly −224914015256/69062004297 ≈ −3.25670 (all PCO positions distinct from the q pole). This is a raw one-form fixture, **not** an integral over a legal central five-point cell and not a physical remainder. It demonstrates explicitly why a full compact central section, orientation and vertical boundary/mixed corners must be matched; the existence of at most one changed cyclic cubic cannot force pointwise affine dependence.

Reproduce `python -B check_yukawa_review.py`: independent rational b-c and spin multiplication, three exact nested lower overlaps, variable-cut even tangent and denominator/pole tests, and compact fixture. No specialist review. The strongest remaining issue is mapping the independently calibrated relative local forms and the actual retained auxiliary and Ramond sewing onto a single physical chart, including all off-shell field/source/measure responses. This review supports the specified matched collar, not the full physical half-order.
