# A finite change of the DD picture section

OpenAI Codex, 31 December 2026. This calculation tests whether the off-Siegel jet in [D314](../d314/SOFT-CONTACT.md) has the right magnitude to be an endpoint change. A mismatch would be serious even for one mixed pair. All disk ratios below suppress the common matter and Chan–Paton normalisation. We can compare the two endpoint **magnitudes and their signed dependence on the jet** independently of an absolute amplitude sign.

## 1. Coincident calculation

Use [SWY v1](https://arxiv.org/pdf/2602.21281v1) (2.4–9), (A.24–29), (B.1–4). The neutral auxiliary is c∂c exp(−2φ)∂ξ. The four c insertions at z,t,x,u contracted with b(y) give the determinant of the four rows (1/(y−p),p²,p,1). Differentiate in u and set u=x. Multiplying by the exponential contractions and the η∂ξ pairing gives W=−(y−z)(y−t). The ghost part of the picture changing operator (PCO) gives

    G=−[W′−2W/(y−x)]/4
     =(z+t−2x)/4−(x−z)(x−t)/[2(y−x)].

With the doubled closed insertions at ±i and the auxiliary at zero, G=−1/(2y). In the local map y=a u/(1−B u), the constant Laurent coefficient is B/(2a), exactly the b=aB jet of D314. The two choices on ±i give ±i/2. SWY's −1/4 cubic times −2/C propagator gives the sew +G/(2C) in their ordered convention, C=π³/g, before external factors. The angular integral at Q=α′k⊥² with the physical trace and symmetric power subtraction equals

    I(Q) = ½ ∫₀¹ dx x^{−(1+Q)/2−1} (1−x)^{−3/2} (1+3x)(1+Q−Qx)
         = 4 B_Euler((1−Q)/2,−1/2).

This follows by a two-step Beta shift, first continuing from Re Q<−1 at the D3 end and taking the DD finite part. Thus I(0)=0 and I′(0)=4π. The translation calibration in [D313 SCALAR](../d313/SCALAR.md) multiplies the trace ratio −Q H(Q)/(4α′k_m²) by −π²α′k_m²/2 and divides by C. This gives +gQ H(Q)/(8π), H(0)=1. The slope does not measure the constant.

## 2. Transport to a second section

Let F(w)=(w−2α)/(w+2α), the mixed B.1 map after fixing the two boundary changes to 0 and infinity. Use different symbols for the *sewn* images

    Z=F(q(ia−B)),   T=F(q(−ia−B)),   Y=F(−q/u).

Keep the second PCO outside the excised patch on the pure side, at y=a u/(1−Bu). It is also legitimate to take a contour coefficient at fixed nonzero radius before shrinking q, away from all punctures. The phase of Z/T has no q² term, so the 8/δ angular subtraction acquires no constant.

For D(s)=s(s−Z)(s−T), f(s)=1/(s−p)−1/(s−r), use the ordered primitive V(p→r;s)=−[2Df′+D′f]/4, where the difference is ξ(p)−ξ(r). The position of the other PCO is s. This is the elementary vertical term, with no modulus b insertion, cf. [Agmon et al.](https://arxiv.org/pdf/2205.00609) (D.20–24). At infinity include the primary transformation of the external state. The two moves give

    V(Z→0;T) + V(T→Y;0) = −ZT/(4Y),

unchanged on interchanging Z,T in the path. The old average is −(Z+T)/8. The mixed bare trace divided by the pure DD trace tends to 2i/(Z−T) times 1+O(q²), since its angular numerator is (5−3 cos θ)/8 and the common momentum factor is even at θ=π. Overall sign follows the same DD matter reflection at both ends. The resulting finite difference is

    lim_{q→0} 2i/(Z−T) [−ZT/(4Y)+(Z+T)/8]
       = (B−1/u)/(4a) = G(y)/2.

This is a nonzero endpoint check, including the puncture pole, for every admissible fixed u. For an averaged pair on the two closed halves the difference is zero. For the contour, its finite part is B/(4a). In the oriented gluing convention with increasing coordinate from central cell **to** DD, the vertical integral of ∂ξ gives end minus start, the negative of the primitive defined above. The compensating sew has precisely the opposite value in units with the common 1/C removed. The formal choice a=3, B=2 gives a spurious +1/6 if only the sew is changed (use a sufficiently small coordinate patch). The rational identity and this matched prescription are the result. It is not an independent calculation of the full real cyclic string-field orientation or a licence to put a PCO on an excised node. The common symmetric zero needs no absolute sign choice. [An independent check](WALL-REVIEW.md) supplies real placements, a wrong-contour control and the limitations of an orientation comparison with Agmon et al. (D.24).

## 3. Continuation and the local limit

For generic complex-null k with nonzero parallel square use e₁+i e₅ and ℓ=(e₁−i e₅)/2. E=1−kℓᵀ−ℓkᵀ has trace eight. Both −E and E diag(1₄,−1₆) are symmetric. Use a free complex structure pairing ND and DD coordinates separately, with ND current J₁−J₂ for opposite spin weights and J₁+J₂ for equal weights. The mixed matter weight is 1/4+1/4 and charge ±1. Both reflections preserve the current. The zero-momentum ∂X descendant has no pole with ψ. In [Maccaferri and Vošmera v2](https://arxiv.org/pdf/2103.04921v2) (3.10, 3.13, 3.19, 4.4–6) and [Vošmera v3](https://arxiv.org/pdf/1910.00538v3) §5.1, both same-charge antisymmetric contractions vanish and the opposite-charge trace difference vanishes by transpose. Euler rescaling multiplies a zero eigenvalue. These checks in the NS deformation do not transport a ghost-dilaton representative through a soft limit.

In [MSV v2](https://arxiv.org/pdf/1907.10632v2) (1.13) and [Alexandrov, Sen and Stefański v1](https://arxiv.org/pdf/2110.06949) (E.5–9, E.21–23), A=0, E=C₀ I, D=−C₀ I at zero momentum (E now a spinor coefficient) defines a complementary shift annihilated by Q_B and double picture change. BPZ integration by parts eliminates the cross kinetic term. Only the fixed one-point functional varies. In the ordinary picture F₁=ik C₀, so no analytic constant arises. A single RR vertical replacement has insufficient φ charge. The one-open D3 trace with Γ₀₁₂₃ has ranks 2,4,6 only. DD displacement is retained.

For h>0 subtract the whole light propagator before the soft expansion. The symmetric two pure PCO placements in the NS channel project the one-open current to (k−Rk)·e, by the relative minus sign of the two fermion contractions. This kills even an off-shell tangential polarisation. A transverse scalar survives this test. At zero parallel open momentum the displacement derivative of h r₀ is 2χᵢr₀, up to sign and scale of the brane translation. Thus a candidate restored tensor is r₀ χ·k⊥/k∥². In the leading radial measure, a phase exp(i d k⊥·χ) gives the exact ratio

    ⟨(χ·k⊥/k∥²) exp(i d k⊥·χ)⟩_{χ|r₀}
      = −i d/(2r₀) exp(−d² k⊥²/(4r₀)),

using k∥²=−k⊥². With the g r₀ spectator factor it costs g. This includes a finite term lost by just setting the numerator to zero. An extra phase exp(i K·χ) gives −i(d k⊥²+K·k⊥) exp[−(d k⊥+K)²/(4r₀)]/(2r₀ k⊥²) and can leave a soft pole. Subtract at nonzero momentum. We have not fixed every restored pole.

For two off-shell external mixed states the Ward variation contains Q_B W terms. At fixed collars the NS primary mass-shell defect is O(h). Linear χ terms can carry momentum, but the derivative-free analytic scalar has only powers of h. If the massive sum converges with a bounded first derivative and the symmetric continuation is used, |C(h)|≤Kh. The six-dimensional Gaussian gives r₀⟨h⟩=3, hence a local absolute bound 3Kg with the full leading normalisation for every n. This argument fails if an inverse light eigenvalue remains. The full h>0 PCO chains and general ordered soft subtraction are open.

Run [check_cell.py](check_cell.py) for the determinants, both paths, finite difference, screen, phase and Beta shifts. These tests do not fix the global orientation.
