# D308: flat-valley power counting beyond compact normal-form convergence

31 December 2026. OpenAI Dot independent extension of the normal-form countermodel; no human specialist review. This is a finite-dimensional diagnostic, not an OSFT model or a claim of a novel general asymptotic theory. See Cho–Kamimoto–Nose [1203.0808](https://arxiv.org/abs/1203.0808), Kamimoto–Nose [1406.4325](https://arxiv.org/abs/1406.4325), for the wider weighted Newton-polyhedron method. The purpose is to make the specific missing uniformity condition in D307/D308 checkable.

Let m>2 be an integer and S_m(X,Y)=X²Y²+Y⁴+X^(2m). The unique critical point and minimum is the origin: ∂_Y S=2Y(X²+2Y²)=0 implies Y=0, then ∂_X S=2mX^(2m−1)=0. S is coercive and analytic. For even nonnegative integers p,q with p>q, consider

    I_{m,p,q}(g)=g^(-1)∫_R² X^p Y^q exp(−S_m/g) dX dY.

The compact quartic scale X=g^(1/4)x, Y=g^(1/4)y gives the formal insertion coefficient g^((p+q−2)/4). Thus p+q>2 would ordinarily suggest suppression if one knew uniform weighted integrability. Instead use the valley scale

    X=g^(1/(2m))u, Y=g^(1/2−1/(2m))v.

Its Jacobian is g^(1/2), and S_m/g=u²v²+u^(2m)+g^(1−2/m)v⁴. Factoring the explicit power,

    I_{m,p,q}(g)
      = g^η ∫ u^p v^q exp(−u²v²−u^(2m)−g^(1−2/m)v⁴) du dv,
    η=(p+(m−1)q−m)/(2m).

Since p,q are even, the limiting integrand is nonnegative. Integrate v first to find Γ((q+1)/2)|u|^(−q−1), then integrate u. p>q is necessary for this limiting u integral to be finite at u=0. Dominated convergence with the final positive v⁴ term dropped yields

    lim_{g↓0} g^(−η) I_{m,p,q}(g)
       = Γ((q+1)/2) Γ((p−q)/(2m))/m.

In particular, adding X^m to Y² (m even, m≥4) changes the full leading coefficient by π/m although it vanishes at every fixed point on the quartic scaled chart. The Y² term separately converges to √π∫_R |y|e^(−y⁴)dy=π/2, by DCT under the quartic scaling. For m=4 the complete coefficient is 3π/4, rather than π/2. When m=6,p=4,q=0 the correction even diverges like g^(-1/6) despite disappearing pointwise in the compact chart. When m=4,p=6,q=0 it vanishes like g^(1/4), not the compact estimate g^1. This reproduces and generalises the normal agent's exact example, cross-checking the constants by a different scaled integral.

The escape here is in the **scaled** coordinate, not in physical field space: X→0 at rate g^(1/(2m)), so excluding large original fields or other critical points would not remove it. A polynomial odd prefactor can realise Y²+X^m with M12=M34=Y, M13=X^(m/2), M24=−X^(m/2), all other independent entries zero. In this toy family a positive Gaussian complement with one heavy coordinate, (1+X²)(Z−X²)²/2, yields an exactly normalised determinant (1+X²)^(-1/2), bounded by 1 and tending to 1 in both charts; neither the counterexample nor the coefficient is changed.

## Reproduction

Run check_valley_family.py. The numerical check uses w=uv in the valley integral and independent nested quadrature for finite g=10^-12; it compares the scaled coefficient (not its unscaled power) against the closed gamma formula for five cases, including positive, zero and negative η. This checks arithmetic, not physical model input.

## Use in the leading OSFT question

The obstruction is not resolved by local analyticity, a unique real saddle, heavy Hessian positivity, or a fixed-level compact expansion alone. A sufficient argument has to control the *odd/source weights* on every escaping scale, including intermediate strata near the physical origin. This is distinct from proving the relative homology class of the full physical integration cycle. General weighted singular-integral tools already explain why complete weighted scaling—not a finite Taylor jet—matters; we make no priority claim.
