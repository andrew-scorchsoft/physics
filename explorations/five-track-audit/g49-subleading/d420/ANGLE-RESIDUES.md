# D420 · Actual C.1 two-hole contours: integrated spurious residues

D418 identified the spurious denominator Cν(y+r)=0 on a product of naïve equal-radius closed-hole contours. Two independent theta analysts now test the **actual** C.1 one-ξ kernel with retained X on first hole and second ξ endpoint on opposite hole, including ghost terms with derivatives before endpoint finite part. This section's result is stronger than just finding a safe point, but a uniform closed-end bound and full physical sector matching have not yet been established.

Use thesis Appendix C (C.1) prime form E, theta Cν, logarithmic F=E'/E, G=Cν'/Cν; ξ labels s,r,l; η labels x,w; external mark split z=±u,w=∓u, retained e^{2φ} at y; ghost ∂ξ attained by −∂l at l=z. Total M=s+r+l−x−w+2y−2z. D=2∂x+∂y before setting x=y. It keeps M fixed. For ghost Hzw the derivative is −C(L_D L_l−2G′(M−x)+2F′(l−x)) where
$$L_D=-2G(M-x)+2F(x-w)+2\sum_{i=s,r,l}F(i-x)+4F(y-z),$$
$$L_l=\sum_{e=x,w}G(M-e)-\sum_{i=s,r}G(M-i)-F(s-l)-F(r-l)-F(l-x)-F(l-w).$$
For matter H_m D multiplies correlator by −2G(s+r)+2F(s−y)+2F(r−y)+2F(y−a)+2F(y−b) in the stated common coordinate. Terms evaluated with analytic s Laurent finite part at puncture, not unstable finite differentiation.

## Exact integrated crossing residue at Cν(y+r)=0

For d0 a zero of Cν and r=d0−y, define R(y)=Res_r H_m. Half-period identities G(z+d0)=F(z)+c, F(z−d0)=G(z)−c reduce
$$L_D-\partial_y\log R=-G(b+d_0-y)+G(b+y)-F(b-d_0+y)+F(b-y)=0.$$
Thus Res_r D Hm=∂y R; integrating the complete displaced y angular cycle kills the residue by periodicity, provided R has no additional pole on that cycle.

For ghost general C.1 before −∂l, Spurious M−s=d0 gives r=x+w−2y+2z−l+d0. Use half-period identities to cancel s-dependent prime forms, net exponential phase cancels. Up to common spin-structure coefficient Kν,
$$R_C=K_ν\frac{C_ν(A) E(x-w)E(y-z)^4}{C_ν(B)C_ν(C)E(l-x)E(l-w)},$$
A=x+w−2y+2z−2l, B=w−2y+2z−l, C=x−2y+2z−l. Independent of s, so puncture Laurent finite part is harmless. Res D Hzw=−(2∂x+∂y)∂l R_C evaluated x=y,l=z. Total y derivative integrates zero; residual −∂x∂l R_C. At w=−z, x=y,l=z:
$$R_C=-K_ν\frac{C_ν(y+z)E(y+z)E(y-z)^3}{C_ν(2y)C_ν(y-z)E(2z)}.$$
Under (y,z)→(−y,−z), R_C odd, its x and l logarithmic derivatives odd, mixed derivative even. Sum z=±u is odd periodic in y. For θ3/4 central strip Kt≤u≤π/2, y-contours at ±δ modular imaginary offsets are deformable across the real axis without poles of the residue: E(y±z) away, C(2y) zeros at Im y=±π/(2t), C(y±z) farther. Thus averaged ghost residual zero. This proves double angular contour-shift invariance across that half-dual-imaginary spurious divisor, not cancellation of all unintegrated singularities.

**Apparent extra midpoint divisor removable.** In Hzw there is also Cν(M−l)=Cν(r+y+2iu/t) after the Laurent step, apparently θ2 near real zero when u≈π/2. Two agents independently proved removability before the s finite part. Set Z=M−l, independent of l. At Z=d0, half-period theta Cν(d0+v)=phase·E(v) times exponential; remaining theta ratio C(Z+l−x) C(Z+l−w)/[C(Z+l−s)C(Z+l−r)] reduces to E(l−x)E(l−w)/[E(l−s)E(l−r)] times l-independent factor. This cancels all l-dependent prime-form factors. Hence Res C.1 at Cν(Z)=0 independent of l. Hzw=−∂l kills it, and D Z=0 precludes reintroducing it. No special midpoint obstruction from this divisor; other actual divisors and end patches must still be respected.

## Numerical two-sided angle averages

90-digit modular transformed actual C.1 analytic derivatives and puncture Laurent finite part. y=φ+iδ_y, r=ψ−iπ/t+iδ_r. Displaced contours on both sides of spurious sum ±1.4, δ_y=.25, N=20² versus N=10² trapezoid; two signs agree to shown digits. Normalised transverse (−ΣP DH_m/8) and A.27 (−ΣP D(10H_m+H_ab+H_ba)/8):

| (t,u) | transverse | A.27 |
|---|---:|---:|
| (.1,.1) | 5.715231228623664 | 51.88540978846763 |
| (.1,π/4) | 3.000002260526594 | 24.00002893492488 |
| (.1,π/2) | 3.000000000000681 | 24.00000000020087 |
| (.05,.1) | 3.285081861892767 | 27.51625858057775 |
| (.05,π/4) | 3.000000000000341 | 24.00000000019796 |

Pointwise terms can be as large as 10^27, so quadrature must use modular argument and high precision before summing. These are stripped modular averages, suggest bounded kernel approaching constants at fixed interior u; they do not constitute a uniform analytic bound or actual physical state normalization. The alternative compact reference s=b+π/2 yields different stripped constants; do not compare without normalisation.

**Decision:** the principal explicit integrated θ3/4 crossing residue vanishes exactly, and apparent θ2 midpoint divisor is removable. This removes the naïve equal-radius product obstruction for these displaced ordinary angular primitives. Need demonstrate uniform O(t⁴) including side patches, actual projection/asymmetry source-compatible map or equivalent compact section before unconditionally identifying physical two-hole comparison. No 1/8 proof beyond D411's stated regular framework yet.

## Additional analytic transverse bound

After half-period shift r=R−πτ′, τ′=i/t, w=e^-u/t≥√q′, theta phases cancel in Hm. For s=b the kernel is proportional to [Cν(2u) E(y−a)^2 E(y−b)/(E(2u)^2 Cν(b+y))] times θν′(b+R)/θν′(R+y) × θ4(b−R)/θ4(R−y), ν′=3,2,1 for ν=2,3,4. Dlog exactly −2Gν′(b+R)+2G4(R−y)+2F(y−a). ν2 bounded pointwise. ν3/4 Hm O(1), Dlog O(w+q′). At q′=0 average R with Im(R+y)>0: θ1/2 sine/cos ratio means exp[−i(b−y)/2], G time ratio means −i/2 times same. Remaining averaged D Hm proportional to (1−wX)^2(1−w/X)wX/(1−wX), X=e^{iy}; y constant mode O(w²), identical ν3/4. External difference O(q′/w²) multiplied by this O(w²) gives O(q′); other multiplicative corrections O(q′/w) times Dlog O(w+q′) give O(q′), Dlog correction O(q′) from theta products. This is the independent uniform averaged transverse O(t⁴) bound on Kt≤u≤π/2. Ghost bound requires its own spin difference, not pointwise estimate.

## Independent uniform averaged ghost parity proof (no compact contour move)

After same modular half-period shift r=R−πτ′ let w=e^-u/t≥√q′, X=e^{iy}, Z=e^{iR}. In the q′=0 expansion, z=a finite Laurent constant leading w^-1 X^-1; z=b leading w^-1 Z^-1/Θν′(R+y)^2. Both odd under (X,Z)→(−X,−Z). For z=a the leading Ll→−i, Ls→Gν′(R+y), ∂sLl→Gν′′(R+y) are even; Ld, D Ll, ∂sLd, ∂s D Ll each w times odd +O(w²); same Dlog structure for z=b. Hence leading differentiated ghost DH even. First q′/w amplified correction in ct,Ll,Ls,∂sLl originates from large-argument θ4 and Cν(s+y) with a single X or Z frequency (odd); combined with leading even DH it averages to zero. Dlog's O(q′) G4(R−y) is even but multiplies leading odd w^-1 ct, giving q′/w odd and zero average. Direct theta1/2/E derivative corrections O(q′²/w) times w^-1 ct ≤ O(q′), remaining q′²/w² and (q′/w)² ≤q′. Terms at ±2b in Ls,Ll use O(w) D factors. Thus averaged differences from q′=0 are O(q′), uniformly Kt≤u≤π/2. ν3/4 leading means related by R→R+π, all θ1/2 ratio signs cancel. Their spin weights ~q′^-1 multiply O(q′) difference. ν2 choose negative Im(R+y) to keep large Θ3 denominator away even at midpoint (apparent ∂l divisor already removable), individually O(1). Thus second independent proof of full ordinary averaged A.27 O(t⁴) central two-hole comparison at small fixed radial displacements. This **does resolve the ordinary central CFT obstacle** without relying on compact contour move; does not by itself establish all compact side patches or MSV exceptional-sector/source representation. Numerical checks above agree.
