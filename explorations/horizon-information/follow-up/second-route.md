# Independent D81 calculation for review

Units r_h = 1. Let 0 ≤ s ≤ S fixed bound, T=d+s, incident radiation derivative p vanishes in [d,T]. Require I(d)=E positive fixed. The relaxed condition here allows nonzero final radiation value. For compact radiation add the mean condition below. If later compensation is required in the relaxed class, begin it after T. No claim about eventual settling. A total energy ceiling exactly E and eventual return to zero forces compact-type cancellation when all E has already arrived.

## Prediction and lower estimate

For sd → γ in [0,∞], d² inf M(T)/E tends to
4 min (∫g'² + γg(1)²/4)/∫g²
over nonzero H¹ functions on [0,1] with g(0)=0, plus ∫g=0 only for the compact class. Infinite γ means impose g(1)=0 and omit the boundary cost. In physical units scale d² and sd by dividing by r_h².

Indeed take a sequence bounded in scaled fraction and write m=M(T), N=√(2dm), a(v)=θ(v,R), w=∫a from zero, g_d(t)=w(dt)/N. Gravity 27 v1 compact.tex argument on [0,T] gives J(v)=∫_R^∞ c_r φ = w(v)/2+o(N) uniformly (its local and far estimates are sup bounds and √(T/d)→1). Thus p=a+J transfers to g_d/2 after scaling by N in L², and g_d→g uniformly along subsequences, weakly H¹. In particular E/(d²m)→∫g²/4 and compact data force ∫g=0. The variation |w(v)−w(d)|≤N√(s/d) over the extension and a=−J imply a/N=−g_d(1)/2+o(1) uniformly there. Therefore
∫g_d'² + (d/N²)∫_d^T a² ≤ 1.
The second term gives γg(1)²/4 for finite γ and forces g(1)=0 for infinite γ. This proves the lower bound.

With β=γ/4 finite, the first positive k solving k cos k+β sin k=0 gives the free minimum k². With mean constraint write g=A sin kt+B(cos kt−1), so the determinant is k² cos k−k sin k+β[k sin k−2(1−cos k)]=0. The least positive root gives the minimum by the Euler equation and compactness. For γ=∞ use ordinary and periodic zero-mean Poincaré, with equality at sin(πt) and sin(2πt) respectively. Hence constants at zero are π² and 4(4.4934…)², at infinity 4π² and 16π².

## Inverse construction

Potential failure to test first is lapse degeneration at large r because radiation amplitude grows like √d. Fix smooth G vanishing near 0, varying over a bounded finite-dimensional family. Let α=d^(−3/2), a_g=αG'(v/d), smoothly extended, δ=d^(−2), v0=d−δ, and χ cut from 1 to 0 smoothly in [v0,d−δ/2], 0≤χ≤1. Use a=χa_g−(1−χ)J. Then p=χ(a_g+J) exactly. Near 0 data are quiet. In γ=∞ recovery choose G zero near 1, including all adjustable profiles.

In x=R(v)/r ∈ [0,3/2], set U=τ/x. At fixed v define
D_x=−xDU²/2, D(0)=1, φ=−∫_0^x U,
c=D/2−xD(1)/2−x∫_x^1 DU²/4, c_x=−D(1)/2−∫_x^1 DU²/4,
J=−∫_0^1 c_x φ dx, θ=a−∫_x^1 cU.
Evolve from U=0, R=1 by
R'=a²/D(1),
U_v+(xR'/R−x²c/R)U_x=[(x²c_x+xc−R')U−θ]/R.
The speed at 0 is zero, at 3/2 strictly outward since (rc)_r=D/2 and c(R)=0. Gravity 27 sharpness.tex Picard argument applies locally on any bounded U sup ball with R in a compact positive interval. All coefficient functions are locally Lipschitz there in sup norm and j≥1 spatial derivatives use only derivatives through j−1. Freeze quadratures and RHS for R, solve linear transport, bound first spatial derivatives by Gronwall, then successive sup differences by the factorial series. Higher spatial derivative bounds follow inductively, time derivatives by equations. Same estimates give continuous parameter dependence and continuation while sup U and R,1/R stay bounded on finite slabs. At x=0, (RU)_v=−θ(0), so radiation is −RU(0). As in v1, Lφ=θ/r by differentiation and infinity value. Recover μ=(r−1)/2−rc/D. The radial mass identity holds, and the remaining mass equation propagates radially from R since μ_r(R)=0 and M'=a²/(2D(R)). This gives a solution of the full exterior equations by the v1 residual argument.

## Uniform estimates

Bootstrap D≥1/2 on this chart and R≤5/4. Then c_r=D(1/2+μ)/r²>0 outside R by μ_r≥0 there, and also inside because c<0. On [0,v0], R−1=O(dα²). For A=‖a_g‖∞ one has
|τ|≤9Ar throughout.
Indeed Lτ+c_rτ=−θ/r, θ=a−∫_R^r cτ/ξ. The integral is positive as an operator on nonnegative arguments on either side, including the reversed sign inside. The supersolution 9Ar works since
rD/2−∫_R^r c ≥ r²c_r≥1/4 outside,
and inside ∫_R^r c≤(R−r)²/(4r)≤r/16, hence the difference is ≥3r/16≥1/8. Compare on finite radial domains by integrating on rays and Gronwall for positive parts. Take the outer edge larger than R. In the exterior, the positive comparison of v1 gives |φ|≤h=∫_0^v |a| and |θ|≤|a|+h by θ=a+∫_R^r c_r φ−cφ. Thus for r≥2d, backward rays stay above r/2 and damping gives |τ|≤C d²α/r. These two bounds imply
∫ τ²/r dr=O(d²α²)=O(1/d),    ∫ τ² dr=O(d³α²)=O(1)
from 2R/3 to infinity, so D improves, sup U=O(√d) and μ exterior stays bounded.

For the tail [v0,T] of length ≤S+1, h'=|a|≤Cα+h/2 by |J|≤h/2, so h+|a|=O(dα), R−1=O(1/d). The θ bound and damping now give |τ|≤C(αr+dα/r) exterior up to r=2d, and ≤Cd²α/r beyond (allow harmless overlap at 2d by enlarging constants in the initial far bound). Inside R and up to r=2 use the same radial integral formula for θ and Gronwall on this bounded interval to get |τ|≤Cdα. Thus both integral bounds persist and the bootstrap closes for all sufficiently large d. In particular the domain covers r≥1. All constants are uniform over the profile parameters.

## Transfer at the end

On the tube φ_R'=a/R+R'τ(R)/R, hence |φ_R−w|=O(α) throughout by the crude bounds. Before v0, |φ−w|≤Cαr out to r=d. Since c_r≤C/r², |φ|+|w|≤Cdα and ∫ c_r=1/2, this gives J=w/2+O(α log d) uniformly. Here w=dαG(v/d).

On the tail set B(v)=∫_{v0}^v |a| and Q(v)=sup exterior |τ|/r. Along past exterior rays |θ|≤|a|+rQ/2. Thus Q≤Cα+C∫_{v0}^v (|a|+Q), and substituting back yields |τ|≤Cαr+C B(v). Integrating φ_r and then c_r gives
J(v)=w(v0)/2+O(α log d+B(v))
since ∫_1^∞ r^−2 log r dr is finite. For sd bounded the crude bound on B gives a=−dαG(1)/2+o(dα) after d uniformly. For sd→∞, G vanishes near 1, so a_g and w(v0) vanish, and Gronwall gives a=O(α log d) on the entire tail. The taper interval costs O(δ d²α²)=o(d^−2) even under the crude estimate.

## Exact constraints

Uniformly in parameters, integration yields
I(d)=∫G²/8+o(1), radiation(d)/√d=∫G/2+o(1),
d²M(T)=(∫G'²+γ G(1)²/4)/2+o(1)
where the γ term is omitted when infinite. Take G=λ(g+ηb) with g nonzero smooth admissible, b a fixed interior smooth bump of integral 1. In the unrestricted case omit η and tune λ by continuity. For compact inputs take |η|≤small ε, and 0<λ_-<λ_+ bracketing √(8E)/‖g+ηb‖ for the entire η interval with strict margins. Radiation has opposite signs at η faces and I−E at λ faces. The rectangular intermediate value theorem gives simultaneous exact zero and exact E. Uniform asymptotics force η→0 and λ→√(8E)/‖g‖. Radiation vanishes on a neighbourhood of d since p vanishes there. Smooth admissible g approximating the minimisers in H¹ are dense by cutting near 0 and also near 1 in the Dirichlet case, then correcting mean by b if necessary. Take this limit after d→∞. No smallness of fixed E enters.
