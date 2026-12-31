# D364 — a charge-one primitive dual-string orbit and opposite-chirality soft detector

31 December 2026. Independent mathematical constraints on a possible string-side route. **Decision:** duality plus the perturbative F1 disk cannot determine the half order, even if one assumes a real radial primitive-orbit completion; an explicit small-argument seed changes it. A further exact conditional opposite-chirality double-soft observable isolates the unknown coefficient, rather than inferring it from the known R² and D²RF² rows. No physical string amplitude, nonlinear completion or specialist verification established.

## 1. Exact frame and primitive orbit

Use τ=x+iy, y=1/g_B. In [Schwarz hep-th/9508143](https://arxiv.org/pdf/hep-th/9508143), [hep-th/9601167 (2.11)](https://arxiv.org/pdf/hep-th/9601167), the Einstein-frame primitive-string tension has factor `|p−qτ|/√y`; the same result follows by the usual SL(2,Z) transformation of the F1 tension. Choose an integral determinant-one matrix with lower row `(−q,p)` (Bezout, since gcd=1). Then

`y'=Im γτ=y/|p−qτ|²`, `g'=1/y'=|p−qτ|²/y`.

The q=1 orbit samples `y'≤1/y`, i.e. **strong**, not weak, F1 coupling even when original y is large. General primitive orbits with q≥1 have `y'≤1/(q²y)`. A tree-level power of the F1 tension does not calculate the physical amplitudes in those transformed strongly coupled sectors. See [SWY 2602.21281v1 §5](https://arxiv.org/html/2602.21281v1#S5) for the proposed modular image sum and their own unprotected-coupling qualification. We do not assume that image sum over physical scattering states is valid, or that interactions, measure, overlapping states and continuum have been included.

For a real radial seed F(u), assume a primitive weight-zero orbit ansatz, not a law of scattering:

`P_F(τ)=F(y)+Σ_{q≥1} Σ_{p∈Z,(p,q)=1} F(y/|p−qτ|²)`.

This sums lower rows modulo sign exactly once: q=0,p=1 identity, q>0 arbitrary coprime p. Cosets of the left parabolic stabiliser Γ∞ (translations and −identity) match these rows. F depends only on Im γτ, so the ambiguity of the upper row does not change it. Right multiplication by SL(2,Z) permutes the terms. For F=O(u^{1+δ}) near zero at fixed finite y, the orbit converges absolutely by comparison to the rank-two lattice; the specific seed below decays faster. No multiplicity two, zeta factor or finite cutoff can silently be added. The tree seed proportional to u is one of the divergent cases, requiring the usual regularization as in SWY; our **additive** deformation is absolutely convergent and does not change that subtraction.

Let `R_q(k)=Σ_{p mod q,(p,q)=1} e^(−2πikp/q)` be the Ramanujan sum (`R_q(1)=μ(q)`, `R_q(0)=φ(q)`). Group p by mod q and unfold the integral over x. Exactly for nonzero k,

`[P_F]_k(y)=Σ_q R_q(k) I_{q,k}(y)`,
`I_{q,k}(y)=∫_R F(y/[q²(t²+y²)]) exp(−2πikt)dt`.

The zero Fourier term has the extra F(y). All unfolding interchanges follow from absolute convergence (integrated absolute values here). For monomial F(u)=u^s, Re s>1, k=1 the integral gives

`[P_F]_1(y)=2 π^s √y K_{s−1/2}(2πy)/[Γ(s)ζ(2s)]`.

Derivation: t=y z, Fourier-transform `(1+z²)^−s` by the Laplace Gaussian, evaluate Bessel integral, and sum μ(q) q^-2s. Its leading positive-charge envelope has integer inverse-y corrections even for fractional s, since the Bessel order is fixed. Any finite linear combination of such monomials has no half correction after the leading envelope is fixed, and a uniformly summable expansion with corresponding Bessel remainder bound would work too. The condition is a **global complex/Fourier remainder bound or actual seed**, not a formal real-u weak-coupling expansion. The contour near t=−iy magnifies the otherwise tiny strong-cusp seed contribution.

## 2. Explicit countermodel in the orbit itself

Take `a,b>4π` unequal and define

`F(u)=u exp(−π/u)[exp(−a u)−exp(−b u)]`.

It is real analytic, exponentially flat at both ends (thus invisible to every perturbative algebraic/logarithmic coefficient of the seed). The orbit converges. For q=1, k=1 complete the square and shift the contour to `t=−iy+√y z` with z on R+i d, d>0 fixed, y>d². Poles at t=±iy are not crossed. The integrand is analytic in this strip and the horizontal connecting ends vanish by Gaussian decay; `a,b>0` and Re(1/(t²+y²))>0 there bound the extra exponentials. Exactly

```
u = 1/[√y z(−2i+z/√y)],
exp(−π/u) exp(−2πit) = exp(−2πy) exp(−π z²),
u(exp(−au)−exp(−bu))=(b−a)u²+O(u³).
```

The small-u expansion on the shifted contour is uniform since `|z|≥d`, `|−2i+z/√y|≥2−d/√y`. Gaussian decay controls all integrals and the difference between the limiting and exact denominators is O(y^-1/2) after the leading scaling (use the difference of reciprocal factors, bounded by a constant times |z|/√y). Integration by parts along the shifted line gives

`∫_(R+i d) exp(−πz²)/z² dz = −2π ∫_(R+i d) exp(−πz²)dz=−2π`.

The factor from `(-2i)^−2` is `−1/4`. Therefore

`I_{1,1}(y)= e^(−2πy)[(π/2)(b−a)y^−1/2+O(y^-1)]`.

For q≥2 shift t to R−iy/q², safely between the poles. Complete the square; the exponential is `exp[−π y(q²+q^-2)] exp[−πq² X²/y]`, and `|u|≤16/(15 q² y)` there, Re u>0. The bound `|e^-au−e^-bu|≤|b−a||u|` follows by integrating the parameter a to b. Thus

`|I_{q,1}|≤(b−a)_abs(16/15)² q^-5 y^-3/2 exp[−π y(q²+q^-2)]`.

All q≥2 are exponentially smaller. The primitive orbit changes the relative half correction arbitrarily (multiply F by any real coefficient) with **zero change to charge-one leading coefficient**, and with no seed perturbative asymptotics changed. It is different from D295/R755's direct modular scalar deformation; here the effect is explicitly inside the radial primitive-orbit ansatz.

### Neutral compensation, nonzero modes and analyticity

Uncompensated F has an undesired charge-neutral `e^-πy` sector. Do not mistake it for the physical I–anti-I action `e^-4πy`. Define

```
T_F(u)=u∫_R F(1/[u(1+t²)])dt = √u∫_R F(1/[u+s²])ds,
S_F(u)=Σ_(q≥1) φ(q)/q² T_F(q²u),
w(u)=exp[−B e^(−Cu)/u²], B>0, C>3π,
G(u)=F(u)−w(u) S_F(u).
```

`[P_F]_0=F(y)+S_F(y)`. For real positive u, explicit seed obeys `|F(1/z)|≤exp(−πz)/(min(a,b)e)` by maximizing `x e^-a x`; hence `|T_F(u)|≤√u e^-πu/(min(a,b)e)`, and `|S_F(u)|≤1/(2 min(a,b)e)` by `φ(q)≤q` and the decreasing Gaussian integral sum. For large u, the difference of exponentials instead gives `T_F=O(u^-3/2 e^-πu)` and the same bound for S. For complex u in the right half-plane, the explicit representation of `F(1/[u+s²])` is analytic and uniformly dominated on compact subsets, since Re `1/(u+s²)>0` and `|u+s²|` bounded below. The q sum converges locally normally by `exp(-π q² Re u)`. Thus T and S are real analytic on u>0. On a fixed small sector around the positive axis, the same uniform bound S=O(1) as u→0 follows from the Gaussian estimate (the quantity `|1/z| exp[-a Re(1/z)]` is uniformly bounded there). The total seed G decays at small u and large u, and its orbit is real analytic: in a sufficiently small complexified neighbourhood of any real (x,y), all `u_{p,q}` remain in that sector uniformly with `|u|=O((p²+q²)^-1)`; the exponentially small terms then converge normally. In particular there is no need to invoke an analytic bump in τ with compact support.

Now exactly

`[P_G]_0(y)=F(y)+(1−w(y))S_F(y)−S_(w S_F)(y)`.

For y→∞, `F(y)=O(poly e^-4πy)`, `1−w(y)=O(e^-Cy/y²)` and `S_F(y)=O(y^-3/2 e^-πy)`. At small positive u, `|w(u)S_F(u)|≤const exp[-B/(2u²)]`. Thus the latter term and every charged Fourier component from the compensator are super-exponentially small at the weak cusp, by the absolute integral bound. Explicitly, since `u≤1/[q²y(1+t²)]` in its ordinary real orbit integral, `exp[-B/(2u²)] ≤ exp[-B q⁴y²(1+2t²)/2]`; integration bounds each by a polynomial prefactor times `exp[-B q⁴y²/2]`, uniformly in Fourier charge. Consequently the compensator removes the forbidden neutral scale **through** action 4π without changing *any* fixed Fourier-charge leading or half-power coefficient from F. This statement does not claim exact higher neutral-action spectrum or a physical instanton–anti-instanton amplitude.

The script numerically checks the explicit kernel and saddle contour. For convenience its compensation bound uses the slightly weaker gate `w_test=exp[-B e^-Cu/u]` with `B=40π,C=4π` (also valid for the displayed stronger w at u≤1). It bounds the difference at charge 1 by `C0 y sqrt(π/B_eff) exp[-(B_eff−2π)y]/[1−exp(-3B_eff y)]`, `C0=1/(2a e)`, `B_eff=B exp[-C/y]`. Thus it verifies numerical values **both with and without** compensation by bounding the difference below the displayed precision, rather than subtracting two extremely tiny oscillatory numbers. For a=4π+1, b=4π+3, scaled coefficient `sqrt(y) exp(2πy) [P_G]_1` approaches π slowly as expected from the large seed parameters:

| y | scaled q=1 | absolute q≥2 error bound | abs compensator error bound |
|--:|--:|--:|--:|
| 8 | −0.0495942861606704 | 1.6e−24 | 4.5e−71 |
| 64 | 0.580644668330267 | 3.1e−178 | 5.0e−2697 |
| 1024 | 2.19735261763194 | 4.7e−2799 | 2.3e−52409 |
| 16384 | 2.88154907148187 | 6.7e−44714 | 2.0e−848763 |
| 65536 | 3.00946750145039 | 3.8e−178838 | 4.8e−3397112 |

The numerical quadrature itself is high precision, not interval-certified; the analytic bounds are independent of it. The explicit F may change other fixed leading charges (its compensated part does not); the all-charge extension in `ALL-CHARGE.md` gives an independently constructed seed if imposing those further data. Neither is a physical spectral or string-state completion.

## 3. A physically specific opposite-chirality soft detector

The existing bottom-scalar ladder (D313/D346/D353) has leading soft multiplication dominated by differentiation of `e^{2πiτ}`. A same-*opposite*-chirality top-scalar ladder has a different property. Use the weight-zero neutral helicity amplitude in Einstein-frame canonically transported fields, and write its charge-one coefficient as `f=e^{2πiτ} A(y)`. Define the antiholomorphic modular covariant derivative on weight `(−n,n)` by

`B_n=−i y ∂barτ+n/2`.

For f of weight zero, `B_0 f=e^{2πiτ}(y A'/2)`. Each B raises the antiweight by one; for a monomial `A=y^-r`,

`B_(m−1)…B_0 (e^{2πiτ} y^-r) = 2^-m (-r)_m e^{2πiτ} y^-r`.

In particular the same-chirality opposite double-soft derivative is

`B_1 B_0 f=−y² ∂barτ² f−i y ∂barτ f`.

It is the target-space covariant Hessian `−y² ∇barτ ∂barτ f` because the axiodilaton hyperbolic metric has `Γ^barτ_barτbarτ=−i/y` (the overall scalar metric scale cancels). It **annihilates** r=0 and r=1 monomials and retains r=1/2 with coefficient `−1/16` (compare single B_0 coefficient `−1/4`). Thus if the properly subtracted and physically transported two-top scalar soft insertion is indeed this covariant Hessian, it gives a direct filter for the first half-power without needing to subtract either the leading holomorphic or ordinary g_B coefficient. Terms with log y require the corresponding derivative polynomial; e.g. r=0 log y does not vanish, and a nonuniform or nondifferentiable asymptotic remainder invalidates the extraction. No such remainder estimate or completed soft transport is supplied here.

For canonical bulk waves in the string-frame convention of D313 the per-soft-insertion factor also contains a known κ proportional to g_B; after stripping these factors the above Hessian measures the ratio. In that convention the relative g_B^(5/2) two-top component is where a relative g_B^(1/2) local correction appears. This is different from claiming the original half-order disk itself gives a top-scalar correction at half-order. Other frame/connection factors must be transported before comparison; at weight zero the opposite-helicity photon phases cancel. A local perturbative coefficient protected at lower derivative cannot determine this new anti-soft amplitude.

At generic finite momenta the component with four photons ++-- and m top bulk scalars has Grassmann degree `8+8m`, saturating the upper bound `16+8m−8` of the eight preserved derivative supercharges (cf. D347 scalar-null and [Lin–Shao–Wang–Yin 1503.02077](https://arxiv.org/pdf/1503.02077), §2). Hence it is an anti-MRV Grassmann structure, related by Grassmann Fourier/CPT to a bottom-scalar MRV amplitude in the **opposite** instanton sector. This does not constrain its overall kinematic function by the lower-multiplicity protected probe or by same-charge bottom coefficients. A local solution for the unknown independent D4F4 coupling exists at linearized level (SWY §5; D295/R755 explicit mixed-scalar D-term). For example the already-established H_(1/2) modular deformation shifts the Hessian coefficient by `−1/16` times its arbitrary normalized leading half shift. Thus neither exact protected F4, R², D²RF² nor their modular derivatives remove the omitted-pair discrepancy by symmetry alone. They provide true lower calibrations, and the direct two-top amplitude would be a valuable independent source test **if computed** at the matching order with the common hard subtraction. No computation of that amplitude is claimed.

The D345 oscillator no-secondary-power result, D356 crossed-helicity elimination and D353/D347 protected probes remain strong within their explicit regular geometric/source class. The orbit countermodel cannot identify an actual missing world-sheet contact, but excludes a shortcut that assumes the strong F1 sector known from the weak F1 disk. The opposite soft detector addresses the physical full coefficient, including any local hard discrepancy, only through a new amplitude/transport calculation. No physical zero or nonzero half-order value follows here.

**Reproduction:** `python check_orbit.py`; convergent monomial Bessel transform, complex-contour integral, moderate/large-y extrapolation with all charge-one q-tail and compensator bounds, and exact symbolic one-/two-top derivative tests. No claim of priority or numerical simulation of string diagrams.
