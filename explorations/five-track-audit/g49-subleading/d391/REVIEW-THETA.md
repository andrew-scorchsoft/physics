# D391 — independent review of charge-one reconstructed theta asymptotics

1 January 2027. Review of [THETA-CHARGE-ONE](THETA-CHARGE-ONE.md) against the actual [D360 LATTICE](../d360/LATTICE.md) and [D362 NEXT-DERIVATIVE](../d362/NEXT-DERIVATIVE.md), plus two focused extensions. **Pass within the stated fixed-cutoff degree-ten reconstruction; no physical degree-eight decision.** No specialist review.

## 1. Normalisation and exact lattice geometry

D360 LATTICE (2) has two continuous four-momentum integrations, giving G(U)=(4π)^−4(det U)^−2 times the compact theta trace. D362 integrates by parts in α,β (u=α+β), retaining all outer boundaries, and derives exactly −O′(0)=∫ dc dd du [u/(u+g)]G(U), g=cd/(c+d). No extra 2 or symmetry factor is needed: the two oriented O graphs of D360 (1) have total weight one in each channel. This is the coefficient of S³ after the external S² and common tensor factors, not the physical degree-eight amplitude.

Poisson-transforming the **two** m coordinates gives (vy/(4π))/√det U; the Fourier phase is ±2πix(n·w), with relabelling w↦−w picking the positive sign. With ℓ=v/(4π), U=ℓ S exactly leaves y/√det S and exp[−πy(nᵀSn+wᵀS⁻¹w)]. The three Schwinger integrations supply ℓ³ versus ℓ^−4 from det U^-2; total constant (4π)^−4 ℓ^−1 is correct. The entire positive charge-one coefficient after stripping Q1's real exponential is therefore

    J_y(a0) = ∫_(u≥0,c,d≥a0) du dc dd
       [u/(u+cd/(c+d))] y(det S)^−5/2
       Σ_(n·w=1) exp[−πy(nᵀSn+wᵀS⁻¹w−2)],

with S=[[u+d,d],[d,c+d]]. The physical regulated quantity is (4π)^−4ℓ^−1 exp(−2πy) J_y(a0).

The exact positive-definite equality Sn=w, sign argument excluding charge-one interior points, unimodular face classification, 12 signed pairs and rank-one fixed-pair corner classification all pass on direct inspection. In particular every k≥2 has an interior solution in u=k−1,d=1,c>a0 **when a0<1**, the before-transition regulator of the report. Qualify that paragraph by this cutoff condition; the assertion is not for arbitrary a0>1. At k=1, rank-zero is impossible for finite n,w and nonzero charge; the fixed-pair rank-one argument correctly allows unbounded integer families and does not claim a uniform theorem there.

## 2. Face expansion and global tail at fixed lower cut

For unit charge on one of two inner edges choose the surviving basis and n=w=e1. Set A=c+u, B=d+u, signed off-diagonal ±u. The excess is exactly

    A+1/A−2+u²/[A²(B−u²/A)].

At A=1+X/√y, u=Z/√y, fixed B, its exponent argument y times excess is

    X²+Z²/B − (X³+2 X Z²/B)/√y + O(y⁻¹).

The linear determinant correction is likewise odd in X. At fixed A,B the hard W starts (1+B)u/B³, since at u=0 W=0 identically, and its derivatives along c,d vanish there. Gaussian integral over X∈R and Z≥0 gives coefficient (1+B)/(2π B^(5/2)) for a single signed face. Four such faces/signs in the fixed inner-cutoff integrand supply precisely Eq. (1):

    lim_(y→∞) √y J_y(a0)
     = (2/π) [2 a0^−1/2 + (2/3) a0^−3/2],   0<a0<1.

The neutral cutoff is imposed on the physical other edge d, not B=d+u. At fixed a0<1, moving its lower B endpoint by u introduces another O(y^-1/2) relative to the already linear W, and cannot change the displayed leading coefficient.

Noncompact bounds also pass. With n'=(a,b) in the two-inner-edge basis, A=c a²+d b²+u(a−b)². Near A=1 forces a finite choice of integer n' when c,d≥a0, and every non-primitive n' is excluded by n'·w'=1. Outside the A-window the positive y=1 integral bounds the exponential remainder uniformly; its finiteness was established in D362. For a=b=±1, c,d stay in a compact window, σ=u+g and the dual mismatch is uniformly separated from every integer. For Gaussian parameter t=y/σ, the sum is at most C t^−1/2 e^(−ct), as follows from a Gaussian integral comparison for t≤1 and decreasing c for t≥1. The A integration costs y^−1/2; σ integral of σ^−5/2√(σ/y)e^(−cy/σ) is O(y^−3/2). Total including prefactor y is O(y^−1). Unequal nonzero a,b give compact positive-definite geometry and a strict gap. If n'=e1 (other analogous), A=c+u and σ=d+u−u²/A is comparable to d. The j=0 term has W det S^−1/2≤C u d^−5/2 and exp(−c y u²/d). Hence d≥R contributes at most

    C √y ∫_R∞ d^−5/2 min(1,d/y) dd
       = O(y^−1/2 R^−1/2 + y^−1),  y≥R.

For j≠0, |j+u/A|≥ [a0/(1+δ)]|j|, with A≤1+δ, giving the same O(y^−1) shifted-Gaussian bound as above. This proves the noncompact extension rather than just positivity on a compact strip. The lower-eigenvalue condition deteriorates as a0→0, exactly as the original report states.

## 3. New critical cutoff transition, a0=1+η/√y

The report excludes a0=1. A scaling calculation completes this specific case, without removing the microscopic ambiguity. Hold real η fixed and take a0(y)=1+η/√y. Uniform bounds just proved remain valid with constants independent of cutoff for a0 in a fixed compact positive interval around 1. In detail, choose the same positive lower bound a_min (say 1/2) and fixed A-window for sufficiently large y; never require every cutoff a0 to lie below the window edge. If the integration region of a case is empty, its nonnegative bound is simply zero. The finite n' census, the exponential y=1 majorant computed at a_min, the Schur-gap estimate, σ comparability, shifted-Gaussian constants (use a_min/(1+δ)) and scaled neutral tail bound all persist. The near-window nonzero-unequal class remains a compact geometry without any equality, uniformly at c,d≥a_min; the equal class remains O(y^−1). Thus the scaled tail outside a compact neutral interval can again be made arbitrarily small.

For one inner charged edge, the constraint on its physical length c=A−u≥a0(y) now cuts the limiting Gaussian plane along X≥Z+η. The other edge b=d≥a0(y) tends to b≥1; use physical b instead of B to avoid treating the cutoff shift as a separate term. On finite b intervals, the linear W tends to the same normal derivative and the Gaussian dominates; the moving-edge step converges almost everywhere. The total four signed branches have exact leading coefficient

    C(η) = lim_(y→∞) √y J_y(1+η/√y)
         = (2/π) ∫_1∞ (1+b)b^−5/2 db
                   ∫_η∞ e^(−π X²)[1−e^(−π(X−η)²/b)] dX.

To see the factor, integrate Z e^(−π Z²/b) over 0≤Z≤X−η, giving b/(2π) times the bracket. The integral is positive, strictly decreasing in η (the pointwise derivative in the region X>η is negative; the integrand vanishes on its changing endpoint). Its limiting values are C(−∞)=16/(3π) and C(+∞)=0 by dominated convergence. These are **critical-layer limits**, not the coefficient at all fixed cutoffs away from 1. At precisely a0=1, elementary Gaussian integration gives

    C(0) = (1/π)∫_1∞ (1+b)b^−5/2 [1−√(b/(1+b))]db
         = (8/3−√2−asinh(1))/π ≈ 0.118118278908632.

For b∈[1,3], independent direct non-asymptotic quadrature (exact transformed Schwinger weight without Taylor expansion) at y=128000 gave four-branch coefficients η=-0.5: 0.3621289178 vs 0.3623397350; η=0: 0.09645433565 vs 0.09678267159; η=+0.5: 0.009646375763 vs 0.009683041525. The corresponding full critical-layer values for η=−1,0,+1 are 0.898273959, 0.118118279, 0.000351274472. Thus even reaching the saddle at the lower cut is a nonuniform effect; one cannot extend Eq. (1) by continuity of its coefficient through a0=1.

## 4. Singular corner lower bound when the cut shrinks, a0=β/y

For fixed β>0 and a0(y)=β/y, the rank-one corners no longer satisfy the constant positive lower eigenvalue. Here an exact rescaling gives an independent **liminf** obstruction, without claiming a global upper bound. Choose any surviving charged edge e, and a second edge as unimodular neutral basis; reverse its sign if required so the third edge is the sum. Call charged edge a, the two small edges b=B/y and h=H/y, both B,H>0. Each signed corner family has n=(±1,±m) and w=(±1,0) with common sign, m an arbitrary integer. Define A_e=a+bh/(b+h)=1+X/√y. The determinant and excess identities are

    det S=(b+h) A_e,
    nᵀSn+wᵀS⁻¹w−2=A_e+1/A_e−2+(b+h)(m+h/(b+h))².

Thus y times excess is X²/(1+X/√y)+(B+H)(m+H/(B+H))². This is checked exactly in an independent symbolic calculation. The positive prefactor y(det S)^−5/2 and dX dB dH y^−5/2 yield overall y times the bounded limiting weight. X integrates to 1 in the Gaussian; no outer cutoff on charged a prevents this. The neutral theta is Θ(s,t)=Σ_{m∈Z} exp[−π s(m+t)²]. For the corner with charged outer edge a=u, both small inner edges satisfy B,H≥β and u/(u+g)→1. For the two corners with charged inner edge a, choose b=B/y as outer u≥0 and h=H/y as the other inner edge H≥β; then g~H/y and the weight tends B/(B+H). The two small edges are interchangeable in Θ by t→1−t and m→−m−1. Each corner has two simultaneous signs, and the three physical edge regions are disjoint for finite B,H,X ranges at sufficiently large y.

Taking finite compact B,H strips bounded away from zero, finite X,m ranges, applying dominated convergence there, then exhausting these lower bounds by monotone positivity proves

    liminf_(y→∞) J_y(β/y)/y ≥
         2 ∫_(B,H≥β) (B+H)^−5/2 Θ(B+H,H/(B+H)) dB dH
       + 4 ∫_(B≥0,H≥β) [B/(B+H)] (B+H)^−5/2
                          Θ(B+H,H/(B+H)) dB dH  > 0.

Both integrals are finite: in coordinates s=B+H,t=H/s, the Jacobian s leaves s^−3/2; integrals over subintervals of t∈[0,1] are at most ∫_0^1 Θ(s,t)dt=s^−1/2, then s≥β or 2β. This result includes arbitrarily many neutral integer m in a controlled increasing-domain lower bound; it is not uniform evaluation of the full lattice. Additional corners/regions or stronger divergences could raise the liminf. In particular the fixed-a0 formula cannot be used as a uniform upper bound with a0=β/y, which would impose an unproved exchange of limits. These are genuine rank-one contributions of the D362 reconstructed positive degree-ten regulator benchmark. The complete D360 degree-eight collapse cancels before integration, so none is a genuine nonzero physical degree-eight half-order defect.

## Decision

The original theta result passes independent normalization, face and tail checks at fixed 0<a0<1. The critical cutoff layer has an exact transition coefficient. A shrinking cutoff a0=β/y exposes all three rank-one corner classes, with the rigorous positive lower bound above at order y after the instanton exponential is stripped. None transfers to the physical IIB small-area limit without the omitted short-distance, cutoff and marked-source companions. No claim of novelty, independent specialist validation, or physical full E.

Reproduction: `python check_theta_review.py` verifies the exact Schur/edge identities, series, critical cutoff integral and direct quadrature, and exact rank-one scaling with each weight. The independent proof of the original noncompact bound and the Fatou/positive-exhaustion lower bound are analytic, not inferred from the finite quadrature.
