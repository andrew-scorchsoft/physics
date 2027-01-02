# Tangent escape survives angular localization: rank-two exact joint diagnostic

D443 annex. **Positive-FI actual rank-one quotient, with a stipulated normalized conditional bosonic Gaussian fibre for one transverse scalar.** Not the full finite-C Pfaffian, actual string source or complete T-dual measure. Angular tightness alone cannot distinguish the equivariant boundary escape from the ordinary bulk integral; a transported joint observable can test the needed map.

Carron [0811.3870](https://arxiv.org/pdf/0811.3870) §2.2 gives the rank-two triangular chart and §4.1(ii) general coercivity. The corrected real quadratic scalar term is the one in SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1) C.3 (fixed FI normalization). Hwang–Yi [1704.08285v2](https://arxiv.org/html/1704.08285v2) §6.1 concerns H-saddle absence for scaled twisted partition functions, not this joint marker. D435 ANISOTROPIC-EH already gives the generic tangent escape c/2. No priority claim.

Let ζ>0,C>0 fixed, d=√2|z| tangent separation in the orthonormal coarse EH coordinate z. At d>0 rotate A,B so

    A=[[d/2,b],[0,−d/2]], B=0, I=(√(ζ−q),√(ζ+q)), J=0,
    b²=q=(√(d⁴+4ζ²)−d²)/2.

The limit d=0 is the bolt. Moment map gives bd=I₁I₂ and qd²=ζ²−q². The exact Higgs locus has transverse Hermitian h=0, since [h,A]=[h,B]=hI=0 and I is cyclic. The positive-FI normal scalar form in trace-orthonormal coordinates h=(xI+yσ₃+uσ₁+vσ₂)/√2 is

    Q=||[h,A]||²+||[h,B]||²+||hI||²,
    H=[[ζ,−q,bd,0],[−q,ζ+2q,−bd,0],[bd,−bd,ζ+q+d²,0],[0,0,0,ζ+q+d²]].

Here H is the quadratic coefficient matrix, not the worldline holonomy logarithm used in the main D443 note. Stipulate the normalized conditional scalar Gaussian law

    ν_z=(C²√det H/π²)e^(−CQ) dx dy du dv.

This does *not* assert physical determinants cancel. Spectral marks are gauge invariant, with no extra Weyl factor beyond D435's quotient density Ω_t.

Schur complement of u,v gives S=[[ζ−q+q²/ζ,−q²/ζ],[−q²/ζ,ζ+q+q²/ζ]], det S=ζ²+q². The eigenvalues of H/ζ, with q'=q/ζ, are 1+q', 1+1/q', and roots of q'λ²−(1+q')²λ+1+q'²=0. The polynomial at λ=2−√2 equals (√2−1)(1−q')² and its midpoint is at least 2, so H≥ζ(2−√2). At d→∞ q=O(d^-2), S→ζI and offdiagonal widths O(d^-1). Thus h eigenvalues approach independent diagonal N(0,1/(2Cζ)).

For holonomy U=exp(i s h), s→0, and fixed tangent macro annulus η≤t|z|≤K, no wrapping survives (Gaussian tails). For max|arg U|≤sL put a=√(Cζ)L and P=erf(a). The limiting conditional probability is P² uniformly on that annulus. Multiplying D435's cone escape density gives mass

    (c/2)[F_(a_t²,b_t²)(K²)−F_(a_t²,b_t²)(η²)] P²,

with a_t,b_t the D435 rotation coefficients, distinct from the angular cutoff a. Ordinary angular tightness is therefore consistent with nonzero tangent escape inside the near-identity chart.

## Joint moments and finite-cut compensator

Use periodic gauge invariant W_s=(4−TrU−TrU†)/s²≤Tr h², tending Tr h². Uniform coercivity gives dominated first and second Gaussian moments. With U_m=Cζ Tr h² the escape law is exponential of mean one. At finite angular cutoff L,

    E[U_m 1_(max≤L)] = P[P−2a exp(−a²)/√π],

not P². Thus U_m−1 has finite-cut residual −2a P exp(−a²)/√π, multiplying the tangent cut mass. It vanishes only as L→∞. The finite-L compensator is 1−2a exp(−a²)/(√π P). This exact difference can diagnose an inconsistent joint subtraction.

On the full angular domain,

    E exp(−C l Tr h²)=sqrt(det H/det(H+lI)),
    det(H+lI)=(l+q+ζ)(lq+qζ+ζ²)
                 (l²q+lq²+2lqζ+lζ²+q²ζ+ζ³)/q²,
    E U_m=1+qζ/(q²+ζ²).

The EH radius relation is r²=|z|²+q=√(|z|⁴+ζ²): at B=0 the U(2) tangent rotation δB=A is horizontal, of norm²=Tr AA†, giving the standard EH angular coefficient and bolt parameter ℓ⁴=ζ². Hence E U_m=1+ζ/(2r²). Euler radial e=12ζ⁴r^-9 dr=6v^-5 dv with v=r²/ζ≥1. Its compact-core marked integral is 21/10, while the escaping marked weight is c/2. The full angular and tangent limit gives 21/10+c/2. Centering by 1 removes the escape, giving 3/5 in the core. The periodic version CζW_s has the same limit by the uniform Gaussian moment bound and D435 tight signed difference.

The second moment is

    E U_m²=(2q'^6+6q'^5+15q'^4+18q'^3+15q'^2+6q'+2)
            /[(1+q')²(1+q'^2)²].

Core Euler measure in q'∈[0,1] is 96 q'^3(1−q'^2)/(1+q'^2)^5 dq'; its exact second-moment integral is 73/10−3log2. Escape E U_m²=2, so the full limit is 73/10−3log2+c. The independent boundary-free Laguerre mark 1−2U_m+U_m²/2 gives 19/20−(3/2)log2.

These normalized fibre transport benchmarks are not a calculation of normal Pfaffian/source transport. They say nothing about arbitrary jointly unbounded scalar valleys off the positive-FI locus, ζ→0 coercivity, actual continuum Fourier regulator or physical amplitude. A separate hostile AI reader passed the rank-two Hessian, EH-radius and moment checks. The accompanying symbolic script reproduces the exact algebra. No specialist validation or priority claim.
