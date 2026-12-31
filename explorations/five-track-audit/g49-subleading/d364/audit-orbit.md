# Independent all-charge radial orbit audit

**Verdict:** the charge-one seed, all-fixed-charge countermodel and neutral gate in D364/ORBIT-SOFT and ALL-CHARGE are mathematically valid. An independent direct real Gaussian–Laplace unfolding avoids the potentially delicate residue/contour crossing argument for the all-charge construction. No physical positivity, string-state completion, uniform-in-charge transseries control, nonlinear supersymmetry or actual D4F4 half-order value follows.

## 1. Primitive orbit and exact integral

Write u=y/[(p−qx)^2+q²y²]. The q=0 term p=1 is the identity seed; q≥1 sums over gcd(p,q)=1 once. Group p by its residue mod q and unfold x, with t=x−p/q (up to sign, which has no effect for even real kernels). The nonzero charge coefficient is

    P_F[k] = Σ_{q≥1} R_q(k) I_{q,k},
    I_{q,k} = ∫_R dt F(y/[q²(t²+y²)]) e^(−2πikt),

where R_q(k)=Σ_(p mod q,coprime) e^(−2πikp/q) is the Ramanujan sum, |R_q(k)|≤q. This convention has no 1/q outside I because t=x−p/q. With t'=qt one obtains the equivalent coefficient R_q(k)/q multiplying the integral with Fourier frequency k/q, not an additional multiplicity. The identity term is absent from k≠0.

For the real Laplace seed in ALL-CHARGE,

    F_raw(u)=∫_0∞ dℓ L(ℓ) exp[−(π+ℓ)/u],

where L(0)=0, L'(0)=α, L and derivatives at most linear, use real Gaussian integration directly. Fubini is justified by the integrable absolute bound |L(ℓ)|≤Cℓ and exp[−q²(π+ℓ)(t²+y²)/y]. The result for every fixed k≥1, q is exactly

    I_{q,k}(y)=√(π y)/q ∫_0∞ dℓ L(ℓ)/√(π+ℓ)
                 exp[−y φ(ℓ)],
    φ(ℓ)=q²(π+ℓ)+π² k²/[q²(π+ℓ)].

The useful identity φ−2πk=(q²(π+ℓ)−πk)²/[q²(π+ℓ)] is nonnegative. This is an independent proof not depending on a contour crossing of a branch point.

- q²<k: the unique interior minimum is ℓ*=π(k/q²−1)>0, φ*=2πk, φ''*=2q⁴/(πk). Laplace's method gives the prefactor √(π y)/(q√(π k/q²)) × √(2π/(y φ''*)) = π/q². Continuity of L suffices for the leading limit; its polynomial growth is controlled by linear growth of φ at infinity. Therefore e^(2πky) I_{q,k}→(π/q²)L(ℓ*), exactly as in ALL-CHARGE. If L(ℓ*)=0 the corresponding leading envelope vanishes. No uniform expansion when k or q grows simultaneously with y is claimed.
- q²=k: the endpoint is stationary, and exactly φ=2πk+q²ℓ²/(π+ℓ). Use L(ℓ)=αℓ+O(ℓ²), ℓ=z/√y. The endpoint coefficient is

      I_{q,q²}=e^(−2πq² y)[πα/(2q³) y^-1/2 + O_q(y^-1)].

  Indeed √(π y)/q times dℓ L(ℓ)/√(π+ℓ) gives α z/(q√y) dz at leading order; ∫z e^(−q² z²/π)dz=π/(2q²). For an error estimate split ℓ≤1 and ℓ>1; on the former e^(−q² z²/(π+1)) dominates the Taylor remainder, on the latter φ−2πk has a positive minimum and grows at least linearly eventually. This both proves L(0)=0 gives no leading envelope and supplies the charge-one half coefficient πα/2 (base α=1/π gives 1/2).
- q²>k: φ'(ℓ)≥q²−k²/q²>0. For fixed k and all sufficiently large q it is ≥q²/2 uniformly for ℓ≥0, so with |L(ℓ)|≤Cℓ,

      |I_{q,k}| ≤ 4 C q^-5 y^-3/2 exp[−πy(q²+k²/q²)].

  This follows by integrating ℓ exp(−yq²ℓ/2); the √π cancels the 1/√(π+ℓ) upper bound. The remaining finite q²>k have their own positive φ' lower bound and strictly larger exponent than 2πk. Even multiplying by |R_q(k)|≤q leaves a summable q^-4 upper bound with exponential tail. For each fixed k, after scaling by e^(2πky) the entire infinite q²>k tail tends exponentially to zero. Thus the finite leading sum derived by the original contour method is justified.

The original **explicit** two-exponential seed F(u)=u e^-π/u(e^-au−e^-bu) can also be checked by its charge-one shifted contour: t=−iy+√y z, z∈R+i d, gives u=1/[√y z(−2i+z/√y)]. For large y, Re u≥0 and |u|≤const/(√y |z|). The exponential difference ≤|b−a||u| for positive a,b, and y|u difference| is bounded by const/|z|². Dominated convergence gives y u²→−1/(4z²); integrating derivative d(e^-πz²/z)/dz yields ∫_(R+i d)e^-πz²/z² dz=−2π. Thus the charge-one coefficient π(b−a)/2 is correct. In this rescaled t convention q≥2 shift t→t−iy/q², bounding |u|≤16/(15q²y), and gives the same q^-5 Gaussian bound as ORBIT-SOFT. This explicit seed need not preserve all leading k>1; the Laplace recursion does.

## 2. Recursive L and linear growth

Let l(z)=L(π z). Base z(1−16z²)^4 on [0,1/4] is C³ at its upper endpoint, with l'(0)=1 on the positive half-line. Translated bump (1−64z²)^4 on |z|≤1/8 is C³ with vanishing first through third derivatives at support boundary, equal to 1 at center and bounded in absolute value by 1. Supports do not intersect. At n=k−1≥1 the leading q=1 coefficient is l(n) while every q≥2 with q²<k samples z=k/q²−1≥0, at most (n+1)/4−1<n/4. These values are already fixed because all later supports start ≥n+7/8. Set the new bump height to

    l(n)=−Σ_(2≤q, q²<n+1) R_q(n+1) l((n+1)/q²−1)/q².

This exactly cancels the finite leading sum for every k≥2; k=1 interior sum already empty. If the preceding function obeys |l(z)|≤C(1+z), then the next |l(n)|≤C(n+1)Σ_(q≥2) q^-3 =C(n+1)(ζ(3)−1)<.203 C(n+1). On the entire nth support, 1+z≥n+7/8, so the same bound holds there; induction starts with finite C for the base. All derivative norms up to degree 3 are bounded by fixed bump derivative maxima times the height, hence linear growth. Supports are locally finite, giving a C³ real L with α=1/π. The Laplace integral is analytic for Re(1/u)>0 regardless of L not being real-analytic. No finite interpolation extrapolation is involved. No critical hidden assumption of bounded total bump measure; linear growth suffices for the integrability.

## 3. Neutral cancellation and gate convergence

The raw Laplace transform grows at most O(u²) as real u→∞. For complex z=1/u in a fixed sector |arg z|<θ<π/8, the estimate |g(z)|≤C'/(Re z)² holds by |L(ℓ)|≤Cℓ. Define the gate w(u)=exp[−B e^-Cu/u²], B>0,C>4π, F0=(1−w)Fraw. Then

    F0(1/z)=[1−exp(−B e^(−C/z) z²)] e^(−πz) g(z).

At small |z| in the sector the square-bracket factor is O(|z|² exp[−C Re(1/z)]) by the elementary exponential difference bound. At large |z|, Re(e^-C/z z²)≥c |z|² uniformly on a closed smaller sector, so the square bracket is bounded. Intermediate compact annuli are controlled by analyticity. Thus F0(1/z) has a global bound C0 exp(−π Re z) in that sector and a stronger bound C1 |z|^-2 exp(−π Re z) at large |z|. On the positive axis at u→∞, F0(u)=O(e^-Cu), while at u→0 its difference from Fraw is superflat.

The neutral unfolding is T_F(u)=√u∫_R F(1/[u+s²])ds, S_F(u)=Σ_(q≥1) φ(q)/q² T_F(q²u). Analyticity in a smaller sector follows from the above majorant since u+s² stays inside it and the principal square root is analytic there. Then

    |T_(F0)(u)| ≤ C0 √|u| exp(−π Re u),
    |S_(F0)(u)| ≤ C0 √|u| Σ_q exp(−π q² Re u)
                  ≤ (C0/2) sqrt(|u|/Re u).

The last inequality is the comparison with the decreasing Gaussian's integral from 0 to infinity; it is uniformly bounded in that sector. The q sum is also locally normally convergent. At u→∞ on positive real axis the stronger large-z estimate gives T,S=O(u^-3/2 e^-πu). The same argument for the simpler explicit ORBIT-SOFT seed uses |F(1/z)|≤ exp(−πz)/(min(a,b)e) on R_+ and its sector analogue via |1/z|exp[−a Re(1/z)] bounded.

Now F_final=F0−w S_(F0). Its neutral orbit coefficient satisfies exactly

    [P_Ffinal]_0 = F0(y)+(1−w(y)) S_(F0)(y)−S_(w S_(F0))(y).

First term O(e^-Cy); second O(y^-7/2 e^-(C+π)y); third super-exponential in y, as follows. For any small positive u≤1/y, e^-Cu≥1/2 at sufficiently large y, so both wFraw and wS are bounded by a constant times exp[−B/(2u²)]. With t=yv and u=1/[q²y(1+v²)], their Fourier integrals are bounded in absolute value by

    C0 y exp[−Bq⁴ y²/2] ∫ dv exp[−Bq⁴ y² v²]
         = C0 sqrt(π/B) q^-2 exp[−Bq⁴y²/2].

Multiplying by |R_q(k)|≤q and summing gives O(exp[−B y²/2]), absolute bound independent of k. This proves for **each fixed k** that both gates preserve every leading envelope and the k=1 half-order limit after scaling; it is not a uniform-in-unbounded-k relative estimate. It also proves no neutral added action below 4π, while leaving other neutral transseries constraints open. The seed itself contains e^-πu asymptotics in its final compensator at large u; that is exactly why its identity orbit term cancels the undesired neutral e^-πy from the other images. The *total orbit* has the claimed suppressed neutral sector; do not say the individual final seed lacks all such exponentials. All algebraic/logarithmic perturbative terms of both seed and orbit are unchanged.

Finally F_final is analytic on a sufficiently small sector of u, bounded at u=0 by exp[−π Re(1/u)] times polynomial plus superflat terms. In complexified x,y near any real point y>0, the denominator (p−qx)^2+q²y² is a uniform small relative perturbation of a positive-definite real quadratic form in (p,q). Hence every lattice u lies in that sector in a sufficiently small common neighbourhood and |u|=O((p²+q²)^-1) uniformly for large rows. Normal convergence proves real analyticity of the resulting real modular scalar; no nonanalytic cutoff in the final modular coordinate is introduced.

## 4. Reproduction and scope

See check_audit_orbit.py for an independent Gaussian-Laplace integrator on the compact piecewise polynomial L supports, plus exact recursive coefficient checks. This confirms convergence to the charge-one half coefficient and cancellation of selected higher leading envelopes numerically with the real integral, not the original contour implementation. The proof above controls the entire fixed-k q-tail and exact infinite recurrence, so numerical finite truncation is not used to claim an all-charge theorem.

This is a mathematical underdetermination even within an assumed radial primitive-orbit ansatz, with strong and weak algebraic perturbative expansions, all fixed leading charge data and neutral scale exclusion below action 4π. It is not a physical dual-string sum, positivity model, uniform transseries, claim of priority or determination of the physical half-order.

Numerical reproduction: charge-one scaled coefficient at y=1024,4096,16384 is 0.4976059491, 0.5013846790, 0.5013283300, with exact limiting value 0.5. At y=65536 the scaled leading-envelope sums at k=10,18,26 are −9.87e−5, −1.71e−4, −7.19e−5, versus individual sector magnitudes 0.01608, 0.01553, 0.00453. Initial finite-y test using tolerance 0.001 at y=4096 was too strict (k=10 residual −0.001425, while the largest sector ≈0.01607); extending to y=65536 passed. These finite-y values are not exact zeros; the exact recurrence cancels only the leading envelopes. No failed analytic assertion was suppressed.
