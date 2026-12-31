# Forward spectral positivity: decision on the half-order ambiguity (D361)

**Scope.** This is an independent gapped, crossing-even forward dispersion/moment calculation, then a comparison with D295/R755. It is a mathematical consistency diagnostic only. It neither fixes the physical string amplitude nor computes a new string diagram. The positive measures below are toy forward data, not complete crossing-symmetric, partial-wave-unitary, interacting UV theories. No specialist has checked them.

Why: a genuine positivity saturation would provide an independent protection mechanism for the charge-one relative half-order term. Conversely, a positive-measure counterexample rules out an attempt to obtain that cancellation from ordinary forward positivity alone.

## 1. Forward dispersion and a sharp interval

Let $s$ denote the crossing-even energy variable (shifted to the crossing centre if appropriate). Assume a gap $s_0>0$, reflection analyticity, crossing $F(-s)=F(s)$, diagonal absorptive part $\rho(t)=\operatorname{Im}F(t+i0)\ge0$ for $t\ge s_0$, and the contour bound and subtractions necessary to write

```
 F(s)=F(0)+(2s²/π) ∫_{s0}^∞ ρ(t) dt/[t(t²−s²)].
 m_j=[s^{2j+2}]F(s)=(2/π) ∫_{s0}^∞ ρ(t)dt/t^{2j+3}.
 x=t^{-2}, R=s0^{-2}, dν = pushforward of (2/π)ρ(t)dt/t³.
 m_j=∫_[0,R] x^j dν(x).
```

The assumption excludes an independent $s^2$ contour/subtraction polynomial; with such a polynomial the statement for $m_0$ does not follow. Higher poles/thresholds that are known can be removed exactly as positive measures, and these tests applied to the *residual unknown positive measure*, not to an arbitrary finite-part renormalised coefficient. $x=0$ is a compactification of infinite energy; an atom there represents a limiting spectrum or a polynomial contour term and need not be an allowed exact finite-energy state.

For a forward photon amplitude with the usual kinematic factor behaving as $s^2$, identify $m_0,m_1,m_2$ with F⁴, D⁴F⁴, D⁸F⁴ coefficients after the same fixed channel and normalisation. This does not establish the dispersion assumptions for the actual D3 brane.

**PROVED (standard moment inequalities).** Fixed $m_0>0$ alone implies $0\le m_1\le Rm_0$, sharp in the closed moment problem. If $m_2$ is also fixed, the sharp interval is

```
                 m_2/R ≤ m_1 ≤ √(m_0 m_2),    0≤m_2≤R²m_0 .
```

The lower bound is the integral of $x(R-x)\ge0$, the upper is Cauchy–Schwarz on (1,x). The lower endpoint is a measure supported at {0,R}, with weight $m_2/R²$ at $R$; the upper is an atom of total mass $m_0$ at $\sqrt{m_2/m_0}$. Mixtures of the endpoint measures preserve $m_0,m_2$, attain the entire closed interval. If $0<m_2<R²m_0$, the lower endpoint is only an infimum for finite-energy spectra: replace 0 by $\epsilon>0$, solve the two weights explicitly $(m_2-m_0\epsilon²)/(R²-\epsilon²)$ at $R$, and take $\epsilon\to0$. Interior values are attainable. If the lowest-threshold residue is prescribed, subtract it first; the residual may have a different allowed support interval (or an open endpoint).

A direct extra test for known $m_3$ is $m_1m_3\ge m_2²$, from Cauchy–Schwarz on $\sqrt{x},x^{3/2}$. Fixed $m_0,m_2,m_3,R$ satisfy both localising matrices

```
 X = [[m1,m2],[m2,m3]] ≥ 0,
 Y = [[R m0−m1, R m1−m2],
      [R m1−m2, R m2−m3]] ≥ 0.
```

These follow by integrating $x p²$ and $(R-x)p²$ for linear $p$, and give a sharp feasibility test for moments through degree 3 in the *closed* interval by the classical truncated Hausdorff moment criterion. For higher degree use the full matrices: at degree (2d), $H_d=(m_{i+j})_{0..d}\succeq0$ and $(R m_{i+j+1}-m_{i+j+2})_{0..d-1}\succeq0$; at degree $2d+1$, $(m_{i+j+1})_{0..d}\succeq0$ and $(R m_{i+j}-m_{i+j+1})_{0..d}\succeq0$. Necessity is immediate from integrating polynomial squares with the appropriate nonnegative weights. Sufficiency of these classical tests on a *closed* interval follows by the univariate Markov–Lukács representation of nonnegative polynomials as sums of weighted squares, and finite-dimensional separation of the compact normalised moment hull. A zero residual mass means all residual moments must be zero. We do not claim a new moment theorem.

Consequently any finite collection of known moments gives sharp closed bounds by maximising/minimising the target $m_1$, with unknown moments as variables, subject to those PSD tests and linear equalities. As a dual certificate, a polynomial $P(x)=\sum_{j\in J} a_j x^j\ge x$ on the support proves $m_1\le\sum_{j\in J}a_j m_j$, and the reverse comparison proves the lower bound. Continuous support outside a known interval or missing contour terms require different tests.

## 2. Saturation is the only way positivity alone becomes an equality

For any positively weighted square matrix above, a null vector gives a polynomial that vanishes on the support of its weight. For instance $m_0m_2=m_1²$ implies all the measure is at $x=m_1/m_0$, because the variance vanishes. If $m_2=Rm_1$, all support lies at the endpoints. If all known moments already fix such a boundary spectrum, there is no deformation at fixed support and moments. The absence of extra finite-energy states is an important premise, not a consequence of supersymmetry or a Fourier coefficient.

More generally, if a PSD affine matrix $M(\delta)=M_0+\delta A+o(\delta)$ must remain positive for both signs of a sufficiently small $\delta$, then $v^T A v=0$ for every $v\in\ker M_0$. In fact the kernel–kernel block of $A$ vanishes by polarisation. For an exactly affine two-sided perturbation the kernel–range block also vanishes: if $v^TM(\delta)v=0$, PSD forces $M(\delta)v=0$. This matters when attempting to infer an equality from a perturbative null moment. A leading axion harmonic of both signs cannot be the sole first nonzero correction to a saturated inequality with no compensating mean or other harmonics at that order. But if there is positive slack of any algebraic order in $y=1/g_B$, a fixed $e^{-2\pi y}y^{-1/2}$ variation times any polynomial sensitivity is too small to fill it. Nonvanishing slack is not established by merely observing that a leading Fourier coefficient matches.

Fourier positivity does not bypass this. At fixed $y$, if support lies in a common interval $0\le x\le R(y)$ for all axions, each nonnegative polynomial $P$ has $b(\chi)=\int P(x)d\nu(x,\chi)\ge0$; its Fourier coefficients obey $|b_k|\le b_0$ and the Toeplitz matrix $(b_{j-i})$ is PSD. Taking $P=x$ or $P=R-x$ with $m_{0,k}=0$ yields $|m_{1,k}|\le\min(m_{1,0},Rm_{0,0}-m_{1,0})$. General nonnegative dual polynomials give analogous constraints. These bound the whole harmonic, not its independent half-order coefficient in an exponentially small expansion. A zero $b_0$ implies $b=0$ almost everywhere; that would force saturation, requiring independent evidence. If the support bound itself depends on axion, the second simple bound is not valid with the axion-dependent product replaced by $R(y)m_{0,0}$.

## 3. Constructive positive spectra with all but one finite moment fixed

Let $J\subset\{0,2,3,...\}$ be the finite set of known moments including 0, and choose $N=\max(J\cup\{1\})$. Take $N+1$ distinct rational points $0<t_i<1$ and fixed positive weights $A p_i$; optionally add a *fixed* threshold atom at $t=1$. Let $\sum_i p_i=1$ including that atom. The nodes in physical coordinates are $x_i=R t_i$, with $R>0$. An ordinary Vandermonde inverse yields a unique vector $v$ on the free nodes satisfying

```
             Σ_i v_i t_i^j = δ_{j1},  j=0,...,N.
```

The threshold atom has $v=0$. Reweight the free nodes by $A p_i+(D/R)v_i$. Then $m_1$ changes by exactly $D$, all other moments through degree $N$ stay fixed, and the threshold and its residue are identical. Both signs are strictly positive whenever $|D|/R<A\min_{i:v_i\ne 0}p_i/|v_i|$. This is an exact rational construction and not a claim of a unique model.

For example nodes $(1/4,1/2,3/4,1)$, equal weights $A/4$, $v=(-10,16,-6,0)$. The base moment is $m_1=5 A R/8$; $m_0=A, m_2=15 A R²/32$. Both signs of $D$ are allowed for $|D|<AR/64$. All four nodes retain positive mass, the first physical threshold (the $x=R$ atom) is unchanged. Smooth positive spectra can also be made by choosing disjoint small intervals about the free nodes and unit-mass smooth bumps instead of deltas. The finite moment matrix tends to the nonsingular Vandermonde, hence remains invertible for sufficiently narrow intervals. These measures define actual crossing-even analytic forward functions by the given Stieltjes integral, with real simple poles for the atomic models and positive forward discontinuity. They do not establish full amplitudes.

This method also works on any supplied baseline positive measure with at least $N+1$ independently adjustable, separated spectral bands away from fixed threshold data. Restrict the measure to sufficiently small disjoint neighbourhoods of distinct support points and solve the finite linear system. Its determinant tends to a Vandermonde after normalising each restricted measure. If the masses in those bands are strictly positive, both signs are realised by sufficiently small bounded multiplicative changes. Exact restrictions on *all* masses/residues or on infinitely many moments are materially different: compact-support full moment data determine the measure by polynomial density, and $\{m_j:j\ne1\}$ even determines $m_1$ (approximate $x$ uniformly by polynomials in $x^2$ on $[0,R]$).

## 4. Matching perturbative data and leading instanton coefficients

First, without using a modular construction, let $D(\chi,y)=\lambda y^{-1/2}e^{-2\pi y}\cos(2\pi\chi)$. This alters precisely the toy $m_1$ at charge ±1 by $\lambda/2$ at half order, with no change in any perturbative coefficient and no change in previously fixed leading harmonics. If $AR$ has only power/log-scale behaviour and the baseline has positive weight margin, this eventually respects positivity for *every* finite $\lambda$, either sign, even arbitrarily large in magnitude. This toy is periodic, not in general modular.

After the blind derivation, D295/R755 was read. Its exact real-analytic modular scalar $H_r=y^{12}(\Delta\overline{E_4^3}+\overline{\Delta}E_4^3)/E^{nh}_{12+r}$ has charge-one Fourier coefficient $y^{-r}e^{-2\pi y}[1+o(1)]$, leaves all algebraic/logarithmic perturbative data alone and changes no fixed-charge leading coefficient. Its symmetry credentials and limited linearised supervertex claim are in [SYMMETRY.md](../SYMMETRY.md) (path relative to intended D361 folder). The measure construction can make this same deformation compatible with forward positivity.

**An explicit globally positive modular toy, without assuming the physical gap.** Let $B(\tau)=C+N E_0(\tau)>0$, where N>0 fixes the chosen D⁴F⁴ normalisation. In the D358 convention
```
 E0 = −log(√y |η|²) = πy/6 − (1/2)log y + Σ_{k≥1} σ_{−1}(k)(q^k+qbar^k).
```
A sufficiently large constant $C$ makes $B>0$ because the modular scalar is continuous on the compact noncusp domain and grows positively at the cusp. This is a toy choice of the finite constant; not an asserted physical subtraction. Choose $A>0$ constant, choose any fixed rational nodal weights as in §3, let $\alpha=\sum p_i t_i$ and use the common threshold parameter $R(\tau)=B(\tau)/(A\alpha)$. Thus the undeformed mean is exactly $B$, all-charge leading Fourier divisor coefficients are exactly those of the modular log, and the lower F⁴ moment is constant. This threshold is not asserted to be the string one; importantly, it need not be axion-independent. In canonical variables a constant $R$ with constant $A$ would be impossible for $B\sim y$.

Take $0<\epsilon<\min_{i:v_i\ne0}p_i/|v_i|$, and define

```
    D_λ(τ)= ε A R(τ) tanh[ λ H_(1/2)(τ)/(ε A R(τ)) ] .
```

This smooth real modular scalar obeys $|D_\lambda|<\epsilon AR$ everywhere, so all nodal weights stay positive at all finite coupling, with any real $\lambda$ (including either sign without smallness restriction on $\lambda$). The gap and each known moment other than target are identical to the undeformed spectrum, as are the $m_1$ perturbative terms and leading coefficients at every fixed charge. The factor $R\sim y$ controls expansion; the extra terms from tanh have at least three factors of $H_{1/2}$ and two inverse factors of $R$. Using the weighted Fourier norm $\sum|a_k|e^{2\pi(y-1)|k|}$ as in R755, $H_{1/2}=O(y^{-1/2})$, $R^{-1}=O(y^{-1})$ in that norm at large $y$ (invert its nonzero mean by the convergent geometric series). Thus $D_\lambda-\lambda H_{1/2}=O_\lambda(y^{-7/2})$ in the weighted norm, and its coefficient at any fixed $k\ne0$ is $O_\lambda(y^{-7/2}e^{-2\pi |k|y})$, too small to affect the leading coefficients or the specified charge-one half-order. The zero mode is beyond all algebraic/logarithmic orders by uniform pointwise exponential smallness, rather than by the weighted norm alone. This is a constructive positive countermodel at the level of *forward* dispersive moments plus scalar modularity. It keeps any finite list of *its own* other coefficients fixed, not an assertion it fits a supplied string spectrum. Known masses or thresholds would have to be imposed independently. Fourier harmonic coefficient of a positive measure is itself signed; topology-by-topology positivity is not supplied by the optical theorem.

## 5. Physical obstruction and repo connections

The real D3 amplitude is not gapped: massless worldvolume states and closed-channel gravity are present. At D⁴F⁴, massless threshold logarithms and local finite-part subtraction matter. The optical theorem applies to the full diagonal physical amplitude; splitting off its nonanalytic terms, changing the finite subtraction scale, excluding reducible bulk exchange, or fixing each instanton charge does not automatically leave a positive residual. G50 (Angular moments of soft forward amplitudes) has an analogous warning: the large semicircle can cancel a positive absorption integral when the contour doesn't vanish. R718 gives an analogous Gram/PSD feasibility test plus explicit converse for linear exchanges, not a proof of an S-matrix completion. Neither provides the missing positive finite-part representation or saturation.

The actual data needed for a positivity protection argument are therefore:
- an independently justified positive diagonal dispersion representation for the *same* common hard local coefficient (including exact treatment of IR and contour),
- its lower moments, gap/support bounds and any fixed spectral contributions, in one physical normalisation,
- a saturation/null-vector identity or a bound whose slack is within the exponentially small desired half-order, rather than polynomially larger.

No such identity is derived here. A weak-coupling gap that moves with moduli may be dealt with pointwise, but one must prove uniformity before extrapolating through gap closure. Equating positivity sector by sector, removing positive discontinuities by a finite counterterm, or assuming zero slack from the protected F⁴ coefficient are invalid shortcuts. The independent D360 tensor/UV calculation remains logically necessary unless new physical constraints supply these missing premises.

**Status:** KNOWN classical moment inequalities; PROVED within the stated toy class explicit positivity-compatible all-leading-data-preserving deformation (building on R755 rather than a novelty claim); physical half-order UNDETERMINED. No claim meets the project's breakthrough bar. Exact rational and Fourier checks: `check_d361_spectral.py`. The closest internal sources read: D295/R755 SYMMETRY.md, R718 EXCHANGE.md, G50 registry summary; separate D361 prior-art agent covers literature search. No physical parameter values or finite subtraction have been inferred here.

**Reproduction:** exact rational sharp-interval/PSD/Vandermonde checks pass for degrees 2–8; numerical modular S,T checks pass at a transformed interior point; charge-one rescaled coefficient for λ=100 is 99.999999990593, 100.0, 100.0 at y=3,4,5 respectively (55 decimal digit working precision; truncated q/Bessel series, not an interval certificate). All nodal weights and preserved moments checked across 64 axion samples for both signs.

Independent review: the tanh remainder has uniform real-axion size O(y^-7/2 exp(−6πy)); the changed neutral target mode begins with λ·1440 y^-1/2 exp(−4πy), not exactly zero. The claimed fixed other moments and all perturbative/leading fixed-charge data are unaffected. See [AUDIT-SPECTRAL](AUDIT-SPECTRAL.md).
