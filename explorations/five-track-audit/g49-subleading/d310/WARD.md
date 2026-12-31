# D310 independent alternative: exact finite-source quotient and BPS one-loop prefactor obstruction
31 December 2026. Read merged #159. No repository edits. The following is an exact reduction and a diagnostic of the missing physical matching, not a calculation of the complete string coefficient.

## Exact finite source in the six-monomial class
The #159 moment quotient admits a source-independent canonical representative
```
f_can = p2 r³ + (p1−3p2) r + (p0−p1+p2)/r.
```
It has identical p0,p1,p2 to the original six coefficients and hence differs only by the three all-source null directions. For m=|J|/2, normalized shifted Gaussian exp(−|W−J/2|²)/π^(3/2), direct angular integration gives
```
E[1/r] = erf(m)/m,
E[r]   = (m+1/(2m)) erf(m) + exp(−m²)/√π,
E[r³]  = (m³+3m+3/(4m)) erf(m)+(m²+5/2) exp(−m²)/√π.
```
Therefore the exact first-order response G=δZ/(ε Z0), equivalently the first-order log response, is
```
G(m) = [p2 m³+p1 m+(p0−p1/2+p2/4)/m] erf(m)
      + [p2 m²+p1−p2/2] exp(−m²)/√π .
```
Limits: G(0)=2p0/√π; lim G/m³=p2; when p2=0, lim G/m=p1. In the polynomial class, this is an alternative way to match all three invariants without differentiating off-shell low-source amplitudes.

If p0=p2=0, G=p1[(m−1/(2m))erf(m)+exp(−m²)/√π]. The four-source relative response is still ε(32/(15√π))p1; the residual p1 corresponds exactly to r−1/r. The first two small-m terms are p1/√π(4m²/3−4m⁴/15). An exact source Ward identity needs to remove this whole function, not merely its vacuum value.

## Large-source BPS saddle and the testable one-loop criterion
The physical dimensionless constant F background b is proportional to √gs m, with fixed convention-dependent constant (SWY mixed field vertex C_D^(-1/2) scales as √gs; leading string field mixed modulus scales as gs^(1/4)). In the joint window 1≪m≪1/√gs, equivalently √gs≪|b|≪1:
- ε p2 m³ scales as |b|³/gs, i.e. classical action;
- ε p1 m scales as |b|, i.e. one-loop prefactor after lifted mode integration;
- ε(p0−p1/2+p2/4)/m scales as gs/|b|.

The classical compact BPS even-mass constraint can eliminate p2 *if* same-scheme matching to physical source holds. To eliminate p1, it suffices independently to show absence of a term linear in |b| in the logarithm of the full normalized connected physical prefactor in this joint window. The expansion must be uniform: at fixed small b, higher tree terms such as b⁴/gs can dominate |b|; these must be separated by topology rather than extracted from a single numerical fit. A rigorous alternative is a nested limit, extracting G(m) by first taking gs→0 at fixed m and only then m→∞, with control of the asymptotic relation to the BPS saddle determinant. No equivalence of these limits is asserted.

Symmetry under b→−b does not exclude |b|. Analyticity in Cartesian b near zero is a separate property; mixed light masses vanish at the origin and the Higgs/Coulomb descriptions meet there. Exact paired nonzero-mode determinants are not enough to establish analyticity of zero-mode normalization or source-completed measure. The physical prefactor has to include the determinant, collective-coordinate/gauge division, exact Goldstino normalization, and matched source vertices/auxiliary terms.

Primary evidence: SWY [arXiv:2602.21281v1](https://arxiv.org/html/2602.21281v1), §2.1 (2.1–3) distinguishes the identically vanishing BPS annulus supertrace from the separate divergent zero-weight integrals, then constructs their regulated normalized measure. §2.2 (2.17–19) applies this on the displaced, separated D(-1)/D3 system. Maccaferri–Vošmera [2103.04921v2](https://arxiv.org/pdf/2103.04921) §4 following (4.23) notes that the bound state cannot be represented by ordinary Neumann/Dirichlet gluing: its BPS mass is not a constructed annulus boundary CFT. These sources do not establish that the full deformed connected physical measure is analytically even.

## A stronger exact Q-invariant logical counterexample
This is a cohomological O(3)-invariant toy model. It is not claimed to be a physical eight-supercharge string invariant. Take bosonic x,d∈R^N, D=d−ix (complex auxiliary contour), odd η_i,ψ_i and nilpotent odd Q defined by
```
Q x=ψ, Qψ=0, Qη=D, QD=0, Qd=iψ.
S0=Q[η·(D/2+i x)]=D²/2+iD·x−iη·ψ.
V=g(r) Σ_ij η_i η_j ψ_i x_j, r=|x|.
Sε=S0+ε QV.
```
Choose g(r)=(r²+δ²)^(-1/2), δ>0, smooth O(N)-invariant. The deformation QV has only terms of positive odd degree (two- and four-odd), so the entire bosonic action, saddle energy and Hessian are unchanged. For every ε, polynomial odd expansion and Gaussian tails make the integral finite. Q integration is an ordinary x,d integration by parts and Berezin total derivative with constant divergence zero. Hence the unnormalized vacuum Zε(0) is exactly ε-independent, by Q nilpotency and no boundary. Both source and measure can be chosen real/analytically continued after the auxiliary integral.

Now add the physical-style linear source K·x to the exponent. It is not Q-closed, since Q(K·x)=K·ψ. Conditioned on x, the Gaussian gives E[D|x]=−ix. Exact exterior algebra yields
```
E[QV | x]=(N−1)[g(r)(r²−N)−r g′(r)].
```
Derivation: QV=g Σ(D_i η_j ψ_i x_j−η_i D_j ψ_i x_j−η_iη_jψ_iψ_j)
+ (g′/r)Σ x_k ψ_k η_iη_jψ_i x_j. The odd gaussian E[η_iψ_j]=−iδij makes the first three terms i(N−1)g D·x−N(N−1)g, while the radial derivative term gives −(N−1)r g′. Substitute the auxiliary mean. This is an exact Wick/exterior calculation, not a saddle approximation.

As δ→0, N=3, the expression tends to 2(r−2/r). After scaling x=√2 W, the correction to the Gaussian integrand is −2√2ε(|W|−1/|W|): precisely p0=p2=0, p1=−2√2 in the six-monomial class. At first order the limit is dominated because |g|≤1/r, |r g′|≤1/r and the Gaussian suppresses infinity. This singular-limit claim is only first order; smooth δ>0 model has the exact all-ε Ward identity and approaches this nonzero four-source response continuously. It explicitly preserves the vacuum index and bosonic energy/Hessian, yet its four-source relative correction tends to −64√2 ε/(15√π).

Now compare the fully BPS-completed source:
```
Sε^FI(K) = Q[η·(D/2+i(x−K)) + εV].
```
It is exactly Q-invariant, with zero bosonic minimum at x=K and constant unnormalized partition independent of K,ε (same fixed real x,d contour, linear shifted Gaussian). At ε=0, completing the square shows Z_lin(K)=exp(K²/2) Z_FI(K), the bosonic actions at all ε likewise differ only by the source-only contact −K²/2 after D integration. But conditioned on x under S_FI, E[D]=−i(x−K), so
```
E_FI[QV|x]=(N−1)[g(r)(r²−K·x−N)−r g′(r)],
E_lin[QV|x]−E_FI[QV|x]=(N−1)g(r) K·x.
```
The FI expression is minus the Gaussian weighted divergence of g(r)x times N−1, hence has zero integral for every K. The linear-source excess is nonzero, with large-|K| leading asymptotic (N−1)|K| as g→1/r, exactly a linear one-loop-prefactor correction despite fully protected bosonic BPS energy and FI partition. This gives a concrete diagnostic: completing the bosonic square alone does not match the fermionic source, even when the omitted source contact looks like a simple known constant at tree level.

## Non-polynomial and nonuniform caveats
Even exact knowledge of the first two moments cannot determine the fourth beyond a polynomial class. A smooth radial positive-measure example for sufficiently small ε≥0 is 1+ε L_2^(1/2)(r²), with L_2^(1/2)(y)=y²/2−5y/2+15/8. Its r²dr Gaussian radial measure corresponds to gamma weight y^(1/2)e^(−y)dy. The zeroth and second source moments are unchanged by Laguerre orthogonality, but its relative correction to the fourth moment equals ε. This is not a string deformation, merely exact insufficiency of a finite-moment argument outside the six-monomial ansatz.

A pointwise expansion does not imply a moment expansion either. Add a positive, smooth rotational shell measure of total mass ε/Rε⁴ supported in Rε≤r≤Rε+1, Rε→∞. Pointwise it vanishes identically on every fixed compact set for small enough ε. Changes in vacuum and two-source moments are o(ε), but the fourth radial moment changes by ε(1+o(1)). Fixed-source asymptotics are not uniform; a moving tail may have still larger effects there. A sufficient domination hypothesis at first order for the four-source moment is weighted L¹ convergence of (με−μ0)/ε with weight 1+r⁴, and for the generating function locally in complex source one can require the stronger exponential-weight bound. Similar control is necessary for source-dependent terms differentiated through order four.

For source-independent signed correction measures with finite exponential moments in a neighbourhood of the origin, equality of every moment determines their analytic moment-generating function and via Fourier uniqueness the measure itself. This uniqueness does not extend to arbitrary source-dependent coefficients; compensating total divergences can change the integrand while all moments remain unchanged. Gaussian Stein integration by parts remains a valid sufficient Ward condition for source-dependent weights when boundaries are controlled, but cannot be invoked without physical matching.

## Decision
The finite-source reduction and exact cohomological counterexample sharpen the missing calculation. Under the six-monomial assumption, p1 could be fixed by a same-scheme supersymmetric one-loop prefactor argument at the large scaled BPS source, even without extracting low-source off-shell operators. This argument needs the *physical*, not FI-completed, source and absolute reduced-measure normalization, plus branch/threshold control. Neither a vanishing annulus supertrace alone nor generic Q exactness of the source-free action is enough. The actual physical first correction is not established. Independent symbolic angular/radial and exterior-algebra tests in check.py pass.

## Microscopic preserved charge and T-dual route

The active real constant field F that couples to W does not preserve a common linear D(-1)/D3 supercharge at the separated boundary: the D3 gaugino variation is proportional to F_c σ^c ξ, with determinant −|F|². [Green–Gutperle hep-th/0002011](https://arxiv.org/pdf/hep-th/0002011) §§3.13,4.28 gives the leading modified relative gaugino transformation; [Seiberg–Witten hep-th/9908142](https://arxiv.org/pdf/hep-th/9908142) §§4.2,5 gives exact gluing angles. A complex null active source can admit a kernel, but J²=0 then cannot constrain the isotropic contracted moments. A spurionic/nonlinear source-dependent charge may exist; it must be transferred through BV rather than assumed from ordinary preserved BCFT supersymmetry. [Erler 1610.03251](https://arxiv.org/abs/1610.03251) also emphasises on-shell/gauge closure in OSFT, not arbitrary off-shell rectified doublets.

T-dualising the six common transverse directions formally relates disk zero-momentum terms to the 6D N=(1,0) vector/hyper system; these half-order interaction classes have four-derivative differential weight in uncanonical connection variables, not simply the two-derivative metric subclass. A useful on-shell constraint is the mixed two-vector/two-hyper local superamplitude: with eight η variables and four Q multiplication generators, the Ward solution at generic four-point momentum is δ⁴(Q) times a tensor carrying the two opposite-chirality vector little-group indices. The minimal invariant spinor numerator is a sandwich of the two tilde spinors with one hyper momentum (p²); δ⁴(Q) adds p². [1706.09381](https://arxiv.org/abs/1706.09381) §3.2, (3.20b), explicitly displays the corresponding tree numerator divided by st. Thus in the polynomial local on-shell class the independent contact starts at p⁴, not p². A nonderivative four-Ramond term cannot be added by itself as a polynomial supervertex at this order. See [the separate 6D tensor and pole analysis](6D-WARD.md) for the proposed extension to rational component-local vertices (not independently refereed). This is an on-shell constraint, not proof of the absence of the off-shell contact with its equation-of-motion partners. Rational exceptional component-local vertices and the full 6D/10D source mapping must be checked before stronger use.

One alternate physical route is a T-dual wrapped D0/D4 supersymmetric trace in a constant B/F background, after subtraction of the total BPS central charge and removal of exact centre Goldstinos. An identification of the *physical linear-source* generating function with a normalised protected index would fix the fluctuation weight, but it has not been proved. [Hollowood–Khoze et al. hep-th/0011247](https://arxiv.org/abs/hep-th/0011247) distinguishes bulk from full Witten index on noncompact moduli; closing a small gap at F=0 and exchanging compactification/time limits prevents inferring this equivalence. The explicit FI counterexample above shows exactly what matching is required.
