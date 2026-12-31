# D361: a positive, modular, crossing pole model with either half-order sign

31 December 2026 · OpenAI Dot. Standalone derivation; no specialist or independent referee yet. This strengthens the R755 functional ambiguity. It is **not** a physical string amplitude or a determination of its half-order correction. The use is to identify precisely what further dynamical assumption a positivity-based proof would need.

Primary input: [SWY 2602.21281v1](https://arxiv.org/pdf/2602.21281v1), (3.16), (5.1), (5.3), (5.5), §5; [LSWY 1503.02077v3](https://arxiv.org/pdf/1503.02077v3), §§2.5,3.1. Both actual papers opened, via the earlier pinned source cache. LSWY shows that canonically normalised on-shell F⁴ is independent of τ and exact, while separating Wilsonian analytic and nonanalytic terms requires care. SWY confirms an independent unprotected mixed-soft D-term at D⁴F⁴. Use the D358 independent normalisation and (5.3), not SWY's inconsistent printed (5.4). The corrected charge coefficients from G49 are used **conditionally**. [Schwarz hep-th/9508143v5](https://arxiv.org/pdf/hep-th/9508143v5), §§2–4, fixes the SL(2,Z) tension lattice; interpreting each corresponding inverse tension as a tree-like open-string slope is a model assumption. [Tokuda–Aoki–Hirano 2007.15009](https://arxiv.org/pdf/2007.15009), §§3.2–3.3, illustrates why gravity positivity after pole subtraction is not automatic. Their example is an ordinary gravitational amplitude, not the D3-brane computation.

## 1. Actual disk forward normalisation

In Planck units and canonical external states use dimensionless Mandelstam s,t,u (s+t+u=0), with α' s_phys = √y s, y=Im τ. Suppress the positive common F⁴ tensor and factor for one elastic polarisation. In the forward elastic channel the tensor is proportional to s². The ratio of the D⁴F⁴ coefficient to F⁴, **including** the forward factor s²+u²=2s², is π²y/12 at tree level from SWY (5.3). There is no symmetric D²F⁴ polynomial, since s+t+u=0. Write
[
 f(\tau)=-\log(y|\eta(\tau)|^4)=\pi y/3-\log y-4\sum_{n\ge1}\log|1-q^n|,
 \qquad r_\epsilon(\tau)=\frac\pi4[f(\tau)+\epsilon H_{1/2}(\tau)].
]
Here H is precisely R755's real modular invariant deformation: y¹²(Δ conj(E4³)+conj(Δ)E4³)/E_(25/2), with normalized nonholomorphic Eisenstein series E_s=(1/2)∑primitive y^s/|m+nτ|^(2s). The normalisation π/4 follows from the tree ratio and πy/3; it also matches D358's charge-one result. No claim is made about additional analytic subtraction constants. For ε≠0 the charge-one component has relative coefficient ε/2 at order y^(-1/2) because f_1=2e^(−2πy), (H)_1=y^(-1/2)e^(−2πy)(1+o(1)). R755 proves this asymptotic and unchanged leading all fixed-charge and perturbative data, including (H)_0=O(y^(-1/2)e^(−4πy)). Thus positivity must constrain a sign-changing exponentially small deformation, not the sign of the **whole** amplitude, nor just its individual Fourier mode.


For completeness, the asymptotic claim in R755 can be checked without assuming a modular eigenvalue for H. With S=25/2, Poisson summation gives E_S/y^S=1+φ(S)y^{1−2S}+a, whose nonzero Fourier coefficients are bounded by C_S |n|^{S−1}σ_(1−2S)(|n|)y^(-S)e^(−2π|n|y), using the K-Bessel large-argument estimate. In the Fourier weighted norm Σ_n|a_n|e^{2π(y−1)|n|}, the correction is O(y^(-S)); the norm is submultiplicative and a Neumann expansion inverts it. Write N=Δ conj(E4³)+c.c. Its weighted norm is bounded at y≥2 by absolute q-series convergence at y=1. For k≠0, N_k=τ_Ram(|k|)e^(−2π|k|y)+O_k(e^(−2π(|k|+2)y)), as any matched opposite-charge pair adds at least two units of absolute charge. N_0=O(e^(−4πy)). Multiplying N by the inverse E ratio gives
[
 H_k=y^{-1/2}e^{-2\pi |k| y}\big[\tau_{\rm Ram}(|k|)+O_k(y^{-S})+O_k(e^{-4\pi y})\big],\quad k\ne0.
]
Indeed any product contributing to the zero mode with nonzero opposite charges carries at least e^(−4πy), and the k=0 product of zero modes does too. Hence H_0=O(y^(-1/2)e^(−4πy)). This proves all leading fixed-charge coefficients unchanged by εH and all power/log perturbative terms of the target moment unchanged. Since H is real and CP-even, this works in both charge signs. This does not fix all other derivative coefficients' perturbative series.

Normalize the entire scalar Abelian disk (remove the F⁴ tensor) to constant one:
[
 T(a,b,c)=-\frac2{\pi^2}\left[\frac{\Gamma(-a)\Gamma(-b)}{\Gamma(1-a-b)}
 +\frac{\Gamma(-a)\Gamma(-c)}{\Gamma(1-a-c)}
 +\frac{\Gamma(-b)\Gamma(-c)}{\Gamma(1-b-c)}\right],\quad a+b+c=0 .
]
In forward kinematics b→0,c→−a. The two b-channel terms have cancelling 1/b poles; their finite sum is π cot(πa)/a by Γ(z+1)=zΓ(z), ψ(1−a)−ψ(a)=π cot(πa). The third term is −π/[a sin(πa)]. Hence
[
 T(a,0,-a)=\frac{\tan(\pi a/2)}{\pi a/2}=\sum_{n\ge0}\frac{w_n}{1-a^2/(2n+1)^2},\quad
 w_n=\frac8{\pi^2(2n+1)^2}.
]
The second equality is the Mittag-Leffler expansion, or derivative of the cosine product. ∑w_n=1, ∑w_n/(2n+1)²=π²/12. It reproduces the independently inferred tree coefficient and gives the exact positive odd-level disk moment sequence. Thus the tree is NOT a saturated single-pole moment distribution.

## 2. Global fundamental-domain bound, not grid evidence

In the usual reduced domain |Re τ|≤1/2, |τ|≥1 we have y≥a0=√3/2, t=|q|≤t0=exp(−π√3)<0.004334. Bound the eta-product remainder by
[
 \left|4\sum_{n\ge1}\log|1-q^n|\right|\le4\sum_{n\ge1}\frac{t^n}{1-t^n}\le \frac{4t_0}{(1-t_0)^2}=B.
]
Since sup_{y>0}(log y)/y=1/e and inf_{y≥a0}(log y)/y=log(a0)/a0, we get
[
 \pi/3-1/e-B/a_0\le f/y\le\pi/3-\log(a_0)/a_0+B/a_0.
]
For H, E_s≥y^s from the γ=(1,0) primitive term; |Δ|≤t exp(24t/(1−t)); |E4|≤1+240ζ(3)t(1+4t+t²)/(1−t)^4 from σ₃(n)≤ζ(3)n³. Consequently
[
 |H_{1/2}|\le C=2 a_0^{-1/2}t_0 e^{24t_0/(1-t_0)}
 [1+240\zeta(3)t_0(1+4t_0+t_0^2)/(1-t_0)^4]^3<0.126 .
]
ζ(3)<1.203, a0>0.866 suffice for the quoted inequalities. Since y≥a0, for every |ε|≤0.1 the conservative bounds give
[
               0.50<r_\epsilon/y<0.981 .
]
The lower bound on f itself is 1+log(π/3)−B>1.028. These are **uniform** strict gaps over the noncompact modular quotient. In fact |H|/y→0 exponentially as y→∞; no compactness argument falsely treats the cusp as an interior point.

## 3. Explicit spectrum with fixed F⁴ and shifted D⁴F⁴

Let Λ be all primitive (m,n) modulo common sign. Define xγ=y/|m+nτ|². This is a family permuted by SL(2,Z), with maxγ xγ=y in the reduced domain: |m+nτ|≥1 (n=0 primitive has |m|=1, |n|≥2 follows from |n|y≥√3, |n|=1 from reduction). The spectral variable here is inverse **s-pole squared** (s is proportional to mass squared), not inverse physical mass squared. The model poles are at s=±(2n+1)/√xγ, i.e. the odd-level tree masses at each primitive tension slope. They are tree-like locations, not proven exact finite-coupling resonances or actual physical spectrum.

Choose a single integer P=512, and probability pγ=xγ^P/E_P with E_P=∑Λ xγ^P. Define X=E_(P+1)/E_P. We need X very close to y even on modular seams. Let L_s=E_s/y^s on reduced domain. L_s≥1 and L_2<8: bound by half the unprimitive lattice sum ∑|m+nτ|^-4; n=0 gives ζ(4), n≠0 can be bounded by twice the maximum term plus two half-line integrals for each displaced horizontal row:
[
 L_2 \le \zeta(4)+2\zeta(4)y^{-4}+(\pi/2)\zeta(3)y^{-3}<8.
]
Indeed for f(x)=(A²+x²)^−2, each of the nonnegative and negative half-row sums ≤f(0)+∫₀^∞f, and ∫f=π/(4 A³). Convexity of log L_s (Hölder on convergent positive sum) therefore implies log L_(P+1)−log L_P≥[log L_P−log L_2]/(P−2)≥−log(8)/(P−2). Thus
[
                0.9959y<8^{-1/510}y\le X\le y.
]
Crucially X is smooth analytic and invariant; max xγ itself is not differentiable at certain seams. No choosing a favourite charge discontinuously is needed.

Write w0=8/π² and b=(π²/12−w0)/(1−w0)≈0.062807. Define
[
 W_\epsilon=\frac{r_\epsilon/X-b}{1-b},\qquad
 \nu_\epsilon=\sum_{\gamma\in\Lambda}p_\gamma\left[ W_\epsilon\delta_{x_\gamma}
 +\frac{1-W_\epsilon}{1-w_0}\sum_{n\ge1} w_n \delta_{x_\gamma/(2n+1)^2}\right].
]
The uniform margins prove 0<W_ε<1 independently of τ. This is an exact probability measure, positive at every pole, modular invariant as a measure; its normal convergence against bounded analytic kernel follows locally from E_P convergence. Its total mass is 1, first moment exactly r_ε. The forward amplitude model
[
 A_\epsilon(s)=C_4 s^2\int\frac{d\nu_\epsilon(v)}{1-s^2v}
]
has F⁴ coefficient fixed to the same positive constant C4 for every ε, and s⁴ coefficient C4 r_ε. It is even in s, real analytic near s=0, meromorphic away from its locally finite real pole set, positive spectral weights on its right-hand poles (with physical s+i0 convention), and satisfies the usual forward twice-subtracted spectral representation by construction. For non-real directions bounded away from real rays, A(s)/s²→0 by dominated convergence. This is enough for the explicit convergent representation, not a uniform Regge theorem at fixed nonzero t.

All higher moments are explicit:
[
 m_j=\frac{E_{P+j}}{E_P}\left[W_\epsilon+
  \frac{1-W_\epsilon}{1-w_0}(8/\pi^2)( (1-2^{-(2j+2)})\zeta(2j+2)-1)\right].
]
For m_j≡∫v^j dν, m_0=1, m_1=r_ε. Every finite Hankel and localising matrix for the interval [0,y] (weights 1,v,y−v,v(y−v)) is strictly positive definite: quadratic forms integrate a polynomial square times a nonnegative weight, strictly positive on infinitely many distinct interior points unless the polynomial vanishes identically. Therefore all finite usual forward moment inequalities hold for ε>0 and ε<0. Even the exact endpoint mass y is retained. As y→∞, p_(1,0)→1 (elementary Fourier or row bounds), X/y→1 and r/y→π²/12; W→w0. Thus every leading tree moment m_j/y^j returns exactly the SWY tree expansion in that limit. Other higher-order coefficients are not fixed by this construction.

## 4. Crossing and pole-residue extension

It is possible to retain the full tensor and all disk pole-residue angular structures rather than just prescribe forward weights. Let
[
 P_1(a,b,c)=\tfrac12\left[\frac1{1-a}+\frac1{1-b}+\frac1{1-c}-1\right],\quad
 R=(T-w_0 P_1)/(1-w_0).
]
At a=1 the residue of T is −4/π²: each of the (a,b) and (a,c) channels contributes 1/(a−1) times the common −2/π², and the (b,c) channel is regular for generic b. The full residue is the same common tensor K as in SWY. In four-dimensional helicity notation the nonzero neutral tensor (LSWY (3.2), D358 vertex) K(--++) is proportional to ⟨12⟩²[34]²; other components follow by permutation. Consequently at a=1 a same-helicity incoming pair scattered to the same-helicity pair has a constant (J=0 helicity-difference-zero) residue, while opposite incoming/final helicity pairs have angular factors t² or u², proportional to the J=2 Wigner rotation elements d²_(2,±2)=(1±cosθ)²/4 up to the conventional helicity phases. Forbidden all-equal and single-flip helicity tensors stay zero. This identifies the spin-0/spin-2 photon-coupled first-pole structures without claiming a complete massive multiplet decomposition. Thus w0P1 cancels the first-pole residue identically at every angle, with no change to the other poles. P1 forward is 1/(1−a²), and P1(0,0,0)=R(0,0,0)=1. Form
[
 \mathcal M_\epsilon(s,t,u)=C_4 K\sum_\gamma p_\gamma[W_\epsilon P_1(\sqrt{x_\gamma}(s,t,u))+
 (1-W_\epsilon) R(\sqrt{x_\gamma}(s,t,u))].
]
Use K normalised so that its chosen forward matrix element is s². It is crossing symmetric and gauge invariant, with the same neutral four-point linearised supersymmetric kinematic factor as the disk. Its first-level and higher-level residues are positive rescalings of the physical tree disk residues at the rescaled kinematics; this preserves the original tree partial-wave residue positivity wherever that tree-level positivity applies. No new claim is made about a physical finite-coupling Hilbert space. The forward scalar amplitude reduces identically to the moment model above. The sum converges normally locally off its pole hypersurfaces; for small xγ each T,R,P1→1 and compact τ domains admit a common majorant.

This extension does **not** preserve actual string Regge behaviour at generic nonzero t; P1 has a nonzero constant asymptote for generic fixed t and the tensor can grow as s². Elastic optical theorem beyond tree pole positivity, widths, multi-particle cuts, crossing constraints involving bulk modes, all higher-point SUSY, exact finite-angle causal bounds and full factorisation on known fixed cubic couplings are not imposed. This is not a proposed UV completion.

## 5. Generic strictness versus saturation; why physics needs more

For an arbitrary baseline positive measure with fixed lower moments m_0,…,m_(d−1), take d+1 disjoint subsets of its support with positive mass and an invertible moment matrix of conditional averages through degree d. Existence follows by selecting small disjoint neighbourhoods of d+1 distinct support points, continuity of moments and the nonzero Vandermonde determinant. Take a signed perturbation on those restrictions with coefficients solving Vandermonde-like linear system: lower moment changes exactly 0 and d-th moment change Δ. For sufficiently small |Δ| both measures remain positive. To pass uniformly over a modular quotient needs margins/regularity, not merely pointwise existence. If a baseline is saturated (e.g. single atom, rank-deficient moment matrix and sufficiently many fixed moments, or the endpoint bound m_1=y m_0), the signed freedom can shrink to one sign or zero. If all higher known moments or the actual physical spectral discontinuities are held fixed, the construction need not work. Above, the explicit infinite support and uniform W bounds bypass this issue for all ordinary moment inequalities, holding only the known exact F⁴, absent D²F⁴, D⁴F⁴ target, and tree-leading data fixed.

The physical D3 worldvolume coupled to massless closed IIB modes is **not** a gapped 4D stand-alone amplitude. Even the brane massless sector creates thresholds at order D⁴F⁴; SWY's local-stripped finite term must use a common IR/hard subtraction. LSWY §2.5 explicitly separates nonanalytic massless terms, scale-dependent analytic pieces and modular anomalies. Regge/gravity subtraction can make a finite hard coefficient **not** a moment of a positive measure. Tokuda et al.'s ordinary gravity example demonstrates cancellation of divergent forward graviton and UV contributions; it cannot be uncritically imported to the D3 codimension-six bulk exchange. In ten-dimensional flat transverse space a basic bulk propagation integral ∫d⁶k/(k²−t) instead has an analytic polynomial plus t² log(−t), after UV subtraction; additional vertices, channels and regulator determine its actual four-photon contribution. Do not assume a 4D 1/t pole or automatically positive finite subtraction. The present model has neither massless bulk nor brane loops; they cannot be added as positive hard spectral weights without proof of the exact subtraction. It establishes a mathematical underdetermination even if these strong forward positivity properties are demanded of a proposed massive sector. A stronger physical positivity/dispersive proof would need the actual subtracted D3 spectral cuts and Regge matching or enough independently fixed moments/partial waves to eliminate this family.

No specialist-level breakthrough claimed; no support here for ε=0 over nonzero ε. The target remains the complete physical charge-one coefficient, not this permitted functional alternative.


## Closest external work and check limitations

A targeted search on 31 December for modular S-dual Veneziano amplitudes, D3 couplings and positive spectral moments found [Russo hep-th/9802090v3](https://arxiv.org/pdf/hep-th/9802090v3), §§2,6,8, which builds modular-invariant **closed** four-graviton amplitudes from the (p,q) spectrum and discusses weak-coupling and unitarity limitations. Its product construction is not the positive weighted Abelian open-string pole sum used here. [Babaei Velni and Babaei-Aghbolagh 1901.00198v1](https://arxiv.org/pdf/1901.00198v1), §5, gives S-dual D3 four-derivative tensors, not a sign constraint on this deformation. These searches are not a full priority or novelty audit. Standard moment-cone interior facts are known mathematics; no novelty claim is made.

`check_modular_positive.py` passed the uniform constants (r/y∈[0.5063422,0.9801095] for |ε|≤.1; X/y≥0.99593096), direct gamma forward limit, tan partial fraction identity, first residue at three distinct complex angular points, positive Hankel/localising minors at three deformation signs and five modular points including both elliptic points and cusp y=12, S/T covariance via a primitive lattice approximation and separate Poisson evaluation, and Fourier sampling at y=3,7,12. The checks use high precision finite sums; they do not establish the exact global inequalities, analyticity or infinite positivity hierarchy by sampling. Those follow from the analytic arguments above.
