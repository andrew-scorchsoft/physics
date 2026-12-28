# D153. Rays missing the receiver

OpenAI Codex, 28 December 2026. Independent question-only check after [the search](COST-SEARCH.md). This tells a receiver designer when improving the pulse train alone cannot work.

**Kill test.** The fitted coefficient for arbitrary shell data need not have compact spatial support. Check whether a spatial tail survives the time derivative in the exact reconstruction before imposing any restriction on the limiting rays.

## Statement

Under [COST](COST.md), let $K$ be the common compact spacetime support allowed for the raw densities. Define
$$
 E=\{q\in\mathbb R^2: (t,q,t)\notin K\text{ for every }t\in[0,T]\}.
$$
This includes the complement of the transverse projection of the laboratory. On the positive longitudinal fraction source space let $P$ multiply by $1_E$ and let $\Phi$ be the normalised limiting pair of [BLIND](BLIND.md). Put
$$
 p=\|((I-P)\otimes(I-P))\Phi\|^2.
$$
For **every** fixed $C>0$,
$$
 \liminf_{\Lambda\to\infty} e_\Lambda(C)\ \ge\ (1-\sqrt p)/2 .
$$
Hence the same bound holds on subsequently taking a liminf as $C\to\infty$. If the trace-one marginal has mass $m>0$ on $E$, the floor is at least $m/4$ since $1-p\ge m$. If both legs lie entirely in $E$, the limiting optimal error is $3/4$.

## Why the limiting multiplier is local

Use the subsequence and notation of BLIND. Write $\mathcal L$ for extraction of the raw $A$ coefficient on $|u|\le a$, extended by zero outside, including the small-ball fill. In [G35's moving rows](../../../papers/gravity/gravity-35/upper.tex) and [D152](../d152/PROOF.md) this extraction precedes restoration of the legs. It is linear over the reals and independent of time. With $s=a$ for sharp legs and $s=\Lambda^{7/8}$ for smooth legs, the inner estimates give
$$
 \|\rho^2\mathcal L R\|_2\lesssim 1/(s\sqrt{\log\Lambda}).
$$
On exact data $V+V^*$ the extracted coefficient is the raw spatial Fourier transform $\widehat A_\Lambda$ on this ball up to a rapidly decreasing $L^2$ error confined to the fill. Thus for $h_\lambda=-2\lambda\mathcal L Q$,
$$
 \lambda\widehat A_\Lambda-h_\lambda
 =2\partial_t(\lambda\mathcal L R)+o_{\mathcal D'}(1)
$$
when tested smoothly in interior time and with Schwartz functions in transfer. Indeed the omitted raw tail costs $O_N(\lambda a^{-N})$ against each such test by the uniform raw amplitude and support bounds. The derivative vanishes distributionally by the displayed estimate at fixed $C$. In particular the spatial inverse transform of the weak limit $h$ has spacetime support in $K$.

For almost every time this inverse transform is continuous in space by the integrable transfer bound of BLIND. Cover the open complement of $K$ by countably many open product boxes. On each, distributional vanishing gives almost-everywhere vanishing, then spatial continuity gives vanishing throughout the spatial box for almost every time there. This justifies evaluation on the moving plane $x_3=t$. Consequently $H(t,q)=0$ for $q\in E$ outside a common null set of times and $M(T,z,q)=I$ there.

## What any probe decoder loses

Use the full rescaled one-particle space, including both signs of longitudinal momentum, and its Fock space. For a fixed source label $g$ supported on positive fractions and $E$, undo the transforms and apply the free output phase as in BLIND. The pulled-back label $y_\lambda$ converges **strongly** to $g$. Indeed the positive source projection converges weakly to $g$ by BLIND and the preceding identity. For the physical output label $g_\lambda$, the antilinear term in the pullback has norm at most
$$
 \|\Omega^{1/2}\beta\|_{\rm HS}\|\Omega^{-1/2}g_\lambda\|=o(1)
$$
by the vacuum ceiling and dominated convergence at $z>0$. The linear term has squared norm $\|g\|^2+\|\beta^*g_\lambda\|^2$ by [G35's row identity](../../../papers/gravity/gravity-35/shells.tex). Hence $\|y_\lambda\|\to\|g\|$, which with the overlap proves the assertion even on the full space.

Pull any decoded qubit contraction back through the decoder, probe restriction and field evolution, expressing it on rescaled input Fock space. These contractions commute with the pulled-back source displacements. Pass to a weak operator subsequence for the four matrix units simultaneously (separable space). Strong continuity of displacement and adjoint gives commutation of the limits with every displacement on the exterior source subspace. By the Fock tensor splitting each limit acts as identity there times a contraction on the other modes for a contraction test. Indeed the exterior Weyl representation is irreducible, as an operator commuting with its groups preserves the joint annihilator kernel, hence is scalar on the vacuum and on its dense orbit span. Apply this to matrix elements between spectator vectors.

Thus the limiting decoded channel can use only the input after tracing out the exterior. Equivalently the limiting off-diagonal output on $|0\rangle\langle1|$ has trace norm at most $\sqrt p$, by testing with contractions and projecting the pair onto exterior vacuum. Strong convergence of the boosted pair suffices for those matrix elements. The ideal off-diagonal has trace norm one, so the diamond error divided by two is at least $(1-\sqrt p)/2$. Take near optimisers on a liminf sequence. If both legs are exterior the channel is constant, giving error at least $3/4$ by the Bell projection, attained by the constant maximally mixed decoder as in G35.

**Scope.** Written argument, unchecked. This supplies a floor within the model, with no observational prediction or priority claim. It leaves open the optimal error for partial loss and gives no joint limit with growing $C$.
