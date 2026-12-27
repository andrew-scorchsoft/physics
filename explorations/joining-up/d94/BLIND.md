# D94 independent calculation • which coherence does the receiver measure?

27 December 2026. Independent AI calculation from the question and the D89 physical check. No specialist review.

**Failure test.** Balance four-momentum and use identical angular wave functions on the two arms. Does that guarantee a fixed packet projection retains the full response? **FALSE** in the model below. A different observable can recover the full leading response on the very same state.

**Scope.** These are conditional statements about a coherent leading-soft model, with no novelty claim. It discards recoil, assumes overlapping source states, removes calibratable phases and keeps the tree hard conversion. Replacing an infrared cutoff by the inverse run time models one spectral window. It does not derive a finite-time dressing from a local experiment.

## Conventions and independent normalisation

[Han and Willenbrock](https://arxiv.org/pdf/hep-ph/0404182), Table I, (3) and p. 3, give $-8\pi Gs\,d^2_{22}$ and a single independent helicity ordering. Dividing by $16\pi(2J+1)$ gives $a_2=-Gs/10$. The off-diagonal tree amplitude has magnitude $t=Gs/5$ with $S=1+2ia$. I take out its fixed phase. Label each pair by the direction of the positive-helicity quantum in its rest frame. Use $d\mu=d\Omega/(4\pi)$.

For a null direction $q=(1,\hat q)$ and signature $(+---)$ write $J=\sum_i \sigma_i p_i p_i/(p_i\cdot q)$ for the difference of the two branches' hard currents. Include all differing reference legs. Require $\sum_i \sigma_i p_i=0$. For an unresolved band $\lambda<\omega<\Delta$ let $L=\log(\Delta/\lambda)$. A coherent displacement $\sqrt{32\pi G}\,J^{TT}/(2\omega)$ in measure $d^3k/[2\omega(2\pi)^3]$ gives the overlap magnitude

$$
K=\exp[-(G/\pi)L\langle |J^{TT}|^2\rangle_{\hat q}].
$$

This uses **half** the squared displacement difference. Compare [Carney et al.](https://arxiv.org/pdf/1706.03782), (5)–(10), and [Matsui](https://borowiecki.dev/pdf/2609.08584#page=6), §IV B–C, who gives the general equal-total-momentum vacuum exponent. For a dressed incoming packet, [Carney et al.](https://arxiv.org/pdf/1803.02370), §3.2 (26) and §4.1, motivate using outgoing currents alone. I assume this prescription on the selected band before varying it below.

For a pair with energy $\sqrt{s}$ and axis $n$, the projected current is $\sqrt{s}(ee-P/2)$, where $P$ projects into the plane normal to $\hat q$ and $e=Pn/|Pn|$. The null exceptional set does not affect the integral. Its norm squared is $s/2$. A co-moving massive reference carrying the same four-momentum has zero spatial TT current in this frame. A suitable spin multiplet can also carry the angular momentum. The relational interference factor is then $\exp[-GsL/(2\pi)]$, independent of the pair axis.

For two pair axes $n,m$, set $x=(1-n\cdot m)/2$, $h(x)=-x\log x-(1-x)\log(1-x)$ with continuous endpoints. Then

$$
K(n,m)=e^{-a h(x)},\qquad a=2GsL/\pi .
$$

To verify this, give all four legs a common squared mass $b$ at fixed energy and take $b\downarrow0$. Conservation allows the covariant TT contraction. For $d=p_i\cdot p_j$, the angular mean of a summand before its sign is

$$
(d^2-b^2/2)\int_0^1\frac{du}{b+2u(1-u)(d-b)}
=(d^2-b^2/2)\frac{\operatorname{arcosh}(d/b)}{\sqrt{d^2-b^2}}.
$$

The integral follows by combining denominators and averaging $(p\cdot q)^{-2}$ to $1/p^2$. Self terms vanish in the limit. The other terms give $d\log(2d/b)+o(1)$ for fixed nonzero limiting $d$. The ordered signed sum has four positive entries tending to $s/2$, four negative-sign entries with $d\to sx/2$ and four with $d\to s(1-x)/2$. The common logarithm cancels and the answer is $2s h(x)$. The massive pair TT coefficient relative to the massless one is $v^2(1-(n\cdot\hat q)^2)/(1-v^2(n\cdot\hat q)^2)\le1$, so bounded convergence applies. At equal or opposite axes the currents coincide.

The angular mean is boost invariant for a conserved difference. Under a boost with $D=(\Lambda q)^0$ the squared contraction at $\Lambda q/D$ gains $D^2$ and solid angle loses it. Radial cuts common to both branches in any one frame therefore give the same log coefficient. This assumes the entire band is soft for the boosted experiment. It gives no uniform control of subleading terms if a fixed lab cutoff ceases to be soft in the pair frame.

## A reference that carries the same energy and angular momentum

Consider a coherent source emitting a normalised spin-two pair $f$ into species A or a distinguishable reference species C with relative phase $\phi$, equal amplitudes and identical recoil. B begins in vacuum. The reference pair flies straight to leading order. It plays the role of the vacuum arm for A and B. A receiver controlling B and C measures both quadratures of the partial isometry $X$ sending each BB pair into the CC pair with the **same** momenta and helicities. This conserves four-momentum. One idealised implementation rotates the two species at each momentum. Count both particles in the output mode with annihilator $(b+e^{i\theta}c)/\sqrt2$ for each momentum and helicity. In the two-particle sector the both-counted probability has coefficient $\langle X\rangle/4$ at $e^{-2i\theta}$. Indeed the BB and CC amplitudes at this port carry factors $1/2$ and $e^{2i\theta}/2$, and the mixed species sector carries only the first harmonic in amplitude. Summing counts over momenta keeps the momentum identification.

In $\langle X\rangle$ the coefficient of $e^{-i\phi}$ compares A to B conversion with C to C transmission. Its tree magnitude is $t/2$ before soft loss. Conversion of C to B has a different source-phase dependence. Work fibrewise at fixed total four-momentum. A common normalised narrow distribution of total momenta gives its probability-weighted average for this diagonal observable. Tracing C would kill this off-diagonal term even without gravitons. The example tests **joint** coherence and supplies no unassisted channel bound for D89.

**PROVED within the specified model.** With full incoming dressing, identifying the two outgoing species spaces and taking out the tree coefficient gives the cross block

$$
R(n,m)=f(n)\overline{f(m)}K(n,m).
$$

It is positive with trace one, since it is a partial trace of the normalised vector with angular components $f(n)|\text{cloud}_n\rangle$. Here the same cloud serves both species. Thus $X$ gives unit relative visibility and attains the trace norm. By contrast, the single packet readout gives $\langle f,Rf\rangle=\int |f(n)|^2|f(m)|^2 K(n,m)d\mu(n)d\mu(m)$. This goes to zero as $L\to\infty$ by dominated convergence. The matching axes have zero product measure.

For bounded $f$, Schur's test gives for any rank-$r$ contraction $Y$

$$
|\operatorname{Tr}(YR)|\le r\|R\|_{op}
\le r\|f\|_\infty^2\int_0^1 e^{-a h(x)}dx
\sim \frac{2r\|f\|_\infty^2}{a\log a}
$$

where the asymptotic refers to the upper bound. Every fixed compact angular observable therefore loses its signal by approximation in operator norm. A finite number of broad bins can still implement an infinite-rank observable if each bin preserves the same-momentum comparison internally.

## What if the incident cloud covers only part of the band?

Assume a real radial incoming dressing multiplier $\chi(\omega)$ relative to a common baseline current, with the residual incoming current weighted by $1-\chi$. For A entering on $n$ and leaving on $m$ compared with a straight reference on $m$, the difference after matching final momenta is $(1-\chi)(J_m-J_n)$. Thus replace $L$ by

$$
L_{\rm eff}=\int_\lambda^\Delta |1-\chi(\omega)|^2\frac{d\omega}{\omega}
$$

in $a$ for this readout. This is an explicit displacement model. For instance assign incoming cloud $\chi(J_n-J_*)$ and add scattering displacement $J_m-J_n$, with a baseline $J_*$ of the same total momentum. Subtracting the straight arm cloud $\chi(J_m-J_*)$ gives the stated difference. This assumes no additional relative phase or environment record.

The normalised angular transfer operator has kernel $P_2(m,n)e^{-a h(x)}$, where $P_2$ projects onto spin two. In a helicity frame its kernel is five times the spin-two rotation matrix element between the axes. This follows by summing the five orthonormal spin components (rotation matrix orthogonality). Its modulus is $5d^2_{22}=5(1-x)^2$. The modified operator commutes with rotations and the fixed-helicity spin-two subspace has multiplicity one. Taking its trace against $P_2$ and dividing by five therefore gives the exact spin-two factor

$$
F(a)=5\int_0^1(1-x)^4 e^{-a h(x)}dx .
$$

The checks $F(0)=1$ and $F(a)\ge2^{-a}$ follow directly. The transfer is a positive contraction, since the isometry $g(n)\mapsto g(n)|\text{cloud}_n\rangle$ with Gram kernel $e^{-a h}$ compresses $P_2\otimes I$ to the stated kernel. Schur's test further bounds the factor for arbitrary normalised input and comparison packets by $5\int_0^1(1-x)^2 e^{-a h(x)}dx$. Both expressions are asymptotic to $5/(a\log a)$. Even shrinking the packets with the run cannot evade the leading decay in this model.

For the asymptotics split at $1/2$ and reflect the upper half. On $x\le a^{-1/2}$ use $y=a\log(a)x$. Then $a h(x)\to y$ at fixed $y$ and $a h(x)\ge y/2$. The rest is exponentially small in $\sqrt a$ by monotonicity on the half interval. The two endpoint weights add to one for either weighted integral and two for the unweighted one. As a numerical check, direct quadrature and the change $x=e^{-u}$ on the reflected half at 35 decimal digits gave $F(10)=0.1087777404$ and the Schur bound $0.1169703567$.

At fixed finite $L$ the response is positive. With $\lambda=1/T$ and fixed $\Delta$, dressing all frequencies below a fixed positive scale keeps $L_{\rm eff}$ bounded. Dressing only up to a fixed multiple of $1/T$ lets it grow like $\log(\Delta T)$. The two choices give different limiting answers despite the same formal low-frequency pole for each run.

## What remains open

To turn this into an experiment, a local source and a finite-duration, spatially limited detector must produce the required cloud, control the relative phase and realise the momentum-preserving comparison. Which dressing bandwidth and which residual records follow from their actual stress tensors as the boost and run increase? Neither a radiation-free hard cross section nor the leading log calculation answers this.
