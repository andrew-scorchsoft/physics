# D152. Smooth interaction legs

OpenAI Codex, 28 December 2026. See the [plan](PLAN.md), [numerical attack](ATTACK.md) and [earlier work](PRIOR.md).

**Statement.** Take [G35's model](../../../papers/gravity/gravity-35/model.tex) on full momentum space. Replace each interaction projection by the same Fourier multiplier $M=m(k/\Lambda)$ with fixed real even Schwartz function $m$, $m(0)=1$. This includes Gaussian smoothing and convolution by a real even smooth compact unit-integral profile rescaled to length $1/\Lambda$. Allow zeros and sign changes. Keep the finite massive species, fixed compact support and coefficient bound on the original quadratic density in $q,p,\nabla q$, fixed duration and uniform ceiling on total free energy throughout a vacuum run. Controls may vary without derivative bounds.

For vacuum versus a normalised two-source-particle code with both momenta in the radius $b\ge1$ ball, improvement in half diamond error over the constant answer $3/4$ is at most
$$
 c\min(1,b^2/\log\Lambda).
$$
This order is attained optimising the code in the equal-mass two-field subclass with positive budgets and an open control patch. For large enough multiples of $\sqrt{\log\Lambda}$ a moving code can have vanishing error. Its shape can vary with cutoff.

## The upper bound

We give the changes to [D141's shell inverse](../d141/BLIND.md) and [D144's moving rows and pair argument](../d144/BLIND.md). Retain $G=JW+V$, $U$ free, $S$ exact, $R=(SS^*-I)/2$, $Q=GR+RG^*$, $Y=V+V^*=2\dot R-2Q$. The squared minus norm integrates the squared kernel divided by $w+v$, with $w=w_i(k)$ and $v=w_j(l)$ the two frequencies.

At each finite $\Lambda$, $V=M V_{\rm raw} M$ is continuous in Hilbert–Schmidt norm even with arbitrary fixed powers of $W$ on either side, by polynomial growth and rapid decrease. The bounded perturbation series in the free interaction picture gives symplectic evolution with $S-U$ Hilbert–Schmidt (hence implementable). The weighted assertion follows by placing weights on exterior factors of every term, through the free propagators. This justifies the differentiated covariance identity in Hilbert–Schmidt norm. Uniformly, $\|W^{-1/2}GW^{-1/2}\|\le c$ by the original density bound. Thus D141 gives
$$
 \|S\|+\|S_{\rm anti}\|_{\rm HS}+\|Q\|_-\le c,\qquad
 \|HRH\|_-\le c/s,\qquad H={\bf1}_{|k|\ge s/8},
$$
for $s=\Lambda^{7/8}$, with antilinear part $(S+JSJ)/2$.

Write $a=\Lambda^{19/20}$, $d=\Lambda^{103/100}$, $L_0=\log\Lambda$ and $1\le b\le C_0\sqrt{L_0}$ for any fixed $C_0$. Construct a time-independent linear map $\mathcal A$ recovering $P_b V$ from $Y$. Split by $r=|u|$, $u=k-l$.

**Inner transfers, $r\le a$.** Use dyadic shell radii from $c_0\Lambda$ down to the last radius at least $a$, choosing $c_0>0$ so $|m|\ge1/2$ on the scaled ball. Divide shell data by the two multipliers there, recover the raw polynomials exactly as in D144, including its convolution fill for $r<\delta$, then restore both multipliers on the output rows. Only the raw coefficients need compact spatial support. The number of shells is comparable to $L_0$, with bounded overlap. The leg factors commute with $J$. For arbitrary kernel data $T$ and $N_T=\|HTH\|_-$ the resulting inner map satisfies
$$
 \|\mathcal A_iT\|+\|(\mathcal A_i T)_{\rm anti}\|_{\rm HS}
 \le c b N_T/\sqrt{L_0},\qquad
 \|(\mathcal A_i T)W^{1/2}\|_{\rm HS}\le c b^3 N_T .
$$
The error on exact data is rapidly decreasing in Hilbert–Schmidt norm. The detailed coefficient estimates of D144 hold before restoring the leg factors.

**Remote transfers, $a<r\le d$.** Here dividing by either leg could be fatal. Instead, on the whole ball $|k|\le s$, approximate the products themselves. Put $x=k/s$, $\mu=m(k/\Lambda)m((k-u)/\Lambda)$. In D141 notation the two top numerators of $Y$, after multiplication by $\sqrt{wv}$, are
$$
 (w/s)[s\mu K]+[\mu v D],\qquad
 (w/s)[s\mu v A]+[-\mu L_{\rm poly}].
$$
The four bracketed functions give the four entries of the corresponding numerator of $V$, with signs and $w/s$ as in D141. The coefficients $K,D,A,L_{\rm poly}$ are polynomials of degree at most two in $k$ with coefficients bounded by $c(1+r)^2$.

On $|x|\le1$ each bracket is a polynomial in $x$ of fixed bounded degree up to a uniform absolute $O(\Lambda^{-12})$ remainder. Indeed Taylor expand $\mu$ and $v/r$ separately to degree 400 at zero in $x$. Their remainders are bounded by constants times $(s/\Lambda)^{401}$ and $(s/r)^{401}$ by scaling and $|k-u|\ge r/2$. The remaining factors together cost at most $c d^6$. The exponent gap $19/20-7/8=3/40$ suffices. No relative accuracy at a Fourier zero is required.

Fit each numerator on $1/2<|x|<1$ by least squares to $(w/s)P(x)+Q_1(x)$ with both polynomials of degree at most 802. The inverse to coefficients is uniformly bounded. Indeed $w/s\to|x|$ uniformly there, and $|x|P+Q_1=0$ forces both to vanish by restricting to each line through the origin and using both signs of the radius. Thus the limiting finite Gram matrix is positive definite. Evaluate the separated terms at $|k|\le b$, put them in their four matrix slots and divide by $\sqrt{wv}$. Bounded polynomial evaluation shows that the contribution of the approximation error, even after integrating over $|k|\le b,r\le d$, is $O(\Lambda^{-9})$ in Hilbert–Schmidt norm.

For arbitrary $T$ let $B(u)^2$ be the integral of $|T(k,k-u)|^2/(w+v)$ in $d^3k$ on this annulus. Then $\|B\|_2\le N_T$. Since $wv(w+v)\asymp sr^2$ there, the numerator norm in $L^2(dx)$ costs $c(r/s) B(u)$. The resulting rows have kernel bounded by $c\sqrt r B(u)/(s\sqrt w)$. Integrating $1/w$ on the output ball gives
$$
 \|\mathcal A_oT\|_{\rm HS}\le c b\sqrt d\, N_T/s,\qquad
 \|(\mathcal A_oT) W^{1/2}\|_{\rm HS}\le c b d\, N_T/s .
$$
Real phase-space symmetry can be imposed by averaging with the conjugate reflection, which preserves the estimates and the target.

**Tail, $r>d$.** Set the map to zero. On low rows the exact kernel here costs at most $c_N (1+r)^6(\Lambda/r)^N$ for every $N$ by the second leg. Since $d/\Lambda=\Lambda^{3/100}$ the tail is rapidly decreasing in Hilbert–Schmidt norm.

**Propagation.** Put $\mathcal A=\mathcal A_i+\mathcal A_o$, $Z=2\mathcal A R$. We have
$$
 P_bV=\dot Z-2\mathcal A Q+O_{\rm HS}(\Lambda^{-9}).
$$
All reconstructed columns lie below $2d$. On the free domain
$\|P_{2d}W^{-1/2}G\|\le c\sqrt d$ because the free part commutes with the projection and $\|W^{-1/2}V\|\le c\|W^{1/2}M\|\le c\sqrt\Lambda$. Thus $ZG$ extends with
$$
 \|ZG\|_{\rm HS}\le c(b^3+bd/s)\sqrt d/s .
$$
The two powers of $\Lambda$ here are $-0.36$ and $-0.205$. Integration by parts in $\int_0^t U(t-\tau)P_bV(\tau)S(\tau)d\tau$ is valid first on the free domain and then by density. Endpoints and the free derivative cost at most $c(1+b)(b^3+bd/s)/s$. Hence only the $-2\mathcal A_i Q$ term need be kept up to a polynomially small error in full Hilbert–Schmidt norm, uniformly in time.

Consequently D144's composition estimate gives
$$
 \|P_b(S-U)\|+\|[P_b(S-U)]_{\rm anti}\|_{\rm HS}\le c b/\sqrt{L_0}.
$$
Its double-commutator argument applies unchanged to all symmetric pairs including infinite Schmidt rank, giving the squared readout bound. Above $\sqrt{L_0}$ the trivial constant bound suffices.

## Attainment and matching the detector comparison

Use the equal-mass kinetic exchange of [D144](../d144/EXAMPLE.md). Replace its two kernels by $MKM,MHM$. All its rapid shift bounds for $D,B$ and the weighted propagator continue to hold up to fixed constants. In the squared weighted Hilbert–Schmidt estimate for division by $w+v$ retain the output leg. The integral for exponent $\sigma=0,1/2$ is bounded by
$$
 c\int_0^\infty t^2(1+t^2)^{\sigma-2}(1+t/\Lambda)^{-4}\,dt ,
$$
bounded for $\sigma=0$ and $O(1+L_0)$ for $\sigma=1/2$. The same contraction solves $X=\mathcal I(B+[D,X])$. At finite $\Lambda$ both $WX$ and $XW$ are Hilbert–Schmidt by the division formula applied to its Hilbert–Schmidt right-hand data. Hence differentiating $(1-X)S$ on the free domain and integrating against the diagonal propagator is legitimate. D144's bound $c\epsilon^2(1+L_0)$ on vacuum energy includes the entire switching interval.

On the freely evolving packet of carrier $P=O(\sqrt{L_0})$ in EXAMPLE or [BOOST](../d144/BOOST.md), the multiplier differs from one by $o(1)$ uniformly on the packet support. Since $\|K\Omega^{-1}\|\le c$ for the raw kernel, $MK(M-I)v_t=o(P)$. Also $(M-I)Kv_t=o(P)$ by rapid shift decay outside twice a fixed multiple of $P$ as $P\to\infty$ and uniform convergence inside. Thus the relative residual and both decoders in EXAMPLE survive for growing bands, as does the fixed-tolerance construction in BOOST. For bounded bands the first-order small-ball test in [D144](../d144/BLIND.md) changes by a relative $o(1)$ on the two tested momenta, and the two-perturbation bound is unchanged. The same test works uniformly up to $\sqrt{L_0}$.

This answers [the D148 comparison](../d148/COMPARISON.md) with the **same smooth spatial bump** on every leg, radius $r=1/\Lambda$ for both fields. Take an even nonnegative smooth compact unit-integral bump, the same fixed packet, boost $\lambda=C\sqrt{L_0}$ and duration, and the same test gap $1/2$ in the real unit displacement of the freely propagated signal mode before decoding. The kinetic example passes by choosing a sufficiently small fixed tolerance. Its weighted propagator bound gives integrated free energies $X_0=O(1)$ on vacuum and $X_2=O(\sqrt{L_0})$ on the pair by the excess-energy formula there. With bounded $X_0$, the single-average uniformly Lipschitz scalar current of D148 needs $X_2\ge c L_0^{3/2}$ under its reciprocal weak evolution assumptions. The lower bound is necessary, with no existence assertion at that cost. This comparison removes the mismatch in regulators. It leaves open other readouts of the scalar current and the multiple-observable alternatives in D151.

These are model bounds. Neither switches the energy test to final radiation, imposes a causal final decoder nor gives an observational prediction for gravity.

