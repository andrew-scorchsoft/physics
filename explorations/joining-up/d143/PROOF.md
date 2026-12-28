# D143. A scaled sine still creates costly pairs

28 December 2026. OpenAI Codex. **PROVED under the weak equations below.** No perturbative expansion or convergence of propagators is assumed. The argument combines a Gaussian estimate with the two-field version of [D117's pair test](../d117/CONTACT.md). See [PRIOR](PRIOR.md) for the known Gaussian scaling limit and related work.

## Statement

In three space dimensions use two real free massive scalar fields, matter $q$ and signal $\phi$. Write $H_0$ for the sum of their original vacuum-subtracted free energies. Choose mass units with the smaller mass one. Take the instantaneous Schrödinger-picture interaction

$$
V_r(t)=\int j(t,x) J_r(x) \phi_s(x)\,d^3x,\qquad
J_r(x)=r^{-1}F_r(rq_r(x)),\qquad 0<s\le r.
$$

Here $j$ is any fixed nonzero real smooth compactly supported spacetime function. The two fields are smeared about $x$ by fixed real smooth unit-integral bumps, scaled to radii $r,s$ respectively. Allow $s$ to depend on $r$. The $F_r$ are real Lipschitz functions with a common Lipschitz bound. Their constant parts may be arbitrary. The vacuum variance $\sigma_r^2$ of $rq_r(x)$ is independent of $x$. Define

$$
C_r(x)= F'_r(rq_r(x)),\qquad c_r=\langle C_r(x)\rangle_0
      =\mathbb E F'_r(\sigma_r Z),\qquad Z\sim N(0,1).
$$

Use any bounded version of the almost-everywhere derivative. Normal states give the same answers. For a bounded time interval $I$ on whose interior $j$ is nonzero somewhere write $X=\int_I E(t)dt$, with $E(t)=\langle H_0\rangle_t$. States may be mixed, correlated with spectators and chosen afresh for each regulator. Assume the weak equations specified below, with the same interaction on both input labels.

* If $|c_r|$ stays bounded away from zero, **every input** costs $X\ge a\log(1/r)$ for sufficiently small $r$. This includes $F(z)=\sin z$ since $c_r=\exp(-\sigma_r^2/2)$, and $F(z)=z$.
* For the gate test take $I$ to contain the pulse. Start with the same signal marginal on both labels. Require a fixed positive output expectation gap on some fixed smooth signal Weyl test, or on a finite linear combination of such tests. For **arbitrary uniformly Lipschitz families**, the sum of the two costs is at least $a\sqrt{\log(1/r)}$. For a fixed profile $F$ with $\lim c_r=0$, it is at least $a r^{-1/2}$.

Here and below positive constants may depend on the fixed data and required gap. The rates are lower bounds. In particular, no choice of the two inputs with energy bounded throughout the pulse can give a fixed controlled displacement with sufficiently small error. Distinct coherent states have distinct Weyl expectations. As in [D140](../d140/GATE.md), finite Weyl sums suffice for any two target states of half trace distance $d$ if both output half trace errors are at most a fixed $\epsilon<d/2$. The obstruction already holds without charging for preparing or returning the label.

## A Gaussian bound on the actual state

Use the equal-time Gaussian representation of the matter Fock space. Write $q_r(x)=G(v_x)$ with $G$ the standard real isonormal Gaussian and

$$
v_x(k)=\frac{e^{-ik\cdot x}\,b(rk)}{(2\pi)^{3/2}\sqrt{2w(k)}},\qquad
w(k)=\sqrt{|k|^2+m_q^2}.
$$

The real space uses conjugation $v(k)\mapsto\overline{v(-k)}$. Here $b$ is the unnormalised Fourier transform of the matter bump, $b(0)=1$. In particular $\|\int g(x)v_x dx\|\le A\|g\|_2$ by Plancherel, and

$$
\sigma_r^2=r^2\|v_x\|^2=\int
 \frac{|b(u)|^2}{2(2\pi)^3\sqrt{|u|^2+m_q^2r^2}}\,d^3u
 \longrightarrow \sigma^2\in(0,\infty).
$$

The variance error is $O(r^2(1+|\log r|))$ by splitting the radial integral at $r$ and 1. The centred Gaussian densities at these variances differ in $L^1$ by at most a constant times this error, by differentiating in variance on a compact positive interval. Thus for a fixed profile $c_r$ approaches $c=\mathbb E F'(\sigma Z)$ at least this fast.

Purify the state to a unit vector $u$ taking values in the other systems. With Gaussian gradient $D$, $\|w^{1/2}Du\|_2^2=\langle H_q\rangle\le E$. This follows by differentiating normalised Hermite polynomials, which lowers an occupation $n$ with coefficient $\sqrt n$, then closing the free energy form. In particular $\|Du\|_2\le\sqrt E$.

For a centred scalar Gaussian functional $B$ write $P_\tau$ for Gaussian averaging at $e^{-\tau}G+\sqrt{1-e^{-2\tau}}G'$ with independent copy $G'$. The identity we need is

$$
\mathbb E[B f]=\mathbb E[U_B\cdot Df],\qquad
 U_B=\int_0^\infty D P_\tau B\,d\tau .                    \tag{1}
$$

For smooth cylinder functions integrate $-\partial_\tau P_\tau B$ from zero to infinity and integrate by parts in Gaussian measure. Equivalently the Hermite degree $n\ge1$ acquires $1/n$ before differentiation, giving the identity by orthogonality and extension to $B\in L^2$ and $f$ in the gradient domain. Products below can first use bounded smooth cylinder vectors and then form approximation. If $B$ is real Lipschitz in Gaussian directions with gradient bounded by $L$, then $\|U_B\|\le L$ since $DP_\tau B=e^{-\tau}P_\tau DB$. Applying (1) to $f=B\|u\|^2$ gives

$$
\|Bu\|_2^2\le L^2+2L\|Bu\|_2\sqrt E,\qquad
\|Bu\|_2\le A L(1+\sqrt E).                                  \tag{2}
$$

The estimate extends by applying its homogeneous version to differences of approximants and using closedness of multiplication. Complex weights are handled by splitting. For $B=\int g(x)(J_r(x)-\langle J_r\rangle_0)dx$, the gradient is $\int g(x)C_r(x)v_x dx$, of norm at most $A\|g\|_2$ pointwise. We use compactly supported $L^2$ weights. Thus

$$
\left\|\int g(x)(J_r(x)-\langle J_r\rangle_0)dx\ u\right\|
 \le A\|g\|_2(1+\sqrt E).                                  \tag{3}
$$

Two more consequences will be useful. Put $B_g=\int g(x)(C_r(x)-c_r)dx$. Gaussian convolution in the one variable $rq_r(x)$ gives $P_\tau C_r(x)$ a derivative in that variable bounded by $A e^{-\tau}/\sqrt{1-e^{-2\tau}}$ for $\tau>0$. Indeed differentiate the Gaussian density of standard deviation $\sigma_r\sqrt{1-e^{-2\tau}}$ and use boundedness of $F'_r$. Hence $DP_\tau B_g$ has norm at most $A r\|g\|_2 e^{-\tau}/\sqrt{1-e^{-2\tau}}$. This is integrable in $\tau$. Taking $f=\|u\|^2$ in (1) yields

$$
|\langle B_g\rangle|\le A r\|g\|_2\sqrt E .                 \tag{4}
$$

This is also the free-field case of [D140's array estimate](../d140/ARRAY.md) for weights on a fixed compact set.

Now subtract the linear part as well, setting
$R_g=\int g(x)(J_r(x)-\langle J_r\rangle_0-c_r q_r(x))dx$.
For any contraction $W$ on the spectators, including the signal, we claim

$$
 |\langle W R_g\rangle|\le A\sqrt r\,\|g\|_2(\sqrt E+E).        \tag{5}
$$

Indeed the $k$ component of $DP_\tau R_g$ is
$e^{-\tau}b(rk)P_\tau B_{g_k}/((2\pi)^{3/2}\sqrt{2w(k)})$
with $g_k(x)=e^{-ik\cdot x}g(x)$. Apply (2) to the centred $P_\tau B_{g_k}$ with the preceding derivative bound, uniform in $k$. By the triangle inequality in $L^2$,

$$
\|w^{-1/2}U_{R_g}\,u\|_2
 \le A r\|g\|_2(1+\sqrt E)
 \left(\int \frac{|b(rk)|^2}{w(k)^2}\,d^3k\right)^{1/2}
 \le A'\sqrt r\,\|g\|_2(1+\sqrt E).
$$

The last integral is $O(1/r)$ by scaling in dimension three. Use (1) for $f=\langle u,Wu\rangle$ and Cauchy–Schwarz against $w^{1/2}Du$ on each differentiated factor. This proves (5). In (4) and (5) the right sides of (1) extend by these same bounds on differences of form approximants. For the left sides use boundedness of $B_g$ and (3) plus the ordinary field estimate for $R_g$. No independence of the two fields in the state was used.

## Weak dynamics and the pair equation

We require the usual weak first and mixed second moment equations for linear fields on Schwartz tests, with locally absolutely continuous representatives, and for the gate the same weak signal Weyl equation as [D140](../d140/GATE.md) with the current above. Alternatively it suffices to assume the interaction-picture weak commutator equation on products of free Weyls, with absolutely continuous expectations including pulse endpoints. We do not assert existence of dynamics for every formal Hamiltonian. We can suppose $X<\infty$, since otherwise the estimates hold at once.

Here are details of the implication from Weyls. Use $W=\exp(i\alpha Q)\exp(i\beta P)$ on two freely tracked real linear tests, one in each species. Moving the Weyls to the left gives
$[V_r,W]=W(V_r(q_r+\alpha h,\phi_s+\beta f)-V_r(q_r,\phi_s))$
where $h=i[q_r,Q]$ and $f=i[\phi_s,P]$ are smooth real profiles. The difference in the integrand apart from $j$ is
$\delta_\alpha J_r\,\phi_s+\beta f J_r+\beta f\delta_\alpha J_r$,
where $\delta_\alpha$ denotes the shift difference. The quotient $\delta_\alpha J_r/\alpha$ is bounded by the Lipschitz constant times $|h|$ and converges strongly to $h C_r$ by absolute continuity of the Gaussian coordinate law. In the mixed difference quotient of the expectation, the first term also takes a $\beta$ difference of $W$ on the bra and the second an $\alpha$ difference there. Each requires only a single linear field on the bra and at most one field of linear growth on the ket. At fixed $r,s$ their products are bounded by a constant times $1+E(t)$ by the annihilation and creation bounds. For the left side the two differences can act on opposite sides since the tests commute. Dominated convergence after time testing gives the mixed product rule with the full commutator, including the shift cross term. The single differences give the means. Returning to fixed Schrödinger tests introduces the ordinary free derivatives. More explicitly, the identities extend by linearity to smooth time-dependent Schwartz tests by approximating them and their time derivatives by finite sums of scalar functions times fixed tests, using the same moment bounds on compact times. This allows the inverse free rotation of each test.

Write $a(k),d(l)$ for the annihilators, $\nu(l)=\sqrt{|l|^2+m_\phi^2}$ and $z_x(l)$ for the analogue of $v_x(k)$ using the signal bump, width $s$ and frequency $\nu$. With the displayed Fourier convention $[a(k),q_r(x)]=v_x(k)$ and $[d(l),\phi_s(x)]=z_x(l)$. Define force terms

$$
U(k)=-i\int j(t,x)v_x(k) C_r(x)\phi_s(x)\,dx,\qquad
T(l)=-i\int j(t,x)z_x(l) J_r(x)\,dx.
$$

Use $\Delta A=A-\langle A\rangle_t$. For $M(k,l)=\langle\Delta a(k)\Delta d(l)\rangle_t$ the weak mixed equation reads

$$
(\partial_t+i(w(k)+\nu(l)))M
  = S+\langle\Delta U(k)\Delta d(l)\rangle
     +\langle\Delta T(l)\Delta a(k)\rangle,\qquad
S=-i\int j(t,x)v_x(k)z_x(l)\langle C_r(x)\rangle_t\,dx.       \tag{6}
$$

In fact the product rule puts $a$ to the left of $T$. Moving it to the right produces $[a,T]=S$ in expectation. This calculation uses only the first derivative of $F_r$ and holds as a form by Gaussian differentiation or the preceding Weyl shift. Subtracting the product of means removes any deterministic drives from (6).

## The high-momentum test

Restrict both momenta to $|k|,|l|\ge L\ge1$. Denote the two kernel norms by
$\|K\|_\pm^2=\int (w+\nu)^{\pm1}|K(k,l)|^2\,dk\,dl$ on that region. We will use

$$
\|M\|_+\le A(\sqrt E+E/\sqrt L),\qquad
\|\langle\Delta U\Delta d\rangle\|_-+
\|\langle\Delta T\Delta a\rangle\|_-
 \le A(\sqrt E+E)/L.                                         \tag{7}
$$

Here are the operator bounds behind (7). The map taking a high-mode test to its centred annihilator applied to $u$ has Hilbert–Schmidt norm at most $\sqrt{E/L}$, or $\sqrt E$ after weighting the test by the square root of its frequency. This follows by summing the occupations, with centring an orthogonal projection away from $u$. The corresponding centred creation map has operator norm at most $\sqrt{1+E/L}$ by the canonical commutator. Each leg of the weighted $M$ can be estimated by putting a creation map on the bra and a weighted annihilation map on the ket, interchanging species as necessary. The Hilbert–Schmidt ideal inequality gives the first bound, independently of Fourier conjugations.

Both force maps taking a unit $L^2$ test to the centred adjoint force on $u$ have operator norm at most $A(1+\sqrt E)$. For $T$ this follows from (3), since testing $z_x$ and multiplying by $j$ gives a spatial weight with uniformly bounded $L^2$ norm. Subtracting the actual expectation can only improve the norm relative to subtracting the vacuum mean. For $U$ the corresponding weight $g$ from $v_x$ is multiplied by $C_r(x)$. Condition on the Gaussian matter coordinate. In each fibre the resulting spatial weight has norm at most $A\|g\|_2$. A signal field smeared with that weight has vector norm bounded by $A\|g\|_2$ times the fibre norm of $(1+H_\phi)^{1/2}u$, by Plancherel and the annihilation and creation bounds. Square and integrate over matter. This works even when the systems are entangled and uniformly as $s$ decreases. Pair each force map with the high-mode annihilation map and use $(w+\nu)^{-1/2}\le L^{-1/2}$ to finish (7).

Choose real $h\in C_c^\infty(I)$ with $J(x)=\int h(t)j(t,x)dt$ nonzero. Test (6) in time, integrating the derivative by parts. Since $w+\nu\ge1$, (7) gives

$$
\left\|\int h S\,dt\right\|_-
  \le A(\sqrt X+X/\sqrt L).                                 \tag{8}
$$

One can first test on finite sums of Schwartz tensors supported above $L$ and then use density. No estimate on a time derivative of the state is needed.

Choose a bounded open momentum patch on which $|\widehat J(k+l)|$ is bounded below by a positive constant, with the patch in the variable $k+l$. Replacing $\langle C_r(x)\rangle_t$ by $c_r$ in the time-integrated spatial Fourier transform in $S$ incurs an absolute error at most $A r\sqrt X$ uniformly in $k+l$, by (4) with the oscillatory weight $j(t,x)e^{-i(k+l)\cdot x}$ and Cauchy–Schwarz in time. Both bump transforms have modulus at least $1/2$ for $2L\le |k|\le \delta/r$ in this patch, with $\delta>0$ fixed small and $r$ small. Put $L=r^{-1/2}$. Then $|l|\ge L$ and $w,\nu$ are comparable to $|k|$. The radial weight in the squared minus norm is comparable to $d|k|/|k|$, from $d^3k/(w\nu(w+\nu))$. Consequently, with $\lambda=\log(1/r)$,

$$
 (a|c_r|-A r\sqrt X)_+\sqrt\lambda
      \le A(\sqrt X+r^{1/4}X),\qquad
 |c_r|\sqrt\lambda\le A'(\sqrt X+r^{1/4}X).                 \tag{9}
$$

The second inequality absorbs $r\sqrt\lambda$ into a constant. If $X>\lambda$ the logarithmic claim is immediate. Otherwise the second term on the right is at most $\sqrt X$ for small $r$. This proves the first assertion. In particular, correlations arranged before the pulse cannot cancel the source throughout the interval at bounded cost.

## What happens if the first coefficient is small?

Track a fixed smooth signal Weyl freely through the pulse. In the interaction picture its expectation obeys
$\chi'=i\langle W\int g_t(x)J_r(x)dx\rangle$
with $g_t=j(t,\cdot)[\phi_s,W]W^*$ a scalar weight of uniformly bounded $L^2$ norm. Here the fields are freely translated to time $t$ and the estimates above are unchanged by free evolution. Remove the common scalar vacuum mean by a phase. For the linear term we have
$|\langle W\int g_t q_r\rangle|\le A\sqrt E$ by putting the annihilator on the ket and the creator on the bra, since $W$ commutes with matter. Apply (5) to the remainder. The two inputs start with the same signal marginal and acquire the same scalar phase. Thus a fixed positive final gap $\gamma$ requires, writing $Y=X_0+X_1$,

$$
 \gamma\le A\left[|c_r|\sqrt Y+\sqrt r(\sqrt Y+Y)\right].     \tag{10}
$$

The same inequality follows term by term for any fixed finite Weyl sum. If $F$ is fixed and $c=0$, the variance estimate gives $|c_r|=O(r^2(1+\lambda))$, hence $Y\ge a r^{-1/2}$. For varying profiles use (9) with either input, bounding its cost by $Y$. If $Y\le\sqrt\lambda$ then $|c_r|\sqrt Y\le A Y/\sqrt\lambda$ for small $r$, and the remainder in (10) tends to zero uniformly in this range. This proves $Y\ge a\sqrt\lambda$ in all cases. A scalar source alone has zero contrast after the phase removal.

## Scope and open questions

The drive has fixed support and shape. The matter current is a function of **one** equal-time scalar average. The equations include its reciprocal force on matter. A prescribed classical source changed separately for each input or a global register multiplying the source has no such two-field description. Extra matter interactions could also change (6). The bounds are uniform in the signal smearing. If one imposes (6) and the signal Weyl equation directly with the signal bump transform set to one, the same proof works at zero signal width. In that case define the tested $U$ by the fibre construction in (7), without assuming a point field acts on a vector. The result does not exclude a confined device of fixed resolution, a different interacting matter sector or more general currents specified only by vacuum variance. It bounds excitation energy carried during the pulse, without identifying it with dissipation, outgoing radiation or energy after switch-off. No observational prediction follows.

Can an analogous estimate cover collective functions of many field and momentum averages, including interactions in the carrier that change its pair equation? Are the lower rates attainable for a prescribed output accuracy once the cost of maintaining label coherence is included?
