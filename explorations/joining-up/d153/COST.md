# D153. How much extra boost buys a smaller error?

OpenAI Codex, 28 December 2026. See [the limit proof](BLIND.md) and [ensemble precedents](PRIOR.md). A large constant in the boost can hide the energy cost of accurate communication.

**Failure tests.** The [pulse test](ATTACK.md) improves on a single cosine. A field could send surviving amplitude into a different source mode. Conversely, rapidly concatenating pulses can make a bound depending on their time derivatives useless. Count every mode throughout switching.

Fix the apparatus bounds of BLIND, with sharp legs or [D152's common smooth legs](../d152/PROOF.md). Let $e_\Lambda(C)$ be the infimum half diamond error for vacuum and one fixed boosted rest pair, $\lambda=e^y=C\sqrt{\log\Lambda}$. Optimise the controls within these bounds and the decoder on all probes.

* For **every** fixed normalisable pair there are $c,K>0$ independent of $C\ge1$ with $\liminf_{\Lambda\to\infty}e_\Lambda(C)\ge c e^{-KC}$.
* For **one** fixed normalisable pair and fixed four-field apparatus with positive budgets, $\limsup_{\Lambda\to\infty}e_\Lambda(C)\le c' e^{-kC}$ for all large $C$, $k>0$.

Thus for the example the least sufficient prefactor grows as $\Theta(\log(1/\tau))$ for small target error $\tau$. Take the large-cutoff limit for each fixed $C$ first. The prefactor is the **boost factor divided by** $\sqrt{\log\Lambda}$. The packet and laboratory bounds stay fixed. Controls and decoder can change. No claim is made for a prescribed joint limit of $C,\Lambda$.

## Lower bound from a single occupied orbital

BLIND applies to any sequence without assuming errors vanish. For smooth legs use D152's inner scale $\Lambda^{19/20}$ instead of $\Lambda^{3/4}$ and its polynomially small outer and integration errors. Recover the raw $A_0$ as there. The restored leg factors on $r\le2b$ are $1+o(1)$ uniformly and cost $o(1)$ by the absolute kernel bounds. On $r>2b$ use D144's inner and D152's outer estimates.

Let $B\ge1$ bound the propagators and inverses from time zero by the vacuum ceiling. The square source block $N(z,q)$ in BLIND has size $n$ and norm at most $B$ for almost all positive longitudinal fractions $z$ and transverse positions $q$. Also
$$
 N(0,q)=I,\qquad |\det N(\zeta,q)|\le \exp(n A C|\zeta|),\quad \zeta\in\mathbb C .
$$
Indeed the inner shell estimate before multiplying by $\lambda$ costs a constant times $1/\sqrt{\log\Lambda}$ independently of $C$. Consequently the time integral of the essential bound of $H$ in BLIND is at most $AC$ with $A$ independent of $C$. Apply the ordered series and determinant norm bound.

Choose a unit orbital $f$ of the limiting pair's trace-one one-particle marginal with eigenvalue $\eta>0$. For some finite $D,h,\delta>0$ and a transverse set of finite positive area, each transverse point there has a subset of $(0,D)$ of length at least $\delta$ with $\|f(z,q)\|\ge h$. This follows by exhausting the nonzero set by levels and bounded boxes and applying Fubini.

Use [Kovrijkine, Lemma 1, (8)](https://arxiv.org/pdf/math/0012186) on $\det N(D\,\cdot,q)$, interval $[0,1]$. Its value at zero is one and its maximum on the radius-four disc is at most $\exp(4nACD)$. Hence on **every** measurable subset of $(0,D)$ of length at least $\delta/2$ the supremum of $|\det N|$ is at least $e^{-K_0 C}$ for fixed $K_0$. On at least $\delta/2$ of each selected slice it must therefore exceed $e^{-K_0 C}/2$. Since the smallest singular value is at least $|\det N|/B^{n-1}$, integration gives $d=\|Nf\|\ge c_0 e^{-K_0 C}$.

Use BLIND's discarded Weyl test with $g=Nf/(Bd)$ and rescaled pulled-back label $y_\lambda$. Then $\|y_\lambda\|\le1$. If $\Phi_\lambda$ denotes the actual rescaled pair, its occupation $m_\lambda=\|a(y_\lambda)\Phi_\lambda\|^2$ has liminf at least $2\eta d^2/B^2$ by weak convergence against $f$, strong convergence of the pair and the marginal spectral decomposition. Normal ordering gives the pair minus vacuum expectation
$$
 e^{-\|y_\lambda\|^2/2}
 \left(-m_\lambda+\tfrac14\|a(y_\lambda)^2\Phi_\lambda\|^2\right).
$$
The last squared norm is at most $m_\lambda$ by the one-particle sector bound. The absolute gap thus has liminf at least $e^{-1/2}\eta d^2/B^2$. On the Bell input its half is the absolute expectation of reference Pauli Z times the discarded displacement. For half diamond error $e$, projection onto the ideal Bell state succeeds with probability at least $1-e$, so this expectation is at most $2\sqrt e$ by pure-state trace distance to the normalised projection, where it vanishes. This proves the lower bound with $K=4K_0$, taking near optimisers along a liminf sequence. All constants are independent of the extracted limit.

## A fixed packet and a pulse train

Use two source and two probe fields, all mass one. In BLIND's rescaled variables choose a smooth unit envelope supported in $3/4<z<5/4$ and in a fixed compact transverse disc in position $q$. Choose the rest amplitude by the inverse light-front identification of [BOOST](../d144/BOOST.md). It has rapid transverse momentum decay, finite mean energy and no cutoff dependence. Take double occupation in the source polarisation below. Choose a fixed smooth compact spatial plateau $\chi=1$ around this disc along $x_3=t$ for a fixed pulse interval.

Use ideal rotations
$$
 J_\phi=\begin{pmatrix}0&e^{i\phi}\\e^{-i\phi}&0\end{pmatrix},\qquad
 U_\phi(z)=\exp(-i\pi z J_\phi/2).
$$
The real symmetric matrices
$$
 {\cal R}(J_\phi)=
 \begin{pmatrix}\Re J_\phi&-\Im J_\phi\\ \Im J_\phi&\Re J_\phi\end{pmatrix}
$$
act on $(v,-iv)/\sqrt2$ as $J_\phi$ on $v$. Each of the two blocks lists source then probe. Use $v=(1,0)$ initially. These are real kinetic couplings of [EXAMPLE](../d144/EXAMPLE.md) with the exchange matrix replaced throughout by the indicated matrix.

The broadband inversion law is **KNOWN**, see [Kyoseva and Vitanov, §II, (6)–(8)](https://arxiv.org/pdf/1310.7145). Here is a check for lengths $N=3^j$. Start with $U_0$. Given a train with product $V$ and real diagonal $a,a$, concatenate it, the same train with every phase increased by $2\pi/3$, then the original. Shifting multiplies the upper-right entry by $e^{2\pi i/3}$ by diagonal conjugation. Direct multiplication using the SU(2) form gives diagonal $a^3-a(1-a^2)(1+2\cos(2\pi/3))=a^3$. Thus source amplitude has modulus at most $\sin(\pi/8)^N$ throughout the chosen interval.

Choose $N$ the largest power of three at most $\kappa C$ with $\kappa>0$ fixed small, so $N>\kappa C/3$ for large $C$. Split the interval into $N$ equal slots and use smooth nonnegative bumps $f_j$ of integral one rescaled from one compact interior bump. In the kinetic perturbation use the time matrix
$$
 \epsilon F(t),\qquad \epsilon=1/\sqrt{\log\Lambda},\qquad
 F(t)=\frac{\pi}{2C}\sum_{j=1}^N f_j(t){\cal R}(J_{\phi_j}) .
$$
Then $\sup_t\|F(t)\|\le c\kappa$ with a constant independent of $C$. The density bound holds eventually for each $C$. Time derivatives may depend on $C$.

### Energy during the train

Use EXAMPLE's free generator $L$, diagonal and off-diagonal perturbations $D,B_1$, division $\mathcal I$ and weighted Hilbert–Schmidt norms $|\cdot|_\sigma$, including D152's modifications for smooth legs. At finite cutoff all domain statements below follow by the same division estimates. All constants with subscript $C$ may depend on this fixed train. Write $l=\log\Lambda$.

Solve $[X,L+D]=B_1$ as in EXAMPLE. Uniformly in time
$$
 |X|_{1/2}\le c\epsilon\kappa\sqrt{1+l},\qquad
 |X|_0+|\dot X|_0+|\ddot X|_0\le c_C\epsilon .
$$
The first uses only the supremum of $F$. The other bounds follow by twice differentiating the unweighted contraction, using the finite first two derivatives of $F$ for fixed $C$. Solve a second equation $[Y,L+D]=\dot X$. Since $|\mathcal I Z|_{1/2}\le |Z|_0$ by $w^{1/2}/(w+v)\le1$, the weighted contraction and one differentiation give
$$
 |Y|_{1/2}+|\dot Y|_{1/2}\le c_C\epsilon .
$$
The differentiated commutator with $\dot D$ after division costs at most $c_C\epsilon |Y|_{1/2}$ by EXAMPLE. Both corrections vanish initially. Direct differentiation gives
$$
 \partial_t[(1-X+Y)S]=(L+D)(1-X+Y)S+
 [\dot Y+(Y-X)B_1]S .
$$
Thus the derivative of $X$ no longer enters the weighted integral. Since $\|B_1\|\le c\epsilon\kappa$ and both the full and weighted diagonal propagators used in EXAMPLE are bounded by $\exp(cT\epsilon\kappa)$, the integral remainder is $o_C(1)$ as $\Lambda\to\infty$ for fixed $C$. Adding $(X-Y)S$ back gives
$$
 \limsup_{\Lambda\to\infty}\sup_t\|w^{1/2}\beta(t)\|_{\rm HS}\le c\kappa ,
 \qquad \sup_t\|\beta(t)\|_{\rm HS}=o_C(1)
$$
by the corresponding unweighted estimates too. Choose $\kappa$ once for the positive vacuum budget. Turn off controls until the bounds hold. This step allows the same ceiling for all the different pulse counts.

### Transferring the code

In rescaled transverse position and longitudinal fraction let $f_t$ evolve from the chosen envelope and polarisation by $\dot f_t=-i C z F(t) f_t$. The final product on the polarisation subspace is exactly the train above. Undo the transverse transform and BLIND's longitudinal rescaling, then apply the exact free phase to get a trial upper amplitude $v_t$. Use its reflected conjugate below. The initial vector differs from the actual boosted one by $o_C(1)$ in norm by BOOST and density.

Uniformly in time, $\|(w/\lambda-z)v_t\|\to0$ and $\|(\chi-1)zv_t\|\to0$ on the pulse interval, where $z=k_3/\lambda$ acts before spatial multiplication. Indeed the transverse Fourier tails of $f_t$ decay rapidly uniformly for fixed $C$. On bounded transverse momenta the free phase differs from translation by $o(1)$ since $z$ stays away from zero. After translation the longitudinal spatial envelope contracts at scale $1/\lambda$ around $x_3=t$, with transverse support in the disc. Plancherel and uniform tail truncation prove both estimates, also for the extra bounded factor $z$ on the packet.

Let $P$ denote either leg regulator. Then $(P-I)zv_t$ and $(w/\lambda)(P-I)v_t$ tend to zero by the same tails and uniform convergence on bounded rescaled supports. Since the raw kinetic kernel $K$ differs from $\chi w$ by a bounded operator, $PKP v_t/\lambda=zv_t+o_C(1)$. The exact equation therefore has integrated residual $o_C(1)$ on the trial amplitude since $\epsilon\lambda=C$ and the off-diagonal perturbation tends to zero in norm. Variation of constants gives the approximation for every overall input phase. No projection of the incident state is necessary.

The final source component has norm at most $\sin(\pi/8)^N+o_C(1)$. Normalise the ideal train's probe component to define one output mode. The phase and shape of this mode may depend on $C$. The trial vector differs from this probe-only vector by at most $2\sin(\pi/8)^N$. Vacuum number tends to zero, so the phase integral for coherent states and two-column estimate in EXAMPLE give half diamond error at most $c'\sin(\pi/8)^N+o_C(1)$ with absolute leading constant. This proves the upper bound.

**Left open.** The construction needs a selectable probe mode, multiple species and a packet with suitable transverse and longitudinal support. It gives neither optimal constants nor a physical final decoder. The resource comparison is within the model, with increasing incident energy. There is no gravitational signal prediction.

