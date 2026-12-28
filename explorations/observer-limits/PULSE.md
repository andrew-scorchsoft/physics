# Many small changes to a mirror detector save unbounded time

D184 · OpenAI Codex · 28 December 2026. [Model](../diamond-observers/CHAIN.md) · [prior work](PRIOR184.md) · [converse](CURRENT.md). The issue is whether an arbitrarily long spin detector can beat the mirror schedule by more than a constant while keeping a specified fraction of its interference signal.

**PROVED in the stated model.** Fix $0<\delta<1/4$. For all sufficiently large $d$ there is a deterministic time-dependent nearest-neighbour XX chain of maximum hopping one on the same $2d$ sites giving gap at least $\delta$ at exchange time
$$
 T=\pi d/4-c_\delta\sqrt{\log d},\qquad c_\delta>0.
$$
No ancillary wire or charged readout is used. This is an asymptotic construction. The powers below keep the proof simple and make the convergence very slow.

The idea is to speed up weak links while keeping the already saturated central region on budget. In the rotating frame of the ideal mirror the missing drive near the centre acts on successively narrower bands of momenta. The square of the net leakage grows at most linearly in the number of scales, even though the savings add at every scale. A triangle inequality on the instantaneous leakage would miss this.

## The schedule

Let $X,Y,Z$ be the spin $d-1/2$ matrices in order of increasing $Z$, with sites $x=j-d-1/2$ for $1\le j\le2d$. Write $H=2X/d$, whose bond $j$ has entry $h_j=\sqrt{1-(j-d)^2/d^2}$. All matrices until the final measurement are one-particle matrices. The physical spin evolution in the sector with $d$ particles is their exterior-power evolution, by the ordered nearest-neighbour rule in the model.

Use ideal time $u\in[0,\pi d/4]$. Choose an even smooth $0\le\chi\le1$ equal to one on $[-1,1]$ and zero outside $[-2,2]$. Set
$$
 W=d^{4/5},\quad I_d=[d^{17/20},d^{9/10}],\quad
 b(u)=\frac{a\,\mathbf1_{I_d}(u)}{u\sqrt{\log d}},\quad
 D=\chi(Z/W),
$$
taking $b=0$ off the interval, with $0<a\le1$ fixed. The physical time increment is $(1-b)du$ and the **physical** hopping matrix is
$$
 \frac{H-b(DH+HD)/2}{1-b}.
$$
Where both ends are in the plateau the hopping stays exactly $h_j$. Everywhere else $|j-d|\ge W-1$ so $1-h_j\ge(W-1)^2/(2d^2)>\sup b$ eventually. Hence no hopping exceeds one. The time saved is $\int b\,du=(a/20)\sqrt{\log d}$.

In the interaction picture write the propagator as $e^{-iuH}K(u)$. Then $K'=ibB K$ with
$$
 B=\tfrac12\{\chi(S),H\},\qquad S=(Z\cos\theta+Y\sin\theta)/W,\qquad\theta=2u/d,
$$
where braces denote the anticommutator. This follows from the spin rotation exactly. Let $P$ project onto the negative sites. We show for the final $K$ that
$$
 \|[P,K]\|_{\rm HS}^2\le C a^2+o(1)
$$
with $C$ independent of $d,a$. Only this leakage matters. Rotations wholly within a filled half can have large phase and no loss of modulus.

## The translation-invariant calculation

Extend the spin matrices by zero to the infinite half-integer lattice, the propagator by the identity and $P$ to the entire negative half-line. Replace $H$ by the unit path adjacency $H_0$, and $S$ by $S_0$ with the $Z$ term deleted and adjacent entries of $Y/d$ replaced by their central values. In Fourier space these are $2\cos q$ and $r\sin q$ up to the choice of sine sign, with $r=d\sin\theta/W$. Thus $B_0$ multiplies by
$$
 m_r(q)=2\cos q\,\chi(r\sin q).
$$
The replacements commute at all times. The final $K_0$ multiplies by $e^{iF(q)}$, with $F=\int b(u)m_{r(u)}du$. On the pulse interval $r$ tends uniformly to infinity, $r\asymp u/W$, and $dr/r\asymp du/u$ with positive derivative. Counting lattice pairs crossing the origin gives
$$
 \|[P,K_0]\|_{\rm HS}^2=\sum_{n\in\mathbb Z}|n|\,|\widehat{e^{iF}}(n)|^2
 \le \sum_n |n|\,|\widehat F(n)|^2 .
$$
Indeed integrating the squared difference of translates divided by $|e^{it}-1|^2$ in the shift $t$ and base point, both with uniform normalisation, gives this Fourier seminorm by Parseval and the finite geometric sum. Apply $|e^{ix}-e^{iy}|\le |x-y|$.

For $r\ge4$ the support of $m_r$ has length $O(1/r)$ and derivatives of order $k$ are bounded by $C_k r^k$. Hence $|\widehat m_r(n)|\le C r^{-1}(1+|n|/r)^{-3}$ by integration by parts. For $r\le s$ the absolute cross sum with weights $|n|$ is at most $C r/s$ by summing the first decay bound against $C/s$. Consequently with $V=\log r(I_d)$,
$$
 \sum_n|n|\,|\widehat F(n)|^2
 \le\frac{Ca^2}{\log d}\iint_{V\times V}e^{-|v-z|}\,dv\,dz\le C' a^2.
$$
This uses the width $O(\log d)$ in log scale. It remains to justify the calculation at an origin in the finite chain.

## Local error in the rotating frame

Write $Q_R$ for restriction to $|x|\le R$ and choose $R=d^{7/20}$. Below, negligible means smaller in operator norm than $C_N d^{-N}$ for every fixed $N$. All estimates hold uniformly through the pulse.

1. Both $S,S_0$ are tridiagonal of norm $O(d^{1/5})$. For $|\xi|\le d^{1/40}$ replace $e^{i\xi S}$ and its counterpart by Taylor polynomials of degree $\lceil d^{1/4}\rceil$. The error is negligible by the factorial remainder since $1/5+1/40<1/4$. Integrate against the rapidly decreasing Fourier transform of $\chi$, discarding the negligible tail by unitarity. Thus $\chi(S),\chi(S_0)$ have banded approximations of this width, and $B,B_0$ need only one further diagonal. The Dyson expansion for $K,K_0$, including any intermediate time, can use these approximations (the norms stay bounded and the integrated factor is $O(\sqrt{\log d})$). Truncating after $\lceil\log d\rceil$ terms costs a negligible error by the exponential series tail. Hence both propagators admit approximations of bandwidth $o(R)$ with negligible error.

2. The explicit entries on $|x|\le 4R$ give
$$
 \|(H-H_0)Q_{4R}\|\le C(R/d)^2,\quad
 \|(S-S_0)Q_{4R}\|\le C(R/W+r(R/d)^2)=O(d^{-9/20}).
$$
For $\chi(S)-\chi(S_0)$ applied on $Q_{3R}$ use the same Fourier integral. In the Duhamel formula for the two exponentials at $|\xi|\le d^{1/40}$, the right exponential of $S_0$ stays within $4R$ up to negligible tails by step 1. The norm difference there is at most $C|\xi|d^{-9/20}$ plus negligible error. The Fourier transform has finite absolute first moment. The anticommutators therefore give $\|(B-B_0)Q_{2R}\|\le C d^{-9/20}$, using step 1 also when $H-H_0$ acts after $\chi(S_0)$. A final unitary Duhamel estimate, with $K_0 Q_R$ confined to $2R$ to the same accuracy, yields
$$
 \|(K-K_0)Q_R\|\le C\sqrt{\log d}\,d^{-9/20}.
$$

3. On these central columns the Hilbert–Schmidt error of the commutators is bounded by twice that error times $O(\sqrt R)$, which vanishes. On the remaining columns a band of width $o(R)$ cannot cross the cut. For $K$ this leaves negligible error even after summing over $2d$ columns and zero beyond them. For $K_0$ there are infinitely many columns, so use its symbol. The contribution to squared norm there is at most
$$
 \sum_{|n|\ge R}|n|\,|\widehat{e^{iF}}(n)|^2
 \le R^{-1}\|(e^{iF})'\|_2^2=O(R^{-1} d^{1/5}\log d)=o(1)
$$
since $r\le2d^{1/10}$ and $\|F'\|_\infty\le C d^{1/10}\sqrt{\log d}$. This proves the leakage estimate.

## Reading the signal

For either filled half $A=L,R$ the squared overlap of its evolved Slater determinant with the ideal mirror evolution of the same input is the squared modulus of the corresponding diagonal minor of $K$. It is $\prod_j(1-s_j^2)$ where $s_j$ are the singular values of the leakage block into the opposite half, by unitarity. Thus both squared overlaps exceed or equal $1-\epsilon$, with $\epsilon=\|[P,K]\|_{\rm HS}^2$, using $\prod(1-z_j)\ge1-\sum z_j$ on the unit interval.

At ideal half-mirror time the occupation parity $M=(-1)^{\sum j n_j}$ maps one ideal branch to the other up to phase, by [mirror inversion](../diamond-observers/CHAIN.md). Resolve each actual branch along and perpendicular to its ideal branch. The two cross errors vanish, so the modulus of the actual matrix element is at least $(1-\epsilon)-\epsilon$. Prepare the independent equal empty/full reference with its relative phase chosen to align the known matrix element. Reading parity after the exchanges gives gap at least $(1-2\epsilon)/4$. Choose $a$ small enough for the fixed target and then $d$ large enough. This proves the claim.

**Left open.** Is the square-root logarithm sharp, even for quadratic controls? At the exact ceiling a loss estimate of this type does not suffice. Physical timing precision, preparing the reference and delivering the parity to one location have separate costs.
