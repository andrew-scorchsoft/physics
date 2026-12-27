# D101 · Independent calculation

27 December 2026. From the registry question and [D94](../d94/PACKET.md), without seeing another D101 solution. No priority claim or specialist review. All logarithms are natural.

**Failure test.** A single complex mode can encode two real coordinates. Even a one-mode Fock space has no dimension bound. Counting accessible basis states cannot rule out fixed-rank recovery. Measuring both quadratures of that mode localises the axis to order $a^{-1/2}$, leaving a logarithmic gap in angular area. Can arbitrary choices of modes or measurements close it?

**PROVED within the matched model below.** For fixed $0<\eta<1$, the least rank giving fringe at least $\eta t$ per original trial satisfies, uniformly in integer $m$,
$$
 r_\eta(a,0)\asymp a\log a,\qquad
 r_\eta(a,m)\asymp_\eta
 \max\{1,\log a/\log(1+m)\}\quad(m\ge1).
$$
Constants can also depend on the fixed packet. Rank one suffices for any such target when $m\ge a^{1-\delta_\eta}$ for some $\delta_\eta>0$. These orders do not determine the sharp exponent of the least $m$ at prescribed small rank and target.

## Reduction

Use the rest-frame band, $p=|f|^2$ bounded and normalised in $d\mu=d\Omega/(4\pi)$, and the real TT displacements $\sqrt a F(n)$ of [D94](../d94/BLIND.md). A common displacement can be removed, absorbing known phases into $f$. Their real Gram kernel is $1/2-h((1-n\cdot u)/2)$, with $\|F\|^2=1/2$. Denote normalised coherent vectors by $|v\rangle$. For a fixed complex rank-$m$ orthogonal projector $P$ and $Q=1-P$, the shared state entering the fringe is the unit vector with components
$$
 \Psi(n)=f(n)|\sqrt a PF(n)\rangle|\sqrt a QF(n)\rangle .
$$
Call the accessible and residual factors $A_n,B_n$. For an accessible POVM $E(dy)$ the unnormalised positive angular state has kernel
$$
 D_{dy}(n,u)=f(n)\overline{f(u)}
 \langle B_u|B_n\rangle\langle A_u|E(dy)|A_n\rangle.
$$
The relative fringe is maximised outcome by outcome by projecting onto the top $r$ eigenvectors, since any rank-$r$ contraction after a phase has Hermitian part with at most $r$ strictly positive eigenvalues, each at most one. Integrate the resulting weights with no renormalisation. One may take trace-class densities relative to the outcome law by taking matrix elements and using positivity and unit trace almost everywhere. Equivalently, maximise acceptance with an outcome-dependent projection. The resulting test on the joint state is an effect between zero and identity. Changing the joint vector by norm $\epsilon$ changes every such acceptance by at most $2\epsilon$ for vectors of norm at most one. This also covers truncations of small total mass. The case $m=0$ follows directly from D94.

## Harmonic estimates

In a real orthonormal harmonic basis $Y_{lj}$ for $\mu$, one can write
$$
 F(n)=\sum_{l=2,4,\dots}\sqrt{\lambda_l}\sum_{j=1}^{2l+1}Y_{lj}(n)e_{lj},\qquad
 \lambda_l=\frac{2}{(l-1)l(l+1)(l+2)}
$$
with orthonormal $e_{lj}$ in the complex one-particle space. Indeed the kernel has zero mean and only even degrees. The Legendre equation integrated against $\log((1-z)/2)$ gives integral $-2/[l(l+1)]$ against $P_l(z)\,dz$ on $[-1,1]$ for $l\ge1$. Apply the three-term recurrence to $zP_l$ and take the even part of $(1-z)\log((1-z)/2)$ with measure $dz/2$ to get $\lambda_l$. The addition theorem gives the claimed Gram kernel and hence the isometry on the span. In particular $5\lambda_2=5/12$ and the full diagonal is $1/2$.

Write $d=\arccos|n\cdot u|$. The squared increment in degree $l$ is $2(2l+1)\lambda_l[1-P_l(\cos d)]$. Uniformly for $0\le d\le\pi/2$,
$$
 1-P_l(\cos d)\asymp\min\{l^2d^2,1\}.
$$
Set $y=P_l(\cos d)$, $k=l(l+1)$. The addition theorem gives $|y|\le1$. Integrating $(\sin d\,y')'=-k\sin d\,y$ gives $|y'|\le Ckd$, hence $y\ge1/2$ up to $c/l$ for small absolute $c$. Integrating again there gives $-y'\ge c'kd$. The energy $y^2+(y')^2/k$ has derivative $-2\cot(d)(y')^2/k$. By $c/l$ it has lost a fixed positive amount and then stays below one by that amount.

## Necessity, allowing every POVM

It suffices to consider $1\le m\le a^{1/3}$ since above this range the proposed lower bound follows from $r\ge1$.

**Residual resolution.** Let $H$ project onto $l\ge L=\lceil a^{1/3}\rceil$, and $S$ onto $H\operatorname{ran}P$. Then $H-S$ projects into $\operatorname{ran}Q$. The covariance of $HF$ under $\mu$ has norm $O(L^{-4})$, so
$$
 \int a\|SF(n)\|^2d\mu\le C am/L^4\le C.
$$
Outside a set of arbitrarily small fixed packet mass $\epsilon^2$, $\sqrt a\|SF(n)\|\le C_\epsilon$. On this good set $G$, orthogonality gives
$$
 |\langle B_u|B_n\rangle|
 \le e^{2C_\epsilon^2}\exp[-a\|H(F(n)-F(u))\|^2/2].
$$
For $d\le a^{-5/12}$, summing even degrees from $L$ to $a^{5/12}$ gives a squared increment at least $c d^2\log a$. For larger $d$, degrees $[L,2L]$ alone give at least $c a^{-5/6}$. Integrating the Gaussian core at both poles and the exponentially small remainder gives a uniform row integral on $G$ of at most $C_\epsilon/(a\log a)$.

**Accessible resolution.** Orthogonality of harmonic gradients gives
$$
 \int\|\nabla PF\|^2d\mu
 =\sum_{lj}l(l+1)\lambda_l\|Pe_{lj}\|^2\le C\log(1+m).
$$
Sum all terms up to $l\le\sqrt m$, then bound each remaining coefficient by $C/m$ and use $\sum\|Pe_{lj}\|^2\le m$. Partition into $N\le C_\epsilon a\log(1+m)$ cells of side comparable to $b=\epsilon/\sqrt{a\log(1+m)}$ by radially projecting subdivided cube faces. The mean-square error of replacing $PF$ by its cell means is at most $Cb^2\int\|\nabla PF\|^2d\mu$ by the square Poincaré inequality in these uniformly regular charts. This follows also by averaging squared coordinate-line differences and using Cauchy–Schwarz. Pass from finite harmonic sums in the Sobolev norm. Replace each $A_n$ by the coherent vector of the mean displacement in its cell, times a phase chosen pointwise to make its overlap real positive. The norm error in $\Psi$ is $O_f(\epsilon)$ since $2(1-e^{-x/2})\le x$ for squared displacement difference $x$. This phase choice is important for complex $P$.

Restrict to $G$. For the $N$ representative accessible vectors take the sum of their outcome laws as dominating measure. Their densities $q_i$ satisfy $\int\max_i q_i\le N$. Positivity bounds the modulus of every off-diagonal POVM density by $\sqrt{q_i q_j}$. The angular kernel therefore has operator norm at most $C_{f,\epsilon}\max_i q_i/(a\log a)$ by the row estimate and Schur's test. Integrating the rank bound gives
$$
 \text{relative fringe}\le O_f(\epsilon)+C_{f,\epsilon}r\,\frac{\log(1+m)}{\log a}.
$$
Choose $\epsilon$ small at fixed target. This proof never bounds the number of outcomes or the dimension of Fock space.

## Sufficiency by localisation and a coherent comparison

Use the coherent POVM $|y\rangle\langle y|\,d^{2m}y/\pi^m$. Its identity resolution follows by integrating monomials in the number basis. Given direction $n$, the outcome has density $\pi^{-m}\exp(-\|y-\sqrt a PF(n)\|^2)$ in Lebesgue measure. The following direction estimates use only these conditional laws. They will select a projection without measuring the hard angle.

For $m\ge14$ measure all even degrees through the largest even $B\le a^{1/4}$ fitting within budget, ignoring unused budget. Thus $\log B\asymp\min(\log(1+m),\log a)$. With probability at least $1-\epsilon$ we can estimate the axis within
$$
 R=C_\epsilon/\sqrt{a\log B}.
$$
Here are the details.

- Fit the real part of the degree-two observation divided by $\sqrt a$ to the nearest degree-two template. Degree two separates axes with norm distance proportional to $\sin d$. With probability $1-\epsilon/2$, the estimated axis $n_0$ lies within $C_\epsilon/\sqrt a$.
- Write $U$ for the map of degrees $4$ through $B$ and $J$ for its tangent differential at $n_0$. By rotational symmetry $J^*J$ is scalar with eigenvalue $\tfrac12\sum_{4\le l\le B,\ {\rm even}}(2l+1)l(l+1)\lambda_l\asymp\log B$. Along a unit-speed great circle the second derivative has norm at most $CB$. Indeed the degree-$l$ rotation generator has frequencies $-l,\ldots,l$ by taking its axis as polar axis, so the squared bound sums $l^4(2l+1)\lambda_l$.
- Subtract $U(n_0)$ from the real higher-degree data divided by $\sqrt a$, apply $(J^*J)^{-1}J^*$, and follow the estimated tangent vector by the exponential map. The Taylor remainder in the data is $O_\epsilon(B/a)$. Conditional on the pilot, the noise projected onto the two tangent directions has norm at most $C_\epsilon/\sqrt a$ except with probability $\epsilon/2$ by independence. The inverse differential costs $O(1/\sqrt{\log B})$. Local smoothness of the exponential map gives the stated error.

For $1\le m<14$ one complex mode suffices. Choose its real and imaginary components along equally normalised degree-two coordinates $n_x n_z$ and $n_y n_z$ with equal weights. The outcome after rescaling estimates both with noise $O_\epsilon(a^{-1/2})$. This map is locally invertible outside $n_z=0$ and $n_z^2=1/2$ as follows from the polar radius $|\sin\theta\cos\theta|$. Discard neighbourhoods of these circles in the error estimate only, of total packet mass below $\epsilon/2$. A finite cover of the remaining compact set by closed patches with Lipschitz inverse gives a bounded list of estimates, one nearest template per patch. With probability at least $1-\epsilon$ some estimate lies within $R=C_\epsilon/\sqrt a$. Constants may depend on $p$.

To translate these estimates to a fringe, make a fine partition with diameter $b=c_\epsilon/\sqrt{a\log a}$ and area comparable to $b^2$ as above. For each outcome project onto the normalised restrictions of $f$ to all nonzero cells intersecting the radius-$R$ balls, including antipodes. The rank is at most $C_\epsilon(1+R^2/b^2)$ by area. To check coherence, replace the *full* cloud in each cell by its value at one representative. The real D94 overlap and $a h(b^2/4)=O(c_\epsilon^2)$ for large $a$ make the joint norm error arbitrarily small. On this replaced state the angular projection gives exactly the same acceptance as selecting the union of these cells, since each cell carries just its one restriction of $f$. On the original state the union test accepts with probability at least $1-\epsilon$ by the estimation bound. Applying the norm error bound twice proves sufficiency for the desired target. No trial is removed from the denominator.

## Rank one at high access

Let $0<\delta\le1/2$ and use all even degrees through $B\asymp a^{(1-\delta)/2}$ fitting in $m\ge a^{1-\delta}$. Apply the estimator only through order $a^{1/4}$ (or the last available degree, whichever is smaller). For all these $\delta$, the estimate fails to localise within $R=C_\epsilon/\sqrt{a\log a}$ with probability at most $\epsilon$.

For each outcome project onto the single normalised angular wave proportional to
$g_y(n)=f(n)\langle y|A_n\rangle$. Its conditional acceptance is the average of $\langle B_u|B_n\rangle$ over two independent draws from the posterior $|g_y|^2d\mu/\|g_y\|^2$. The residual displacements in this choice of harmonics are real, so all these overlaps are positive. Averaged over outcomes the two axes are within $2R$ except for probability at most $2\epsilon$. In that range the harmonic increment bound gives
$$
 a\|Q(F(n)-F(u))\|^2
 \le Ca\sum_{l>B}l^{-3}\min\{l^2(2R)^2,1\}
 \le CaR^2(1+\log_+(1/(BR)))\le C_\epsilon(\delta+o(1)).
$$
Hence acceptance is at least $(1-2\epsilon)\exp[-C_\epsilon(\delta+o(1))]$. Choose $\epsilon$ first, then $\delta$ sufficiently small. Conversely, the necessity bound forces polynomial growth of $m$ at any fixed rank and target.

## What remains open

The exact limiting rank-$r$ efficiency for $m=a^\alpha$ at fixed $0<\alpha<1$ is undetermined here. The mechanism uses coherent measurements of freely selected global modes of the rest-frame band. A detector limited in solid angle, duration or phase reference may fail to implement them. Which estimates survive those restrictions? This model calculation does not predict a laboratory signal.
