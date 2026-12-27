# What can the last cut tell us?

D85 and D86, 27 December 2026. See [independent checks and a sharper three-cut test](recordref.md), [search](final85.md) and [numerics](records_check.py). We use the reconstruction and theorems of Gravity 26 (G26). No change in the field equations.

Throughout, $N=1/\sqrt{\Lambda}$, $g(R)=R-\Lambda R^3/3$, $h(R)=1-\Lambda R^2$, $m_N=g(N)/2=N/3$ and $r_-(m)$ is the smaller positive root of $g(R)=2m$, extended by continuity to $r_-(m_N)=N$. Use the mass rate $u=dm/dv$ and the same future, time normalisation and smoothness as G26. A prime on the radius denotes an affine derivative. The available integration constant is $C>0$ with $C R'(0)<g(R(0))$. Write
$$
S=C+\int_0^\lambda h(R)\,d\lambda,\quad
2m=g(R)-S R',\quad \frac{dv}{d\lambda}=\frac{2R}{S},\qquad u=-\frac{S^2R''}{4R}.
$$
For $0<r<N$ and $P>0$, let $L(r,P)$ be the unique positive rate solving $Y_{L}(1-\Lambda r^2)=\Lambda P^2$ in the comparison equation of G26. Set $L(r,0)=0$. It is continuous, strictly increasing in $P$, and bounded below by $P^2/[4(N^2-r^2)]$ by the comparison and integral estimates in G26. Continuity at zero follows by comparing with each fixed positive rate in a neighbourhood of $r$.

## D85 · Finite cuts, with or without a cosmological prior

Suppose $0=\lambda_0<\cdots<\lambda_n=b$, $n\ge1$, and $R(\lambda_i)\in[l_i,w_i]\subset(0,N)$ with closed intervals, singleton intervals allowed. Error bars on area translate by the increasing map $R=\sqrt{A/(4\pi)}$. There are no observations of derivatives. A rate bound from an earlier cut and a rate bound from $b$ concern different experiments.

### No assumption between the cuts beyond the Vaidya equations

Test finite variables $r_i\in[l_i,w_i]$ and $p_i\ge0$. Put $d_i=(r_i-r_{i-1})/(\lambda_i-\lambda_{i-1})$. For each $i=1,\ldots,n$ require
$$
p_{i-1}>d_i>p_i\qquad\text{or}\qquad p_{i-1}=d_i=p_i. \tag{1}
$$
On that interval define
$$
U(t)=\min\big\{r_{i-1}+p_{i-1}(t-\lambda_{i-1}),\ r_i+p_i(t-\lambda_i)\big\},\qquad
J_U=\int_0^b h(U(t))\,dt .
$$
These integrals are elementary. A linear piece of length $s$ from $x$ to $y$ contributes $s[1-\Lambda(x^2+xy+y^2)/3]$.

**Claim.** The intervals admit a smooth black-hole history if and only if (1) is feasible. The exact infimum of $\sup_{v\ge v(b)}u$ is
$$
\inf_{(1)} L(r_n,J_U p_n). \tag{2}
$$
This leaves finitely many real variables and the single scalar G26 barrier. The feasible branches include strict inequalities. Taking closures of individually nonempty branches is permitted for computing an infimum by continuity. Simply replacing all strict signs with weak ones in the initial feasibility test admits spurious corners.

**Proof.** Concavity and eventual stationarity force nonnegative non-increasing affine slopes. Their mean on each interval is the secant, with equality to either endpoint slope only on a straight segment. This gives (1). Tangent lines bound the true radius from above, whence $J=\int h(R)\ge J_U$. If $p_n>0$ the necessity comparison in G26 uses only these signs and the state at $b$, giving the strict lower bound $L(r_n,J_U p_n)$ since $S(b)>J$. A zero final slope already forces stationarity afterwards.

Conversely, the two lines for a strict interval meet in its interior. Their minimum is non-decreasing and concave, and the consecutive pieces are affine with the same slope in a neighbourhood of each measurement. Extend by the endpoint lines a short distance. Convolve with a smooth nonnegative even mollifier of small compact support. This preserves the affine pieces near every sample exactly, preserves monotonicity and concavity, and gives uniform convergence to $U$. Take $C>0$ small enough for positive initial mass. Reconstruction gives a smooth non-decreasing mass, constant near each measurement, and a constant past extension. For $p_n>0$, choose any cap strictly above $L(r_n,J_U p_n)$. Make the smoothing scale and $C$ small enough that the final state still has strict barrier slack. The measured endpoint rate is zero and extends by zero for a short distance, so G26's smooth blend, stop and causal comparison give an admissible extension. For $p_n=0$, continue the plateau forever, giving the smaller static root since $r_n<N$. Thus each feasible branch is realisable and (2) follows. A positive infimum cannot be attained.

**Decision without solving the full programme.** Assuming feasibility, zero future influx is attainable for one cut interval ($n=1$), for any feasible last secant equal to zero, or if any feasible choice has $d_{n-1}>d_n$. In the last case, when $d_n>0$ the last interval cannot have $p_{n-1}=p_n=d_n$ forced by earlier data. Indeed if it currently has equality then the penultimate interval is strict and $p_{n-1}$ can be moved slightly above $d_n$ while preserving that strict interval. Now set $p_n=0$. If all feasible choices force $d_{n-1}=d_n>0$, the final two intervals are straight and $p_n=d_n$. Then a positive infimum occurs exactly when $\inf_{(1)}p_n>0$, a finite linear optimisation on each nonempty branch. To see this, $b\min_i h(w_i)\le J_U\le b$ and $r_n$ lies in a compact interior interval. Use the bound on $L$ and continuity at $P=0$. For strictly increasing, strictly concave observations sampled from a dust history the zero-cost construction always works, even for exact values and arbitrarily many finite samples. It allows large *unobserved* pre-cut rates.

For an earlier cut $\lambda_i$, $0<i<n$, a valid lower bound on the later peak is (2) with $r_i,p_i,\int_0^{\lambda_i} h(U)$ in place of final data, still enforcing (1) on **every** interval. This is at least sensitive to a forced positive forward secant and retains the entire G26 barrier. For a simpler bound one may use $p_i\ge\max_{j>i}(l_j-w_i)_+/(\lambda_j-\lambda_i)$ and $J_i\ge\sum_{k\le i}(\lambda_k-\lambda_{k-1})h(w_k)$. Sharpness for this earlier-bound objective does not follow since later prescribed cuts can restrict the continuation. The exact optimisation (2) concerns the final observation.

### A complete flat dust history is required through the last cut

Now require equality with a single dust FLRW curve on the *whole* recorded interval, even between samples. This assumption is stronger than knowing the origin of the measured numbers. Use $H_\Lambda=\sqrt{\Lambda/3}$, $y=(\rho/\rho_\Lambda)^{1/3}$ and the canonical affine epoch
$$
t(y)=\frac1{H_\Lambda}\int_y^\infty\frac{dz}{z^2\sqrt{1+z^3}},\qquad
D(t(y))=\frac1{H_\Lambda y}\int_0^y\frac{dz}{\sqrt{1+z^3}} .
$$
Here $t$ is an affine coordinate, not cosmic proper time. This follows from $a=1/y$, $d\lambda=a\,dt_{\rm cosmic}$ and $dy/dt_{\rm cosmic}=-Hy$. The increasing $D$ has $D'>0$, $D''<0$. Set $[a_i,c_i]=[D^{-1}(l_i),D^{-1}(w_i)]$ and $z_i=(b-\lambda_i)/b$. A possible curve has terminal epoch $e$ and duration $d>0$ satisfying
$$
a_n\le e\le c_n,\qquad
d_-(e)=\max\left(0,\max_{i<n}\frac{e-c_i}{z_i}\right)\le d\le
d_+(e)=\min_{i<n}\frac{e-a_i}{z_i}.
$$
Drop $e$ if $d_+\le0$ or $d_->d_+$. With specified affine scale use its prescribed $d$ and check these restrictions. Otherwise define $J(e,d)=\int_{e-d}^e h(D(t))\,dt$. The infimum for unknown affine scale is the infimum over allowed $e$ of
$$
\max\left\{L(D(e),J(e,d_-)D'(e)),\quad
       \frac{-D''(e)}{4D(e)} J(e,d_-)^2\right\}. \tag{3}
$$
With fixed scale replace $d_-$ by $d$ throughout. Indeed both arguments of the maximum are invariant under the common change of affine scale and increase with duration at fixed endpoint. Apply G26 for each candidate curve and approach duration zero from above when necessary. For feasible data the infimum is positive if and only if durations have positive infimum. All allowed epochs lie in a compact interior subinterval with $h(D)$ and $D'$ bounded away from zero. For free scale, arbitrarily short durations occur exactly when all the epoch intervals intersect, assuming feasibility for some positive duration. Necessity follows by compactness and sufficiency by convex combination with the zero-duration configuration at a common epoch. This infimum is never attained by a dust match of positive duration.

For instance a gap $l_j>w_i$ at two observed cuts forces a positive duration, hence positive cost with the full prior. The identical measured samples taken from a dust history permit zero cost without that prior. This difference persists even with zero instrumental errors.

## D86 · smooth stopping when the rate cannot change arbitrarily fast

Use the complete dust record, $r=R(b)$, $p=R'(b)>0$, $J=\int_0^b h(R)\,d\lambda$. Require $0\le u\le F$ and $|du/dv|\le A$ from the last cut onwards, $A>0$, allowing $F=\infty$. At $A=0$ the required positive initial rate cannot settle to zero. Vary
$$
J<s<J+g(R(0))/R'(0),\quad
m_0=\tfrac12(g(r)-sp),\quad u_0=-s^2R''(b)/(4r)>0,\quad B=m_N-m_0.
$$
The reconstructed dust mass for $C=s-J$ is analytic near the last cut. Use advanced time $t=v-v(b)$. Require its analytically continued rate to obey both bounds on some right neighbourhood of zero (including zero). This **germ condition** is necessary even if the chosen continuation is only smooth. If the analytic continuation violated a bound immediately, the first nonzero Taylor coefficient of the corresponding difference from the bound, including order zero, forces the same violation for any smooth continuation. If the difference vanishes to all orders, the analytic continuation satisfies equality locally. When bounds also cover the measurements, check them along the reconstructed record as well.

For a nonnegative compactly supported continuous trial $u$ with total added mass $M\le B$, let $Z(u)$ be the radius at $t=0$ obtained from
$$
m(t)=m_0+\int_0^t u,\qquad
\dot R=\frac{g(R)-2m(t)}{2R},\qquad R(T)=r_-(m_0+M),
$$
integrating backwards from any time after the support. We use $M=B$ only as a comparison at the limiting root. Set
$$
u_-(t)=(u_0-At)_+,\qquad M_-=u_0^2/(2A).
$$
If $B>M_-$ and $F\ge u_0$, choose $T>u_0/A$ so that
$$
u_+(t)=\big[\min\{u_0+At,F,A(T-t)\}\big]_+,\qquad \int_0^\infty u_+(t)\,dt=B.
$$
The integral increases continuously and strictly from $M_-$ to infinity as $T$ increases from $u_0/A$. The flat part is optional.

**Criterion.** The given cut can be matched if and only if some $s$ satisfies the germ condition and
$$
B>M_-,\qquad Z(u_-)<r<Z(u_+). \tag{4}
$$
Consequently the optimal peak is the infimum in $F$ of this scalar search in $s$. It permits bisection in $F$ for each $s$. For the last feasible cut at a given $A$ use $F=\infty$ and take the supremum of the endpoints passing (4). No monotonicity in the cut is required.

**Proof of necessity.** The backwards ray stays in $[r_-(m_0),N]$. In backwards time the vector field points inward at these two boundaries. Also $P=g(R)-2m$ satisfies $\dot P=h(R)P/(2R)-2u$ with terminal value zero, so $P\ge0$ along the ray. Ordered mass paths yield ordered $Z$ by comparison in backwards time, strictly so if the masses differ on any open subinterval. For example, subtract the two backwards equations and use a scalar integrating factor with bounded coefficient on the compact radius interval. Compare both rays at the same terminal time, extending each by its final plateau. The terminal radii are ordered as well.

Any admissible smooth profile is at least $u_-$ pointwise, with strict difference somewhere since $u_-$ has a corner at its stop. Its total is strictly less than $B$ and the lower inequalities follow. Up to the start of the descending ramp of $u_+$ every competitor lies below $u_+$. On that ramp $u-u_+$ is non-decreasing because $u'\ge-A$, and afterwards $u-u_+\ge0$. The cumulative difference therefore never exceeds zero, since it starts at zero and finishes strictly negative. Thus $Z(u)<Z(u_+)$.

**Proof of sufficiency.** The corners are not used as physical controls. Let $w$ be the analytic rate in the germ condition. For small $\delta>0$ begin with $w(\phi(t))$, where $\phi(0)=0$, $\phi'=1$ near zero, $0\le\phi'\le1$ and $\phi'=0$ after $\delta$, all smooth. This matches the entire jet at the cut, obeys both caps and ends in a constant $a_\delta\to u_0$. Follow the constant for a further $2\delta$, then use the lower ramp starting at $a_\delta$, extended by the constant on the left and zero on the right and mollified by a nonnegative smooth kernel supported in $[-\delta,\delta]$. Join on the constant part only. The derivative and height bounds survive convolution. The total tends to $M_-<B$. For the upper approximation first fix a target area slightly below $B$ but above $M_-$. Use the same procedure with the upper ramp of that area starting at $a_\delta$. Durations depend continuously on the data, including at a vanishing plateau. For small $\delta$ the total is below $B$. Send the target up to $B$. The approximating controls converge in $L^1$ on bounded time intervals containing their supports. Terminal roots are continuous up to $m_N$ and the backwards ODE stays away from zero, so the two limiting $Z$ values are attained as limits.

Choose approximations whose $Z$ values bracket $r$. Interpolate the **rates** by convex combinations. They agree with the measured rate near zero, obey both caps, remain subextreme and stop smoothly in finite time. Continuity gives one with $Z=r$. The generator then agrees by uniqueness with the measured one, including its affine normalisation after matching $v'(b)=2r/s$. The past extension and causal separation of G26 apply. This proves (4).

For the future-only case with finite $A$ a feasible rate cap at fixed $s$ can be reduced slightly if $F>u_0$, by continuity and the strict inequalities. If $F=u_0$, the germ condition may bind, so a general assertion of nonattainment needs more argument. In fact, in the stated **future-only** dust problem the global infimum over $s$ cannot be attained. At an attaining pair $F=u_0$, the germ requires $u'(0)\le0$ and $|u'(0)|\le A$. Write $u=D s^2$ at the cut with $D=-R''/(4R)>0$ as a function of affine time. Then
$$
u'(0)_{\rm advanced}=\frac{s^2}{2r}\big(s D' + 2D h(r)\big).
$$
For slightly smaller $s$ this quantity is strictly larger when its original value is nonpositive, since $3s D'+4D h(r)<0$ there. It remains strictly between $-A$ and $A$ for a small enough decrease. Choose $F_{\rm smaller}$ strictly between the two heights. By continuity (4) still holds and now both germ constraints have strict slack. This contradicts attainment. This last argument need not apply if the caps extend to the measured interval.

### Where the last feasible cut lies

Fix the starting cut. Let $X=N-r\downarrow0$, $B_0=\lim_{r\uparrow N} Jp/2>0$. The crossing is at finite positive affine time. In a neighbourhood of the crossing $s$ remains in a bounded interval away from zero, $u_0$ and the germ derivatives are uniformly bounded, and
$$
B=\tfrac12[g(N)-g(r)+sp]\ge B_{\min}(r)=\tfrac12[g(N)-g(r)+Jp]=B_0+O(X).
$$
The endpoint masses are bounded away from zero there. Even as the starting mass tends to zero, a fixed interior portion of the strictly concave measured curve contributes a fixed positive increment by $m'=-S R''/2$.

For fixed finite $A$, no cuts sufficiently close to $N$ work, even without a height cap. Indeed on any admissible ray $r\le R\le N$. Choose a short fixed time so the added mass, at most $u_0t+At^2/2$, stays below $B_0/4$ there. For small $X$, $g(R)-2m(t)$ is then bounded below by a positive constant. The resulting fixed positive radius increase cannot fit inside $X$. This also excludes any family where $A$ stays bounded. G26 already forces $F\to\infty$.

For $A,F\to\infty$ the two backwards comparisons give a sharper conclusion. The lower profile lasts $O(A^{-1})$ and has total $O(A^{-1})$, so $Z(u_-)$ stays uniformly away from $N$ by the mass margin. The upper profile lasts $T=O(A^{-1/2}+F^{-1})$, taking $1/F=0$ when unbounded. On that profile $R=N+O(T)$ uniformly by bounded velocity. Since $g'(N)=0$,
$$
N-Z(u_+)=\frac1N\int_0^T \left(B-\int_0^t u_+\right)dt + O(T^2)
=\frac1N\int_0^T t u_+(t)\,dt+O(T^2). \tag{5}
$$
Define
$$
H_A(B,F)=
\begin{cases}
\sqrt{B/A}, & F\ge\sqrt{AB},\\[2pt]
(B/F+F/A)/2,& F<\sqrt{AB}.
\end{cases}
$$
Extending the initial ramp back to $-u_0/A$ produces a symmetric triangle or trapezoid with area $B'=B+u_0^2/(2A)$ and half-duration $H_A(B',F)$. Its centre of mass in time lies at $H_A(B',F)-u_0/A$. Subtract the missing triangular part of first moment $-u_0^3/(6A^2)$. Hence the moment in (5) is $B H_A(B,F)+O(A^{-1})$ uniformly, since $B$ stays bounded above and below and the half-duration is continuously differentiable in area with derivative bounded for large caps. In particular
$$
\inf_s (N-Z(u_+))=\frac{B_{\min}}{N}H_A(B_{\min},F)+
O\big((A^{-1/2}+F^{-1})^2\big). \tag{6}
$$
Use monotonicity of the leading term in $B$ and approach $s=J$ from above. No monotonicity of the exact comparison in $s$ is assumed. In this limit all germ conditions are slack.

**Consequences.** With no height cap, the distance of the supremal feasible radius below $N$ is asymptotic to
$$
\frac{B_0^{3/2}}{N\sqrt A}\qquad (A\to\infty).
$$
Indeed (6) and (4) exclude every gap below $(1-\epsilon)$ times this expression and admit a cut at $(1+\epsilon)$ times it, for each fixed $0<\epsilon<1$ and large $A$. For moving caps put $a=A N^2X^2/B_0^3$ and $f=FNX/B_0^2$. If $a$ tends to a fixed $a_*<1$, no match exists even with unrestricted peak. If $a\to a_*>1$ (including infinity), the infimum of $f$ tends to
$$
\frac{1}{1+\sqrt{1-1/a_*}}. \tag{7}
$$
To see this test each fixed $f>0$ in (6), dividing by $X$. The limiting cost in radius units is $1/\sqrt{a_*}$ for $f\ge\sqrt{a_*}$ and $(1/f+f/a_*)/2$ otherwise. The strict criterion separates all values except equality, so monotonicity of feasibility in the cap proves the infimum limit. At $a_*=\infty$ this recovers $1/2$, the leading G26 constant. At $a_*=1$ the leading comparison alone does not decide feasibility. Formula (4) still applies. The argument neither changes the final static area theorem nor bounds an astrophysical luminosity.

### The next term for the last cut

With $F=\infty$ define $\zeta=A^{-1/2}$, $u_*=\lim_{r\uparrow N}[-J^2 R''(b)/(4r)]$. For the supremal feasible radius, the gap is
$$
X_{\rm crit}=\frac{B_0^{3/2}}{N}\zeta
 +\left(\frac{B_0u_*}{2N}+\frac{B_0^3}{2N^3}\right)\zeta^2+O(\zeta^3).
$$
Thus the exact choice $A=B_0^3/(N^2 X^2)$ does not suffice for small $X$. A limiting ratio $a\to1$ alone still leaves the answer open.

**Proof.** For the upper comparison write $\delta=N-Z(u_+)$ and $I=\int_0^T t u_+(t)\,dt$. The identity $d(R^2)/dt=g(R)-2m$ gives
$$
2N\delta-\delta^2=2I-\int_0^T[g(N)-g(R)]\,dt=2I+O(\zeta^3)
$$
since $T=O(\zeta)$, $R=N+O(\zeta)$ and $g'(N)=0$. The extended triangle gives $I=B^{3/2}\zeta-Bu_0\zeta^2+O(\zeta^3)$ uniformly. Expanding the smaller root for $\delta$ yields
$$
\delta=\frac{B^{3/2}}{N}\zeta+
\left(\frac{B^3}{2N^3}-\frac{B u_0}{N}\right)\zeta^2+O(\zeta^3).
$$
The displayed polynomial in $\zeta$ is strictly increasing in $s$ for all small enough $\zeta$. The derivative of its leading coefficient is uniformly positive since $\partial_sB=p/2$ and the second coefficient has uniformly bounded derivative. Thus, within $O(\zeta^3)$, the infimum over $s$ is the polynomial at $s=J$. At this endpoint $dB_{\min}/dr=J R''/(2p)$ since $dJ/dr=h(r)/p$. Hence $B_{\min}=B_0+(Nu_*/B_0)X+O(X^2)$. Substitution for $X=O(\zeta)$ gives
$$
\inf_s\delta=\frac{B_0^{3/2}}{N}\zeta
 +\frac{3u_*}{2\sqrt{B_0}}X\zeta
 +\left(\frac{B_0^3}{2N^3}-\frac{B_0u_*}{N}\right)\zeta^2+O(\zeta^3).
$$
The lower and germ tests are slack here. Subtract this expression from $X$ and use the positive coefficient $1-3u_*\zeta/(2\sqrt{B_0})$ of $X$ to bracket the strict feasibility transition to $O(\zeta^3)$. This comparison does not assume monotonicity of the exact optimiser.
