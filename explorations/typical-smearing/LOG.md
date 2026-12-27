# The transition on a logarithmic scale

D51 · 27 December 2026 · Estimates for the six-point experiment

For fixed powers the pulse at the two extreme corners costs $\exp[-O(\log^2 r)]$. At a logarithmic propagation distance this could be more than the entire gain. We instead vary two points **inside** the source and detector. They are close enough to their time faces for a short evolution to be reliable, yet far enough inside for the two smooth weights to cost less than any fixed power.

Use [the six-point geometry](LOG-GEOMETRY.md) and [the point normalisation](POINT.md). The units here are smearing units unless specified. Write $T=1/h$, $L=\epsilon^{-1/2}$, $l=\log L$, $X=T/L$ and $r=T\sqrt L$ in window units. We assume
$C_*l\le X\le l^6$ with $C_*$ sufficiently large and $L\to\infty$.
Take the central displacement $D=q-p$ in

$$
 A L l\le D^0\le A L l+L\sqrt l,\qquad |\mathbf D|\le L\sqrt l .
$$

Here $A$ is a fixed large constant chosen before $C_*$. Keep the cutoff $B=T^{1/3}$ in smearing units. All failure estimates below are for the expected number of bad eligible tuples divided by the geometric integration volume $V_r$. In upper bounds we remove the selection and empty-link indicators, extending each formula from the event where it represents the coefficient. The integration coordinates in LOG-GEOMETRY have bounded normalised densities with respect to the indicated uniform distributions. We use the original Poisson process after inserting the prescribed tuple by Mecke.

## 1. A shorter central interval

Keep the same damping as [POINT](POINT.md), so $\epsilon\|R\|_2^2=1-l^{-2}$. Its argument works in this shorter cylinder with threshold

$$
 \Pr\left\{|F_B(D)|<\epsilon e^{\lambda D^0/L}L^{-1}l^{-3/2}\right\}=o(1).
 \tag{1}
$$

Indeed take $n\asymp l$ instead of $l^2$ in the local limit argument of POINT §2. The centred displacement in units of $\sqrt n$ stays bounded. This gives $v-a\ge c L^{-2}l^{-2}$ throughout the cylinder. The bracket and count comparison estimates remain valid on the shorter horizon, and averaging still costs at most $C L^{-4}$ times the space-time integral. After division by the standard deviation the proposed threshold is $O(l^{-1/2})$. Thus the Gaussian argument gives (1) and allows an extra fixed factor in the threshold. The cutoff error from [GEOMETRY (2)](GEOMETRY.md) remains negligible.

In [BYPASS](BYPASS.md) let $S_*=A L l+L\sqrt l$. The same field $M$ there obeys $\|M\|_2\le C L l$ by POINT (7). The cylinder now has volume comparable to $L^4 l^2$. Hence uniformly in the shift $a$,

$$
 \mathbb E_D M(D-a)\le C/L .
$$

In the single and double jumps retain the ratio $e^{-\lambda a^0/L}$ for each displacement removed from the central field. The same disk integral as BYPASS (3) gives

$$
 \int E_n(a)e^{-\lambda a^0/L}\,d^4a
 \le \frac{C}{T^2}\int_0^\infty t e^{-\lambda t/L}dt
 \le C/X^2.
$$

Here $n$ stands for the direction on the long leg. With a shared vertex retain both ratios, whose product is $e^{-\lambda D^0/L}$. Consequently the expected absolute sum of all bypass errors divided by $\epsilon^3 e^{\lambda D^0/L}$, with this normalisation **inside** the expectation, is at most

$$
 C\big(L^{-1} X^{-2}+L^{-1}X^{-4}+L^{-4}l^{-2} X^{-4}\big)
 =o(L^{-1}l^{-3/2}).
$$

As in BYPASS, the required directions of $p-w$ and $v-q$ can be held fixed in these integrals. Combining (1) with Markov's inequality gives, outside an expected $o(V_r)$ bad tuples,

$$
 |\Delta_p\Delta_q F_B(w,v)|
 \ge c \epsilon^3 e^{\lambda D^0/L} L^{-1}l^{-3/2}. \tag{2}
$$

## 2. The incoming pulse before the first switch

Put $d=l^{-10}$, $b=\log(1/d)$, $U=d T$, and $j_d=\exp[-\log^2(d(1-d))]$. The point $P$ is at physical time depth between $d(1-1/b)$ and $d$ after the start of the pulse. Its spatial position ranges over a fixed interior box. Let $H_J(u)$ be the field produced by all earlier sampled sources at the inserted point $u$, including $J(u/T)$ as a possible source. In other words,

$$
 H_J(u)=J(u/T)+\sum_{z\prec u}J(z/T)F(z,u),
$$

with the raw edge-product response and all counts in the same process. Coordinates include the fixed origin of the window. The field uses only points earlier than $u$. In the slab of width $U$ following the first time face, its mean is $H_0=(I+r_{\rm reg}*)J(\cdot/T)$, where $r_{\rm reg}$ denotes the undamped kernel called $r$ in POINT. The prefactor $\epsilon$ in the mean raw point response exactly cancels the sampling density.

On this slab we have

$$
 \|H_0\|_\infty\le C U^2 j_d,\qquad
 \inf_P H_0(P)\ge c U^2 j_d/b^2,\qquad
 \|H_0\|_2\le C (T^4 d)^{1/2} U^2 j_d . \tag{3}
$$

For the first estimate integrate the absolute radial bound of [D49 MEAN](../smearing-limit/MEAN.md) over duration $U$, using that the time pulse is increasing here. The last estimate follows by causal support. For the middle one the translated-test formula there gives
$H_0(P)=T^2 (G_0*J)(P/T)/\kappa+O(1+\log T)$ uniformly. Integrate the continuum cone over physical delays between 0 and $d/b$. On that interval the spatial factors are bounded below on the chosen interior boxes and the time factor is at least $c j_d$, since changing depth from $d$ to $d(1-2/b)$ changes its logarithm by a bounded amount. The radial weight is proportional to the delay. The error is negligible since $j_d=L^{-o(1)}$ and $T\ge L$.

The relative mean-square fluctuation on this slab satisfies

$$
 \left(\int_{\rm slab}\mathbb E|H_J-H_0|^2\right)^{1/2}
 \le C(U/L)\|H_0\|_2 . \tag{4}
$$

To see this use [D49 PROOF §§2–3](../smearing-limit/PROOF.md) with a prescribed final point. Start the ordinary field at $H_0$. The initial source contact is already in $H_0$. A visit can end at a sampled source and is then included by evaluating $H_0$ there. At the prescribed final point there is no quadrature and no final point mass. The zero-order field is $H_0$. For $n\ge1$ the kernels of the averaged differences are exactly the prefix operations in that proof, with the final ordinary position integrated over the slab. The $n$ inserted points supply $\epsilon^n$ in a mixed difference and the isometry leaves $L^{-n}$ in the norm. The interior estimate there with damping length $U$ bounds each order by $e(C U/L)^n\|H_0\|_2$, including the number of patterns. Zero-extend the input and restrict the output at each step, which is exact by causality on the slab. Summing is valid because $U/L=dX\le l^{-4}$.

The $P$ integration has bounded density times $b/(T^4 d)$. By (3) and (4) the root mean square of $H_J(P)-H_0(P)$ is at most $C\sqrt b (U/L)U^2 j_d=o(U^2 j_d/b^2)$. Also, uniformly for a fixed displacement $a\succ0$,

$$
 \mathbb E_{P,N}|H_J(P-a)|\le C\sqrt b\, U^2 j_d. \tag{5}
$$

Only the part of this translate in the slab can contribute. For $H_{J,B}$, the truncated field, we retain (5) and the lower bound $|H_{J,B}(P)|\ge c U^2 j_d/b^2$ with probability tending to one under the stated averaging. Only an absolute first moment of the truncation error is needed for these two assertions. Indeed insertion of the earlier source and [GEOMETRY (2)](GEOMETRY.md) bound the expected absolute change uniformly by $C T^4\exp(C_R T-c B^4)$.

## 3. Skipping the exterior point

Write $u_0=U_\epsilon(0)=\epsilon b_0$. The first factor of the sixfold difference in [LOG-GEOMETRY](LOG-GEOMETRY.md) is

$$
 A_{\rm in}=u_0 H_{J,B}(P)+
 \sum_{z\prec P}\Delta U_B(z,w)H_{J,B}(z).
$$

Here the second term is over sampled points and uses the background count without $P$. For each term the open interval of the jumping edge is independent of the earlier field after inserting $z$. Other prescribed points are outside these regions. The formula for the jump sum can be bounded on the ordinary process after dropping the void and choice indicators. Use the direction of $w-P$ rather than $p-w$ as angular coordinate in this bound. The change of angle has uniformly bounded density by the timelike two-step geometry. The displacement $a=P-z$ has time at most $U$ whenever the field is nonzero. By [BYPASS (3)](BYPASS.md) the integral of the absolute edge envelope is at most $C(U/T)^2=C d^2$. The factor $\epsilon^2$ of a count difference and the density $1/\epsilon$ leave one power of $\epsilon$. Thus by (5) the averaged expected absolute jump cost is at most

$$
 C\epsilon d^2\sqrt b\,U^2 j_d=o(\epsilon U^2 j_d/b^2).
$$

Time reversal gives the same conclusion for the final factor $A_{\rm out}$. No independence of the three factors is required. Outside an expected $o(V_r)$ bad tuples they satisfy

$$
 |A_{\rm in}|,\ |A_{\rm out}|\ge c\epsilon U^2 j_d/b^2 .
$$

Together with (2) the absolute sixfold coefficient is at least

$$
 c (\epsilon U^2 j_d/b^2)^2 \epsilon^3 L^{-1} l^{-3/2} e^{\lambda A l}
 \ge L^{\lambda_{\min}A-7-o(1)} .
$$

Here $\epsilon U^2=(dX)^2=L^{-o(1)}$, $\lambda_{\min}>0$ is a fixed eventual lower bound and $\log r=(3/2)l+O(\log l)$. Choose $\lambda_{\min} A>21$, for example, and then take $C_*$ large enough for the geometry. This gives a coefficient exceeding $r^8$. If $X/l\to\infty$, any larger fixed $A$ is permitted, giving a coefficient above any prescribed power of $r$. These are asymptotic existence estimates. They do not give a numerical value for a critical constant.
