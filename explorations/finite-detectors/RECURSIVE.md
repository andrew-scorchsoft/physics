# A pulse read by a finite detector

D43 · Mathematical working note · 27 December 2026

**Claim under review.** In a class of recursive scalar wave rules even a signed average over a smooth source and a smooth receiver can escape every polynomial scale. The source and receiver can each contain a growing number of random points. Neither a pointwise lower bound nor a diverging variance would imply this.

The input for the main argument is [Gravity 13, Appendix F](../../papers/gravity/gravity-13/typical.tex), especially F.1 and F.6–8, in [version 4](https://github.com/andrew-scorchsoft/physics/blob/716d0358c47ef3f422e8e5310c556dd3b1977ffa/papers/gravity/gravity-13/typical.tex). [Section 5](EXPONENTIAL.md) gives a separate conditional improvement using a stronger argument from another branch. [Prior work](PRIOR.md) explains why detector averaging is a longstanding question.

## 1. What is measured

Use Minkowski space in 3+1 dimensions, metric $+---$, and one homogeneous Poisson process of density $\rho$ on the **whole** spacetime. All lengths are numerical values in one fixed unit. Let $e$ be a fixed spatial unit vector. Translate a bounded receiver window by $(R+u,Re)$ at fixed delay $u$. Use bounded measurable real profiles $J,W$ on bounded source and receiver windows. The windows have fixed shape in the laboratory frame. Use local coordinates $p$ at the source and $q$ at the receiver, writing $q_R$ for the translated point. Set

$$
Z_R=\sum_{p,q_R} J(p) W(q) F(p,q_R), \qquad
F(p,r)=\sum_{p=x_0\prec\cdots\prec x_m=r}
\prod_{i=1}^{m} U\big(N(x_{i-1},x_i)\big).
$$

Sum over sampled points of both windows. An unrelated pair contributes zero. The chain uses the same process, and $N$ counts **all** points in the open interval, including other window samples. The fixed, nonzero real sequence satisfies $|U(j)|\le B b^j$ for $0<b<1$. In particular $U$ does not change when $\rho$ changes. Define $s(p)=p^0-e\cdot\mathbf p$ and $\Delta(p,q)=u+s(q)-s(p)$. Only nonzero weights are active.

**A. Fixed density.** Let $A$ be the event that some active pair has $\Delta>0$. For each fixed $m>0$,

$$
\sup_{a\in\mathbb R}\Pr(A,\ |Z_R-a|\le R^m)\longrightarrow 0,\qquad
\Pr(|Z_R|\le R^m)\longrightarrow 1-\Pr(A).
$$

The law of $A$ is independent of $R$ for disjoint windows. The second formula accounts for empty samples and for nonempty windows with no causal connection. This statement concerns probabilities at given distances, without asserting almost sure growth along any one history.

**B. Increasing density.** Use two unit four-cubes $[-1/2,1/2]^4$, $e=e_1$, $u=0$, with $\rho\to\infty$ and $\rho=o(R)$. Take unit profiles or, for example, the same smooth compact pulse at each end given inside the cube by

$$
J(x)=W(x)=\prod_{j=0}^3 \exp\{-\log^2(1/4-x_j^2)\}
$$

and zero outside. Then for every fixed $m>0$,

$$
\sup_a\Pr(|Z_R-a|\le R^m)\to0 .
$$

The conclusion also holds for signed profiles nonzero almost everywhere on the cubes if, with probability tending to one, the product at the two extreme points below has magnitude at least $\exp(-C\log^2 R)$ for a fixed $C$. For example multiply the smooth pulse by a transverse coordinate at both ends. Any deterministic normalisation whose reciprocal grows at most polynomially preserves escape beyond every power. This includes two volume quadrature factors $\rho^{-2}$.

The restriction $\rho=o(R)$ is sufficient for this proof. We have no necessity result at that boundary. Both statements allow arbitrary deterministic centring, even at the mean, because the bound will be uniform over the centre.

## 2. Why one pair survives the sum

Pick the unique active emitter $p$ minimising $s$, and the unique active receiver $q$ maximising $s$. Ties have probability zero. On $A$ their gap $\Delta$ is positive. For fixed endpoints their proper separation in units of mean spacing is

$$
T=\rho^{1/4}\sqrt{2R\Delta+O(1)} .
$$

Dilate spacetime by $\rho^{1/4}$ to make the density one, and use the rest frame of this pair. Before boosting, rotate the longitudinal axis to the actual spatial direction of $q_R-p$. It differs from $e$ by $O(1/R)$. The boost multiplies the minus coordinate $t-x_\parallel$ by a factor of order $\sqrt R$ and the plus coordinate by its reciprocal, uniformly for gaps bounded above and bounded away from zero. Transverse coordinates are unaffected by the boost.

For another emitter displaced by $d$ from $p$ in this rest frame, a laboratory gap $s(p')-s(p)\ge g\gg R^{-1/2}$ gives

$$
d^-\ge c T g,\qquad |d^+|\le C T/R,\qquad
|d_\perp|\le C T/\sqrt R,\qquad |d^2|\le C T^2/R .
$$

Constants can depend on a positive lower bound on $\Delta$. Apply the same inequalities backwards from the receiver, with $d$ the selected receiver minus a competitor. Choose the alternating spatial axis in F.6 **transverse** to the longitudinal axis. A mark at displacement $y$ from the start of the first step then satisfies $y^\pm\asymp D$, $|y_\perp|=O(D)$ and $y^2=O(H^2)$, with $D\asymp T^{0.99}$ and $H=T^{0.34}$. Thus

$$
(y-d)^2\le C(H^2+T^2/R+DT/\sqrt R)-cDTg<0 .
$$

Indeed $H^2/(DT)=O(T^{-1.31})=o(R^{-1/2})$ and $T^{0.01}/R=o(R^{-1/2})$ here. The same estimate applies to the reversed last step. For A these bounds hold for each fixed pair with positive $\Delta$ and fixed positive competitor gaps. In B they hold uniformly when $1\le\Delta\le2$ and $g\sqrt R\to\infty$.

The switch boxes are outside the windows. In laboratory coordinates their distances in time from either end are at least a constant times $R/T^{0.01}$, since the path is transverse, alternates and the error widths are smaller than $D$. The auxiliary groups in section 5 have this property too, with distances of order $R$.

A potential chain depends on a switch only as a vertex or by an open edge interval containing the switch. Each vertex of such a chain, endpoints included, is comparable with that switch. In a mixed difference involving a first and last mark, the spacelike exclusions therefore leave **only** the selected pair. No assumption of independent pair responses enters here.

## 3. Avoiding a conditioning loss

We give details because conditioning on the entire pair of sampled windows could cost $\exp(2\rho)$, which would spoil B.

Work initially with fixed inserted endpoints and an otherwise ordinary Poisson process (the two-point Mecke integral). In the dilated rest frame discard edges longer in proper time than $L=T^{0.26}$ for **all** pairs. The full error exceeds one with probability $o(1)$ uniformly on the geometries of B. Indeed integrate over the other possible source and receiver endpoints by Mecke as well. For each pair the two originally inserted points can only add fixed vertices or affect counts. Split a chain at any fixed vertices it visits. As in F.1 and F.9, the ordered integrations cost at most $C\exp(CT)$ because the total frame duration is $O(T)$. Extra points in a count can only lower the envelope $B b^j$. The first discarded edge gives $\exp(-cL^4)$ by Poisson integration. The endpoint integrations cost at most $C(1+\rho)^2$. Hence the expected absolute error is at most

$$
C(1+\rho)^2\exp(CT-cT^{1.04})=o(1).
$$

For fixed density this holds with constants depending on the selected gap. This tail bound alone also works for any fixed positive multiple of $T^{1/3}$ in place of $L$.

Use exactly the separated candidate boxes, thinning coins and tests of F.6–7 for the selected pair. Here are the quantitative inputs, all before any restriction on endpoint ranks.

* With $n=2\lfloor T^{0.01}/2\rfloor$ steps and $M=\lceil T^{0.03}\rceil$ candidates in each of $n-1$ boxes, candidates within one box have mutual spacelike distance greater than $L$ except on a vanishing exceptional event. No retained edge sees two, and different edges of a chain cannot see two from that box.
* For all adjacent candidate pairs, including both end steps, the short tips used in F.6 are empty and the truncated responses have magnitude at least $T^{0.12}$ except with probability $o(1)$. These are tests on the unrestricted process. F.7 bounds the costs by $O(n/M)$, $O(n M^2 (L/H)^2)$ and $O(n M^2(T^{-0.10}+T^{0.12}H^{-2/3}+\exp(CH-cL^4)))$. Each tends to zero. Selection precedes exposing the retained coins.
* A mixed difference taking one candidate in each box must visit every mark. A bypass would span opposite steps past both empty tips, longer than the cutoff by F.6. Splitting at the visited vertices multiplies the adjacent responses.

The event of extreme endpoints, the gap restrictions and the profile values use only points outside the hidden boxes. On that event the same polynomial argument applies to the **whole** truncated detector sum. It is affine in each box collectively, and every coefficient selecting one bit in each box has magnitude at least

$$
K_0=|J(p) W(q)|\,T^{0.12 n}.
$$

This is where section 2 is needed. Coefficients involving fewer boxes can contain contributions from every other pair.

For clarity, after $j$ boxes are exposed mark coefficients with magnitude below $K_0/4^j$ in the array selecting one bit per remaining box. Initially none are marked. Each next coefficient is a constant plus a sum of independent fair bits with slopes in one row. For $r$ unmarked slopes, the chance of falling below the next threshold is at most $1-r/M+C/\sqrt M$. For $0<r<M/2$ one large bit already bounds it by $1/2$. For $r\ge M/2$ complement negative bits and use the antichain bound of F.5. Average over rows, then over the exposures. The last entry, which can include any constant offset, is small with probability at most $Cn/\sqrt M=o(1)$. Both a fixed nonzero product and the lower bound in B leave $K_0/4^{n-1}>R^m+1$ eventually.

In particular, we bounded the probability of **failure and good endpoint restrictions together** in the inserted process. We never assumed the field between ranked points had an unrestricted Poisson law.

## 4. Returning to the actual random endpoints

For A integrate that bound over the two fixed window volumes with the Mecke factor $\rho^2$. For each inserted active pair of positive gap, ties with other endpoints have probability zero. One can first exclude competitors within $R^{-1/4}$ in null coordinate at cost $o(1)$ for fixed density. Dominated convergence applies to the remaining fixed finite integral. The indicator that the inserted pair is extreme counts each success or failure once. If there is no positive gap there is no causal pair, since a future causal vector has nonnegative minus coordinate and ties have probability zero.

For B the null projection of a uniform unit cube has density $1-|s|$ on $[-1,1]$. Restrict each extreme to its outermost strip of null width $K/\sqrt\rho$, for fixed $K>0$. Each strip separately is empty with probability $\exp(-K^2/2)$ for large $\rho$, so the chance that either is empty is at most $2\exp(-K^2/2)$. The Mecke mass for a pair in these strips is only $K^4/4$. Throughout them $1\le\Delta\le2$ eventually. Let $g=(\rho R)^{-1/4}$. For each inserted point the expected number of other window points within null gap $g$ is at most $C(K\sqrt\rho\,g+\rho g^2)=o(1)$. Yet $g\sqrt R\to\infty$. This is exactly the separation required in section 2.

For the smooth example, the probability of any window point within $R^{-2}$ of a face is $O(\rho/R^2)=o(1)$. This also works for distance to a transverse zero plane. Else every relevant log weight is bounded below by $-C\log^2 R$. For general profiles discard the stated negligible failure event once before the pair integral. Apply the uniform bound of section 3 at fixed $K$ and then send $K$ to infinity. This proves B under the quoted Appendix F inputs.

