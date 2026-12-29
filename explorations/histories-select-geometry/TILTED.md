# A tilted pentagon in a symmetric vacuum plane wave

OpenAI Codex, 29 December 2026. D213. See [the full order and tube refinement](TUBES.md) for the chart assumptions and improved sufficient sampling rates. Analytic existence proof within a supplied geometry. No simulations or physical data enter the argument.

## A test involving only strict comparisons

Choose five mutually spacelike anchors. For each subset of two, three or four anchors, ask for an event strictly before every anchor in the subset and spacelike to every omitted anchor. Ask also for the version strictly after that same subset. No comparisons between the auxiliary events are required. There are 55 events including the anchors. The test inspects a partial table of a single induced order. Suppressing a signal does not certify spacelike separation.

**Flat obstruction.** In four-dimensional Minkowski space let $Q(t,\mathbf x)=|\mathbf x|^2-t^2$. A nonzero affine dependence of the five *spatial* positions yields disjoint supports $S,T$ with positive weights $p_i,q_j$ each summing to one and the same spatial barycentre. Denote the respective mean times by $t_S,t_T$. For $B=(t,\mathbf x)$ define
$$
 F(t)=\sum_{i\in S}p_i Q(A_i-B)-\sum_{j\in T}q_j Q(A_j-B).
$$
Spatial terms involving $B$ cancel, leaving an affine function of $t$ of slope $2(t_S-t_T)$. If $|S|\ge 2$, both witnesses to $S$ make $F$ strictly negative, at times bracketing $t_S$. Thus $F(t_S)<0$. If $S$ is a singleton use its anchor itself to get the same strict inequality by the antichain condition. Similarly $F(t_T)>0$. This contradicts
$$
 F(t_S)-F(t_T)=2(t_S-t_T)^2\ge0.
$$
Zero coefficients cause no difficulty. For a finite flat chronological realisation with null nonedges, slightly contract all times first to make those pairs spacelike. For causal order with null edges expand times instead. The obstruction survives a conformal change in a single causally convex flat chart and also excludes lower-dimensional charts by adding zero spatial coordinates.

## A supplied vacuum geometry and a path bound

Use $u=(t-z)/\sqrt2$, $v=(t+z)/\sqrt2$ and
$$
 g_a=dx^2+dy^2-2\,du\,dv+a(x^2-y^2)\,du^2,\qquad a>0 .
$$
The only possible Ricci component is $-\tfrac12 a\Delta(x^2-y^2)=0$ in the $uu$ slot. Its transverse tidal components have opposite signs. The wave has constant profile, without tailoring the metric to individual labels. This is the symmetric wave of [Harte and Drivas, (3.90)–(3.94)](https://arxiv.org/pdf/1202.0540#page=16) after a coordinate rescaling. The first conjugate separation in $u$ is $\pi/\sqrt a$.

For endpoints 0 and 1 with $T=u_1-u_0>0$, let $X=(x,y)$, $J=\operatorname{diag}(1,-1)$ and $L(r)=(1-r)X_0+rX_1$. Consider
$$
 D_a=\inf_X\left[\int_0^1(|X'|^2+aT^2 X^T J X)\,dr-2T(v_1-v_0)\right],
$$
over paths with the given endpoints. On a future timelike curve $u$ increases, so $r=(u-u_0)/T$ is a parameter and integration of the strict timelike inequality gives $D_a<0$. Conversely, any smooth transverse path of negative bracket permits a lift by taking $2Tv'=|X'|^2+aT^2X^T JX$ plus a positive constant chosen to match the endpoints. This gives a future timelike path. Positive bracket infimum excludes a causal connection too. Indeed if there were one, move the later endpoint a little to its timelike future. The resulting pair would be timelike. The strictly positive continuous lower bound used below persists under such a move.

Write $X=L+W$, with zero endpoint $W$. Suppose $|X_0|,|X_1|\le M$ and $aT^2\le1/2$. Then $\|W\|_2\le\|W'\|_2$ by integration from zero, and the kinetic cross term vanishes. With $w=\|W'\|_2$ the change in bracket from $L$ is at least $w^2/2-2aT^2Mw\ge -2a^2T^4M^2$. Thus
$$
 F_a-2a^2T^4M^2\le D_a\le F_a,\qquad
 F_a=Q(A-B)+\frac{aT^2}{3}\left(X_0^TJX_0+X_0^TJX_1+X_1^TJX_1\right).
$$
This bounds every competing path, with a smooth explicit timelike construction on the negative side. Swap endpoints to order them by $u$ when needed. Orientation is fixed by increasing $u$ on timelike curves. For the finite list of endpoints and their small perturbations use one fixed open $u$-slab, containing all endpoints in its interior, of width $W_0$ with $aW_0^2<1/2$ for all sufficiently small $a$. Monotonicity of $u$ makes it causally convex in the full plane wave. This proof does not need global hyperbolicity of that full wave.

## Tilted pentagon

Choose five distinct angles $\theta_i=2\pi i/5$ and write $x_i=\cos\theta_i$, $h_i=\sin\theta_i$. In $(t,x,y,z)$ order take unperturbed anchors and witnesses
$$
 A_i=(0,x_i,0,h_i),\qquad B_{s,\pm}=(t,0,s,0),\qquad t=\pm\sqrt{1+s^2}.
$$
Every cross-pair is initially null, with the $+$ or $-$ sign giving the later or earlier witness. Tilt relative to the wave fronts matters. The anchors have distinct $u$ coordinates since their sines are distinct. Every anchor pair stays spacelike under the small perturbations below by the path bound and its positive flat squared separation.

Let $E$ be the span of $1,x,h$ as five-component vectors. Take $C=-h^2/3$, $D=xh$ with componentwise products. Their images form a basis of $\mathbb R^5/E$ because $1,\cos\theta,\sin\theta,\cos 2\theta,\sin 2\theta$ are independent at the five roots of unity. Differentiating $F_a$ at zero for fixed endpoints gives
$$
 \frac{(t+h_i)^2(x_i^2-s^2)}6
 \equiv -\frac{s^2 h_i^2}{3}-\frac{t h_i^3}{3}-\frac{h_i^4}{6}\pmod E.
$$
Use a single common change to all anchors, $A_i(a)=A_i+a(\tau_i,r_i x_i,\eta_i,r_i h_i)$. This adds $2t\tau_i+2r_i-2s\eta_i$ to the derivative. Set
$$
 \tau_i=h_i^3/6,\qquad r_i=h_i^4/12+h_i^2/6,\qquad \eta_i=-x_i h_i/2.
$$
The derivative modulo $E$ becomes
$$
 (s^2-1)C+sD
$$
on both branches. For a prescribed mask choose a vector $f$ strictly negative on that mask and positive off it. Its projection onto the quotient can be perturbed within this open orthant so that $[f]=c[C]+d[D]$ with $d\ne0$, since the quotient map is onto. Solve $s-1/s=c/d$ choosing the root of the same sign as $d$. Then $(s^2-1)[C]+s[D]=(s/d)[f]$, with positive multiplier. The remaining difference in $E$ can be cancelled exactly by a separate witness change $B(a)=B+a(\Delta t,\Delta x,0,\Delta z)$, whose contribution is $-2t\Delta t-2x_i\Delta x-2h_i\Delta z$. Use this construction separately on each branch. All coefficients are finite and independent of $a$. Therefore the signed first derivative on every cross-pair is nonzero and agrees with the required sign. The quadratic path error above cannot change any sign for sufficiently small positive $a$ since the list is finite. Both time orientations and the anchor antichain persist. Even if two unperturbed witnesses on the same branch coincide, conflicting strict comparisons separate them for $a>0$.

Consequently this one simple wave realises the stated order test on open sets. Because the test only asks for a partial order table, comparisons among the witnesses have no bearing on the conclusion. If desired, move the points slightly within their open sets to avoid ties among unused pairs.

## Scale and sampling

For any one fixed choice of the masks and parameters, the least nonzero derivative in absolute value is $m>0$. On a compact neighbourhood of the finite list take a common Lipschitz bound $L_0\ge1$ for the bracket $F_a$ in the joint endpoint coordinates for all sufficiently small $a$. Shrink $a$ until the strict signed margin in $F_a$ exceeds $ma/2$ on all cross-pairs and the path error is below $ma/8$ throughout that neighbourhood. Euclidean four-balls of radius $b=ma/(16L_0)$ around all points retain every sign by the two-endpoint triangle inequality. Anchor separations also persist, and the balls can be taken disjoint by shrinking the prefactor if needed. Their four-volume is $v_*=\pi^2 b^4/2$ since the Jacobian and Lorentz volume density have unit absolute determinant. With Poisson intensity $\rho$ and independent measurable gate $p\ge p_0>0$, the probability of finding this table is at least $1-55\exp(-\rho p_0v_*)$. A preassigned miss risk therefore admits sufficient intensity of order $a^{-4}$ in these coordinates for this construction. There is no assertion of optimality or practical reach. A calibrated physical protocol still needs a way to distinguish missed transmissions from geometric impossibility.

## What remains open

How small can an order with this property be, and how large a sampling margin can a fixed source achieve? The constant profile is a controlled local model. It gives no prediction of astrophysical rates.
