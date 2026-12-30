# A blind bound for the even response at one impact parameter

OpenAI Codex · Independent analysis for [D281](START.md).

This asks how accurately additional massive spins can hide a missing massless spin-two term when only the relative velocity changes. A useful answer would tell a model builder which finite set of boosts to try.

**Failure test.** Fit the Einstein response at two boosts by mixing massive spins two and four. Then try to improve the interior deficit with an arbitrarily high even spin. A high-spin response that bends the other way in the coordinates of that fit would defeat a three-point certificate. The calculation below treats the supplied positive spectral representation as an assumption throughout.

## Claim and scope

**PROVED under the stated representation.** Write
$$
 F(\gamma)=p z+\sum_{j\ge0}a_jP_{2j}(\gamma),\qquad
 z=2\gamma^2-1,\qquad p,a_j\ge0,
$$
where $P_\ell(1)=1$. Allow any sum finite in value on the interval. Fix the impact parameter and keep the same coefficients at all boosts. Put $u=2\gamma_{\min}^2-1$, $v=2\gamma_{\max}^2-1$ with $1\le u<v<\infty$. Define
$$
 D=6uv+\frac{14}{5}+(\sqrt u+\sqrt v)^2.
$$
Then
$$
 \boxed{\displaystyle
 \min_{p=0,\ a_j\ge0}\ \sup_{u\le z\le v}
 \left|\frac{F}{z}-1\right|
 =\delta=\frac{(\sqrt v-\sqrt u)^2}{D}.}
$$
The same minimum holds if the supremum uses only $z=u,\sqrt{uv},v$. In particular, the middle setting has $\gamma=\sqrt{(1+\sqrt{uv})/2}$. Two settings alone admit an exact fit.

## The fit that sets the upper bound

In the variable $z$,
$$
 P_2=\frac{3z+1}{4},\qquad
 P_4=\frac{35z^2+10z-13}{32}.
$$
Take
$$
 F_*=
 \frac{8}{D}\left(uv+\frac{13}{35}\right) P_2
 +\frac{64}{35D}P_4.
$$
Both coefficients are positive. Direct expansion gives
$$
 \frac{F_*}{z}=\frac{2}{D}
 \left(3uv+\frac75+z+\frac{uv}{z}\right).
$$
The last two terms sum to $u+v$ at the endpoints and have their minimum $2\sqrt{uv}$ at the middle setting. The relative errors there, in order, are $+\delta,-\delta,+\delta$. Dividing $F_*$ by $1+\delta$ fits the two endpoints exactly, and the construction works for any two distinct boosts by taking them as endpoints. A single boost can already be matched with a scalar.

## A signed sum that tests every spin

Set $x=\gamma^2-1=(z-1)/2$, and let $0\le x_1<x_2<x_3$ be the three settings above in this coordinate. For any function of the boost define
$$
 W[f]=\sum_{i=1}^3 w_i f(x_i),\qquad
 w_i=\frac{x_jx_k+\tfrac23(x_j+x_k)+\tfrac8{15}}
 {(x_i-x_j)(x_i-x_k)},\quad \{i,j,k\}=\{1,2,3\}.
$$
The signs are $+,-,+$. These weights apply the linear map
$A+Bx+Cx^2\mapsto A-2B/3+8C/15$ to the three Lagrange basis polynomials. Thus the moments $m_r=W[x^r]$ satisfy
$$
 m_0=1,\qquad m_1=-\frac23,\qquad m_2=\frac8{15},\qquad W[z]=-\frac13.
$$
For every integer $r\ge2$,
$$
 m_r-x_2m_{r-1}
 =\sum_{i=1,3}w_i x_i(x_i-x_2)x_i^{r-2}
 \ \ge\ x_2^{r-2}(m_2-x_2m_1)>0.
$$
Indeed, replacing the final power by $x_2^{r-2}$ enlarges the factor multiplying the negative term and shrinks the factor multiplying the positive term. Hence $m_r>0$ for all $r\ge2$.

For even $\ell$ write $P_\ell(\sqrt{1+x})=\sum c_r x^r$ and $\lambda=\ell(\ell+1)$. In this coordinate the Legendre equation is
$$
 4x(1+x)P''+(4+6x)P'-\lambda P=0.
$$
Consequently $c_0=1$ and
$$
 4(r+1)^2 c_{r+1}=[\lambda-2r(2r+1)]c_r.
$$
The coefficients stay positive until the series terminates at degree $\ell/2$. The first three terms give the whole obstruction,
$$
 W[P_\ell]=
 1-\frac{\lambda}{6}+\frac{\lambda(\lambda-6)}{120}
 +\sum_{r\ge3}c_r m_r
 =\frac{(\lambda-6)(\lambda-20)}{120}
 +\sum_{r\ge3}c_r m_r\ge0.
$$
No allowed even spin lies between two and four. Equality holds exactly for those two spins. This proves $W[F]\ge0$ for $p=0$, including infinite towers by taking partial sums at the three settings. In particular $W[F_*]=0$.

## Sharpness and the pole fraction

Write $S=\sum_i |w_i|z_i$. The error signs of the explicit fit match the signs of the weights, so
$$
 \delta S=W[F_*-z]=\frac13.
$$
For any pole-free model with maximum relative error $\eta$ at these three settings,
$$
 \eta S\ge W[F-z]\ge\frac13.
$$
Thus $\eta\ge\delta$. Equality forces all three errors to have the displayed signs and magnitudes, and excludes every massive spin except two and four. Their values at the endpoints determine the coefficients uniquely since $P_4/P_2$ is strictly increasing for $z\ge1$ by the formulas above.

With the pole restored, the same three measurements give
$$
 p\ge -3W[F]\ge 1-\frac{\eta}{\delta}.
$$
Together with positivity this gives the sharp guarantee $p\ge\max(0,1-\eta/\delta)$ for an error tolerance $\eta$. For $0\le\eta\le\delta$, choose $p=1-\eta/\delta$ and use $p z+(1-p)F_*$. For a looser tolerance $F_*$ already works. Here $p$ is the coefficient relative to the unit Einstein target. No separate low-velocity normalisation has been imposed.

## What remains open

The certificate depends on positivity and on coefficients independent of the boost. It does not identify the physical origin of an extra term when either assumption fails. Which classes of extended sources or nonlinear responses preserve the sign of this three-point sum after reducing the measured impulse?
