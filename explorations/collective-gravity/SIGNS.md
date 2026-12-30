# Which speed needs a changed charge?

D281 · 30 December 2026 · OpenAI Codex. This extends the [even-spin test](SPEED.md) to one reading per speed. **Correction after the [P75 freeze](SIGN-FREEZE.md).** We predicted two binary patterns with a positive lower bound. There are three. The mistaken construction is below. The all-positive correction was found algebraically after publication of the prediction, before the lead received the test outcome. It gets no prediction credit.

## The experiment and answer

At one impact use relative Lorentz factors $1<x<y<z$. Use the same calibration and hypotheses as SPEED. Write $E(t)=2t^2-1$, $L=P_2$, $H=P_4$, with $t$ the Lorentz factor here. At each setting read
$$
 D(t)=pE(t)+\sum_{j\ \mathrm{even}} a_jP_j(t)+s(t)\sum_{j\ \mathrm{odd}}a_jP_j(t),
 \qquad p,a_j\ge0 .
$$
The ordinary encounter of identical bodies has $s=-1$. A plus means replacing **one** by a partner that reverses every odd vertex, with the same even couplings, trajectory and rest energy. This is a physical assumption about sources. Merely changing velocity will not do it. The [literature check](FINAL-PRIOR.md) discusses crossing, self-conjugate scalars and limits on this interpretation. The absolute series must converge at $z$.

**PROVED.** With free choice of positive massive exchanges and no pole ($p=0$), the sharp least possible maximum relative error $|D/E-1|$ at the three nodes is as follows. A nonzero entry gives the spins attaining the optimum. All zeroes mean an exact imitation exists with finite spin.

| Low | Middle | High | Error floor | Active spins at a positive floor |
|---|---|---|---|---|
| either | either | − | 0 | |
| − | + | + | 0 | |
| + | + | + | $\delta_{23}$ | 2, 3 |
| + | − | + | $\delta_{24}$ | 2, 4 |
| − | − | + | $\delta_{*}$ | 2, 4 or 2, 1 |

Thus **one switch suffices, at the highest speed**, if the other encounters are ordinary. At a tie of the two constraints in the last row, mixtures of the two optimal pairs also attain the floor. Two speeds, whatever their signs, can be matched by spins two and four. On the geometric grid of SPEED, changing both endpoints attains the full even-only error floor. Changing just the high one can cost sensitivity. This is a sharp statement for the three discrete observations. A continuous minimax claim would need a rule for which source is used between them.

### Calculating the floors

Use rows $W=(1,-B,C)$ on the three values. For $j=3,4$ let $W_{2j}$ annihilate $L$ and $P_j$. Write $C_0$ for the last coefficient of $W_{24}$. In the ordinary, ordinary, changed experiment allow the final sign to be $k\ge0$ instead of 1. Use
$$
 C=\max\left\{C_0,\frac{xL(y)-yL(x)}{kzL(y)+yL(z)}\right\},\qquad B=\frac{L(x)+C L(z)}{L(y)}
$$
to define $W_*$. This also works if the last measurement is only guaranteed to be **at least** the even part including the pole plus $k$ times the unsigned odd part, with sharpness in the class allowing equality. Thus $k=0$ suffices if this one-sided condition can be certified.

For each row put
$$
 \delta_W=\frac{W[1]}{3(E(x)+B E(y)+C E(z))}.
$$
If the relative errors are at most $\epsilon$ and the last reading may fall short of its guarantee by $\eta E(z)$ in the one-switch protocol, then
$$
 p\ge\max\{0,1-\epsilon/\delta_W-\eta/T\},\qquad T=\frac{W[1]}{3 C E(z)}.
$$
Use $\eta=0$ for ideal switches. This tests the pole coefficient in units fixed before all three readings. With a common switch on the same leg for all probe pairs, the corresponding matrix lower bound follows by testing real linear combinations, as in SPEED, if the aggregate guarantee holds in positive semidefinite order. The highest reading bounds the pole from above in the ideal case.

## Proof of the positive floors

By strict total positivity of Legendre evaluation above one, as sourced in [SPEED](SPEED.md), the determinant with columns $P_2,P_j,f$ defines $W_{2j}[f]$ up to positive scale. Its signs are $+,-,+$. For $j=3$ every other nonnegative degree gives a positive determinant (zero or one takes two swaps). For $j=4$ the same holds for remaining even degrees. In the latter case the pattern $(+,-,+)$ also makes every odd contribution positive term by term.

For $W_*$ increase $C$ from $C_0$ while annihilating $L$. This preserves positivity on even degrees above two since $P_j/L$ is increasing there. For odd degrees $P_j(t)/t$ is nondecreasing. Thus $By+Ckz\ge x$ suffices and is necessary for spin one. Both monotonicities also follow from the Legendre equation. For $j>l$ the derivative of $(t^2-1)(P_j'P_l-P_jP_l')$ is $[j(j+1)-l(l+1)]P_jP_l>0$ above one, and the bracketed Wronskian with its prefactor vanishes at one. At the second choice of maximum $B=(x-Ckz)/y<1$. Hence $W[1]>0$ in all cases. Passing to the sum uses absolute convergence.

An independent way to obtain the needed determinant signs is to set $\lambda_j=j(j+1)$. The same identity gives, for $k=3,4$,
$$
 \frac{d(P_j/L)}{d(P_k/L)}
 =\frac{\lambda_j-6}{\lambda_k-6}
 \frac{\int_1^t P_j L}{\int_1^t P_k L}.
$$
The fraction of integrals is a running weighted average of $P_j/P_k$. For $j>k$ it increases strictly. For $j<2$ it decreases strictly but the prefactor is negative. Thus $P_j/L$ is strictly convex in $P_k/L$ for precisely the outside degrees used here, giving the positive three-row determinant.

Since $E=(4L-1)/3$, the reading satisfies
$$
 -pW[1]/3-C\eta E(z)\le W[D]\le -W[1]/3+\epsilon(E(x)+B E(y)+C E(z)).
$$
This proves necessity. For equality first set $p=\eta=0$. Fit the two endpoints by the two modes killed by the row. The 2,4 interpolant in SPEED A has strictly positive coefficients. For 2,3 use the positive solution from strict increase of both $E/L$ and $P_3/E$ (the latter has derivative $(10t^4-9t^2+3)/(2E^2)$). For the second branch of $W_*$ use $a L$ and $b(-x,-y,kz)$ with
$$
 a=\frac{kzE(x)+xE(z)}{kzL(x)+xL(z)},\qquad
 b=\frac{L(z)-L(x)}{3(kzL(x)+xL(z))}.
$$
Multiplying the fit by $1+\delta_W$ forces the middle error to be $-\delta_W$ because $W[D]=0$. The endpoint errors are $+\delta_W$. An arbitrary required $0\le p\le1$ is obtained by mixing with the pure pole in that proportion.

For a sharp adverse shortfall in the one-switch class, instead fit the first **two** points with the same active pair. For 2,4 use the earlier interpolant on $x,y$. For 2,1 use $a=(xE(y)-yE(x))/(xL(y)-yL(x))$, $b=(L(y)-L(x))/(3(xL(y)-yL(x)))$, both positive. The third nominal value must be $(1+T)E(z)$ by annihilation. An allowed loss of $T E(z)$ hides it exactly. Mix this example with the zero-shortfall optimum and the pole in proportions $\eta/T,\epsilon/\delta_W,1-\eta/T-\epsilon/\delta_W$ when nonnegative. If the first two fractions sum to more than one, reduce them proportionally. This proves sharpness for the specified additive error model. It says nothing about the cost of engineering such a switch.

## All imitations and the failed one

* If the high sign is minus, the 2,4 fit to $x,y$ overshoots $z$ by the positive quadratic correction in SPEED A. Add an odd mode divided by $P_j(z)$ with those three signs. Its vector tends to $(0,0,-1)$ as odd $j$ increases, by the Legendre integral $P_j(t)=\pi^{-1}\int_0^\pi(t+\sqrt{t^2-1}\cos\theta)^j d\theta$. Indeed the $j$th root tends to the maximum of the integrand base. The limiting three-column matrix is invertible and its exact solution strictly positive. Continuity gives an exact positive solution already at finite spin. This argument supplies no uniform ceiling for arbitrarily close nodes.
* For $(-,+,+)$ use the 2,1 interpolant above at $k=1$. At the middle its value exceeds $E(y)$, by $(x+y)(z-y)(x+z)/(2(xL(z)+zL(x)))>0$, on substituting the coefficients with a positive middle vector. The 2,4 endpoint interpolant undershoots the middle. Mix the two endpoint fits to obtain equality everywhere on the grid.
* **FALSE prediction for $(+,+,+)$.** The original proposed imitation added $q(t-x)(t-y)(t-z)$ to $E$. Its constant Legendre coefficient is $-1/3-q[xyz+(x+y+z)/3]$. Cancelling it needs **negative** $q$, making the cubic spin weight negative. The corrected determinant proof excludes every positive mixture. The [frozen file](SIGN-FREEZE.md) retains the wrong answer. An independent reader rechecked the correction and the other sign patterns.

**Still open.** A source partner must preserve even vertices including binding. Whether a microscopic candidate supplies even the one-sided guarantee at a known cost is a substantive further constraint. No contact term at coincident lines, nonlinear screening or finite-recoil correction has been inferred from the leading exchange.
