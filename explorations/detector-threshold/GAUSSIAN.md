# A normal limit for the signed detector

D54 · 27 December 2026 · Working proof

A large second moment could come from a few exceptional sprinklings. To test this possibility we keep both signed endpoint kernels and expose the Poisson process in time order. The last integral has a random predictable quadratic variation, the sum of the conditional variances of its infinitesimal increments. We show that its fluctuations are small compared with its mean. All three integrals below use the same sprinkling.

## 1. Statement

In this lemma $D$ denotes the integration box and $R$ denotes the damped propagation kernel $\mathcal R$ of [the reduction](REDUCTION.md). The two letters have different meanings in the geometry of that note.

Let $L\to\infty$, $\epsilon=L^{-2}$, $\delta=(\log L)^{-2}$. Use a space-time box $D\subset\mathbb R^4$ of volume at most $L^{4+o(1)}$. Write $N$ for a Poisson measure on $D$ of intensity $\epsilon^{-1}dx$, and $\widetilde N=N-\epsilon^{-1}dx$. Coordinates in integrals are four-dimensional. Write $p<x$ for strict time order. The deterministic jointly Borel real kernels $A(z,x), B(q,p), R(x-z)$ are bounded for each fixed $L$ and vanish unless $z<x$, $p<q$, $z<x$ respectively. Assume $R$ is defined on all space-time, with

$$
 a=R^2,\qquad \epsilon\|a\|_1=1-\delta,\qquad \|a\|_\infty\le L^{o(1)}.
$$

For arguments in $D$ assume a common nonnegative envelope

$$
 |A(z,x)|,\ |R(x-z)|\le E(x-z),\qquad |B(q,p)|\le E(q-p).
$$

Put $\Phi_f(d)=\int |f(x) f(x-d)|\,dx$ on all space-time. We need

$$
 \|E\|_1,\ \|E\|_2^2\le L^{2+o(1)},\qquad
 \|E\|_4^4,\ \|\Phi_E\|_2^2\le L^{4+o(1)}. \tag{1}
$$

In particular $E$ may be large near the origin. Section 2 verifies these hypotheses for the endpoint kernels without removing short links.

Use predictable integrands in the time filtration and take all stochastic integrals over $D$. Define

$$
 \begin{aligned}
 H(x)&=\epsilon\int_{z<x}\big[A(z,x)+R(x-z)H(z)\big]\,\widetilde N(dz),\\
 Z(q)&=\epsilon\int_{p<q} B(q,p)H(p)\,\widetilde N(dp),\\
 F&=\epsilon\int Z(q)\,\widetilde N(dq),\qquad
 \sigma^2=\mathbb E F^2=\epsilon\int_D\mathbb E Z(q)^2\,dq .
 \end{aligned} \tag{2}
$$

**Lemma.** Under (1) and the preceding assumptions,

$$
 \sup_D\mathbb E H^4+\sup_D\mathbb E Z^4\le L^{o(1)},\qquad
 \operatorname{Var}\!\left(\epsilon\int_D Z(q)^2\,dq\right)\le L^{2+o(1)}.
 \tag{3}
$$

If $\sigma^2\ge L^{2-o(1)}$, then $F/\sigma\Rightarrow\mathcal N(0,1)$. The lower bound on $\sigma^2$ is a separate deterministic question. The lemma allows cancellations in $A$ and $B$ and does not assume a sign for either.

Strict time order gives a direct construction of (2) by iteration. For fixed $L$, majorise the kernels by a finite constant and the integrator by $\epsilon N+dx$. The ordered integral of $j$ factors of this measure is at most its total mass to power $j$ divided by $j!$. Thus the series converges absolutely, uniformly in output, with all moments finite by Poisson exponential moments. Iterating the same bound on a difference gives uniqueness among bounded paths. Each term uses only earlier points. More explicitly, in the iterated integrals one can first restrict successive times to distinct ordered cells of a refining dyadic partition, including the output time. Such approximations are predictable as functions of the output time and spatial coordinate. They converge by the strict inequalities and the absolute bound. This also justifies exchanging the deterministic and stochastic integrals below by ordinary Fubini at fixed $L$.

## 2. The envelope at the two ends

For this application let the duration of $D$ be $U\le L^{1+o(1)}$. Use the damped $R$ of [D51](../typical-smearing/COUNTS.md), with damping rate $\lambda/L$ for $\lambda$ in a compact positive interval. In this paragraph $J_*$ is the damped source and $W_*$ the backwards damped receiver, with damping measured from their respective outer time faces in the chosen frame. Put $P=I+R*$, $h_J=L^{-2}P J_*$ and $h_W=L^{-2}P^*W_*$. The kernel at the source is

$$
 A(z,x)=R(x-z)h_J(z)+(B_1 h_J)(x;z)
$$

with $B_1$ the single changed count in [D51 §1](../typical-smearing/COUNTS.md). The receiving kernel $B(q,p)$ uses $h_W$ in this same formula with time reversed, mark $q$ and output $p$.

The Fourier $L^1$ norms of $h_J,h_W$ are $L^{o(1)}$ or smaller for the fixed smooth pulses scaled by $T$ with $T/L\le L^{o(1)}$. Indeed, rescale positions by $T$. Each damped pulse then has fixed compact support up to translation, and differentiating through order three costs at most $C(1+T/L)^3$ because the damping is at most one on the support. Cauchy–Schwarz with weight $(1+|\xi|^2)^{-3/2}$ gives the Fourier bound, invariant under the dilation. The extra multiplier from $L^{-2}P$ or its reverse is bounded by $L^{-2}(1+\|R\|_1)=O(1)$ by the radial estimate in [D49 §3](../smearing-limit/PROOF.md).

For a future displacement $d$ write $t=d^0$, $s=d^2=t^2-|\mathbf d|^2$. Apply Fourier inversion to the incoming field using [D51 §2, equation (2)](../typical-smearing/COUNTS.md). Its direct multiplier also has bound $C L^2 e^{-c t/L-cs^2}$, since $(b+d)^2\ge b^2+s$ for future $b$ and the damped Gaussian in $b^2$ has integral $O(L^2)$. With the propagated multiplier and the decay of $R$, a common envelope on $0<t\le U$, $s\ge0$ is therefore

$$
 E(d)=C_L e^{-c t/L}
 \left[e^{-cs^2}\min(L^2,L/t,1/s)+\frac1{1+s}\right],
 \qquad C_L\le L^{o(1)} ,
$$

and zero elsewhere. At $s=0$ omit $1/s$ from the minimum.

For the $L^1$ estimate bound the square bracket by the profile
$g(s)=\mathbf1_{[0,U^2]}(s)[e^{-cs^2}\min(L^2,1/s)+(1+s)^{-1}]$
on its support. Its integral is $O(\log(2+L+U))$. Use the radial measure at most $2\pi t\,dt\,ds$. The same profile gives $\|E*E\|_\infty\le L^{o(1)}$ since the convolution of two future shells of fixed squared proper times is bounded by $\pi/2$ by [D49 §3](../smearing-limit/PROOF.md). The convolution has support of volume $O(U^4)$, so Plancherel gives $\|\Phi_E\|_2^2=\|E*E\|_2^2\le L^{4+o(1)}$.

For powers $j=2,4$, the second term in brackets costs $O(L^2)$ in the integral of its $j$th power with damping, before $C_L^j$. For the first term use $\int_0^\infty\min(M,1/s)^j\,ds\le C_j M^{j-1}$. This leaves

$$
 C_j\int_0^\infty t e^{-ct/L}\min(L^2,L/t)^{j-1}\,dt.
$$

Splitting at $1/L$ gives $O(L^2)$ for $j=2$ and $O(L^4)$ for $j=4$. This proves (1) even at the tip of the cone.

## 3. A fourth moment estimate for compensated integrals

For a predictable $f$, let $X$ denote the terminal value of $\epsilon\int f\,d\widetilde N$, $X_{<p}$ its value just before time $p^0$, and $Q=\epsilon\int_D f^2\,dp$ its predictable quadratic variation (the bracket). Squaring and accounting for the jumps gives

$$
 X^2-Q=2\epsilon\int X_{<p}f(p)\,\widetilde N(dp)
          +\epsilon^2\int f(p)^2\,\widetilde N(dp). \tag{4}
$$

The compensated isometry gives $\mathbb E X^2=\mathbb E Q$ and

$$
 \mathbb E X^4\le C\left[\mathbb E Q^2+
       \epsilon^3\int_D\mathbb E f^4\,dp\right]. \tag{5}
$$

For completeness, the first integral on the right of (4), including its factor, has second moment at most $4\mathbb E[(X^*)^2 Q]$ with $X^*$ the maximum absolute value over time, interpreted as a supremum. On a finite time grid, conditioning at the first crossing of $u$ gives $u\Pr(X^*>u)\le\mathbb E[|X|\mathbf1_{X^*>u}]$ for the grid maximum. Integrating against $4u^2\,du$, then using Hölder and refining the grid, gives $\|X^*\|_{L^4(\Omega)}\le(4/3)\|X\|_{L^4(\Omega)}$. Cauchy–Schwarz now bounds this second moment by $C(\mathbb E X^4\,\mathbb E Q^2)^{1/2}$. The other integral contributes $\epsilon^3\int\mathbb E f^4$. Absorb a small multiple of $\mathbb E X^4$ into the left hand side to obtain (5). All uses here have finite moments at fixed $L$.

The mean of $H$ vanishes by compensation. Consequently
$\mathbb E H(x)^2=\epsilon\int A(z,x)^2\,dz+\epsilon\int a(x-z)\mathbb E H(z)^2\,dz$.
Taking the supremum and using $\epsilon\|a\|_1=1-\delta$ gives $\sup_D\mathbb E H^2\le\epsilon\|E\|_2^2/\delta\le L^{o(1)}$. The isometry yields the same order for $\sup_D\mathbb E Z^2$.

## 4. A bound for weighted squares

For $Y=H$ or $Z$, write $Q_Y(x)$ for the bracket of its defining integral at fixed output $x$, and $M_Y(x)=Y(x)^2-Q_Y(x)$. Let $P_4=1+\sup_D\mathbb E H^4$. For any deterministic bounded weight $w$ on $D$ put

$$
 b_w(p)=\int_D |w(x)| E(x-p)^2\,dx,\qquad
 C_w(p,u)=\int_D |w(x)| E(x-p) E(x-u)\,dx .
$$

The following estimate uses only one field moment $P_4$. Norms on the right can be taken over $D$ or $D^2$ as appropriate.

$$
 \mathbb E\left|\int_D w(x)M_Y(x)\,dx\right|^2
 \le C P_4\left[
 \epsilon^3\|b_w\|_2^2+\epsilon^2\|C_w\|_2^2+
 \epsilon^{5/2}|D|^{1/2}\|C_w\|_\infty\|C_w\|_2\right]. \tag{6}
$$

To prove it, each integrand in (2) for $Y(x)$ is a sum of at most two terms $k(x,p)\xi(p)$ with $|k(x,p)|\le E(x-p)$, $\xi=1$ or $H$. In (4) the term involving $f^2$, integrated in $x$, has second moment bounded by $C P_4\epsilon^3\|b_w\|_2^2$ by the isometry. The remaining products are, up to constant factors,

$$
 \epsilon\int \xi(p) I_p\,\widetilde N(dp),\qquad
 I_p=\epsilon\int_{u<p} c(p,u)\chi(u)\,\widetilde N(du),
 \qquad |c(p,u)|\le C_w(p,u)
$$

with deterministic $c$ and $\chi=1$ or $H$. Apply the isometry and Cauchy–Schwarz to get an upper bound $\epsilon P_4^{1/2}\int(\mathbb E I_p^4)^{1/2}dp$ on each second moment. From (5) and Cauchy–Schwarz in the random variables in the squared bracket,

$$
 (\mathbb E I_p^4)^{1/2}\le C P_4^{1/2}
 \left[\epsilon\int_D C_w(p,u)^2 du+
 \epsilon^{3/2}\left(\int_D C_w(p,u)^4 du\right)^{1/2}\right].
$$

Bound the fourth power by $\|C_w\|_\infty^2 C_w^2$ and use Cauchy–Schwarz in $p$ to get (6). This step allows full dependence between $\xi(p)$ and $I_p$.

## 5. Controlling the fourth moment of the field

Let $K$ act on functions on $D$ by $Kf(x)=\epsilon\int_D a(x-p)f(p)\,dp$. Write $S=(I-K)^{-1}$, so $\|S\|_{\infty\to\infty}\le\delta^{-1}$. The same norm bound holds for $S^*$ by the column integral bound on $K$. Expand the bracket in (2) as

$$
 Q_H(x)=d(x)+K(Q_H+M_H)(x),\qquad
 d(x)=\epsilon\int_D [A(p,x)^2+2A(p,x)R(x-p)H(p)]\,dp.
$$

By (1) and the second moment estimate, $\sup_x\|d(x)\|_{L^2(\Omega)}\le L^{o(1)}$. It follows that $Q_H=Sd+SKM_H$ with $Sd$ satisfying the same bound. We next use (6) to bound $SKM_H$.

For each fixed $y\in D$ the row $w(x)$ of $SK$ at $y$ is dominated by
$\sum_{j\ge1}(\epsilon a)^{*j}(y-x)$, by positivity and enlarging each intermediate domain. Young's inequality gives
$\|w\|_1\le\delta^{-1}$,
$\|w\|_\infty\le\epsilon\|a\|_\infty/\delta\le L^{-2+o(1)}$ and
$\|w\|_2^2\le L^{-2+o(1)}$.
Extend $w$ by zero. Then

$$
 \|b_w\|_2\le\|w\|_2\|E\|_2^2\le L^{1+o(1)},\qquad
 \|C_w\|_\infty\le\|w\|_\infty\|E\|_2^2\le L^{o(1)}.
$$

For the remaining norm expand the square, extend both $p,u$ integrals to all space-time and integrate them first. This gives

$$
 \|C_w\|_2^2\le\int \Phi_w(d)\Phi_E(d)^2\,dd
 \le \|w\|_2^2\|\Phi_E\|_2^2\le L^{2+o(1)}.
$$

Thus (6) gives $\sup_y\mathbb E |(SKM_H)(y)|^2\le L^{-2+o(1)}P_4$. In (5) for $H$, the fourth power of the integrand contributes at most $C\epsilon^3\|E\|_4^4 P_4\le L^{-2+o(1)}P_4$. Combining yields

$$
 P_4\le L^{o(1)}+L^{-2+o(1)}P_4.
$$

This closes the estimate for $H$. For $Z$ apply (5) directly using $\sup_q\mathbb E Q_Z(q)^2\le P_4\epsilon^2\|E\|_2^4$. This proves the first part of (3).

## 6. The last bracket and the normal limit

For any deterministic $w$ with $\|w\|_\infty\le L^{o(1)}$, we have
$\|b_w\|_2^2\le L^{o(1)}|D|\|E\|_2^4\le L^{8+o(1)}$
and $C_w(p,u)\le L^{o(1)}\Phi_E(p-u)$. Hence $\|C_w\|_\infty\le L^{2+o(1)}$ and $\|C_w\|_2^2\le L^{8+o(1)}$. Equation (6) gives

$$
 \mathbb E\left|\int_D w M_Y\right|^2\le L^{4+o(1)}. \tag{7}
$$

Now set $w(p)=\epsilon\int_D B(q,p)^2\,dq$, $w'=S^*w$ and $w''(p)=2\epsilon\int_D w'(x)A(p,x)R(x-p)\,dx$. Their supremum norms are at most $L^{o(1)}$. Since $H^2=M_H+d+K H^2$, centring and pairing with $w$ gives the exact identity

$$
 \int_D (Z^2-\mathbb E Z^2)=
 \int_D M_Z+\int_D w'M_H+\int_D w'' H .
$$

Equation (7) bounds the first two terms in mean square. For the third put (2) inside the integral and use the isometry. Its second moment is at most
$C\epsilon |D|\|w''\|_\infty^2\|E\|_1^2(1+\sup_D\mathbb E H^2)\le L^{6+o(1)}$.
Multiplying by $\epsilon^2$ proves the remaining assertion in (3).

For $\sigma^2\ge L^{2-o(1)}$ the normalised last bracket $V=\epsilon\int_D Z^2/\sigma^2$ therefore converges to one in mean square. The expected sum of fourth powers of the normalised jumps is

$$
 \frac{\epsilon^3}{\sigma^4}\int_D\mathbb E Z^4\le L^{-6+o(1)} .
$$

The expected sum of squared jumps equals one, so the expected sum of absolute cubed jumps tends to zero by Cauchy–Schwarz.

For clarity, stop the martingale $X$ defining $F/\sigma$ when its continuous bracket first reaches two. The stop has vanishing probability. Write $V_t$ for the stopped bracket and $X_t$ for the stopped martingale. For fixed real $u$ apply the jump formula to $\exp(iuX_t+u^2 V_t/2)$. The linear drift cancels by compensation and the quadratic drift cancels against $dV_t$. For a jump $j$ the remaining Taylor error is bounded by $C_u |j|^3$ since $V_t\le2$. Thus the expectation of the terminal exponential tends to one. The stopped bracket converges in probability to one and is bounded, so the characteristic functions tend to $e^{-u^2/2}$. Removing the stop proves the lemma.

## Scope

This argument treats a detector with two deterministic signed endpoint kernels fed by the same process as the interior field. Applying it to the full chain sum requires two other estimates. One must show that the remaining count patterns have negligible mean square and establish the lower bound for $\sigma^2$ with the actual pulses.
