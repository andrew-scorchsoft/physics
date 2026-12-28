# D175 independent derivation

This calculation asks how much interference a collective observer can detect while preserving a whole classical record for a second observer.

A possible failure would be an instrument that retains quantum information for the decoder and beats every proposed binary measurement followed by a basis readout. I test this first, allowing any joint decision and final decoder, even one which uses the decision.

## Exact reduction for known phase

Write $d=2^n$, $n\ge1$, $0\le e\le1$. The two hypotheses are
$\rho=((I+vX)/2)^{\otimes n}$ and $I/d$. A known phase can be removed by a diagonal unitary. In the joint $X$ basis their distributions are $P$ (independent plus signs, probability $t=(1+v)/2$) and $Q$ (uniform). We maximise the acceptance probability under $P$ minus that under $Q$, since exchanging the decisions reverses the sign. Call the optimum $G_n(v,e)$.

Combining any instrument and its decoder gives effects $A_{b,x}$ for decision $b$ and decoded string $x$. Conjugate them by each bit flip and relabel $x$ accordingly, then average. Both hypotheses are invariant, and the worst allowed decoding error on basis inputs stays at most $e$. The marginal $F_b=\sum_x A_{b,x}$ commutes with all bit flips, so it is diagonal in the joint $X$ basis. Write its entries as $p_s$ for acceptance and $1-p_s$ for rejection.

For either $F=F_b$, the diagonal of $\sqrt F$ in the record basis is constant, $m=\operatorname{tr}(\sqrt F)/d$. For each $x$, the Cauchy–Schwarz inequality gives
$$
 |\langle x|z\rangle|^2\le m\langle z|F^{-1/2}|z\rangle
 \qquad(z\in\operatorname{supp} F),
$$
using the inverse on the support. Each $A_{b,x}$ has support there. Apply the bound to its eigenvectors, multiply by the eigenvalues and sum over $x$. The contribution of decision $b$ to mean success is at most
$$
 \frac1d\sum_x\langle x|A_{b,x}|x\rangle
 \le\frac m d\operatorname{tr}(F^{-1/2}F)=m^2.
$$
One Kraus operator $\sqrt{F_b}$ for each decision, followed by a record-basis decoder, attains $m^2$ on **every** input string. It also works when the decoder has no access to the decision.

Consequently, with $p_s=\sin^2\theta_s$ and $0\le\theta_s\le\pi/2$, the exact answer is
$$
 G_n=\max\{E_P p-E_Q p:\ 1-|E_Q\exp(i\theta)|^2\le e\}. \tag{1}
$$
The cost equals $E_{Q\times Q}[1-\cos(\theta_s-\theta_{s'})]$. In particular,
$$
 \operatorname{Var}_Q(p)\le \tfrac12 E_{Q\times Q}\sin^2(\theta_s-\theta_{s'})
 \le 1-|E_Q\exp(i\theta)|^2\le\operatorname{Var}_Q(\theta). \tag{2}
$$
The first bound uses the difference of two squared sines. Zero error forces a constant decision probability.

For a finite computation one can average $p_s$ within each plus-count class. Concavity of both square roots increases or preserves the two components $E_Q\sqrt{p}$ and $E_Q\sqrt{1-p}$. This leaves just $n+1$ variables. The feasible set in $p$ is convex, since the success is the sum of weighted geometric means $\sqrt{p_sp_{s'}}$ and $\sqrt{(1-p_s)(1-p_{s'})}$.

An alternative exact formula for $e>0$ uses $r=P/Q$ and $c=\sqrt{1-e}$.
$$
 G_n=\max_{0\le\alpha\le\pi/2}\ \inf_{\lambda\ge0}\left[
 E_Q\max_{0\le u\le1}\{(r-1)u+\lambda(\cos\alpha\sqrt{1-u}+\sin\alpha\sqrt u)\}
 -\lambda c\right].
$$
Indeed the length in (1) is the maximum projection onto a unit vector in the positive quadrant. Fix that direction and impose projection at least $c$. The constraint is concave in $p$ with a strictly feasible point (take a constant close to $\sin^2\alpha$ in the open interval). Lagrange duality is exact here. Equivalently, the best objective versus required projection is a non-increasing concave function on $(-\infty,1]$. Take a supporting line at $c<1$ with slope $-\lambda$ to recover the formula.

## Pure state

When $v=1$, one sign string has $P$ mass one. Average $p$ over all the other strings as above. With angular separation $\delta\ge0$ in the favourable direction, the cost is $2(d-1)(1-\cos\delta)/d^2$. The gap is bounded by $(1-1/d)\sin\delta$, attained by centring the two angles on $\pi/4$. Thus for a uniform superposition against the uniform mixture on $d$ labels,
$$
 H(d,e)=(1-1/d)\sqrt{2u-u^2},\qquad
 u=\min\left\{1,\frac{ed^2}{2(d-1)}\right\}. \tag{3}
$$
Set $H(1,e)=0$. The argument works for every integer $d\ge2$ by averaging cyclic shifts and using their Fourier basis. For known phase $G_n(1,e)=H(2^n,e)$. In particular $ed\to0$ gives $H\sim\sqrt{ed}$ as $d\to\infty$ for positive $e$. At $ed\to L\in[0,\infty)$ the limit is $f(L)=\sqrt{1-(1-L/2)_+^2}$, and for $ed\to\infty$ the limit is one.

## Common unknown phase, pure state

Take $((|0\rangle+\exp(i\phi)|1\rangle)/\sqrt2)^{\otimes n}$ with the same $\phi$ throughout. Optimise the minimum signed gap over $\phi$ with the choice of sign fixed. The phase average bounds this from above and removes cross terms between distinct record weights $k$. Both averaged hypotheses assign weight $d_k/2^n$ to block $k$, $d_k=\binom nk$. Within that block the pair is precisely a uniform superposition and the uniform mixture.

Compress the joint effects to a block. Any decoded string outside that block can be reassigned to a label inside without increasing the error on any block input. Equation (3) therefore bounds each conditional gap. Conversely, measuring weight first and implementing each optimal block instrument preserves the per-string guarantee and achieves the same gap at every phase. The optimum is
$$
 \sum_{k=0}^n 2^{-n}d_k H(d_k,e). \tag{4}
$$
This gives zero at $n=1$. For $e_n 2^n/\sqrt n\to L\in[0,\infty]$ the limit is
$$
 E\left[f\left(L\sqrt{2/\pi}\exp(-Z^2/2)\right)\right],
 \qquad Z\sim N(0,1),\quad f(\infty)=1.
$$
Indeed $z=(2k-n)/\sqrt n$ converges in law to $Z$ under the block weights, and Stirling's formula gives $d_k\sqrt n/2^n=\sqrt{2/\pi}\exp(-z^2/2)+o(1)$ uniformly on bounded $z$. The summands $H$ are bounded by one, so the tails can be discarded after taking the limit on compact intervals.

## Mixed state, known phase

Fix $0<v<1$, let $e_n>0$ and put $A_n=-\log e_n$. Use natural logarithms and write
$$
 \begin{aligned}
 D(x\Vert y)&=x\log(x/y)+(1-x)\log((1-x)/(1-y)),\\
 J(x)&=D(x\Vert 1/2),\quad K(x)=D(x\Vert t),\\
 \ell(x)&=J(x)-K(x)=x\log(2t)+(1-x)\log(2(1-t)),\\
 V(x)&=x(1-x)\log^2(t/(1-t)).
 \end{aligned}
$$
For a string with plus fraction $x$, $\log r=n\ell(x)$. Write $\Phi$ for the standard normal distribution function.

### Transition in the gap

If
$$
 \frac{A_n-nJ(t)}{\sqrt{nV(t)}}\longrightarrow b\in[-\infty,\infty],
 \qquad\text{then}\qquad G_n(v,e_n)\longrightarrow\Phi(-b). \tag{5}
$$
In fact for any $w\ge\log 2$,
$$
 P\{\log r\ge A_n+w\}-e_n\exp(-w)
 \le G_n\le P\{\log r>A_n-w\}+\exp(-w/2).
$$
For the lower bound accept exactly on the indicated set. Its $Q$ mass $q$ is at most $e_n\exp(-w)$ and the cost $2q(1-q)$ is affordable. For the upper bound write $G_n=E_Q[r(p-E_Qp)]$ at the optimum. The high likelihood set contributes at most its $P$ mass. On the complement Cauchy–Schwarz and (2) bound the contribution by
$\sqrt{e_n\exp(A_n-w)E_Qr}=\exp(-w/2)$.
Under $P$, $\log r$ is a sum of independent terms of mean $J(t)$ and variance $V(t)$ per record. Taking $w=n^{1/4}$ proves (5) by the central limit theorem and tightness.

### Exponential rates

Assume $A_n/n\to a\in[0,\infty)$. Write $x_a$ for the root of $J(x)=a$ on $[1/2,1]$ whenever it occurs below, and $x_*$ for the root of $\ell(x)=0$ in $(1/2,t)$. Define
$$
 t_2=\frac{t^2}{t^2+(1-t)^2},\qquad
 \Gamma=2(t^2+(1-t)^2)=1+v^2.
$$
Then
$$
 \lim_{n\to\infty}-\frac1n\log G_n=
 \begin{cases}
 0 & a\le J(t),\\
 K(x_a)& J(t)<a<J(t_2),\\
 (a-\log\Gamma)/2 & a\ge J(t_2),
 \end{cases} \tag{6}
$$
and
$$
 \lim_{n\to\infty}-\frac1n\log(1-G_n)=
 \begin{cases}
 K(\max\{x_*,x_a\})& a<J(t),\\
 0 & a\ge J(t).
 \end{cases} \tag{7}
$$

For (6), let $P_x,Q_x$ denote the masses of one plus-count class and take decisions constant within classes. By (2) its contribution to the centred gap is at most $P_x\min(1,\sqrt{e_n/Q_x})$. The estimates
$$
 (n+1)^{-1}\exp(-nK(x))\le P_x\le\exp(-nK(x))
$$
and their $J,Q$ counterparts follow by comparing with a Bernoulli law of parameter $x$ for which the class is a mode. Summing over classes shows that the lower limit of the exponent is at least
$$
 \min_{0\le x\le1}\left\{K(x)+\tfrac12(a-J(x))_+\right\}. \tag{8}
$$
Reflection about $1/2$ favours the right half, and increasing $x$ from $1/2$ to $t$ cannot increase either term. For $x\ge t$, $K$ increases, while
$2K(x)-J(x)=D(x\Vert t_2)-\log\Gamma$ is minimised at $t_2$. Thus a minimiser is $t$, $x_a$ or $t_2$ in the three respective ranges of (6).

For the reverse bound take a class nearest that minimiser and set its angle to $\pi/4+\delta/2$, all other angles to $\pi/4-\delta/2$, where $\delta=\min(1,\sqrt{e_n/Q_x})$. The cost is at most $Q_x\delta^2$ by (2). The gap is $(P_x-Q_x)\sin\delta$. At the limiting minimiser $\ell(x)\ge J(t)>0$, so $Q_x/P_x$ vanishes exponentially. Since $\sin\delta\ge\delta\sin 1$, this gives exactly the exponent (8).

For (7), the loss $1-G_n$ is the sum of the miss and false acceptance probabilities. It is at least $\sum_x\min(P_x,Q_x)$ for class-constant decisions. A class nearest $x_*$ gives the exponent bound $K(x_*)$ from above. For the further restriction imposed by decoding, either $E_Qp\ge1/4$ or $B=\{p\ge1/2\}$ satisfies $Q(B)\le16e_n$ by (2). In the latter case take any $1/2<x\le t$ with $J(x)<a$. The class nearest $x$ has $Q$ mass exponentially greater than $16e_n$, so it is outside $B$ and contributes at least half its $P$ mass to the miss probability. For $J(x_*)<a<J(t)$ take $x\uparrow x_a$, and for $a\ge J(t)$ take $x\uparrow t$. This proves the required upper bounds on the loss exponent.

For attainability at $a<J(t)$, accept if the plus fraction exceeds a fixed $y$ strictly between $\max(x_*,x_a)$ and $t$. The $Q$ mass has exponent $J(y)>a$, so the hard decision is affordable for large $n$. The miss probability has exponent $K(y)\le J(y)$ by the same class estimates. Take $y$ down to the stated endpoint. For $a\ge J(t)$ non-negativity suffices.

### When the variance bound becomes sharp

A second normal window controls the relative accuracy of the variance bound. If
$$
 \frac{A_n-nJ(t_2)}{2\sqrt{nV(t_2)}}\longrightarrow b\in[-\infty,\infty],
 \qquad\text{then}\qquad
 \frac{G_n}{\sqrt{e_n\Gamma^n}}\longrightarrow\sqrt{\Phi(b)}. \tag{9}
$$
In particular $G_n\sim\sqrt{e_n\Gamma^n}$ when $a>J(t_2)$.

Indeed $E_Qr^2=\Gamma^n$, and the probability $R$ with density $r^2/\Gamma^n$ relative to $Q$ is a product with plus probability $t_2$. Write $T=\sqrt{\Gamma^n/e_n}$, $w=n^{1/4}$ and $B_\pm=\{r\le T\exp(\pm w)\}$. Under $R$, the mean of $\log r$ is $n\ell(t_2)=n(J(t_2)+\log\Gamma)/2$, and its variance is $nV(t_2)$. Hence $R(B_\pm)\to\Phi(b)$.

On $B_+$, Cauchy–Schwarz and (2) bound the centred gap contribution by $\sqrt{e_n\Gamma^n R(B_+)}$. Outside, it is at most $E_Qr^2/(T\exp w)=\sqrt{e_n\Gamma^n}\exp(-w)$. This suffices when $b=-\infty$. Otherwise put
$$
 z=\sqrt{\frac{e_n}{\Gamma^n R(B_-)}}\,r\,\mathbf1_{B_-},
 \qquad \theta=\pi/4+z.
$$
Here $\sup z\le\exp(-w)/\sqrt{R(B_-)}\to0$ and (2) bounds the cost by $E_Qz^2=e_n$. The acceptance increment above $1/2$ is $\sin(2z)/2=(1+o(1))z$ uniformly. Its $P$ mean is asymptotic to $\sqrt{e_n\Gamma^n R(B_-)}$ while its $Q$ mean is at most $\sqrt{e_n}$. This proves (9).

## Scope

These are mathematical bounds for unrestricted collective instruments. They leave open the implementation cost of attaining the trade-offs with local gates. No priority claim is made.

Independent derivation by OpenAI Codex.
