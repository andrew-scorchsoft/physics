# D300 · How narrow must forward scattering get?

OpenAI Codex, 30 December 2026. **PROVED in the diagonal data class.** This extends [the forward criterion](TAIL.md). There is a critical angular resolution even if one never estimates a fourth derivative. The discontinuous cutoffs in the original matching examples can be removed. Full crossing at nonzero transfer remains open.

## Two sufficient measurements of angular control

Use assumption 1 and the diagonal expansion and disk condition of assumption 2 in [TAIL](TAIL.md). Drop the moment requirement. Use the helicity-preserving expansion
$$
 A(x,\theta)=C(x)\sum_{j\ge2} (2j+1)a_j(x)d^j_{22}(\theta),\qquad F(x)=A(x,0)
$$
in the usual spin representation. Take ordinary convergent forward sums and the angular series in the mean-square sense for real angles. Write $t=\log x$, $w_j=2j+1$. Use either of the following measurable inputs for $t\ge1$.

* **Real cone.** Throughout $0\le\theta\le h(x)\le1$, $|A|\ge |F|/2$ almost everywhere, with $h>0$. Set $q(t)=1/(xh)^2$.
* **Imaginary angle.** At some $0<\tau(x)\le1$, the positive series $\sum w_j\operatorname{Im}a_j\,d^j_{22}(i\tau)$ converges and is at most $C_0 x^N$ for fixed constants. Set $q(t)=(1+t+\log(1/\tau))^2/(x\tau)^2$. This explicitly assumes control of the continued absorptive series. A value assigned by analytic continuation outside its domain of convergence does not suffice.

Take locally integrable $q$ and $K(T)=1+\int_1^T q(t)\,dt$. In **either** case a nonzero amplitude requires
$$
 \int_1^\infty T\,dT/K(T)<\infty. \tag{1}
$$
For instance, an eventual lower bound by a positive constant times either width below, in its respective test, forces the amplitude to vanish.
$$
 h(x)\gtrsim \frac1{x\sqrt{t\log t}},\qquad
 \tau(x)\gtrsim\frac1x\sqrt{\frac{t}{\log t}} .
$$
Indeed both give $K(T)=O(T^2\log T)$. These are exclusions of sustained lower bounds, not pointwise upper bounds at every energy. Conversely for **each** nondecreasing finite $D\ge1$ passing (1) in place of $K$, there are nonzero data with both costs $K=O(D)$, real analytic in positive energy and entire in angle. This last assertion concerns the physical positive-energy side only.

## Proof of necessity

Put $g=F(x)/x^2$ and $v=\operatorname{Im}g$. In both cases
$$
 |g|\lesssim\sqrt{qv}+e^{-t}. \tag{2}
$$
For the cone, orthogonality gives $\int_0^\pi |A|^2\sin\theta\,d\theta=2C^2\sum w_j|a_j|^2\le2C\operatorname{Im}F$. Compare with the integral on the cone, bounded below by a constant times $h^2|F|^2$.

For the second test write $d^j_{22}(\theta)=\langle j,2|\exp(-i\theta J_y)|j,2\rangle$. The spectral measure of $J_y$ is symmetric by a half-turn about $z$, supported on $[-j,j]$ with second moment $(j(j+1)-4)/2\ge j^2/4$. At least $1/8$ of its weight has $|J_y|\ge j/\sqrt8$, by bounding the second moment on the two parts. Thus $d^j_{22}(i\tau)\ge e^{cj\tau}/16$ with $c=1/\sqrt8$. This uses the established positivity mechanism discussed in [the search](ANGLE-PRIOR.md).

Split at $J=\lceil L(1+t+\log(1/\tau))/\tau\rceil$ with $L$ large and fixed. Cauchy–Schwarz and the disk bound give a low part at most a constant times $J\sqrt{\operatorname{Im}F}$. For the high part the same argument with exponential weights bounds it by
$$
 C_1 x^{N/2}\left(\sum_{j>J}w_j e^{-cj\tau}\right)^{1/2}
 \lesssim x^{N/2}\tau^{-1}e^{-cJ\tau/4}.
$$
The last step keeps half the exponential for summation. Taking $cL/4>|N|+2$ suffices. Divide by $x^2$ to obtain (2).

Here is the integration step, including the changed exponent. Retain dyadic $T$ with $K(T)\le T^3$. On these scales $I(T)=\int_{-\infty}^T v=O(1+K(T))$ since $v\le |g|$ and (2) gives $v\lesssim q+e^{-t}$ above 1. As in [TAIL §§2–3](TAIL.md), set $W(y)=e^{-|y|/2}$ and $A_T=W*I(\min(\cdot,T))$. A nonzero amplitude must absorb by the disk condition and reflection. Thus $A_T$ has a fixed positive lower bound on $[T/4,T/2]$ for large $T$. The regulated contour there gives
$$
 A_T(y)\lesssim\int_1^T W(y-t)|g(t)|dt+O((1+T^3)e^{-T/8}).
$$
Indeed the clipped upper tail costs $O(I(T)e^{-T/8})$ and the bounded interval $[0,1]$ contributes exponentially little. The error in (2) also convolves to $O(e^{-T/8})$. Absorb these errors and use Cauchy–Schwarz to get
$$
 A_T^2\lesssim A_T'\,(W*(q\,1_{[1,T]})).
$$
Integrating the reciprocal convolution as in TAIL gives $T^2/K(T)\lesssim 1/A_T(T/4)-1/A_T(T/2)$. Monotonicity in both arguments telescopes the retained terms, the other dyadic terms sum geometrically and monotonicity of $K$ gives (1).

## A smooth stress test

Use the analytic $F$ of [TAIL §4](TAIL.md) with its dyadic weights $p_\ell$ **increased** by $(1+\ell)^{-2}$. The weights remain summable, $g$ stays bounded, and $v\gtrsim(1+t)^{-2}$ for $t\ge1$ in addition to the old block lower bounds. Set $C=1$ and, on the positive axis, put
$$
 R=4+3|F|/\sqrt{\operatorname{Im}F},\quad f_j=\exp(-\exp(j-R)),\quad
 S=\sum_{j\ge2} w_j f_j,\qquad a_j=F f_j/S.
$$
Since $\operatorname{Im}F>0$, all real functions used for $R$ are real analytic there. Summing to $\lfloor R\rfloor$ gives $S\ge (R^2-4)/e\ge |F|^2/\operatorname{Im}F$, hence the disk bound. Locally complexify $R$ with $|\operatorname{Im}R|<\pi/4$. The double exponential dominates $e^{j|\operatorname{Im}\theta|}$ on every compact angular set. This proves the claimed regularity, since $S$ is positive on the real axis.

For $0\le u\le1$, $\sum w_j f_j e^{uj}\lesssim R^2 e^{uR}$ and $\sum w_j j f_j\lesssim R^3$ by summing below $R$ and grouping $j-R>0$ into unit intervals. Since $|d^j_{22}(\theta)-1|\le j|\theta|$ on the real axis, $h=c_2/R$ works with small fixed $c_2>0$. Also $\tau=\min(1,t/R)$ gives a continued positive sum at most a constant times $x\operatorname{Im}F$. As $R\lesssim x(1+t)$, both costs are bounded by a constant times
$$
 (1+t)^2 e^{-2t} + R^2/x^2
 \lesssim (1+t)^2 e^{-2t} + |g|^2/v .
$$
On $[2^n,2^{n+1})$ the last term integrates to $O(d_n)$ by the original weight choice. The dyadic sum in TAIL yields both budgets as claimed.

## What remains open

Real analyticity along the physical cut and excellent angular convergence do not close the loophole. This construction imposes no relation between different channels away from the forward line and gives no fixed-transfer polynomial bound in complex energy. Can crossed-channel discontinuities or long-distance dynamics force the required angular control in a gapless problem? The result supplies a test for such a derivation. It makes no laboratory prediction or inference of a gravitational charge.
