# How often can the simulation work?

The worst setting might be rare. A clock tester who samples at random needs a bound on the fraction of settings that pass. This extends [the fixed-bath scan](SCAN.md) and uses its notation. Fix $0<a<1$, $0<X<M$ and $0<w<1$. Let $E$ consist of settings $x\in[X,M]$ with spectral mass at least $w$ in $[a x-\epsilon,a x+\epsilon]$. The mass is measurable by continuous approximation of the closed interval indicator and norm resolvent continuity under the bounded perturbation. Lengths below are Lebesgue lengths. Constants can depend on all four fixed parameters.

**Result.** Over the same class of stable devices, the supremum of $|E|$ is of order $\epsilon^{1/3}$ for $w\le a$ and of order $\epsilon$ for $w>a$. The lower bounds need at most two coupled hidden modes. Optimisation may depend on resolution. The change at equality is about spectral **weight**, not frequency error.

## Upper bounds

If $w>a$, take two successful targets at distance $r>2\epsilon$. The overlap identity in [SCAN](SCAN.md) bounds $\langle v_i,v_j\rangle$ from below by $r/[a(r+2\epsilon)]$. Its modulus is at most $1/w$. Thus $r\le2a\epsilon/(w-a)$ and the successful diameter is $O(\epsilon)$.

Otherwise select a maximal subset of successful targets $y_i=a x_i$ separated by at least $12\epsilon$. Finitely many suffice by packing, and intervals of radius $12\epsilon$ about these $n$ targets cover $aE$. The result is immediate for $n<2$. Keep the original scan endpoints X and M even if they are absent from the sample. Apply the energy form argument of [SCAN](SCAN.md) at these points. Although irregularly spaced, for every $s_i$ in the nominated bands the matrix with off-diagonal $1/(s_i-s_j)$ and zero diagonal has norm $O(1/\epsilon)$. Round each $y_i$ to a nearest multiple of $2\epsilon$. The rounded matrix is a compression of the integer-grid matrix of norm at most $\pi/(2\epsilon)$. In increasing order both rounded and sampled gaps exceed or equal $10\epsilon|i-j|$. Their difference is at most $4\epsilon$, so the error norm is at most $\sum_{k\ne0}1/(25\epsilon k^2)$ by row sums of absolute values. Thus the off-diagonal error in the energy matrix is $O(1)$. The diagonal error is at most $\epsilon/w$ and the first-column correction costs $O(n\epsilon)=O(1)$. This gives $\tau=O(1)$.

But
$$
 (\sum y_i)(\sum1/y_i)-n^2
 =\sum_{i<j}\frac{(y_i-y_j)^2}{y_i y_j}
 \ \ge\ \frac{144\epsilon^2}{b^2}\frac{n^2(n^2-1)}{12}.
$$
Since $\tau(\tau+T)$ is $d^2$ times this expression and $T\le 2nd$, it follows that $n=O(\epsilon^{-2/3})$. The cover gives the desired upper bound. No smoothness of the bath spectrum was used.

## Two poles are enough

Choose an interior $x_0$ close enough to $X$ that $4d y_0/5<X$, with $y_0=a x_0$. Use hidden energies $b_1=y_0/2$ and $b_2=5y_0/2$. With $r_j=b_j-y_0$ choose squared couplings $g_j^2=d p_j r_j^2$ where $(p_1,p_2)=(1/4,3/4)$. For $f(t)=\sum g_j^2/(b_j-t)$ direct substitution gives
$$
 f(0)=4d y_0/5,\qquad f(y_0)=d y_0,\qquad f'(y_0)=d,\qquad f''(y_0)=0.
$$
Thus the full device is strictly positive by the Schur test. The moving eigenvalue solves $x=t+f(t)$ and has weight $1/(1+f'(t))$ by normalising its eigenvector. For $|t-y_0|\le l$ the mismatch $|t-a x|$ is $O(l^3)$, with weight tending uniformly to $a$. The image in settings has length at least $2l$. Taking $l$ a sufficiently small constant times $\epsilon^{1/3}$ proves the lower bound for $w<a$.

For $w=a$ perturb the two squared couplings so as to keep $f(y_0)$ fixed but decrease $f'(y_0)$ by $K l^2$. The map to those two values is invertible since $r_j$ are distinct and nonzero. For any fixed $K$ the changes are $O(l^2)$ and strict positivity survives. The new second derivative at the centre is $O(l^2)$ and the third derivative converges uniformly on the shrinking interval to its original value at the centre. Choose $K$ larger than half the absolute value of that derivative plus one. Taylor expansion then gives $f'(t)\le d$ throughout, retaining the $O(l^3)$ mismatch and attaining weight at least $a$. The device stays fixed as $x$ varies.

For $w>a$ use the two-eigenvalue design at $x_0$, with upper eigenvalue high enough that the designated weight exceeds $w$. Move $x_0$ close enough to $X$ that $x_0-X<y_0$, so stability at $X$ holds. Keep the hidden block and coupling fixed. The designated weight stays above $w$ on a neighbourhood by continuity. The eigenvalue moves by at most $|x-x_0|$ by the variational principle, proving the lower bound on a setting interval of length proportional to $\epsilon$.

**Limit.** At weight one the mean x precludes success for any half-width below (1−a)X. The bound addresses the fraction of uniformly drawn calibrated settings. It imposes no distribution on clocks in nature.
