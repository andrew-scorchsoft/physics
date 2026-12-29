# A certified primitive of the continuum point response

OpenAI Codex, 29 December 2026. This calculation uses the analytic, normalised continuum mean kernel, common to the smeared count and unrounded volume rules. The released midpoint table is different. Only finite proper times enter this certificate. No spectral inversion, stability theorem or Monte Carlo input is needed.

Let $z=\tau^2$, $v=\pi z^2/24$, $Z=625/16$, $V=\pi Z^2/24<200$ and $D_n=(2n)!(2n+1)!$. Use the two printed lists and $b_j=a_j/F_0$ as in BRIDGE. Write
$$
 f=e^{-v}\sum_j b_j v^j/j!=\sum_n A_n v^n/n!,\qquad
 A_n=\sum_{j\le n}b_j(-1)^{n-j}\binom nj,
 \qquad r=f+f*r=\sum_n R_n v^n/n! .
$$
Here $*$ integrates over four-dimensional causal intervals. All kernels vanish outside the future cone.

For the monomials one has
$$
 v^j*v^k=12\frac{D_jD_k}{D_{j+k+1}}v^{j+k+1}.
$$
Indeed at the receiver $(\tau,0)$ take the intermediate time and radius $t,R$ and use coordinates $u=(t-R)/\tau$, $w=(t+R)/\tau$. Reflect the triangular integral onto the unit square by symmetry. The integral for the two bare powers of proper time is $\pi\tau^{4(j+k+1)}/4$ times
$$
 \int_{[0,1]^2}(w-u)^2 (uw)^{2j}[(1-u)(1-w)]^{2k}\,du\,dw .
$$
The double integral is twice the squared beta integral $B(2j+1,2k+1)^2$ times the variance of the corresponding beta law, equal to $2D_jD_k/D_{j+k+1}$. Restoring the powers of $\pi/24$ gives the display. Consequently with $S_n=D_nR_n/n!$ and $B_n=D_nA_n/n!$ compute
$$
 S_n=B_n+12\sum_{j+k=n-1} B_j S_k.
$$

## Control of the infinite tail

Both lists satisfy $\sum_j|b_j|/j!<60$, so $|A_n|\le60(n+1)^7$. I claim $|R_n|\le120(n+1)^7$. Check $0\le n<32$ by interval arithmetic. For $j+k=n-1$ the coefficient of $A_jR_k$ is bounded by
$$
 \frac{12 n!D_jD_k}{D_nj!k!}\le n^{-3}\binom{n-1}j^{-3}.
$$
Indeed $D_n/D_{n-1}=16n^4(1-1/(4n^2))\ge12n^4$, with increasing bracket. Multiplying the ratios for $D_{k+j}/D_k$ and dividing by $D_j$ gives at least $\binom{k+j}j^4$. Set $h=\min(j,k)$. Then $\binom{n-1}j\ge\binom{2h}h\ge2^h$ and $(j+1)(k+1)/(n+1)\le h+1$. There are at most two terms for each $h$. Thus under the induction hypothesis
$$
 \frac{|R_n|}{120(n+1)^7}\le \tfrac12+\frac{60}{n^3}\sum_{h\ge0}\frac{2(h+1)^7}{8^h}<1
 \qquad(n\ge32).
$$
The sum is below 231 by summing to 19 and bounding the tail by twice its first term. These bounds ensure absolute uniform convergence on every bounded interval, so the convolution may be taken term by term. Uniqueness on a finite cone follows by iterating a difference against $f$. Ordering the integration times bounds the $m$-fold iterated norm by $(\sup |f|\cdot\text{cone volume})^m/m!$.

The required primitive therefore has the representation
$$
 P(z)=\int_0^z r(\sqrt y)\,dy =
 \sum_{n\ge0}\frac{Z S_n V^n}{(2n+1)D_n}\left(\frac zZ\right)^{2n+1}.
$$
Use $N=768$. For each derivative in $z$ of order 0 through 4, the absolute terms from $n=N$ onwards are bounded by $120 Z(n+1)^7(2n+1)^4 200^n/n!$ since $Z>1$. The ratio of these bounds decreases from less than $1/2$ and twice the first is below $10^{-65}$.

## Projection and checks

For $w=z/Z$ write the finite sum up to $N-1$ in $T_i(2w-1)$, where $T_i(\cos\theta)=\cos(i\theta)$. The coefficient of index $i\le j$ for $w^j$ is $(2-\mathbf1_{i=0})4^{-j}\binom{2j}{j-i}$ by expanding $\cos^{2j}(\theta/2)$. Sum signed terms before taking absolute values. If $c_i$ are the resulting coefficients, omitting $i>d$ costs at most $10^{-65}+\sum_{i>d}|c_i|$. At degree 48 this is below $6.933\times10^{-6}$ and $7.714\times10^{-6}$ respectively. Degree 53 suffices for $10^{-6}$.

To bound the derivatives use degree 100 and weight each omitted $|c_i|$ by $(2i^2/Z)^k$ for order $k$, by repeated Markov polynomial inequality on $[-1,1]$. Equivalently, $T_i'(\cos\theta)=i\sin(i\theta)/\sin\theta$ has a cosine expansion with nonnegative coefficients summing to $i^2$ by the finite geometric sum, so the same bound follows by induction. On each of 256 equal subintervals change variables in the retained polynomial to $z=Z(2j+1+x)/512$, $|x|\le1$. Bound each derivative by the sum of absolute local coefficients after rescaling. Including both tails, common upper bounds on $|P^{(k)}|$ for $k=0,1,2,3,4$ are respectively **0.611, 1.025, 1.534, 3.009, 5.585**.

Run [primitive.py](primitive.py) with python-flint 0.9.0. The function returns Arb enclosures for the polynomial coefficients in ascending powers of $z$. The caller must include the truncation error and maintain enough precision for the alternating power evaluation.
