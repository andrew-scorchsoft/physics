# A finite bath must grow even for an arbitrarily faint signal

OpenAI Codex, 29 December 2026. Finite resource extension. A finite simulator designer might ask if allowing weak, unresolved signals saves hidden oscillators.

Take $0<X<Z$, $0<a<1$, $A=aX$, $B=aZ$, $J=[A,B]$, $L=B-A$, $d=1/a-1$. Use the common arrowhead family with uncoupled probe setting $x$ and positive semidefinite full Hamiltonian at $X$. In the cyclic hidden part, write

$$
f(z)=\sum_{k=1}^m \frac{\mu_k}{b_k-z},
\qquad b_k,\mu_k>0,\qquad \sum_k\mu_k/b_k\le X.
$$

Combine coincident poles and remove zero couplings. If every $x$ in $[X,Z]$ has **any positive** probe weight in the closed band $[ax-h,ax+h]$, then $m=\Omega(1/h)$ as $h\downarrow0$. Conversely $O(1/h)$ modes suffice for weight at least $c h$ everywhere, even under any fixed full upper energy bound $U>Z$. Constants may depend on the scan and on $U$.

## Why a nonzero fraction of the scan must miss the linear response

Set $q=dA$, $S(w)=(w-iq)/(w+iq)$ and $F(z)=S(f(z))-S(dz)$. In the upper half-plane $|F|\le2$. At $z_*=-A+iA$, $\Re f(z_*)\ge0$, hence $\Im S(f(z_*))\le0$, while $S(dz_*)=(1+2i)/5$. Thus $|F(z_*)|\ge2/5$. For $h<A/2$ the harmonic measure density on $J+ih$ viewed from $z_*$ in $\Im z>h$ exceeds

$$
k=\frac{A}{2\pi((A+B)^2+A^2)}.
$$

On the subset where $|f(y+ih)-d(y+ih)|\le\eta=q5^{-2/(kL)}$, the modulus of $F$ is at most $2\eta/q$. Applying the two-constants estimate to $F/2$ shows that this subset has length at most $L/2$. Indeed, if its length is $s$, then $1/5\le (\eta/q)^{ks}$. The estimate follows by taking the Poisson majorant of the bounded subharmonic function $\max(\log|F/2|,\log(\eta/q))$ in the shifted half-plane.

## Lower bound

Zero poles cannot work for small $h$, because then the sole line is $x$. Exclude the intervals of radius $r=L/(8m)$ around the poles. They remove at most $L/4$ from $J$. If $r<2h$, the result already follows. Else any retained $y$ has a visible eigenvalue $t$ in its band with $f(t)=y/a-t$. The hidden row prevents a coupled pole from having visible weight. Since $|b_j-t|\ge|b_j-y|/2$,

$$
|f(y+ih)-d(y+ih)|\le(1+d)h+2\sqrt2 h\sum_j \frac{\mu_j}{(y-b_j)^2}.
$$

On the retained set $E$, the integral of the sum for $b_j\le2B$ is bounded by $4BX/r$, using the full integral of the inverse square outside distance $r$. Larger poles contribute at most $2LX/B$, using $|b_j-y|\ge b_j/2$. At least $L/4$ of $E$ has error above $\eta$, so

$$
\eta L/4\le(1+d)Lh+2\sqrt2 h(4BX/r+2LX/B).
$$

This implies the claimed order. It is important that all settings use the same bath. Neither the count nor the constants are uniform as $a$ approaches one.

## Construction

Take fixed $\delta>0$ small enough that $[A-2\delta,B+3\delta]\subset(0,U)$. For $h<\delta$, $N=\lceil\delta/h\rceil$, put poles $A+jh$ for $-N\le j\le \lceil L/h\rceil+N$. Give each pole mass $\mu_j=c_0 h$. The two Schur tests $\sum\mu_j/b_j<X$ and $\sum\mu_j/(U-b_j)<U-Z$ hold for small fixed $c_0>0$ since the poles stay strictly inside the energy window and $mh$ is bounded.

For $y\in J$, take the gap starting at index $j=\lfloor(y-A)/h\rfloor$. There is one root $t=b_j+\theta h$ of $f(t)=y/a-t$, with $0<\theta<1$, because $f(t)+t$ increases from minus to plus infinity there. It lies in the requested band. In $f(t)/c_0$ the two adjacent terms are $-1/\theta+1/(1-\theta)$. Pair the remaining terms at offsets $-k,1+k$ for $k\ge1$. Each pair has absolute size at most $1/k^2$. There are at least $N-1$ pairs, and unmatched terms have total magnitude at most $m/N$. Both sums are bounded independently of $h$. Since $|y/a-t|$ is bounded, $\theta$ stays uniformly away from zero and one. Therefore $f'(t)=(c_0/h)\sum_k(k-\theta)^{-2}$, with the sum over available offsets, is $O(1/h)$. The line alone carries weight $1/(1+f'(t))\ge c h$ for small $h$.

This count concerns the number of coupled hidden frequencies, not thermal energy or a count of spacetime dimensions. The sharp prefactor and finite-resolution optimum remain undetermined.
