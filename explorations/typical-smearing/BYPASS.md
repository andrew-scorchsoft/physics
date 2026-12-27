# A path that skips a central point

D51 · 27 December 2026 · Error in the four-point switch

Use [the geometry and notation](GEOMETRY.md) of the switch $P,w,p,q,v,Q$. We prove its estimate following (3). Use smearing units throughout this calculation. The candidate rank and the four empty-link requirements are essential to the coefficient identity, but we will remove their indicators in upper bounds on bad tuples.

## 1. Point inputs and the integration law

Put $S_*=A L l^2+L$. Write $D=q-p$, uniform in the cylinder

$$
 S_*-L\le D^0\le S_*,\qquad |\mathbf D|\le L.
$$

All bounds below also apply with a bounded weight on this cylinder. It has volume comparable to $L^4$. By the coordinate calculation in [GEOMETRY §3](GEOMETRY.md), the quadruple measure divided by $D_r$ is bounded by a fixed constant times the product of this uniform law, the law of a uniform $p$ in its physical box, and the bounded squares and angular integration measures. In particular the two directions of $p-w$ and $v-q$ can be held fixed while integrating in $D$. Their energies depend on the other parameters but are uniformly comparable to $T$.

For two prescribed endpoints let $F_B(y)$ denote the raw truncated point response at displacement $y$ in an ordinary retained process. Use zero outside the future cone. Define

$$
 M(y)=\epsilon^{-1}e^{-\lambda y^0/L}\mathbb E|F_B(y)|
 \,\mathbf1_{0<y^0\le S_*}.
$$

We use the two conclusions of [the point analysis](POINT.md),

$$
 \|M\|_2\le C L l,\qquad
 \Pr\{|F_B(D)|<\epsilon e^{\lambda D^0/L} L^{-1}l^{-4}\}=o(1). \tag{1}
$$

For the first, apply Cauchy–Schwarz in probability to the space-time second-moment bound there. The cutoff alters this norm by at most $C S_*^2\exp(C_R T-cB^4)$ by (2) of GEOMETRY. For the second, use the point limit with an extra fixed factor of two in its small-ball threshold and apply the same cutoff estimate and Markov. Fixed factors do not change that limit. In particular for every fixed shift $u$,

$$
 \mathbb E_D M(D-u)\le C L^{-2}\|M\|_2\le C L^{-1} l .\tag{2}
$$

An angular or position restriction within the bounded product density can be dropped before applying this inequality.

## 2. Mixed differences on the void event

Insert the candidate quadruple by Mecke and keep the endpoint inserts $P,Q$. All other retained points form an ordinary process of density $1/\epsilon$. On the empty-link event we can split $\Delta_p\Delta_q F_B(w,v)$ by visits and jumps. Take the background with all four candidates removed, and then insert $w,v$ as endpoints. Each skipped mark is absent from the background count used in its difference. Write $u_0=U_\epsilon(0)$.

* Visiting both central marks contributes $u_0^2 F_B(p,q)$, where the two arguments indicate the prescribed endpoints.
* If only $p$ is skipped, there is a first ordinary vertex $s$ in $I(p,q)$ reached by the jumping edge from $w$, giving a term $\Delta U(w,s) F_B(s,q)u_0$ for each such $s$. The notation $\Delta U(w,s)$ denotes the first forward count difference at the background count on that edge, with the same geometric cutoff. Reverse the construction when only $q$ is skipped.
* Skipping both using two distinct edges gives terms $\Delta U(w,s)F_B(s,t)\Delta U(t,v)$ for ordinary $s,t$ in $I(p,q)$, $s\prec t$, and also the shared-vertex terms $\Delta U(w,s)\Delta U(s,v)$.

In fact a contributing chain must account for $p,q$. The outer voids allow no extra vertex in $I(w,p)$ or $I(q,v)$. An edge from $w$ directly to $q$ or from $p$ directly to $v$ has squared duration at least $c T S_*$, by $D^0\asymp S_*$ and $|\mathbf D|\le L$. The edge from $w$ to $v$ has squared duration comparable to $T^2$. All three are discarded, which exhausts the remaining cases. The factors for a jumping edge use no endpoint count except for the skipped mark whose difference is being taken.

For bad-tuple bounds take the absolute values of these jump terms, retaining the signed sum within each central $F_B$. These majorants, and the leading point term, are defined without any voids. Drop the indicators of the void and ranking events for the upper bounds. The leading failure probability is then $o(1)$ by (1). In an expected jump sum apply Mecke to its one or two ordinary vertices. For fixed vertices the open edge intervals and the open interval of the central response are disjoint. The endpoint inserts outside those intervals do not affect the counts. Hence the expected absolute factors separate. These assertions concern the given quadruple before choosing any other hidden bits.

## 3. Cost of a jumping edge

For a count $k$, binomial coupling and the finite list give

$$
 |U_\epsilon(k+1)-U_\epsilon(k)|\le C\epsilon^2 e^{-c\epsilon k}.
$$

Thus the expected absolute difference for an edge of displacement $d$ is at most $C\epsilon^2\exp[-c(d^2)^2]$ by the Poisson generating function, whether or not the cutoff is imposed.

Write $a=s-p\succ0$ and $n$ for the spatial direction of $p-w$. Since the latter link has time comparable to $T$ and is future timelike,

$$
 (s-w)^2\ge c T(a^0-n\cdot\mathbf a).
$$

For example, if the dot product is negative, $a^0-n\cdot\mathbf a\le2a^0$ suffices. Thus the first jump has expected absolute cost at most $C\epsilon^2 E_n(a)$, where

$$
 E_n(a)=\mathbf1_{\{a\succ0,\ a^0\le S_*\}}
   \exp[-c T^2(a^0-n\cdot\mathbf a)^2],\qquad
 \int E_n(a)\,d^4a\le C(S_*/T)^2 . \tag{3}
$$

At fixed time $t$ and null coordinate $u=t-n\cdot\mathbf a$ the transverse disk has area at most $2\pi t u$. Integrate in $u$ then $t$. The same estimate holds for the final jump with $b=q-t$ (here $t$ is a vertex) and the spatial direction $n'$ of $v-q$. Neither envelope depends on $D$ at fixed integration angles.

## 4. Comparing with the main term

Divide by $\epsilon^3 e^{\lambda D^0/L}$, the scale before the small-ball factor in the main term. Write $\theta=(S_*/T)^2$. A single skip has normalised expected cost, averaged over the tuple coordinates, at most

$$
 C\int E_n(a)\,\mathbb E_D M(D-a)\,d^4a\le C\theta L^{-1}l .
$$

The powers are $\epsilon^2$ for the difference, $\epsilon$ for the central response and $\epsilon$ for the empty edge, with $1/\epsilon$ for the ordinary vertex. The exponential ratio is at most one. The reverse case is identical.

Two skips with distinct ordinary vertices give at most

$$
 C\int E_n(a)E_{n'}(b)\,\mathbb E_D M(D-a-b)\,d^4a\,d^4b
 \le C\theta^2 L^{-1}l .
$$

For a shared vertex there are two differences and only one Poisson integration. The cost is at most
$C\mathbb E_D(E_n*E_{n'})(D)\le C L^{-4}\theta^2$
by the cylinder density and (3).

Since $T/L$ grows as a fixed positive power of $r$, $\theta$ decays faster than any inverse power of $l$. The total error is $o(L^{-1}l^{-4})$ on this normalised expectation scale. By Markov's inequality and (1), the expected number of eligible tuples on which the mixed difference falls below the threshold after (3) of GEOMETRY is $o(D_r)$. This proves the required estimate without selecting a point response on the basis of its observed size.
