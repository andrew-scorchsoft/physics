# A finite crossing for the full signed count inverse

D72 · 27 December 2026 · Working proof

Use the [cubes](README.md) at $R=4$. Write $T=1/h$, $\epsilon=(X/T)^2$, $0<X\le T$. For every $T\ge 10^5$ there is exactly one $X_*$ at which $\operatorname{Var}S=1$. An explicit, deliberately wide interval is
$$
 10^{-10}T^{-3}<X_*<
 U(T)=\frac{4\log^2(80T)+15\log T+60}{0.015}<T. \tag{1}
$$
In particular at $T=10^5$ there is a crossing below $83\,000$. The upper endpoint grows as $\log^2 T$. This is much weaker in order than the asymptotic formula but needs no unspecified onset or error constant. The [finite exclusion](ABSOLUTE.md) for $1\le T\le 2.5$ leaves a gap in $T$. We have not determined when the first crossing appears, or proved monotonicity in $T$.

The new ingredient is a bound on a whole run of changed counts between visits. It allows a number of inserted points proportional to $X$ without requiring the errors for individual edges to be $O(1/X)$. All lengths in the construction are in smearing units. We use the [ordered difference formula](../smearing-limit/PROOF.md#2-exact-expansion-with-inserted-points) with $F_n$ its dimensionless difference kernel. It applies to both bounds below. For the lower bound, any set of timelike ordered marks gives
$$
 \operatorname{Var} S\ge \kappa^2 T^{-12}\epsilon^n\int |F_n|^2\,dz_1\cdots dz_n . \tag{2}
$$
There is no factorial on this ordered set. Here and below integrations of positions use four-volume.

## 1. A set of long paths of known measure

Take $240\le X\le T$, $N=2\lfloor X/240\rfloor$, $n=N+1$, $d=0.025$, $E=(5T-3d)/N$. Thus $E\ge 598T/X$. Place the first mark $d$ to $2d$ after the earliest time face and the last the same depth before the final time face. Use nominal centres with these depths $1.5d$ and spatial coordinates at the window centres. Divide their straight segment into $N/2$ equal pieces. At each division point, including the two ends, take the odd-index mark in a box of half-width $0.05 E$ in each coordinate, with the above time restriction at the ends. The spatial boxes at the ends lie within $T/8$ in each coordinate.

For each pair of consecutive such marks let $w$ be the difference, $s=w^2$. The time and longitudinal components of $w/E$ differ from $2$ and $1.6T/(T-3d/5)$ respectively by at most $0.1$. Each transverse component has magnitude at most $0.1$. In particular $s>0.699 E^2$. Split $w$ into two future steps, with independently chosen squared proper times $u,v$ in $[0.001,0.015]$. In the rest frame of $w$ let the first spatial direction have $e_2$ component above $0.9$, using a rotation-free boost. Its length is
$$
 p=\frac{\sqrt{(s-u-v)^2-4uv}}{2\sqrt s}.
$$
The intermediate four-volume is $p\,du\,dv\,d\Omega/(4\sqrt s)$, by differentiating $u=t^2-p^2$, $v=(\sqrt s-t)^2-p^2$. Here $p>0.49\sqrt s$, the cap area is $0.2\pi$, and each split contributes at least $0.05(0.014)^2$. In the lab the transverse boost correction in either step is at most $|w_2|$ by the formula $w_2(t+\mathbf w\cdot\mathbf p/(w^0+\sqrt s))/\sqrt s$ and $t+p\le\sqrt s$. Thus consecutive steps alternate in the sign of their second spatial component, of magnitude at least $0.26E$. Their times lie in $[0.26E,2.1E]$. For any neighbours $A,C$ the Minkowski product satisfies $A\cdot C\ge 2(0.26 E)^2$ by bounding the product of the other spatial components by Cauchy–Schwarz (or projecting to the time and second spatial axes). This also holds across a division point.

Altogether the measure is at least
$$
 d^2(0.1E)^2[b E^4]^{N/2},\qquad b=0.05(0.014)^2(0.1)^4=9.8\times10^{-10}. \tag{3}
$$
Indeed there are $N/2-1$ full internal boxes, two boxes of time width $d$, and $N/2$ splits.

## 2. Bounds for changing one interval count

Let $H=(I+r*)J_T$, $K=(I+r_{\rm rev}*)W_T$, with $J_T,W_T$ the scaled profiles. The all-visited contribution is $P=H(z_1)K(z_n)\prod r(z_{i+1}-z_i)$. The [chain decomposition](../smearing-limit/LOWER.md#4-why-the-all-visited-contribution-survives) expresses every other term using blocks of consecutive jumped marks. A block jumping $m$ marks has kernel $k^{(m)}(V)$, where $V$ is its edge volume. The Poisson series and finite differences give
$$
 |k^{(m)}(V)|\le55\,2^m\min(1,32 e^{-V/2}).
$$
Each one-step diamond has volume at most $v_0=3\,10^{-5}$. Throughout such a diamond $1<r<1.02$ on timelike displacements. Indeed $k(0)=80000/79403$, $|k'|\le110$, and all terms after $k$ in $r$ cost at most $1.02(e^{1.02v_0}-1)$ by ordered volume. This applies also to the two exterior cones cut off at time $2d$, each of volume at most $\pi(2d)^4/3<7\,10^{-6}$.

In particular $H(z_1),K(z_n)\ge\exp[-7-\log^2(80T)]$ since each spatial factor has distance product at least $15/64$, and the time factor has distance product at least $d/(2T)$. In the past of $z_1$ the maximum of $|H|$ is at most $3H(z_1)$ by the same spatial comparison with $1/4$, monotonicity of the time factor and the small cone volume. Reverse time for $K$.

For an interior leg of a jumping edge use Lebesgue measure on the incident one-step diamond, with a unit atom at the far end only if it is visited. For an exterior leg integrate against $H$ or $K$ and divide by the corresponding end value. Its absolute mass is at most $2.1\,10^{-5}$. We claim the remaining kernel has $L^2$ norm (absolute value without interior legs) at most
$$
 0.09^m . \tag{4}
$$

* If a jump spans two or more full steps, the volume suppresses even long jumps. For $j\ge2$ consecutive full steps group them in disjoint pairs. By the reverse triangle inequality their total proper time is at least $0.52E\lfloor j/2\rfloor$. Here $j\ge m-1$. Consequently $V>100m$, even for $m=1,2$, and the exponential bound including the leg norms proves (4) for this part. All $m\ge3$ are covered.
* For $m=2$ any interior atom forces two full steps. The remaining two continuous legs cost at most $220v_0=0.0066$ including the kernel, since each exterior mass is below $\sqrt{v_0}$. For $m=1$ two continuous legs cost at most $110v_0$. One exterior leg and one atom cost at most $110(2.1\,10^{-5})$.
* For a single jumped mark with one atom and one continuous interior leg, write the displacement as $A+B$ with $A$ a full step and $B$ a piece of the adjacent step $C$ starting from the common mark. Reverse the picture if needed. With $t=B^0$ and $\alpha=t/C^0$, causality of both pieces gives $|\mathbf B-\alpha\mathbf C|^2\le\alpha(1-\alpha)C^2$. Hence
$$
 A\cdot B\ge 0.064Et-0.51\sqrt{Et}.
$$
Indeed $2(0.26)^2/2.1>0.064$ and $2.1\sqrt{0.015/0.26}<0.51$. For $Et\ge625$ the edge has $V>300$. For $Et<625$ the spatial section of the diamond lies in a ball cap of height at most $C^0-|\mathbf C|\le0.058/E$ by monotonicity of the null coordinate along $C$. The cap volume is at most $\pi t(0.058/E)^2$, also when this height exceeds the diameter. The square root of its integrated volume is below $46/E^2$. Each such leg therefore costs at most $110(46/E^2+32e^{-150})<0.015$.

Adding the bounds over the disjoint choices of legs (even by triangle inequality, counting both atom orders) gives (4). Between two jumping edges the connector on a gap is the identity for a shared ordinary vertex plus the integral with kernel $r$ for distinct vertices. Its operator norm is at most $1+1.02v_0$. Between a visit and a jump the vector has norm at most $\sqrt{1+1.02^2 v_0}$, including the atom. Both are below $1.01$. This accounts for shared endpoints once, even when two jumping edges touch.
## 3. Controlling cancellations for an arbitrarily long chain

Divide by $P$. Every run of $m$ jumped marks with fixed subdivision now has absolute weight at most $(0.09\cdot1.01^2)^m$. At most $2m$ gap factors have been removed and each was at least one. The connectors and block norms multiply by Cauchy–Schwarz. Summing all $2^{m-1}$ subdivisions gives a signed weight $w_{i,m}$ for a run ending at $i$, bounded by $0.095(0.19)^{m-1}$.

Distinct runs factor exactly, since the visited mark between them fixes the endpoint on both sides. There is no integration over that mark. The weights include all lost factors of $P$, with the exterior convention only at the actual ends. Let $Z_i$ sum products of these run weights on positions $1,\ldots,i$, freezing every position to the right as visited. With $Z_{-1}=Z_0=1$,
$$
 Z_i=Z_{i-1}+\sum_{m=1}^i w_{i,m}Z_{i-m-1},\qquad Z_n=F_n/P.
$$
The first term covers a visit at $i$, and the other terms force a visit immediately before the last run if there is room. Inductively $Z_i/Z_{i-1}\ge0.8$, since the total possible loss from one in the ratio is at most $0.095/(0.8-0.19)<0.2$. This step avoids subtracting an error growing exponentially with the total number of marks.

Combining (2)–(4) therefore gives
$$
 \operatorname{Var}S\ge
 \kappa^2 T^{-12}\epsilon\,0.8^2 e^{-28-4\log^2(80T)}
 d^2(0.1 E)^2
 \left[0.8^2\epsilon\sqrt b E^2\right]^N.
$$
The quantity in brackets exceeds $7$, $N>X/120-2$, $\epsilon\ge T^{-2}$ and $\kappa>0.6$. In particular
$$
 \log\operatorname{Var} S>
 0.015X-4\log^2(80T)-15\log T-60 .
$$
At $U(T)$ the right side vanishes so the log variance is positive, and $U(T)/T$ decreases from below $0.83$ on the stated range.

## 4. A quantitative other side

Here is an elementary, very conservative way to bound the positive series near zero. For $T\ge1$, truncate all displacements at time $5T$. Use $\|r\|_2\le 10T$ from radial integration and the [enclosed rate](../../papers/gravity/gravity-21/README.md) $\lambda_*<1.26$ (the squared norm is at most $50 T^2\lambda_*^2$). Consequently $\|(I+r*)J_T\|_2\le 11T^5$ by Young's inequality and $\|J_T\|_1\le T^4$, $\|J_T\|_2\le T^2$. For any intermediate ordinary density take the joint $L^2$ norm in its output and the marks so far. Time restrictions can only decrease the bounds using absolute kernels.

Use the [ordered operations](../smearing-limit/PROOF.md#3-a-bound-for-every-intermediate-operation). An ordinary visit costs at most $10T$. For a changed edge with $m\ge1$ inserted marks at fixed displacement, integration of their ordered positions in the norm contributes $V^{m/2}/\sqrt{m!}$. The product with $|k^{(m)}|$ is bounded by $6000^m B$, $B=\mathbf1_{0<t\le5T,\ y\succ0}e^{-V(y)/4}$, by the exponential series for $e^{V/2}$. We have $\|B\|_1\le500T^2$ by the radial measure $2\pi t\,dt\,d(y^2)$, and $\|B\|_2\le 23T$.

For ordinary input, at fixed displacement translate the output and use the preceding norm in the new marks, then integrate displacements by Minkowski. This costs $6000^m\|B\|_1$ before propagating. For clarity, propagation by $r$ bounds the cost instead by $6000^m\|B\|_1\|r\|_1$, which would lose too much. Keep the **first** new mark fixed for the propagated term, as in the linked proof. With $b$ from that mark to the end of the changed edge, put $Q(b)=\mathbf1_{b\succ0}\int_{a\succ0}B(a+b)\,da$. The remaining $m-1$ marks obey the same $6000^m B$ bound. At fixed output relative to the first mark, apply Minkowski in $a,b$ to the incoming density translated by $-a$, with the first mark integrated in the norm. Then take the norm in relative output. The propagated part thus costs at most
$$
 6000^m\||r|*Q\|_2\le 6000^m(10T)\int V(y)B(y)\,dy
 \le 6000^m(10T)1000T^2.
$$
The last integral uses the same radial bound and the ratio of the two Gaussian integrals in $y^2$, equal to two. For input at a visited atom combine the visit and the change. The visit position itself integrates the incoming norm, and the direct and propagated kernels cost at most $6000^m(\|B\|_2+10T\|B\|_1)$. The final pairing costs at most $T^2$ by Cauchy–Schwarz, also sufficient for a terminal point mass since $|W_T|\le1$.

Thus $10^8 T^3$ per mark suffices. There are at most $8^n$ patterns by compositions of $n$ and labelling each part visit, change, visit with immediate change from its atom, or terminal point mass. Taking $8^n$, summing the square roots of the variance terms gives
$$
 \operatorname{sd}S\le11T\,q/(1-q),\qquad q=8\cdot10^8 XT^2<1.
$$
This is at most $0.88/(1-0.08/T)<1$ at the lower endpoint in (1). The full nonnegative series converges even at $\epsilon=1$ by finite Poisson moments. Its continuity and strict increase (at least one coefficient is positive by §3) finish the proof. This lower endpoint is only a bound on noise in absolute units.
