# Two interval lengths recover a chiral stress profile

D165 · 28 December 2026. This test uses real states and complements the [trial metric calculation](BLIND.md). Only one chirality varies. The observable is the entropy difference for **one connected interval** at fixed laboratory time. No stress measurement is supplied.

## Physical input

Take the vacuum on the line in a unitary diffeomorphism-covariant 2D CFT with central charge $c>0$ in the varying sector. Act with a smooth orientation-preserving chiral reparametrisation $F$ equal to the identity outside a compact set. Choose the convention in which fields are evaluated at $F(x)$ and orient the varying coordinate to increase from left to right. The other sector remains in the vacuum. Assume the standard single-interval entropy formula with a common local endpoint regulator and vacuum subtraction. Put

$$
 D(a,b)=\frac{F(b)-F(a)}{\sqrt{F'(a)F'(b)}},\qquad
 s(a,b)=\frac{6}{c}(S_F-S_0)=\log\frac{D(a,b)}{b-a},\qquad
 Q=\frac{12\pi}{c}\langle T_{++}\rangle=-\frac12\{F,x\}.
$$

Here $\{F,x\}=F'''/F'-3(F''/F')^2/2$. Transforming the two-point function of replica twists of [weight $c(n-1/n)/24$](https://arxiv.org/pdf/1405.2792#page=7) gives the logarithm in the entropy limit. See [the conformal transformation, (16)–(20), (34)–(39)](https://arxiv.org/pdf/1605.00341) and [the stress and Hill conventions, (2.4)–(2.10)](https://arxiv.org/pdf/1901.04499). We take that entropy relation as an input. In the semiclassical Bañados dictionary $Q$ is one metric function. The geometries are locally AdS. The state change acts on the boundary, with measurable stress. It changes neither local curvature invariants nor the Einstein equation.

## FALSE · one fixed length suffices on a finite patch

For any finite $X\ge1$, length one can give $s(x,x+1)=0$ for **every** $0\le x\le X$, yet $Q$ differs from zero within $(0,1)$. Start on $[0,1]$ with $F(x)=x+\lambda b(x)$ for a nonzero smooth bump supported inside $(0,1)$. To continue to the next unit interval solve

$$
 \frac{dF(x+1)}{dx}=\frac{(F(x+1)-F(x))^2}{F'(x)}
$$

with the value at its left end inherited from the preceding step. This forces $D(x,x+1)=1$. At the first join both pieces agree with the identity near 1. At each subsequent join the delay equation on either side uses a smooth preceding piece, so uniqueness with the common value gives smooth gluing. On any fixed finite number of intervals, continuous dependence about the identity solution gives a smooth solution arbitrarily close to identity in $C^4$ for sufficiently small nonzero $\lambda$ (induct on the intervals with $F'$ bounded away from zero). Continue one extra interval past the required endpoints, then cut off $F(x)-x$ smoothly there. Extend by identity on the left. Positivity of $F'$ survives. If $Q=0$ on the seed, $F$ is projective there, hence identical to $x$ by agreement on an open set, a contradiction. Equivalently use the linear system below with $Q=0$.

This construction gives no fixed amplitude as $X$ increases. On the whole line a known identity tail and the length-one record allow one to advance the same equation with the observed $D^2$ in the denominator. Do not infer a global kernel.

## PROVED · two fixed lengths suffice

Rescale the unit if required. For $x$ throughout a closed interval of positive length take three functions

$$
 A=D(x,x+1),\qquad B=D(x,x+2),\qquad C=D(x+1,x+2).
$$

The length-one scan needs one extra translated copy. No variation of the lengths or independent motion of an endpoint is allowed. Primes below mean **common translation**. Define

$$
 a=-C/A,\quad b=B/A,\quad
 p=\frac12\left[\frac{A'}A-
 \frac{1-a^2-b^2-A(ab'-ba')}{Aab}\right].
$$

Then pointwise, including one-sided limits at the ends,

$$
 \boxed{Q=p'+p^2-A^{-2}.}
$$

**Proof.** Put $u=(1,F)^t/\sqrt{F'}$, $v=u(x+1)$ and $w=u(x+2)$. With the determinant as bracket, $[u,u']=1$, $u''=Q u$ by differentiation and $[u,v]=A$, $[u,w]=B$, $[v,w]=C$. Consequently $w=au+bv$ and

$$
 u'=p u+v/A,\qquad v'=-u/A+qv,\qquad p+q=A'/A.
$$

The identity $[w,w']=1$ gives $1=a^2+b^2+A(ab'-ba'+ab(q-p))$, which determines $p$ as above. Compare coefficients of $u$ in $u''$. Positivity of each chord ensures no denominator vanishes. At the vacuum $A=C=1,B=2,p=-1,Q=0$. This proof uses no bulk equation. It is related to the three-vector arguments for [self-Bäcklund curves, §3](https://arxiv.org/abs/2010.02719) and [continuous friezes, §3](https://arxiv.org/abs/1312.3021). The usual formula $D_{bb}/D=Q(b)$ moves just one endpoint, so cannot be applied directly to fixed lengths.

At least one doubled interval detects the preceding counterexample if the unit scan covers starts $[0,2]$ and the doubled scan covers $[0,1]$. This is minimal in distinct lengths for that design. If both reparametrisations are allowed, both chiral stresses are unknown and the central charges agree, the equal-time entropy is a sum and swapping the two oriented spatial profiles leaves it unchanged. One extra length does not remove that ambiguity. If the time or boost may change, the set of chiral intervals changes too.

## PROVED · optimal finite cost, even against other lengths

Use target $Q|_{[0,1]}$ in uniform norm. Restrict to the above smooth compact departures with $1/2\le F'\le2$ and $|F^{(j)}|\le1$ for $j=2,3,4$. Each query of $s$ has arbitrary absolute error at most $\delta$. Over deterministic adaptive strategies with $N\ge1$ queries the minimax error satisfies

$$
 e_N\asymp \min\{1,\max(N^{-1},\delta^{1/3})\}.
$$

The upper bound uses only the three translated records. The lower bound even permits arbitrary endpoint pairs $a<b$.

**Upper.** For lengths 1 and 2 the chords are in $[1/4,8]$ and their first three derivatives are uniformly bounded. For $\delta\le1$, exponentiating costs $O(\delta)$ absolute chord error. Choose a uniform mesh with step comparable to $h=\max(1/N,\delta^{1/3})$ and with three replies per node within budget (for example $\lfloor1/(6h)\rfloor$ equal cells when $h\le1/12$). Use a quadratic through three neighbouring nodes, one-sided where needed. Taylor's formula gives error at most $C_0(h^{3-j}+\delta h^{-j})$ for derivative $j=0,1,2$ throughout the cells. For small enough $h$ the recovered values stay separated from zero and the rational inverse is Lipschitz on the resulting bounded jets. This gives $O(h)$ uniformly with $O(1/h)$ operations for a piecewise representation. Return zero for larger $h$, using the uniform bound on $Q$. Fixed-cost elementary functions and exact arithmetic do not price state preparation or entropy estimation.

**Lower.** Compare identity with $F=x+\kappa h^4 b((x-x_0)/h)$ for a fixed interior bump in the unit interval, rescaled into a subinterval of $[0,1]$, $0<h\le1$. Take a sufficiently small fixed $\kappa>0$. The derivative bounds hold and $\|Q\|_\infty\ge c_0 h$ by evaluation where $b'''\ne0$ (the squared second derivative term is $O(\kappa^2 h^4)$). The secant slope and both endpoint derivatives differ from one by $O(h^3)$ for **every** interval, however short. Thus all $s$ are $O(h^3)$. For $h$ a small constant times $\min(1,\delta^{1/3})$ when $\delta>0$, errors can return zero throughout. Independently, on the zero transcript at most $2N$ endpoints lie in $[0,1]$. A gap of length at least $1/(2N+1)$ fits the bump without touching any endpoint, giving exact zero replies even to intervals enclosing it. Each pair forces error at least half its separation, also under adaptation.

[A second derivation](BLIND-CFT.md) gives an all-vertex formula and a sharp coverage test. With all intervals inside a patch of width $W$ and only lengths $L,2L$, the entire patch is recoverable exactly when $W\ge 3L$. The adaptive lower bounds on the recoverable set even permit arbitrary intervals.

## What remains open

Can a finite collection of tilted scans stably separate both arbitrary chiral sectors? How much of this design survives without the vacuum-orbit restriction or a known entropy bias? No result here supplies the number of copies needed to evaluate an entropy.
