# How many stable marginal surfaces can hide behind one horizon?

**D60 · Working proofs in classical general relativity · 27 December 2026**

A numerical search can find many nested spheres on which the outgoing flash of light is momentarily neither spreading nor contracting. If the mass outside is fixed, how large can their areas add up to? There is no finite limit on one slice, even with a regular centre and non-increasing density. Two ways of refining the question do give sharp limits. Weight each area by how strongly the surface responds to an outward shift, or integrate over the proper time of collapsing dust.

These are bounds on geometric surfaces. They do not assign an independent entropy to each one. No specialist has checked this work.

## 1. The stability measurement

Use $G=c=1$, four spacetime dimensions and zero cosmological constant. Take a smooth spherical spacelike slice with one regular centre and areal radius $r$ increasing strictly outwards with positive radial derivative. Write $n$ for the future unit normal and $e$ for the unit outward radial vector in the slice. Set $U=n(r)$, $\Gamma=e(r)>0$ and $F=2m=r(1+U^2-\Gamma^2)$, twice the Misner–Sharp mass. At a round future marginally outer trapped surface (MOTS),

$$
\theta_\pm=2(U\pm\Gamma)/r,\qquad \theta_+=0,\qquad \theta_-<0,\qquad F=r.
$$

Take $F'=h(r)r^2$ with prime denoting a slice derivative in areal radius. With zero radial matter current the spherical Einstein constraint gives $h=8\pi\rho$ (see the energy gradient in [Hayward, eqs. 2.1–2.7](https://arxiv.org/pdf/gr-qc/9710089)). Otherwise our single-slice inequalities require hypotheses on $h$ itself. A root $F=r$ must have the collapsing sign $U=-\Gamma$ to count.

The MOTS stability operator is the variation of $\theta_+$ under deformation along $\psi e$. For constant speed one, it differentiates $\theta_+$ in proper radial distance. The result is constant by symmetry, so the positive constant eigenfunction supplies its principal eigenvalue. Differentiate $(\Gamma-U)(\Gamma+U)=1-F/r$ at the root to get

$$
\lambda_0=e(\theta_+)=\frac{1-F'(r)}{r^2},\qquad
s=r^2\lambda_0=1-h(r)r^2 .
$$

Strict stability means $s>0$. This is a local outward variation on a slice. It says nothing about the absence of another root farther out or about long-term dynamical stability. For the smooth spherical data on a ball or $\mathbb R^3$ here, [Booth, Cox and Margalef-Bentabol, Theorem 3.1](https://arxiv.org/pdf/2311.02063#page=7) also rules out stable non-spherical MOTSs. We only need round ones.

## 2. A sharp spacing and area bound

**Proposition A.** Suppose $h\ge0$ is non-increasing out to a marginal sphere at $B$. Let $a<b\le B$ be any two marginal radii with the smaller one strictly stable. Then $0<s_a<1$ and

$$
\frac b a\ \ge\ q(s_a),\qquad
q(s)=\frac{\sqrt{12/(1-s)-3}-1}{2}.
$$

Indeed $b-a=F(b)-F(a)\le h(a)(b^3-a^3)/3$. This excludes $h(a)=0$ and gives the inequality. Equality forces $h$ constant between the roots, whence $h(b)b^2>1$ and the outer one is unstable. In particular the inequality is strict between stable roots.

Let $A_i=4\pi r_i^2$, $A_B=4\pi B^2$. For every finite ordered selection of strictly stable inner radii, append $B$ and telescope the spacing inequality. For **any** nonnegative weight $w$,

$$
\sum_{r_i<B} A_i w(s_i)\ \le\ C_w (A_B-A_1),
\qquad C_w=\sup_{0<s<1}\frac{w(s)}{q(s)^2-1}.
$$

Here $A_1$ is the smallest selected area. Taking suprema over finite selections covers accumulation points without assuming a next root exists. With a regular centre and finite $h(0)$ each strictly stable sphere has $r_i^2>3/h(0)$ by integrating from the centre (equality gives an unstable constant-density edge). Thus $A_1$ can be replaced by $12\pi/h(0)$ for nonempty selections. Without a prescribed central density the best uniform coefficient relative to $A_B$ alone is $C_w$, including the possibility $+\infty$.

* For $w(s)=s$, $q^2-1=s(q+1)(q^2+q+1)/(q+2)>2s$ and the ratio tends to equality as $q\downarrow1$. Thus **the sum of the inner areas weighted by dimensionless stability is at most half the outer area**. The coefficient is sharp. For $w=s^p$ with $p\ge0$, a finite uniform bound exists exactly when $p\ge1$.
* For $s_i\ge s_0>0$ the inner area sum is at most $A_B/(q(s_0)^2-1)$. If also $r_i\ge a_0$, their number is at most $\log(B/a_0)/\log q(s_0)$. For example $s_0=1/2$ gives $q=(\sqrt{21}-1)/2$. At most one such inner sphere can lie in the outer half of the radius.
* Without monotonicity, a controlled correction still works. For $h$ of bounded variation use $h(u)\le h(a)+V^+_{[a,b]}(h)$ on each interval, where $V^+$ sums only increases. For smooth $h$ this gives
  $\sum_i s_i r_i^2\le (B^2-r_1^2)/2+\int_{r_1}^B r^4(h')_+\,dr$.
  Indeed $s_a\le1-3a^2/(a^2+ab+b^2)+a^2V^+_{[a,b]}(h)$ and the contribution of the first two terms times $a^2$ is at most $(b^2-a^2)/2$. This last estimate makes no sharpness claim about the correction.

### Realising the spacings

Choose any finite sequence of target radii ending at $B$ and positive stabilities less than one with every ratio strictly above the indicated $q$. Give the endpoints values $h(a)=(1-s_a)/a^2$ and similarly at $b$. Then

$$
h(a)>\frac3{a^2+ab+b^2}>h(b).
$$

Place a smooth non-increasing step from the left value to the right, constant on small neighbourhoods of both endpoints. As its centre slides across the interval, the weighted integral $\int h r^2\,dr$ ranges across $b-a$ for sufficiently narrow width. Choose the centre giving equality. Repeat from zero with central height $>3/r_1^2$, using integral $r_1$. Join to a smooth non-increasing cutoff beyond $B$ so short that $h r^2<1$ all the way to vacuum. Then $F(0)=0$, every prescribed sphere has the right mass and derivative, and there is no larger root. Narrow transitions give only one intervening unstable root per interval. In the sharp step limit $r-F$ is negative at the step since it increases from there to zero at $b$. On the left constant portion it is strictly concave for $r>0$, starts at zero with positive slope, and crosses just once before the step. Sufficiently narrow smooth steps preserve those signs.

These profiles give genuine collapsing data. Use marginally bound Lemaître–Tolman–Bondi (LTB) dust with shell label $x$ and $R(0,x)=x$. In the matter region

$$
ds^2=-dt^2+R_x^2dx^2+R^2 d\Omega^2,\quad
R^{3/2}=x^{3/2}-\tfrac32\sqrt{F(x)}\,t,\quad
8\pi\rho=\frac{F_x}{R^2R_x}.
$$

Here $t$ is synchronous dust proper time. The initial $U=-\sqrt{F/x}$ and $\Gamma=1$. The focusing time $t_s=2x^{3/2}/(3\sqrt F)$ is non-decreasing since $xF_x\le3F$ by density monotonicity. Writing $R^3=9F(t_s-t)^2/4$ shows $R_x>0$ at every positive radius before focusing, including when continued into constant-$F$ vacuum using the original formula. Thus no shell crossing spoils the slice. The centre is regular and homogeneous near zero. The vacuum is Schwarzschild in freely falling coordinates. We use its mass parameter, avoiding an ADM surface integral on this slowly decaying slicing. Density monotonicity was needed on the tested slice only.

Choose $N$ inner radii of constant stability $s$ in geometric progression with ratio $q(s)+\epsilon$ up to $B$, and fix the outer stability independently in $(0,1)$. Let $N$ increase and then let $\epsilon$ decrease to zero. The weighted geometric sum divided by $A_B$ tends to $w(s)/(q(s)^2-1)$. Optimising over $s$ proves sharpness. A common exterior beyond $B$ can be used by keeping the outer step to vacuum fixed. In this argument a dust layer can extend past $B$. Section 3 places all the matter strictly inside the common outer sphere.

## 3. A fixed exterior with arbitrarily many stable inner spheres

Here is an explicit smooth family with one regular centre, a common vacuum collar, fixed mass, fixed volume on the chosen slice and uniformly controlled derivatives of every fixed order. Lengths are in units of a fixed scale. A smooth step on $(a,b)$ has positive derivative throughout that interval and rises from zero to one there and is constant outside. All averages below use smooth probability densities positive on the open interval and vanishing to all orders at both ends.

Build a reference density $h_0$ as follows.

1. For $r\le1$ average over $a\in(1/2,1)$ the profile $3/a^2$ up to $a$, then $1/r^2$ above $a$. The integrated mass function for each profile equals $r^3/a^2$ up to $a$ and $r$ above. Thus $F_0<r$ for $0<r<1$ and $F_0(1)=1$.
2. Take $h_0=1/r^2$ from 1 to 2, so $F_0=r$ there.
3. Above 2 average over $a\in(2,2.1)$ the profile $1/r^2$ up to $a$ then $1/a^2$. Multiply by a smooth cutoff decreasing from one at 3 to zero at 3.2. For $2<r\le3$, $F_0>r$, and $F_0(3)\ge 2.1+(27-2.1^3)/(3\cdot 2.1^2)>3.2$. Thus $B=F_0(3.2)>3.2$ is the vacuum marginal radius.

These integrals give a smooth non-increasing density with $h'_0<0$ on an open neighbourhood of $[1,2]$. Let $\chi$ be a nonnegative smooth cutoff equal to one on that interval and supported in this neighbourhood away from zero. For a step $S$ on $(1,2)$ and integer $N\ge1$ put

$$
F_N=F_0-\delta e^{-N^2}\chi(r)\cos((2N+1)\pi S(r)).
$$

Choose the support of $\chi$ close enough to $[1,2]$ that $h_0>0$ and $h'_0$ is bounded strictly below zero throughout it. The changes in $h=F'/r^2$ and its first derivative there are uniformly $O(\delta)$, since a fixed number of derivatives costs at most a fixed power of $N$. A common sufficiently small $\delta>0$ keeps $h_N$ nonnegative and non-increasing, with smooth convergence at all orders. The perturbation has the same sign as $F_0-r$ on either side of the interval wherever it is nonzero. There are exactly $2N+1$ inner round roots where $S=(j+1/2)/(2N+1)$, $0\le j\le2N$. Odd $j$ gives $F'_N<1$ and hence exactly $N$ strictly stable inner spheres. Each has area above $4\pi$. Their summed area divided by $4\pi B^2$ exceeds $N/B^2$.

All profiles share the same exterior, including the outer part of the dust and the entire vacuum, from the chosen slice onwards. The surface of the dust is already inside $B$. In the collapsing vacuum chart the outgoing null speed is $1-\sqrt{B/r}$, so the vacuum sphere $B$ is the future black-hole boundary there. The interior volume on this flat slice is $4\pi B^3/3$ for every $N$. No large hidden volume or extra asymptotic end is required. An earlier common time with every round sphere untrapped exists since $t_s(x)-2F(x)/3\ge-2B/3$. We do not identify the past histories of event horizons through the matter.

**Cost.** At the roots $s_i\le \delta e^{-N^2}(2N+1)\pi\|S'\|_\infty$. Arbitrarily many individually stable spheres can approach a degenerate limit. Stability need not be uniform. The limit itself is a marginal interval and its members are not strictly stable.

### Even infinitely many on one slice

Set $z=r-3/2$ and instead use $F=F_0+\delta\chi e^{-1/z^2}\sin(1/z)$, extending the perturbation by zero at $z=0$. Again small $\delta>0$ suffices, since the function is smooth and its first two derivatives are bounded. The sign outside $[1,2]$ agrees with $F_0-r$ wherever the cutoff is positive. Inner roots are $z=0$ and $z=\pm1/(k\pi)$, $k=1,2,\dots$. At nonzero roots

$$
s=\delta(-1)^k(k\pi)^2e^{-(k\pi)^2}.
$$

Even $k$ gives strict stability. These spheres accumulate at one degenerate sphere, with no open interval of marginality. Their ordinary area sum diverges on this one slice and their stability-weighted sum converges. The construction requires structure on arbitrarily short length scales. It says nothing about physically resolvable microstates. All roots except the accumulation point are simple, even though in floating point their slopes will soon be indistinguishable from zero.

## 4. A sharp proper-time bound without monotone density

**Proposition B.** Take marginally bound collapsing dust before the first shell focuses, with $F_x\ge0$, $t_s'\ge0$ and no shell crossing. Take a finite cloud of total $F=B=2M$ matched to collapsing Schwarzschild vacuum. Let $I$ be any interval in this regular evolution. On each regular slice count strictly stable round spheres other than the outermost round marginal sphere, whether the latter lies in dust or vacuum. Write $\mathcal I(t)$ for these inner spheres. For any bounded nonnegative non-decreasing weight $w$,

$$
\int_I\sum_{i\in\mathcal I(t)}w(r_i(t))\,dt
\ \le\ \frac23\int_0^{B}w(u)\,du.
$$

In particular, with $A_B=4\pi B^2$ the final Schwarzschild area,

$$
\int_I N_{\rm inner}(t)\,dt\le\frac{4M}3,\qquad
\int_I\sum_{i\in\mathcal I(t)}\frac{A_i(t)}{A_B}\,dt\le\frac{4M}{9}.
$$

Time is measured by synchronised comoving dust clocks, continued in the freely falling vacuum chart. It is neither a distant observer's time nor the sum of proper times along the marginal tubes, which need not be timelike. No monotone density is required for these bounds.

**Proof.** The curve of marginality in shell labels is $t=H(x)=t_s(x)-2F(x)/3$, since $R=F$ there. Its derivative satisfies $H'=R_x-F_x$ on the curve because $R_t=-1$ there. Thus strict stability corresponds to an upward crossing of the time level by $H$, since $s=1-F_x/R_x$. In vacuum the crossing is upward. At a regular value, pair each inner upward crossing with the next downward crossing. The latter has at least as large a radius, and distinct pairs use distinct downward crossings. Critical values have measure zero by Sard's theorem for a smooth curve (omit also any isolated interface times for piecewise smooth matching). On regular pre-focusing slices the roots stay away from the centre, and in the exterior there is at most one. Integrating the downward crossings by the one-dimensional change of variables with multiplicities gives

$$
\int_I \sum_{\rm down} w(F(x))\,dt
=\int_{H\in I} w(F(x))(-H')_+\,dx
\le\frac23\int w(F(x))F_x\,dx.
$$

The final integral with the factor $2/3$ is the claimed bound. This also covers arbitrarily many turning points by summing over the open intervals where $H'<0$. Restricting to radii $\ge aB$ costs at most $(1-a)4M/3$ in integrated count. Thus seeing $N$ such inner spheres throughout a common duration $T$ requires $NT\le(1-a)4M/3$, even if their identities change.

**Sharpness over this class.** Use $u=F$ as the dust coordinate. Fix a small $\epsilon>0$, exclude a central core $0\le u\le\epsilon$ and an outer interval $B-\epsilon\le u\le B$, and divide the rest into equal cells of width $d\ll\epsilon$. On each cell take $H$ from zero up to $L=2(1-\eta)d/3$ in width $\eta d$, then linearly down to zero on the rest, $0<\eta<1$. Extend left with slope $-2/3$, right with the same slope. The function $t_s=H+2u/3$ is non-decreasing, constant near the centre with value $2\epsilon/3>L$, and constant near the outer edge. These define dust via $R^3=9u(t_s-t)^2/4$ with a regular homogeneous centre. There is no shell crossing on $0<t<L$ since $R_u>0$ for $u>0$. The edge has already crossed $B$ by time zero. A finite density jump to vacuum is allowed at this free dust boundary, with continuous mass, the same free-fall velocity and no surface layer (the timelike boundary has induced metric $-dt^2+R^2d\Omega^2$, zero normal acceleration and unit normal derivative of $R$ on both sides).

Round off the graph corners by convolution in $u$ with an even smooth positive mollifier of radius $o(\eta d)$, extending the end slopes first. This preserves $H'\ge-2/3$ and leaves a linear neighbourhood of the centre and edge. Every cell contributes a stable inner crossing for all but $o(d)$ of the levels in $(0,L)$, since the untouched rising segment covers that much. The weighted contribution is bounded below by $(L-o(d))$ times the sum of the left endpoint weights. First take $d\to0$ with $\eta,\epsilon$ fixed, then $\eta,\epsilon\downarrow0$. Monotone weights are Riemann integrable, yielding the stated supremum. The example for sharp time bounds need not have non-increasing density. It differs from the smooth example of Section 3.

### Nonzero shell energy

For general collapsing LTB dust set $\Gamma(x)=\sqrt{1+2E(x)}>0$ and $R_t^2=F/R+2E$. Require a single falling branch through each crossing, $R_x>0$, $F_x\ge0$, regular slices and a single exterior vacuum root at most. Use the standard LTB radial line element $R_x\,dx/\Gamma$ and the same synchronous proper time. At $R=F$ one has $R_t=-\Gamma$ and $H'=(R_x-F_x)/\Gamma$. Thus the same pairing gives, without requiring ordered focusing times,

$$
\int_I \sum_{i\in\mathcal I(t)}w(r_i(t))\,dt
\le\int w(F)\frac{F_x}{\Gamma}\,dx=2\int w(F)\,dm_{\rm rest}.
$$

The last equality follows by integrating the density with the proper volume element. If also $t_s'\ge0$, integrate the collapse equation from $R=F$ to zero to get $H=t_s-FW(E)$ with $W(E)=\int_0^1\sqrt{y/(1+2Ey)}\,dy$ (compare [Miyamoto, Jhingan and Harada, §2.1](https://doi.org/10.1093/ptep/ptt027)). Then $(-H')_+\le W(E)F_x+F|W'(E)|(-E_x)_+$. Use the smaller of this bound and $F_x/\Gamma$ pointwise. In particular $t_s'\ge0$, $E\ge0$ and $E_x\ge0$ retain Proposition B since $W(E)\le2/3$. The parabolic examples show that the constant cannot be improved uniformly in this larger class.

## What remains open

For nonzero shell energy, can the ratio to the rest-mass bound approach one? Every individual contributing downward crossing gives strict inequality since $R_x>0$. A nonspherical version of the spacing test would need a replacement for the ordered mass coordinate. No direct observable at infinity is claimed.

