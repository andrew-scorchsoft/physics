# Preserving a preferred direction on one sample

D73 · 27 December 2026 · A fixed receiver response

The experiment in [AVERAGE](AVERAGE.md) gains precision by rotating the source and receiver together. What if the receiver is more sensitive in one transverse direction in the laboratory? A uniform mean can then converge to the wrong answer. Two remedies have different costs. Signed weights on the available scalar readings preserve the directional response at a factor of three in leading variance. If the field values at the receiver are available, a second linear readout can preserve it at **no leading variance cost**. The directional part alone has a later transition and loses the logarithm in the angular variance law.

We retain the Poisson law, propagation, interval counts, supports and coordinate access of [FLAT §1](FLAT.md). These results concern an anisotropic measurement. They leave changes of the wave operator or of the geometry as separate questions.

## 1. The signal and the two ways to measure it

Use $S_\phi$ for the aligned co-rotations of [MITIGATION](MITIGATION.md), with common mean $\mu_T$, continuum response $s>0$ and standard deviation $\sigma$. Write $S[J,W]$ for the signed reading, bilinear in the source and receiver. Put
$$
 Q(y,z)=4(z^2-y^2),\qquad
 Y_\phi=S[J_\phi,(1+\delta Q)W_\phi],\qquad |\delta|\le1 .
$$
The transverse coordinates are in window units. The gain is fixed in the laboratory, nonnegative on every rotated support for sufficiently small $|\delta|$. In fact the largest squared transverse radius is $5/16$, so $|\delta|\le4/5$ suffices. The linear formulas also allow signed responses. The desired direction is zero. Write $P_\phi=S[J_\phi,Q_\phi W_\phi]$ where $Q_\phi$ rotates **with** the windows. Its mean $q_T$ is constant in $\phi$. Reflection in $y$ kills the $yz$ term in the mean of the laboratory gain after changing to the rotating frame. This gives exactly
$$
 \mathbb E Y_\phi=\mu_T+\delta q_T\cos(2\phi),\qquad
 Y_\phi^{\rm cont}=s+\delta q\cos(2\phi),\qquad
 0.054<q/s<0.063.                                               \tag{1}
$$
The bound holds for every $R\ge4$ by §4. Both $\mu_T-s$ and $q_T-q$ are $O(T^{-2})$ by [the smooth mean estimate](../smearing-limit/MEAN.md). Thus a 10% coefficient $\delta=0.1$ gives a bias in the continuum angular mean of between 0.54% and 0.63% of $s$ in magnitude.

Throughout the logarithmic band of FLAT write $r=X^{1/4}$ and $a=\lambda H$. Let brackets denote either a half-turn integral with measure $d\phi/\pi$ or an equal mean on $\phi_j=\pi j/N$, $0\le j<N$, with $N\ge3$ allowed to vary. Put
$$
 V=\operatorname{Var}\langle S_\phi\rangle
 \sim\sigma^2\left(\frac1N+D_a\frac{\log(\min(N,r))}r\right),
 \qquad D_a=\frac{2}{\sqrt{\pi a}\int_{\mathbb R}e^{-16at^4}\,dt},
$$
where $N=\infty$ means continuous rotation. This is [AVERAGE (1)](AVERAGE.md).

**Scalar readings.** For $0\le\tau\le1$ form
$$
 A_\tau=\langle(1+2\tau\cos(2\phi))Y_\phi\rangle .
$$
Then
$$
 \mathbb E A_\tau=\mu_T+\tau\delta q_T,\qquad
 \operatorname{Var} A_\tau=(1+2\tau^2+o(1))V .                    \tag{2}
$$
After centring and scaling the limit is standard normal. At $\tau=1$ these weights preserve the direction-zero mean at every density. They attain the smallest leading variance among deterministic weights on the same grid or circle of uniformly bounded total variation reproducing constants and the prescribed cosine. Any nonnegative weights reproducing both have to concentrate at angle zero, since $\cos(2\phi)\le1$ with equality only there modulo $\pi$.

**Resolved receiver.** If separate linear readouts are possible, either of
$$
 B=\langle S_\phi\rangle+\delta P_0,\qquad
 B'=\langle S_\phi+\delta P_\phi\rangle
$$
preserves $\mathbb E Y_0$ exactly, has variance $\sim V$ and has a standard normal limit after centring and scaling. They need no extra propagation solves when the values at the receiver have been retained. In $B$ the correction is simply $Y_0-S_0$ on the same sample, with subscript zero denoting orientation. Even a general fixed smooth multiplicative gain $1+g$ with $g$ vanishing at the receiver tip works in $B$ with the corresponding observed correction. The cosine weights require the angular mean model in (1).

**When does the bias cost more than the variance saved?** Put $b=\mathbb E Y_0-(s+\delta q)$ and $d=\delta q_T$. For the continuum target $s+\delta q$,
$$
 \begin{aligned}
 \operatorname{MSE}(A_\tau)&=[b-(1-\tau)d]^2+(1+2\tau^2+o(1))V,\\
 \operatorname{MSE}(A_0)-\operatorname{MSE}(Y_0)
     &=d^2-2bd-(\sigma^2-V)+o(\sigma^2),\\
 \operatorname{MSE}(A_0)-\operatorname{MSE}(A_1)
     &=d^2-2bd-2V+o(V).
 \end{aligned}                                                  \tag{3}
$$
Thus the leading budgets for the squared bias at negligible $b$ are $\sigma^2-V$ against a single reading and $2V$ against the signed correction. Use strict margins on the indicated error scales. At any finite density the same comparisons are exact on using the actual variance differences instead. For the target $\mathbb E Y_0$ set $b=0$ exactly. The leading quadratic risk then has minimum at $\tau=d^2/(d^2+2V)$, an oracle choice if $d,V$ are unknown. No such inputs are needed for $A_1$ or $B$.

For instance take continuous means throughout this example. Halfway between the single and continuous-average crossings in [AVERAGE (6)](AVERAGE.md), the individual $Y_0$ escapes every bounded interval in probability. The uniform mean tends in mean square to $s$, missing $\delta q$ for fixed nonzero $\delta$. All three corrected means tend in mean square to $s+\delta q$. The unit standard deviation crossing for $A_1$ is earlier than for $B$ by $(\log 3)/(2\gamma)+o(1)$ in $X$, with $\gamma=\lambda D$. The grids and gains are held fixed while varying $X$ at a given $T$.

## 2. Why the leading noise hardly changes

The large contribution comes from a region where the laboratory gain differs little from one. Write $\widetilde U=U-\mathbb EU$. Uniformly in the orientation,
$$
 \|\widetilde Y_\phi-\widetilde S_\phi\|_2
       \le C|\delta|\sigma/r^2,\qquad
 \|\widetilde P_\phi\|_2\le C\sigma/r^2 .                       \tag{4}
$$
For $g$ as above the corresponding bound is $C_g\sigma/r$.

Here and in §3 we use the endpoint estimates for the **signed** inverse including the count changes. To see (4), in the receiver frame the scaled spatial variables of [FLAT §3](FLAT.md) give transverse coordinates $u_2/r^2,u_3/r$ up to rotation and reflection. Multiplying the receiver input by $r^2Q$ or $r^2Q_\phi$ costs at most a fixed polynomial in $u$, including all fixed scaled spatial derivatives. Therefore the tilted squared norm and the squared norms with these derivatives are bounded by constants times the original squared mass in FLAT (4), by the product and tail estimates there. For $rg$ the same follows from $|rg|\le C r(t+|\mathbf z|)$ with inward time $t$ and local position $\mathbf z$. On the tip patch $Xt\le C(X\Psi+\sum|u_j|^{p_j})$, and all fixed moments of $X\Psi$ cost at most powers of $\log X$. Derivatives of positive spatial order in scaled coordinates have at least one factor $1/r$ before multiplication by $r$.

The $O(L)$ endpoint multiplier bound and [FLAT (8)](FLAT.md) now give a variance bound $O(\sigma^2)$ for either scaled reading. The discarded orders, short times and reduction errors there are negligible even after any fixed polynomial loss in $X$, since all these inputs and their derivatives have at most such extra costs and the lab time gap is unchanged. This argument uses only upper bounds at a zero of the amplitude. Substituting a zero into a relative equivalent for nonzero tip amplitude would not justify (4).

By [AVERAGE](AVERAGE.md), $V/\sigma^2\gtrsim(\log r)/r$. Thus (4) costs $o(\sqrt V)$ in centred norm for every family of weights of bounded total variation, including all those in (2). It proves the two claims for the resolved receiver.

For the scalar weights first use the unmodified process. Put $V_2=\langle\operatorname{Cov}(S_0,S_\phi)\cos(2\phi)\rangle$. Its difference from $V$ is $O(\sigma^2/r)$ by [MITIGATION (3)](MITIGATION.md) and $1-\cos(2\phi)=2\sin^2\phi$. In particular $V_2\sim V$. The covariance depends only on angular difference and is even. Therefore for $C_\tau=\langle(1+2\tau\cos(2\phi))S_\phi\rangle$,
$$
 \operatorname{Cov}(S_\phi,C_\tau)=V+2\tau V_2\cos(2\phi)
$$
at every index of the given grid or circle. Since the cosine has mean zero and mean square $1/2$, the variance is $V+2\tau^2 V_2$. Any alternative weights of mass one and cosine moment $\tau$ give a difference from $C_\tau$ uncorrelated with it. This proves the minimum for the unmodified covariance and by (4) the leading lower bound for the perturbed readings. The exact mean in (2) follows from the same cosine identities.

The bracket proof of [MITIGATION §4](MITIGATION.md) applies with signed weights. For total variation $M$, use the probability measure of absolute weights divided by $M$ in Jensen's inequality and pay $M^4$ for fourth moments and $M^2$ for centred bracket norms. Here $M\le3$, and the retained integral variance stays $L^{2+o(1)}$. The continuous case follows as in [AVERAGE §2](AVERAGE.md). This proves the normal limits using (4). The single $Y_0$ has standard deviation $\sim\sigma$ and the same centred limit as $S_0$ by (4), proving (3) and the escape assertion. At fixed $T$ each deterministic linear combination still has the variance series with nonnegative coefficients of [MITIGATION §1](MITIGATION.md), by combining the difference kernels before squaring. For the displayed estimators with fixed weights the leading equivalent changes by $e^{2\gamma h}(1+o(1))$ under a bounded offset $h$ in $X$, giving the crossing comparison by monotonicity.

## 3. A later transition for the quadrupole itself

The direction-zero response derivative $q$ can be of interest on its own. It is also the continuum difference between two gain settings divided by their separation. The signed reading $P_\phi$ isolates this derivative at each orientation, with the gain pattern now carried with the apparatus. We claim
$$
 \operatorname{Var}P_0\sim\frac{\sigma^2}{4a r^4},\qquad
 \operatorname{Var}\left(\frac1\pi\int_0^\pi P_\phi\,d\phi\right)
 \sim\frac{D_a\sigma^2}{4a r^5}.                                 \tag{5}
$$
In particular the angular gain in the variance ratio is $D_a/r$, with **no logarithm**. Both limits are Gaussian after centring and scaling. For the grid mean of the $P_\phi$, the variance divided by $\operatorname{Var}P_0$ is asymptotic to
$$
 \begin{cases}
 1/N & N/r\to0,\\
 \displaystyle\frac1N\sum_{j\in\mathbb Z}\mathcal R(\pi j/c)
       & N/r\to c\in(0,\infty),\\
 D_a/r & N/r\to\infty ,
 \end{cases}
 \qquad
 \mathcal R(w)=\frac{64a}{Z}
     \int_{\mathbb R}t^4 e^{-16at^4-aw^2t^2}\,dt,\qquad
 Z=\int_{\mathbb R}e^{-16at^4}\,dt .                            \tag{6}
$$
It too has a standard normal limit after centring and scaling. In the notation $x=(\log T)/\gamma$, $r_x=x^{1/4}$, the continuous quadrupole crossing is
$$
 X_{*,P,\mathrm{av}}=X_{*,\mathrm{aligned}}
     +\frac{1}{2\gamma}\log\frac{4a r_x^5}{D_a}+o(1).             \tag{7}
$$
Thus at a schedule halfway from the ordinary angular crossing to (7), the ordinary continuous angular mean escapes every fixed bounded interval and the continuous quadrupole angular mean recovers $q$ in mean square. This statement concerns a different observable from the full $s+\delta q$.

### The scaled correlation

Use $r^2P_\phi$ in the mixed covariance calculation of [AVERAGE §1](AVERAGE.md). For angular distance $\theta$ modulo $\pi$, if $r\theta\to w$ finite we have
$$
 \frac{r^4}{\sigma^2}\operatorname{Cov}(P_0,P_\theta)
   \longrightarrow \frac{16}{Z}\int_{\mathbb R}t^4 e^{-16at^4-aw^2t^2}\,dt .  \tag{8}
$$
Indeed the only change in the two receiver factors is multiplication in their own scaled coordinates by $4(u_3^2-u_2^2/r^2)$. Here the multiplier is on the **input** to the endpoint operator. To justify replacing that endpoint, use [FLAT (5)–(8)](FLAT.md) with norms measured against the original unmodified input mass. The scaled spatial derivative bounds were verified in §2 above. The gradient bound for the modified tilted input follows from the same integration by parts with this polynomial in the amplitude. Its differentiated term costs $O(r^2)$ in window derivatives and the term involving the Laplacian of the cost still has expectation $O(X^2/\log X)$ with the polynomial squared, by the product estimate. This proves frequency localisation, and by the bounded higher scaled derivatives also localisation after each required scaled spatial derivative. The replacement error in each single retained integral therefore has norm $o(1)$ in units of the unmodified single standard deviation, by FLAT (8). For the mixed products Cauchy–Schwarz suffices at this bounded $r\theta$ scale.

In the bisector variables of AVERAGE (4), with long coordinates $z=rt$, $z'=v-rt$, the two scaled receiver multipliers both tend to $4t^2$. The short coordinates there are bounded on each compact rescaled set. The exponential tail estimates in the same proof still hold after multiplying by fixed polynomials in the short coordinates, $t$ and $v$. This gives (8). Integration by parts gives $\int t^4 e^{-16at^4}\,dt=Z/(64a)$, proving the single variance in (5) and the normalised profile $\mathcal R$.

For integration over the full circle we need the stronger envelope
$$
 \frac{r^4}{\sigma^2}|\operatorname{Cov}(P_0,P_\theta)|
                  \le \frac{C}{(1+r\sin\theta)^5}.             \tag{9}
$$
Return to the spatial cells of [MITIGATION §3](MITIGATION.md). In a receiver input cell $m$ of side $b=T/\sqrt X$, the multiplying factor $r^2Q_\phi$ is bounded by $C(1+|m|)^2/r^2$, since the boost leaves transverse positions unchanged. Thus the norm bound in MITIGATION (4) after taking square roots has this extra factor. The same is true in (5) with output cell $l$ in place of $m$. Indeed $(1+|m|)^2\le(1+|l|)^2(1+|l-m|)^2$, and the extra polynomial is summable against the exponential transfer estimate there, with boundedly many neighbouring cells handled directly.

Use the resulting two receiver bounds in the mixed ordered isometry. Retain the receiver exponentials and sum in the source cell against the central exponential in the cell difference. In units of the unmodified variance the bound is
$$
 \frac C{r^5}\sum_{l\in\mathbb Z^3}
   (1+|l|)^4 e^{-c(h_0(l)+h_\theta(l))}
 \le \frac{C'}{r^5(1/r+\theta)^5},\qquad 0\le\theta\le\pi/2 .
$$
The factor $1/r$ in addition to $1/r^4$ comes from normalising by the single aligned overlap. In the bisector frame $h_0+h_\theta$ bounds a constant times $|x|+|y|+(1/r+\theta)|z|$ from below. Integration over cells gives the last inequality. The omitted terms cost less than every inverse power of $r$ as in (4). This proves (9).

### From the profile to the experiment

Now $\mathcal R(0)=1$ and
$$
 \frac2\pi\int_0^\infty \mathcal R(w)\,dw
   =\frac{64a}{Z\sqrt{\pi a}}\int_{\mathbb R}|t|^3e^{-16at^4}\,dt
   =D_a .
$$
Equations (8)–(9) give the continuous result by dominated convergence. In the sparse case of (6), all nonzero separations contribute $O((N/r)^5)$ to the row sum by (9). In the intermediate case apply dominated convergence on the integer index, counting positive and negative separations. For a dense grid the mesh in $w$ tends to zero, (8) gives uniform convergence to a continuous function on compact sets by its sequential form, and (9) bounds the tails by an integrable decreasing function. This gives the Riemann limit in (6).

The same martingale argument as in §2 applies. The signed windows have uniform smooth bounds and the same lab time gap and tilt, so the bracket and fourth moment estimates apply as before. The retained variance loses at most a fixed power of $X$ by (5)–(6), remaining $L^{2+o(1)}$. The inversion giving (7) is the argument of [AVERAGE (6)](AVERAGE.md), using the multiplier in (5) over a displacement of order $\log x$. The normal limit and the $O(T^{-2})$ mean error give the stated separation.

## 4. Certifying that the continuum response really changes

Use null coordinates $u=(t-x)/\sqrt2$, $v=(t+x)/\sqrt2$ centred at each window, and put $p=(y,z)$, $M=\sqrt2R\ge M_*=4\sqrt2$. Write
$$
 f(d)=e^{-\log^2d}\mathbf1_{d>0},\qquad
 B=v^2+y^2+4z^4,\qquad F(u)=f(1/4-B-u^2)
$$
with zero extension understood. A prime on a coordinate denotes the receiver. Define $I_{ij}$ as $4\pi M$ times the continuum reading with receiver multiplier $(y')^{2i}(z')^{2j}$. Since the lab time gap is positive, the retarded kernel is $\delta(2(u'-u)(M+v'-v)-|p-p'|^2)/(2\pi)$. Integration in $u'$ gives
$$
 I_{ij}=\int (y')^{2i}(z')^{2j}\frac M{M+v'-v}
   \int F(u) F_{\rm rec}(u+h)\,du\,dv\,dp\,dv'\,dp',
 \qquad h=\frac{|p-p'|^2}{2(M+v'-v)} .
$$
In particular $s=I_{00}/(4\pi M)$ and $q/s=4(I_{01}-I_{10})/I_{00}$.

First set $h=0$ and replace the rational factor by one. Put
$$
 F_{ij}(u)=\int y^{2i}z^{2j}F(u)\,dv\,dp,\qquad
 K_{ij}=\int F_{00}F_{ij}\,du .
$$
At zero shift averaging over simultaneous reversal of $v,v'$ puts the rational factor between $1$ and $1+(v'-v)^2/31$ since $|v'-v|\le1$. The cross term vanishes by parity. In a section the additional moment of $v^2$ is $F_{i+1,j}/(2i+1)$ by polar integration in $v,y$. Thus restoring the denominator at zero shift increases $K_{ij}$ by at most
$$
 H_{ij}=\frac1{31}\int\left(F_{10}F_{ij}
                         +F_{00}F_{i+1,j}/(2i+1)\right)du .
$$

The two longitudinal profiles are nonnegative, even and decreasing on the positive axis. Their overlap is maximal at zero shift by decomposing each into indicators of centred intervals. Its derivative at zero vanishes and its second derivative is bounded in magnitude by $\|\partial_uF\|_2\|\partial_uF_{\rm rec}\|_2$ by integration by parts. Write $A=1/4-B>0$, $k=-2\log A/A$. We have
$$
 \|\partial_u F\|_2^2\le 2 f'(A)\int F(u)\,du
       \le 2\sqrt{\pi k}\,f(A)^2=:g(B)^2 .
$$
Indeed $f'$ is increasing on $(0,1/4]$ since $4\log^2d+2\log d-2>0$ there. Use $4u^2 f'(A-u^2)^2\le4u^2f'(A)f'(A-u^2)$ and integrate by parts. The last inequality follows from $f(A-u^2)\le f(A)e^{-ku^2}$ by log concavity. Set $g=0$ if $B\ge1/4$.

Define $D_{ij}^{(k)}=\int |p|^{2k} y^{2i}z^{2j}g(B)\,dv\,dp$. The Taylor bound on the overlap costs $h^2/2$ times the two derivative norms. Average $M/(M+v'-v)^3$ over reversal. Its upper bound is the average at $v'-v=\pm1$, $M=M_*$ by convexity in the difference and monotonicity in $M$. Under reversal of $p$ alone, the average of $|p-p'|^4$ is at most $|p|^4+|p'|^4+6|p|^2|p'|^2$. Consequently
$$
 \begin{aligned}
 E_{ij}&=\frac{M_*}{16}\left((M_*-1)^{-3}+(M_*+1)^{-3}\right)
 \left(D_{00}^{(2)}D_{ij}^{(0)}+D_{00}^{(0)}D_{ij}^{(2)}
                            +6D_{00}^{(1)}D_{ij}^{(1)}\right),\\
 K_{ij}-E_{ij}&\le I_{ij}\le K_{ij}+H_{ij}.
 \end{aligned}
$$

For reproducibility, change variables to $v^2,y^2,4z^4$. Under $y^{2i}z^{2j}dv\,dp$ the volume up to $B=b$ is
$$
 \frac{\sqrt\pi\,\Gamma(1/2+i)\Gamma(1/4+j/2)}
      {2^{3/2+j}\Gamma(1+\alpha)} b^\alpha,
 \qquad \alpha=5/4+i+j/2 .
$$
Expand $|p|^{2k}$ by the binomial theorem. Both $f(1/4-u^2-B)$ and $g(B)$ decrease in $B$ because $f$ and $f'$ increase in their argument, and $g^2=2\sqrt{\pi f'(A)f(A)^3}$. [check_anisotropy.py](check_anisotropy.py) uses upper and lower sums on 1,536 equal cells each in $u^2,B\in[0,1/4]$, integrating these powers and the $du$ weights exactly up to ball rounding. In each cell the arguments at opposite corners differ by two mesh widths for the pulse. All decision bounds use real balls with 100 bits of working precision. Rounded outwards they give

| $(i,j)$ | Bounds on $10^6K_{ij}$ | Upper bound on $10^6E_{ij}$ | Upper bound on $10^6H_{ij}$ |
| --- | ---: | ---: | ---: |
| $(0,0)$ | $[75.44,76.42]$ | 0.618 | 0.100 |
| $(1,0)$ | $[1.519,1.542]$ | 0.021 | 0.00185 |
| $(0,1)$ | $[2.625,2.662]$ | 0.037 | 0.00331 |

These bounds imply (1). Running with `--check` also evaluates the unshifted integrals and denominator allowances independently by cylindrical quadrature, and checks the weights on finite grids and the profile integral. These additional floating point checks have no role in the inequalities.

## What remains open

The proof uses [the earlier angular analysis](AVERAGE.md) and the [prior comparison](PRIOR4.md). It gives no finite-density bound on the noise penalty. How large are the actual variance differences in (3) when each receiver has many sampled points? A perturbation of propagation could move the maximising ray or change the exponential rate. The small cost in (4) need not survive such a change.
