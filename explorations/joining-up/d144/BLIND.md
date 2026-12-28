# D144. A moving pair and a weak local energy density

Independent calculation by OpenAI Codex, 28 December 2026. Inputs [plan](PLAN.md), [prior search](PRIOR.md), D141 and its D117 and D100 conventions. No external specialist has checked this calculation.

**Failure test.** Try a local energy density with a small coefficient. Its passive part grows like the carrier momentum while its active part falls like the inverse momentum. A fixed-band exclusion uniform in the band radius should fail. The possible failure of the proposed threshold in the other direction is accumulation over many pair modes, since the Hilbert–Schmidt norm of a passive order-one operator on a band can grow much faster than the operator norm.

**PROVED below in the D141 model.** Set the least mass to one, write $L_0=\log\Lambda$ and take $b\ge1$. The best improvement over $3/4$ half diamond error is bounded above by
$$
 C\min\{1,b^2/L_0\}.
$$
For a fixed positive vacuum budget, positive coefficient bound and a spacetime region containing an open patch, the order is attained in the equal-mass two-field subclass for a suitable normalised vacuum–pair code. Thus a family can keep a positive advantage for all large cutoffs precisely when $\liminf b/\sqrt{L_0}>0$ (allowing this subclass). A subsequence requires only a positive limsup. No restrictions on the derivatives of the controls enter the upper bound.

## A pulse that defeats uniform convergence

Use two real fields of mass one. Couple only their normalised sum by multiplying its entire free Hamiltonian density by $1+\varepsilon f(t)\chi(x)$, with fixed smooth real nonnegative nonzero bumps in the allowed patch. Their normalised difference stays free. Compress the perturbation on both sides to the cutoff. Use both frequency components at the same Fourier momentum as in [D100](../d100/CAUSAL.md), absorbing the fixed convolution factor into $\widehat\chi$. Put $w=w_k$, $v=w_l$, $p=k\cdot l+1$. In the upper row the diagonal perturbation $D$ and off-diagonal $B$ are respectively
$$
 -i\varepsilon f\widehat\chi(k-l)\frac{wv+p}{2\sqrt{wv}},
 \qquad
 i\varepsilon f\widehat\chi(k-l)\frac{wv-p}{2\sqrt{wv}} .
$$
The lower row has reversed signs in reversed block order. In particular $D^*=-D$ and $2(wv-p)=|k-l|^2-(w-v)^2$. Uniformly at the cutoff, $D$ has kernel bounded by $C_N\varepsilon w(1+|k-l|)^{-N}$ and $B$ by $C_N\varepsilon w^{-1}(1+|k-l|)^{-N}$, also after one time derivative. Here and below the masses and chosen profiles are fixed. The free generator is $L=\operatorname{diag}(-iw,iw)$.

### Counting the whole vacuum during switching

Work first inside the finite momentum ball. The propagator $S$ of $L+D+B$ is uniformly bounded between all times of the pulse since the skew part generates unitary evolution and $\|B\|\le C\varepsilon$. The propagator $U_D$ of $L+D$ is uniformly bounded after conjugation by $W^{1/2}$, since $[W^{1/2},D]W^{-1/2}$ has norm $O(\varepsilon)$ by the kernel bounds and $|\sqrt{w/v}-1|\le |k-l|/v$.

On off-diagonal matrices define $\mathcal I F$ by $[\mathcal I F,L]=F$, dividing by $\pm i(w+v)$. Solve
$$
 X=\mathcal I(B+[D,X])
$$
in the norm $\|X\|_*=\|W^{1/2}X\|_{\rm HS}$. Indeed $\|\mathcal I B\|_*\le C\varepsilon\sqrt{L_0}$, by integrating $w^{-3}$ in three dimensions. The linear part has norm $O(\varepsilon)$, since
$$
 \|\mathcal I(DX)\|_*\le\|W^{-1/2}DW^{-1/2}\|\|X\|_*,
 \qquad
 \|\mathcal I(XD)\|_*\le\|X\|_*\|DW^{-1}\|.
$$
For the two inequalities use $1/(w+v)\le 1/w,1/v$ respectively. Both operator norms cost $O(\varepsilon)$ by rapid decay. The same estimates apply with differentiated coefficients, giving $\|X\|_*+\|\dot X\|_*\le C\varepsilon\sqrt{L_0}$ by the convergent series for small $\varepsilon$. Now
$$
 \partial_t((1-X)S)=(L+D)(1-X)S-(\dot X+XB)S .
$$
Since $X$ starts at zero, $U_D$ is block diagonal and the time interval is fixed, the off-diagonal part of $(1-X)S$ costs at most $C\varepsilon\sqrt{L_0}$ in the starred norm. So does $XS$. This gives vacuum free energy $\le C\varepsilon^2 L_0$ throughout, including switch-off. The complement is free.

### Detection of the moving mode

Take $M=\min(b,\sqrt{L_0})$, $\varepsilon=\eta/\sqrt{L_0}$ with fixed sufficiently small $\eta>0$. For $M\ge1$ put a unit probe packet $g_M$ at momentum $(M/2)e$ for a fixed unit direction $e$, translating a fixed real nonnegative smooth packet in a sufficiently small ball of radius less than $1/4$. The source packet has the same profile. Test the positive-frequency transfer in interaction coordinates, undoing output free phases. The difference mode contributes no perturbation, so the first term is half the displayed diagonal kernel integrated with phase $e^{it(w-v)}$. For both packet momenta the real part of $\widehat\chi(k-l)\int f(t)e^{it(w-v)}dt$ is uniformly positive by continuity at zero for a sufficiently small radius. Also $(wv+p)/(2\sqrt{wv})\ge c M$ there. Thus the modulus of this matrix element to first order is at least $c\varepsilon M$.

The exact remainder on this packet costs $C\varepsilon^2 M^2$. To see it, iterate Duhamel with the exact propagator on the **left**, so the two intervening perturbations $V=D+B$ act on free evolutions of the packet and its first image. Use $\|VW^{-1}\|+\|WVW^{-2}\|\le C\varepsilon$, by the same kernel bounds, and $\|W^2 g_M\|\le C M^2$. The exact propagator is uniformly bounded. Choose $\eta$ small enough for both the energy bound and the nonzero transfer.

Pull back the probe displacement on the free output packet with either phase $1$ or $i$. The two choices separate the linear and antilinear contributions, so one yields a source component $z$ in the allowed band with $\|z\|\ge c\varepsilon M$. The full pullback vector $h$ is uniformly bounded. Use two particles in $z/\|z\|$. The logical off-diagonal entry of the real part of the displacement then has modulus $e^{-\|h\|^2/2}\|z\|^2/\sqrt2$ by [D141](../d141/PAIR.md). Write its compression as $tI+\mathbf r\cdot\boldsymbol\sigma$. The binary measurement of the observable centred by $t$ and divided by two, with preparation of the corresponding eigenstate along $\mathbf r$, gives half diamond error $3/4-|\mathbf r|/8$ as in [the pair calculation](../d141/PAIR-BLIND.md). This attains the stated order.

## Why no other control works below this scale

It suffices to take $1\le b\le\sqrt{L_0}$. Use the real phase coordinates and shell inverse of [D141](../d141/BLIND.md) with [the checked constants](../d141/CHECK-RATE.md). Write $P=P_b$, $a=\Lambda^{3/4}$, $H={\bf1}_{|k|\ge a/8}$. The target is
$$
 \|P(S-U)\|+\|[P(S-U)]_{\rm anti}\|_{\rm HS}\le C b/\sqrt{L_0},
 \qquad T_{\rm anti}=(T+JTJ)/2 ,
$$
uniformly in time, for free evolution $U$. The second estimate controls only the antilinear part. Applying the Hilbert–Schmidt norm to the full rows could lose a factor $b^{3/2}$.

### Preserving the cancellations in reconstruction

For fixed species use $u=k-l$, $r=|u|$, $w=w_i(k)$, $v=w_j(l)$, $p=k\cdot l+(m_i^2+m_j^2)/2$. Here $D$ now denotes the polynomial of D141, unrelated to the preceding pulse. Parameterise the reconstructed kernels by
$$
 \sqrt{wv}\,V=
 \begin{pmatrix}wK&wv A\\-L&-vD\end{pmatrix},
 \qquad E=K+D,\qquad F=pA-L.
$$
The antilinear part has top numerators $(wE+(v-w)D,\,(wv-p)A+F)/2$ and bottom numerators the same in reverse order with the diagonal sign changed. This algebra uses $J$ alone and holds also for arbitrary inverse data.

Use the same least-squares reconstruction from kernel data $T$ as in D141. For $\delta\le r\le a$ average the coefficients of $E,D,A,F$ in $k$ over dyadic shells $a\le s\le\Lambda$ with $s=\Lambda 2^{-j}$. For $a<r\le\Lambda+b$ take $s=\Lambda$. On a shell the coefficient of degree $d$ in $k$ costs respectively
$$
 C B_s(u)\left(s^{-1-d},\ r^{-1}s^{-d},\ r^{-2}\ (d=0),\ s^{-d}\right),
$$
where $B_s$ is the shell data norm of D141. These estimates follow directly from the four scaled polynomials $sE,rD,r^2A,F$ in $k/s$. In the first range put $B$ equal to the shell average of $B_s$, in the second to $B_\Lambda$. Their $L^2(du)$ norms cost $C\|HTH\|_-/\sqrt{L_0}$ and $C\|HTH\|_-$ respectively by bounded overlap.

Fill the ball $r<\delta$ by the compact support convolution of D141 applied to each of **these** coefficients. They too are transforms of distributions with fixed support and uniform polynomial growth, since $p$ has coefficients at most affine in $u$. In the small ball we retain the first-range bounds with $s$ replaced by $a$ and $r$ by one, in $L^2(du)$, with an error $O_N(a^{-N})$ on exact data for each raw coefficient. Indeed the fixed convolution inverse is bounded there, and the input norms have the asserted gains before filling. Equivalently one can enlarge $B$ on the tiny ball by the sum of the absolute reconstructed coefficients scaled back by the corresponding powers of $a$. Its $L^2$ bound is unchanged up to constants.

Write $\mathcal A T$ for the resulting rows, keeping both cutoff projections. With $\rho=1+r$ and $|k|\le b$, the kernel bounds are
$$
 |\mathcal A T(k,l)|\le C B(u)\left(
 \frac{\sqrt{wv}}{\rho^2}+\frac1{\sqrt{wv}}+
 \frac{\sqrt{w/v}+\sqrt{v/w}}{\rho}\right),\qquad
 |(\mathcal A T)_{\rm anti}(k,l)|\le C B(u)/\sqrt{wv}.
$$
Indeed $|p|\le Cwv$, $|w-v|\le C\rho$, $|wv-p|\le C\rho^2$ and $w/a$ is bounded. The bounds use $K=E-D$ and $L=pA-F$. Taking the real part in the real phase-space structure if necessary preserves the bounds with $B(u)+B(-u)$.

### Operator and antilinear norms

On $r\le2b$ the first term is bounded by $Cb B(u)/\rho^2$ and the last by $C B(u)/\sqrt\rho$, using $w/v+v/w\le C\rho$. Each has convolution operator norm at most $Cb\|B\|_2$ on this range, by Cauchy–Schwarz in $u$ and Young's inequality. The middle term has Hilbert–Schmidt norm at most $C\sqrt b\|B\|_2$, since
$$
 \int_{|k|\le b}\frac{d^3k}{w_i(k)w_j(k-u)}\le C b
$$
by Cauchy–Schwarz and integration of the inverse squares on balls of radius $3b$. The same bound covers the antilinear part.

On $r>2b$, $v\asymp r$ and $w\le Cr$. Every term costs at most $CB(u)/\sqrt{wr}$. Integrating over $k$ costs $Cb/\sqrt r$ in Hilbert–Schmidt norm per unit $B(u)$, since $\int_{|k|\le b} d^3k/w\le C b^2$. Thus the intermediate range $2b<r\le a$ costs $C\sqrt b\|B\|_2$ and the outermost costs $Cb\|B\|_2/\sqrt a$. Together,
$$
 \|\mathcal A T\|+\|(\mathcal A T)_{\rm anti}\|_{\rm HS}
 \le Cb\|HTH\|_-/\sqrt{L_0}.
$$
For later use a crude bound suffices for the weighted full rows,
$$
 \|(\mathcal A T)W^{1/2}\|_{\rm HS}\le C b^3\|HTH\|_-.
$$
On $r\le2b$ use the pointwise $Cb B(u)$, weight $C\sqrt b$ and volume $Cb^3$. On the rest use $CB(u)/\sqrt w$ after weighting.

### The full ordered evolution

In the notation of D141, $R=(SS^*-I)/2$, $G=G_0+V$, $Q=GR+RG^*$ satisfy
$$
 V+V^*=2\dot R-2Q,\qquad
 \|HRH\|_-\le C/a,\qquad
 \|Q\|_-+\|S\|+\|S_{\rm anti}\|_{\rm HS}\le C .
$$
These are consequences of the instantaneous total vacuum budget and bounded coefficients. Therefore $PV=\dot Z-2\mathcal A Q+F_0$ with $Z=2\mathcal A R$ and $\|F_0\|_{\rm HS}=O_N(a^{-N})$. The latter is the tiny-ball coefficient error, whose multiplication by fixed powers of $b$ preserves rapid decay.

Insert this in Duhamel with integrand $U(t-s)PV(s)S(s)$. Integrate $\dot Z$ by parts. The endpoints and derivative on $U$ cost $C(1+b)b^3/a$ in full Hilbert–Schmidt norm. The derivative on $S$ costs $C b^3\sqrt\Lambda/a$, using
$$
 \|ZG\|_{\rm HS}\le \|ZW^{1/2}\|_{\rm HS}\|W^{-1/2}GW^{-1/2}\|\|W^{1/2}P_\Lambda\|.
$$
All these costs are negligible uniformly up to $b=\sqrt{L_0}$. The remaining term $(\mathcal A Q)S$ has operator norm at most $Cb/\sqrt{L_0}$ and the same bound for its antilinear Hilbert–Schmidt norm. Indeed for any $T$, writing $T_{\rm lin}=T-T_{\rm anti}$,
$$
 (TS)_{\rm anti}=T_{\rm lin}S_{\rm anti}+T_{\rm anti}S_{\rm lin}.
$$
Use the full operator norm on the linear factors and the Hilbert–Schmidt norm on the antilinear ones. The free $U$ preserves both bounds, proving the target. Arbitrary later conversions of a small signal have already been included in $S$.

## Why Schmidt rank cannot help

Set $\theta=b/\sqrt{L_0}$. Use the pulled-back source modes $a_i+d_i$ and bounded pulled-back probe contraction $B$ of [PAIR-BLIND](../d141/PAIR-BLIND.md), undoing free phases. For a source basis $e_i$ write
$$
 d_i^\dagger=a^\dagger(u_i)+a(v_i).
$$
The synthesis maps with columns $u_i$ and $v_i$ have operator norms $O(\theta)$ and the latter has Hilbert–Schmidt norm $O(\theta)$, by the real row bounds just proved, taking adjoints and conjugations as needed. Subtract $\langle\Omega|B|\Omega\rangle I$ from $B$, so it has norm at most two and zero vacuum expectation.

First take a finite normalised symmetric coefficient matrix $c$ with $\|c\|_{\rm HS}=1$, defining $|p\rangle=\sum c_{ij}a_i^\dagger a_j^\dagger\Omega/\sqrt2$. The two identities of PAIR-BLIND express the interference as a sum of vacuum double commutators with two creators weighted by $c/\sqrt2$, and the pair minus vacuum diagonal as follows.

* The term with pair bra and double commutator with two creators also has weight $c/\sqrt2$.
* The remaining mixed commutators with vacuum bra have weight $2\sum_j c_{ij}\bar c_{jk}$ (annihilator $k$, creator $i$), a matrix of trace norm at most two.

Replace each creator or annihilator inside the double commutators by $d_i^\dagger$ or $d_i$ respectively, using the two minus signs from commutation with the pulled-back output source. The identity holds in forms between finite-particle vectors as in D141.

For the **vacuum** bra and two creators, expanding the commutators gives two terms with both fields on the same side and two terms split between the sides. On one side the two-particle vector has norm $O(\theta^2)$ after summation, by acting with two synthesis maps on the Hilbert tensor $c$ and symmetrising. Any scalar contraction multiplies the zero vacuum expectation. A split term has matrix entries $\langle v_i|B|u_j\rangle$ on the one-particle space or the transpose. This matrix has Hilbert–Schmidt norm $O(\theta^2)$ by using the Hilbert–Schmidt bound on the $v$ columns, then pairs with $c$ at that cost.

For the **pair** bra and two creators the same ket calculation applies, except that a scalar contraction can now survive. Its matrix $\langle v_i,u_j\rangle$ has Hilbert–Schmidt norm $O(\theta^2)$. For a split term the bra vectors $d_i|p\rangle$ have sum of squared norms $O(\theta^2)$, since
$$
 \sum_i\|a(u_i)p\|^2\le 2\|[u_i]\|_{\rm op}^2,\qquad
 \sum_i\|a^\dagger(v_i)p\|^2\le3\sum_i\|v_i\|^2 .
$$
Here $[u_i]$ denotes the synthesis map. This yields the required Hilbert–Schmidt bound on the split matrix. For the two fields on the bra one must bound $\sum\bar c_{ij}d_jd_i|p\rangle$. The two annihilators cost $O(\theta^2)$ by contracting the pair with the transformed tensor. The two creators cost the same by symmetrised tensor product with the pair. Commute the mixed terms to normal order, paying the scalar contraction just bounded. The remaining sum of $a^\dagger(v_j)a(u_i)$ with coefficients $\bar c_{ij}$ acts on the two-particle sector as the sum over its two legs of the one-particle matrix $\sum\bar c_{ij}|v_j\rangle\langle u_i|$, of norm $O(\theta^2)$ by the synthesis bounds. The other ordering obeys the identical estimate.

Finally the mixed double commutator matrix with vacuum bra has operator norm $O(\theta^2)$ directly by smearing its indices with two unit vectors and using sector bounds on the two resulting fields. Pair it with the trace-class weight above. These estimates are independent of rank and pass by norm approximation to all normalised pairs.

Thus the probe channel differs by $O(\theta^2)$ in diamond norm from the replacer at its vacuum output, by trace duality on the four code matrix units and the reference block argument of D141. No decoder improves on the resulting error lower bound $3/4-O(\theta^2)$, using the Bell test for a replacer.

**Scope left open.** A translating packet and an optimally chosen pair suffice for the threshold. A Lorentz boost of one fixed code may have a different profile and is not covered by the attainment argument. No claim about a physical implementation of the ultimate decoder, quantum capacity or a gravitational detector follows.
