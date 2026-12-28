# Attacking the pressure bounds

A speed measurement could tell an observer how much gravitating mass must be present if a thin layer cannot evade the bound. Try an initially empty annulus with maximal radial stress, then a concentrated outer shell. A dependence on an unmeasured boundary pressure or a first-order contribution at arbitrarily small total compactness would defeat the exterior claim.

**Verdict.** Both pressure bounds survive these tests. In [PRESSURE](PRESSURE.md) the 49.5% is a lower bound on **enclosed mass**, relative to the inference with zero radial pressure. In [EXTERIOR](EXTERIOR.md) the second-order statement is **one-sided** and uses a cap on mass all the way out. These checks concern the proofs and numbers. They do not assess priority, any galaxy fit or dynamical stability.

## Can radial stress replace more than half the mass?

For the annulus, I started with the radial field equation and $m'\ge S$, in the notation of PRESSURE. If $q$ is constant,
$$
 (r^{1+2q}m)'\ge q r^{1+2q}.
$$
For $m(a)\ge0$ this gives a minimum ratio at $b$ of at least
$$
 \frac{1+2q}{2+2q}\big[1-(a/b)^{2+2q}\big].
$$
The sign of $1-2m/r$ allows the same comparison with a speed floor in place of $q$. For the general cap, start from $wm'\ge S$ and use $r^{(1+2l)/w}$ as the integrating factor when $w>0$.

An attack that saturates the one-sided inequality really does obey both sides of DEC **on the annulus**. Take $m(a)=0$, $z=(a/r)^{2+2q}$ and $u=q/(2+2q)$. Then
$$
 y=u(1-z),\qquad S=D=u[1+(1+2q)z],\qquad
 P/D=q-\frac{(1+q)(1+2q)z}{1+(1+2q)z}.
$$
The last ratio lies between $-1/2$ and $q$. This construction needs $S(a)=q$ at zero enclosed mass. A regular DEC core excludes it by the $(rS)'\le3D$ argument on the last positive interval of $S$. The stronger flat-speed result for $P\ge0$ also checks out, since direct substitution yields $2P\le 2(1+2q)y-q$.

At 200 km/s, I get $q=4.4506002242\times10^{-7}$, a ratio $0.49500023055249$ at $b/a=10$, and $0.99999899861684$ for the stated radial particle speed cap. Fourth-order Runge–Kutta with 1,000 equal steps in $\log r$ on $\dot y=q-(2+2q)y$ gave $0.49500023055241$ for the DEC saturation profile. At 10 kpc the direct SI conversions give $9.30005\times10^{10}$ solar masses and $4.50178\times10^{-5}$ Pa.

For Bound 2, $m\le M_b$ and $D\ge0$ give $\int K(y+S)dr\le M_bJ+wH(M_b-m(a))$. The factor $1-2M_b/a$ can multiply a lower limit for the mean only when non-negative. The separate large-mass case handles precisely that issue. The uniform 20% window yields $-0.2/\log(0.8)=0.896284$ in the stated limit. The alternative weighted formula uses the **upper** speed bound because the extra term on the left is $2(Q-q)m/r\ge0$. Point samples alone supply neither a positive lower envelope nor a positive lower limit on a bin average without further assumptions.

## Can a large stress gradient in the exterior beat the estimate?

My first check used DEC. Write $x=M/r<1/2$, use $u$ for the running radius and let a dot denote differentiation with respect to log radius. For $P\ge0$,
$$
 \dot S+\frac{D+S}{1-2y}S\ge-\frac{D+S}{1-2y}y.
$$
Here $0\le D+S\le2D$, so the integrating factor starting at $r$ stays below $\exp[2x/(1-2x)]$. Finite mass gives a sequence at infinity with $D\to0$, hence $S\to0$ on that sequence. Integrating outwards and using $\int_r^\infty 2mD\,du\le M^2-m(r)^2$ gives
$$
 S(r)\le \frac{\exp[2x/(1-2x)]}{1-2x}\,\frac{M^2-m(r)^2}{r^2}.
$$
This already rules out a positive first-order term for DEC, even if $D$ spikes. The finite-radius check in PRESSURE follows directly by integrating $(e^\Phi S)'$ with $e^\Phi/r$ non-increasing.

I then checked the stronger result in EXTERIOR without DEC. Use its $a,b,A,B$, $N=e^\Phi$, $J=a(rN)'$ and $J_0=b(rb)'=1-x$. The angular equation gives
$$
 \dot N=J/a-N,\qquad \dot J=J-aN+2PN/a.
$$
For the weighted difference $W=bJ-J_0N=bN(A-B)$, direct differentiation gives
$$
 \dot W-\frac{B(a-b)}{ab}W
 =N\left[(a-b)(B^2/a-b)+2bP/a\right]\ge0.
$$
This verifies the subtraction and sign in the comparison using the lapse itself. If $W$ ever becomes positive, it stays above a positive constant. Then $N\to1$, $a,b\to1$ and $B\ge1$ would force $q$ to stay above a positive constant, contradicting the finite log lapse. If $W=0$ at one radius, the integrating factor and the upper bound give $W=0$ thereafter. Strict positivity of the first term for $a>b$ forces $a=b$ on that tail. The equality, lapse and orbit consequences follow. No derivative fall-off is needed.

The pressure bound can be read off without expanding the mass inequality. Since $a\le1\le B$,
$$
 S=aA-\frac{1+a^2}{2}\le aB-\frac{1+a^2}{2}
 \le B-1=\frac{x^2}{b(1-x+b)}.
$$
The last expression is $x^2/2+O(x^3)$. This bound survives arbitrarily thin ordinary layers. For example, take $m$ rising linearly from zero at $r_0$ to $M$ at $r_0+\epsilon$, vacuum farther out, and $P=0$ in the layer. Starting at the outer edge with $A=B$, the equation $\dot A=-(A-a)^2/a$ has a uniformly bounded right side near that initial value since $a\ge b(r_0)>0$. Thus $A(r_0)\to B(r_0)$ and $S(r_0)\to B(r_0)-1$ as the width tends to zero. The example tests the exterior hypotheses only. A regular DEC core could not supply this inner pressure at zero mass.

**Failure of a two-sided reading.** On $r\ge r_0\gg M$, take $k=Mr_0/4$, $m=M-k/r$ and $N^2=1-2m/r$. Then $D=P=k/r^2$, $S=-D$, and $q=(M/r-2k/r^2)/(1-2m/r)>0$. These satisfy exterior DEC, yet $|S(r_0)|=M/(4r_0)$. Radial tension can reduce the speed at first order. Also, if density can have either sign, the limiting ADM mass need not cap all intermediate masses. The proof explicitly requires the cap.

**Left open.** How closely can a regular core and a specified physical stress law approach these separate annulus and exterior limits simultaneously?
