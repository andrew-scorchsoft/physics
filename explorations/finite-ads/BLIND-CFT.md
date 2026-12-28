# Which translated intervals determine chiral stress?

This checks what a boundary observer would need to measure to infer a local one-point function using intervals with a hard lower size limit. It concerns one chiral reparametrisation of the line vacuum with the other sector fixed. It gives no inference about the observability of a bulk horizon.

The first test is to hide a change of stress while preserving every measured chord. An infinitesimal null mode alone would not settle that test. For a positive inverse, one must avoid differentiating at a fixed endpoint if only common translations have been measured.

## KNOWN inputs and conventions

Take an increasing smooth diffeomorphism $f$ with $f'>0$. Write $c>0$ for the chiral central charge. With the same regulator as for the vacuum, define

$$
D_{ab}=\frac{f(b)-f(a)}{\sqrt{f'(a)f'(b)}},\qquad
\Delta S_{ab}=\frac c6\log\frac{D_{ab}}{b-a},\qquad
q=\frac{12\pi}{c}\langle T_{++}\rangle
=-\frac{f'''}{2f'}+\frac34\left(\frac{f''}{f'}\right)^2 .
$$

Here $D$ is signed. See [Sheikh-Jabbari and Yavartanoo](https://arxiv.org/pdf/1605.00341), (16)–(17), (25)–(30), (34) and the CFT discussion following it, with the unwrapped line vacuum and a single varying chirality. [Ecker et al.](https://arxiv.org/pdf/1901.04499), §§2–3, (2.6)–(2.12) and (3.1)–(3.4), give the Hill equation, factorisation and stress normalisation. Their one-endpoint derivative is unavailable in a fixed-length scan. The line has no winding or competing interval branches. Direct checks give $D_{ab}=b-a$ in vacuum and $D_{ab}=\sinh(k(b-a))/k$, $q=k^2$ for $f=e^{2kx}$ on a patch with $k>0$, matching the constant positive example in (21)–(22) of the former source.

## PROVED here · one length has an exact ambiguity

Fix $L>0$, any bounded patch, and any target $x_*$ therein. Choose a seed on the tile of length $L$ centred at $x_*$. It agrees with the identity near the tile ends. Take $f(x)=x+u(x)$ with $u,u',u''$ zero at $x_*$ and $u'''(x_*)$ prescribed. A rescaled smooth cut-off times a cubic does this with arbitrarily small $C^1$ size.

Extend to the next tile on the right by solving, for $a(t)=f(t)$ given on the preceding tile,

$$
b'(t)=\frac{(b(t)-a(t))^2}{L^2 a'(t)},\qquad b(t)=f(t+L),
$$

starting with the value at the shared boundary. On the left use reflection $f(x)\mapsto -f(-x)$. This enforces $D_{t,t+L}=L$ exactly. On the first join both sides agree with the identity nearby, by uniqueness. At each subsequent join the ODE already holds on the preceding side and its coefficients glue smoothly, so it continues the same smooth function. The identity solves every step. On a fixed tile the right-hand side is uniformly locally Lipschitz in $b$ near that solution when $a'$ stays near one. Continuous dependence gives existence and $C^1$ closeness on the tile for a sufficiently small $C^1$ seed. Only finitely many tiles are needed. Extend beyond all measured endpoints and smoothly cut the perturbation to zero in the spare margin, keeping $f'>0$ by that same closeness.

Every translated measurement is now the vacuum value, while $q(x_*)=-u'''(x_*)/2$ is arbitrary. With a fixed bump and sufficiently small amplitude this also gives distinct stresses in any positive smoothness ball of fixed finite order about vacuum. This construction does not assert a collision for data on the entire infinite line.

## PROVED here · three translated chords recover stress at every vertex

Use any distinct vertices $a,b,d$ whose three pairwise chords are recorded as functions of a common translation. Write $s_{ab}=\log|D_{ab}|$, $p_{ab}=\partial_a s_{ab}$ and use a dot for common translation. Only the $s$ and their dotted derivatives are measured. Define

$$
r_a=\frac12\left[\dot s_{ab}+\dot s_{ad}-\dot s_{bd}
+\frac{D_{ab}^2-D_{ad}^2}{D_{ab} D_{ad} D_{bd}}\right].
$$

Then

$$
q(a)=\dot r_a+r_a^2+
\frac{D_{bd}^2}{4D_{ab}^2D_{ad}^2}
-\frac12\left(D_{ab}^{-2}+D_{ad}^{-2}\right).
$$

To see this, direct differentiation gives

$$
p_{ab}=-\frac{f'(a)}{f(b)-f(a)}-\frac{f''(a)}{2f'(a)},\quad
p_{ab}-p_{ad}=-\frac{D_{bd}}{D_{ab}D_{ad}},\quad
\partial_b p_{ab}=D_{ab}^{-2}.
$$

Substitute $\dot s_{ab}=p_{ab}+p_{ba}$ in $r_a$ and apply the difference identity at $b,d$. This leaves $(p_{ab}+p_{ad})/2$. The functions $1/\sqrt{f'}$ and $f/\sqrt{f'}$ solve $y''=qy$ by differentiation. Their determinant $D_{ab}$ therefore has $\partial_a^2D_{ab}=q(a)D_{ab}$. Consequently $\dot p_{ab}=q(a)-p_{ab}^2+D_{ab}^{-2}$. Average the two such equations at $a$ and use the squared difference identity to obtain the formula. Permuting the three vertices needs the signed chords above. For a direct sign check, the vacuum gives $q=0$ even at an outside vertex.

For $[0,W]$ with all intervals of lengths $L,2L$ wholly inside it and $W>2L$, take the three points $t,t+L,t+2L$. Thus the recoverable set contains

$$
E=\bigcup_{j=0}^2 [jL,W-2L+jL].
$$

One-sided translation derivatives suffice at the edges. This covers the whole patch if $W\ge3L$. With a different convention for allowed translations, any translated triangle available on a non-degenerate range still gives all three vertex ranges.

### Sharpness at the patch edges

For $2L<W<3L$, any point outside $E$ lies in one of the two open strips $(W-2L,L)$ and its translate by $L$. Reflection about $W/2$ exchanges them. Consider the lower strip. Pick a small interval $[v,e]$ around the target inside it. Modify $a(t)=f(t)=t+\delta\phi(t)+\lambda\psi(t)$ there with smooth bumps supported in its interior. Choose $\phi$ cubic near the target, $\psi$ non-negative, non-zero and away from the target. On its translate solve the preceding ODE from $b(v)=v+L$. At the identity the linear response $w=\partial_\lambda b$ satisfies

$$
w'-2w/L=-\psi'-2\psi/L,\qquad
w(e)=-\frac4L\int_v^e e^{2(e-t)/L}\psi(t)\,dt\ne0.
$$

The implicit function theorem gives $\lambda(\delta)$ enforcing $b(e)=e+L$. ODE uniqueness makes $b=t+L$ near both ends. Set $f$ equal to the identity elsewhere. Only the paired strips can contribute changed endpoints of length $L$, and they match exactly. No length $2L$ touches them at an endpoint. Stress at the target changes for every sufficiently small non-zero $\delta$. This proves that $E$ is exact.

For $W<2L$ the one-length result applies. At $W=2L$ only one long chord is recorded. The same two-strip construction covers $(0,L)$ and $(L,2L)$. Even the three remaining points are ambiguous. Choose $0<\rho<L/2$ and seed $a(t)=f(L+t)$ on $[-\rho,0]$ as $L+t$ plus a small cubic perturbation near zero, vanishing near $-\rho$, and a control bump supported strictly between those neighbourhoods. Solve for $b(t)=f(2L+t)$ from $b(-\rho)=2L-\rho$ and use the same end derivative to impose $b(0)=2L$. Use identity on $[L+\rho,2L-\rho]$ and fill the remaining pieces by reflection across $L$ using $f(L-t)=2L-f(L+t)$. The pure cubic makes the reflection smooth at the centre. The construction preserves every length-$L$ chord, and $f'$ equals one at $0,L,2L$, preserving the long chord. Differentiating the ODE at zero yields $b''(0)=0$ and $b'''(0)=-a'''(0)\ne0$, so all three stresses change. Continue the short ODE beyond zero and cut off in a spare margin as before to extend to the line.

## PROVED here · sampling and noise on the recoverable set

Fix $W>2L$, $c,L$, and a positive bound $M$ on $\|q\|_{C^{m,\beta}([0,W])}$ for integer $m\ge0$, $0<\beta\le1$. Put $s=m+\beta$. Suppose each of $N$ deterministic interval queries has adversarial additive entropy error at most $\epsilon$. For large $N$ and small $\epsilon$ the best worst-case uniform error on $E$ is

$$
\asymp N^{-s}+\epsilon^{s/(s+2)} .
$$

Constants depend on the fixed parameters and regularity. The same rate applies to stress by rescaling. It concerns the number and precision of interval entropy values, with no model for how many copies of a state an entropy estimate would require.

**Upper bound.** Chords have uniform $C^{m+2,\beta}$ bounds under translation. Indeed take the two Hill solutions with identity initial matrix at zero. Their determinant at the two endpoints equals $D$ by the ODE and diagonal data $D_{aa}=0$, $\partial_b D_{ab}|_{b=a}=1$. The first-order system gives uniform bounds on both solutions and first derivatives by Grönwall's inequality, then $y''=qy$ gives the stated regularity by successive differentiation.

Both measured absolute chord lengths are uniformly bounded away from zero. Otherwise pass to a uniformly converging subsequence of $q$ by equicontinuity, and converging endpoint pairs by compactness. The limiting determinant stays non-negative for every ordered pair by continuous ODE dependence. A vanishing chord of length $L$ or $2L$ has at least one endpoint interior to $[0,W]$ since $2L<W$. Varying that endpoint with the other fixed gives a non-negative solution near an interior zero, with derivative zero there. Uniqueness contradicts unit slope in magnitude at coincidence. This also bounds the derivatives of the log chords uniformly to order $m+2$ with Hölder control.

Use three uniform scans on $0\le t\le W-2L$, with $\lfloor N/3\rfloor$ translations each. In the log chords the noise is at most $6\epsilon/c$. At a target translation take $m+3$ lattice sites within $O(d)$ and separated by order $d$, where $d$ is the larger of the grid spacing and $\epsilon^{1/(s+2)}$, rounding up to a grid multiple. One-sided sites work at either boundary. Interpolate each log chord with a polynomial of degree $m+2$. For orders $j=0,1,2$ its derivative errors are

$$
O\big(d^{s+2-j}+\epsilon d^{-j}\big).
$$

Indeed the differentiated interpolation weights scale as $d^{-j}$ and the Taylor remainder on the stencil is $O(d^{s+2})$. The recovery formula is smooth on the resulting bounded data and derivatives since the chords stay separated from zero. This gives the upper rate.

**Lower bounds.** Choose a smooth bump $\phi$ supported in $(-1,1)$, equal to $z^3/6$ near zero. For small $h$ take

$$
f_h(x)=x+\kappa h^{s+3}\phi((x-x_*)/h).
$$

For fixed sufficiently small $\kappa>0$ these are diffeomorphisms in the class. In the Schwarzian, the third derivative term has amplitude $O(\kappa h^s)$, and the squared second derivative term has amplitude $O(\kappa^2h^{2s+2})$. Rescaling the argument costs at most $h^{-s}$ in the stated norm, with smooth bounded denominators in rescaled coordinates. At $x_*$ the stress variable differs from vacuum by $-\kappa h^s/2$.

* For a noise obstruction, the numerator divided by $b-a$ is the interval average of $f_h'$. This and the endpoint derivatives differ from one by $O(\kappa h^{s+2})$. Hence every entropy differs from vacuum by $O(c\kappa h^{s+2})$. Choose $h$ a small constant times $\epsilon^{1/(s+2)}$ with $x_*$ inside $E$. A vacuum record is compatible with both states.
* For a sampling obstruction, run the protocol on vacuum. Its at most $2N$ endpoints leave a gap of length at least $(W-2L)/(2N+1)$ within $[0,W-2L]$. Put the bump inside this gap with $h$ a fixed fraction of that lower bound and centre $x_*$ at the gap midpoint. All queried endpoint values and first derivatives agree exactly with vacuum, hence so do all readouts, including for adaptive deterministic queries.

An estimator common to two records must incur at least half their stress separation on one of them. Taking the larger lower bound gives the asserted order. Without a regularity bound, even finitely many exact queries leave stress arbitrary at a specified point. A cubic bump can be supported away from every distinct queried endpoint except the target itself, where it preserves value and first derivative. Even a continuum scan with positive error allows arbitrarily large stress at a point by keeping the bump $C^1$-small.

## Limits

This blind derivation makes no priority claim. It establishes a conditional inverse on a particular state family. It leaves open what combined measurements distinguish both varying chiralities and how a physical entropy estimation procedure translates the deterministic error budget into a cost in copies. The result does not establish a general reconstruction of spacetime or a step towards unification.
