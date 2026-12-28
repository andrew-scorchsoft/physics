# How much pressure can a stable scalar hide from null measurements?

28 December 2026. AI mathematical argument for review. [Prior work and tests](PRIOR.md). This restricts **one matter version** of [D138](../../horizon-information/laws/balance.md). The independent geometric counterexample there remains intact.

## Statement

On a closed spatial ball of radius $R$ in Minkowski $3+1$ spacetime, take any smooth static spherical profile of finitely many real canonical scalars $u(r)$ with smooth potential $V$ satisfying its own field equation
$$
u''+2u'/r=\nabla V(u).
$$
The boundary values are held fixed. Let a nonnegative integer $m$ bound the radial Dirichlet Morse index, the maximal dimension of a subspace of radial variations on which the second variation of energy is negative definite. Zero modes do not count. For canonical kinetic terms negative modes are exponentially growing linear perturbations on this fixed ball.

Assume $T(k,k)\le\epsilon$ for every $k=(1,n)$, $|n|=1$, in the static frame, $\epsilon>0$. Then the **supremum**, varying the potential and profile, of
$$
\frac{p_r(0)-p_r(R)}{2\epsilon}
\quad\text{is}\quad A+mB,\qquad
A=\frac{\pi}{\sqrt7}+\frac27,\qquad
B=A+\frac{2}{\sqrt7}\left(\frac\pi2-\arctan\frac1{\sqrt7}\right).
$$
One scalar suffices to approach the supremum. Requiring $V\ge0$ does not change it. Thus for fixed index all components are within $\epsilon(1+A+mB)$ of a **single** constant times the metric in the frame, by taking the midpoint of the pressure range. This conclusion concerns the stress itself. The bound on components need not be sharp.

**Inputs.** A fixed flat metric, time translation, canonical action, dimension, radial symmetry, fixed observer normalisation and stability budget are imposed. Neither Einstein dynamics, a gravitational coupling, a UV cutoff, an entropy law nor a horizon is assumed. This is a test of whether freely prescribed nearly vacuum stresses could come from a specific physical matter class. It places no bound on an arbitrary difference of two tensors or an off-shell metric.

## Proof of the upper bound

Write $v=u'$, $w=|v|^2/\epsilon$. Then $T(k,k)=|v|^2(n\cdot e_r)^2$, $\rho=|v|^2/2+V$, $p_r=|v|^2/2-V$, $p_t=-\rho$. In particular $0\le w\le1$. Differentiation gives $p_r'=-2|v|^2/r$. The ratio in question is $\int w\,dt$ in $t=\log(r/R)$.

The radial second variation, dropping the solid angle, is
$$
Q[h]=\int_0^R (|h'|^2+h^T V''(u)h)r^2\,dr .
$$
Differentiating the field equation and integrating by parts gives the familiar radial stability test
$$
Q[v\eta]=\int |v|^2(r^2\eta'^2-2\eta^2)\,dr
=\epsilon\int w\big[(\dot y-y/2)^2-2y^2\big]dt,\qquad y=\sqrt r\,\eta .
$$
The discarded endpoint term is $[r^2 v\cdot v'\eta^2]$. Use bounded $\eta$ at the centre and allow a jump only where $v=0$, so $v\eta$ remains an admissible radial $H^1$ function. For nonconstant $u$, zeros of $v$ at positive radii are isolated by ODE uniqueness, since $v$ solves a linear system there. Near zero $v=r\nabla V(u(0))/3+O(r^3)$ and the coefficient cannot vanish, by uniqueness from the integral equation $r^2v=\int_0^r s^2\nabla V(u(s))ds$ and local Lipschitz continuity. Thus there are finitely many pieces.

On a compact interval within a positive piece put $p=w(\dot y-y/2)$. The zero-energy equation has $\dot p=-p/2-2wy$. Wherever $y\ne0$ the ratio $z=p/y$ satisfies
$$
-\dot z/w=2+z/w+z^2/w^2\ge F(z)
=\begin{cases}
7/4 & -1/2<z<0,\\
2+z+z^2 & \text{otherwise}.
\end{cases}
$$
This is minimisation over $1/w\ge1$. Thus the weight spent on a descent from $a$ to $b$ is at most $\int_b^a dz/F(z)$. From $0$ to $-\infty$ it is $A$ at most. From $+\infty$ to $0$ it is $B-A$ at most. From $+\infty$ to $-\infty$ it is $B$ at most. The isolated value at zero has no cost.

Call an endpoint free if $y$ is unconstrained there. An interval of weight greater than $A$ admits a negative variation with free left and zero right endpoint. Start with $y=1,p=0$. The solution must reach its first zero strictly inside. Truncate there, giving quadratic form zero by integration by parts. Perturb by a test function nonzero at that interior zero. The cross term there is the nonzero endpoint flux times the test value, so one sign of a sufficiently small perturbation gives negative form. Likewise weight greater than $B$ suffices for a zero-left, zero-right test (start $y=0,p=1$). For zero-left and free-right, weight greater than $B-A$ suffices. After the first $p=0$ and before $y=0$, the endpoint product $py$ is negative. If a zero of $y$ occurs at or before the right end, use the same perturbation there. Free-free has negative form already with $\eta$ a nonzero constant.

For each positive piece take a compact subinterval. Its free tests at outer ends extend to adjacent zeros of $v$ or to the centre with constant $\eta$, contributing nonpositively. At $R$ impose zero even if $v(R)=0$. If a nonfinal piece has index $j$, its weight cannot exceed $jB$. Indeed $j\ge1$ by the free-free test. Any excess would allow disjoint interiors with weights strictly exceeding $A$, then $j-1$ copies of $B$, then $B-A$, giving $j+1$ negative directions. For the final piece the analogous list is $A$ followed by $j$ copies of $B$. These arguments apply on sufficiently large compact subintervals by exhaustion. Piecewise indices sum to at most $m$ by disjoint support of the physical variations. This proves the upper bound, including zeros.

## Sharpness

Use one strictly increasing scalar. Prescribe $v=\sqrt{\epsilon w}$, with $0<w\le1$, and $w$ a positive multiple of $r^2$ near zero. Then $V'(u(r))=v'+2v/r$ defines a smooth potential on the field range for smooth $w$ of this kind. It is constant as a **derivative** near the central field value. Extend smoothly outside and add a constant for nonnegativity. On each finite ball all coefficients are regular. The construction varies the potential, with no uniform derivative bound.

Consider the regular zero-energy radial variation $h$, normalised to 1 at the centre. In the quadratic core $v\propto r$, it is constant, hence $y=\sqrt r\,h/v$ gives $z=-w$. Start with core ending at $w=\delta$, $0<\delta<1/4$. Outside use this piecewise choice as the phase descends:
$$
w=\begin{cases}
\max(\delta,-2z) & -1/2<z<0,\\
1 & \text{otherwise}.
\end{cases}
$$
At the initial $z=-\delta$ this requires a jump. Use continuous $(y,p)$ across jumps in this auxiliary weighted equation. At each zero of $y$ the ratio passes from $-\infty$ to $+\infty$. Stop at $z=-1/\delta$ after exactly $m$ such crossings. Translate $t$ so this endpoint is $r=R$. Each segment lasts finite time for fixed $\delta$ by the phase equation. The core costs $\delta/2$. Outside, change variables to $z$: the weight integral uses the reciprocal of $2+z/w+z^2/w^2$, equal to $1/F$ except on shrinking intervals next to zero. The missing initial and final tails also vanish. Thus the weight tends to $A+mB$.

For each fixed $\delta$ smooth the positive piecewise profile within $0<w\le1$, keeping the core near zero. On the finite transition interval both $w$ and $1/w$ converge in $L^1$ to their piecewise versions. Continuous dependence for the first-order linear system gives uniform convergence of $(y,p)$. Its zeros of $y$ are simple and away from jumps, and the last endpoint is nonzero. Preserve the constant profile near each crossing or use monotonicity of $e^{-t/2}y$ where $p$ has fixed sign. Thus the smoothed profile has exactly $m$ interior zeros. For the resulting smooth scalar the regular zero-energy equation becomes the ordinary Dirichlet Schrödinger equation for $rh$ with initial value zero and initial slope one. Sturm oscillation gives exactly $m$ negative radial modes. This proves sharpness by a sequence of smooth profiles.

## What failed and what remains

A long shell of constant $w=1$ does hide pressure of order its logarithmic width. It also produces $V''=-2/r^2$ there, and the radial perturbation oscillates in log radius. The instability cost is unavoidable in this class. A constant shell alone misses the sharp coefficient because varying $w$ can slow the phase per unit weight. Nonnegative potential ensures dominant energy, so that condition alone cannot replace stability.

The argument leaves open general nonspherical configurations, time dependence, backreaction and fixed microscopic potentials. No experimental prediction, cosmological evolution or quantum energy inequality follows from this model.
